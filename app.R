library(shiny)
library(bslib)
library(DT)
library(rhandsontable)
library(tidyverse)
library(data.table)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(viridis)
library(jsonlite)
library(visNetwork)
library(svglite)
library(shinycssloaders)
library(plotly)

options(shiny.maxRequestSize = 300 * 1024^2)

# ==============================================================================
# 1. CONSTANTS & DOMAIN CATALOGS
# ==============================================================================

`%||%` <- function(a, b) if (!is.null(a)) a else b

SYSTEM_SAMPLE_COLS <- c("Include", "Raw_Header", "Custom_Sample_Name", "Sample_Type", "Injection_Order")

KNOWN_DB_PREFIXES <- c(
  "HMDB", "CHEBI", "KEGG", "LM", "LIPIDMAPS", "PUBCHEM", "CID", "SID",
  "CAS", "INCHIKEY", "METLIN", "MASSBANK", "GNPS", "MSDIAL", "REFMET",
  "SWISSLIPIDS", "SLM", "FOODB", "YMDB", "ECMDB", "BMDB"
)

LLM_MODEL_CATALOG <- list(
  "Google Gemini" = c(
    "gemini-2.5-flash",
    "gemini-2.5-pro",
    "gemini-2.0-flash",
    "Custom Model ID..."
  ),
  "OpenAI" = c(
    "gpt-4o",
    "gpt-4o-mini",
    "o3-mini",
    "gpt-4.1",
    "Custom Model ID..."
  ),
  "Anthropic Claude" = c(
    "claude-sonnet-4-20250514",
    "claude-3-7-sonnet-latest",
    "claude-3-5-haiku-latest",
    "Custom Model ID..."
  ),
  "OpenRouter / Custom OpenAI-Compatible" = c(
    "google/gemini-2.5-pro",
    "anthropic/claude-sonnet-4",
    "openai/gpt-4o",
    "deepseek/deepseek-r1",
    "Custom Model ID..."
  )
)

# Clean Scientific Vector Emblem for shinyMZParseR (Hexagonal Ring + Chromatographic m/z Peak)
SHINYMZPARSER_LOGO_SVG <- HTML('
<svg width="28" height="28" viewBox="0 0 36 36" fill="none" xmlns="http://www.w3.org/2000/svg" class="mzparser-logo-svg">
  <polygon points="18,3 31,10.5 31,25.5 18,33 5,25.5 5,10.5"
           fill="#1E293B" stroke="#38BDF8" stroke-width="2" stroke-linejoin="round"/>
  <path d="M9.5 22.5H13L15.2 15L18 25L20.8 11L23.2 22.5H26.5"
        stroke="#F8FAFC" stroke-width="2.1" stroke-linecap="round" stroke-linejoin="round"/>
  <circle cx="20.8" cy="11" r="2" fill="#38BDF8"/>
</svg>
')

# ==============================================================================
# 2. VECTORIZED mzTab 2.0.0-M PARSER & DUAL-POLARITY MERGER
# ==============================================================================

first_pipe <- function(x) {
  s <- sub("\\|.*$", "", trimws(as.character(x)))
  s[s %in% c("", "null", "NA", "nan", "NaN")] <- NA_character_
  s
}

clean_run_location <- function(loc_str) {
  if (is.null(loc_str) || is.na(loc_str) || tolower(trimws(loc_str)) %in% c("", "null")) return("")
  path_clean <- URLdecode(sub("^file:(///|//|/)", "", trimws(loc_str)))
  fname <- basename(gsub("\\\\", "/", path_clean))
  fname <- sub("\\.(wiff\\.scan|wiff|mzml|mzxml|abf|raw|d)$", "", fname, ignore.case = TRUE)
  trimws(fname)
}

compute_matrix_sn_ratio <- function(abund_mat, blank_cols = NULL, sample_cols = NULL) {
  if (ncol(abund_mat) == 0) return(rep(100.0, nrow(abund_mat)))
  s_cols <- intersect(sample_cols %||% colnames(abund_mat), colnames(abund_mat))
  if (length(s_cols) == 0) s_cols <- colnames(abund_mat)
  
  sig_mat <- abund_mat[, s_cols, drop = FALSE]
  pos_masked <- ifelse(sig_mat > 0, sig_mat, NA_real_)
  signal_amp <- apply(pos_masked, 1, function(r) {
    if (all(is.na(r))) return(0.0)
    as.numeric(quantile(r, probs = 0.90, na.rm = TRUE))
  })
  
  b_cols <- intersect(blank_cols %||% character(0), colnames(abund_mat))
  positive_all <- sig_mat[sig_mat > 0 & !is.na(sig_mat)]
  
  if (length(b_cols) > 0) {
    blk_mat <- abund_mat[, b_cols, drop = FALSE]
    noise_amp <- rowMeans(blk_mat, na.rm = TRUE)
    floor_noise <- if (length(positive_all) > 0) as.numeric(quantile(positive_all, 0.05)) else 1.0
    noise_amp <- ifelse(noise_amp > 0, noise_amp, floor_noise)
  } else {
    floor_noise <- if (length(positive_all) > 0) max(as.numeric(quantile(positive_all, 0.10)), 1e-6) else 1.0
    row_min_pos <- apply(pos_masked, 1, function(r) if (all(is.na(r))) floor_noise else min(r, na.rm = TRUE))
    noise_amp <- pmax(row_min_pos * 0.5, floor_noise)
  }
  
  sn <- ifelse(noise_amp > 0, signal_amp / noise_amp, 0.0)
  round(pmin(pmax(sn, 0.0), 1e6), 2)
}

quantile_normalize_mat <- function(mat) {
  ranks <- apply(mat, 2, rank, ties.method = "min", na.last = "keep")
  sorted_mat <- apply(mat, 2, sort, na.last = TRUE)
  row_means <- rowMeans(sorted_mat, na.rm = TRUE)
  out <- apply(ranks, 2, function(r) row_means[r])
  dimnames(out) <- dimnames(mat)
  out
}

parse_mztab_matrix <- function(filepath, ion_mode_label = NULL) {
  lines <- data.table::fread(filepath, sep = "\n", header = FALSE, quote = "", showProgress = FALSE)[[1]]
  lines <- lines[nzchar(trimws(lines))]
  
  mtd_lines <- lines[startsWith(lines, "MTD\t")]
  mtd_map <- list()
  if (length(mtd_lines) > 0) {
    mtd_dt <- data.table::fread(text = paste(mtd_lines, collapse = "\n"), sep = "\t", header = FALSE, fill = TRUE, quote = "")
    if (ncol(mtd_dt) >= 3) {
      mtd_map <- as.list(setNames(trimws(mtd_dt[[3]]), trimws(mtd_dt[[2]])))
    }
  }
  
  read_section <- function(hdr_pat, row_prefix) {
    h_idx <- which(startsWith(lines, hdr_pat))
    d_lines <- lines[startsWith(lines, row_prefix)]
    if (length(h_idx) == 0 || length(d_lines) == 0) return(NULL)
    data.table::fread(
      text = paste(c(lines[h_idx[1]], d_lines), collapse = "\n"),
      sep = "\t", header = TRUE, data.table = FALSE, fill = TRUE, quote = ""
    )
  }
  
  df_sml <- read_section("SMH\t", "SML\t")
  df_sme <- read_section("SEH\t", "SME\t")
  if (is.null(df_sml)) stop("Invalid mzTab 2.0.0-M file: Missing SMH/SML section.")
  
  n_rows <- nrow(df_sml)
  sml_col <- grep("^sml_id$", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  sml_ids <- if (!is.na(sml_col)) trimws(as.character(df_sml[[sml_col]])) else as.character(seq_len(n_rows))
  
  score_vec <- rep(NA_real_, n_rows)
  align_vec <- rep(NA_real_, n_rows)
  sn_vec    <- rep(NA_real_, n_rows)
  
  if (!is.null(df_sme)) {
    sml_col_sme <- grep("sml_id|sma_id", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    sc_col_sme  <- grep("best_search_engine_score|score", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    al_col_sme  <- grep("alignment_score|match_score|rt_similarity", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    sn_col_sme  <- grep("signal_to_noise|s_n|sn_ratio", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    
    if (!is.na(sml_col_sme)) {
      sme_ids <- trimws(as.character(df_sme[[sml_col_sme]]))
      m_idx <- match(sml_ids, sme_ids)
      if (!is.na(sc_col_sme)) score_vec <- suppressWarnings(as.numeric(first_pipe(df_sme[[sc_col_sme]])))[m_idx]
      if (!is.na(al_col_sme)) align_vec <- suppressWarnings(as.numeric(first_pipe(df_sme[[al_col_sme]])))[m_idx]
      if (!is.na(sn_col_sme)) sn_vec    <- suppressWarnings(as.numeric(first_pipe(df_sme[[sn_col_sme]])))[m_idx]
    }
  }
  
  cand_name_cols <- grep("chemical_name|metabolite_name|compound_name|identifier|description", colnames(df_sml), ignore.case = TRUE, value = TRUE)
  cand_name_cols <- cand_name_cols[!grepl("database", cand_name_cols, ignore.case = TRUE)]
  name_col <- cand_name_cols[1]
  for (cc in cand_name_cols) {
    if (mean(!tolower(trimws(as.character(df_sml[[cc]]))) %in% c("", "null", "none", "nan", "na")) > 0.05) {
      name_col <- cc; break
    }
  }
  if (is.na(name_col)) name_col <- colnames(df_sml)[1]
  
  db_col    <- grep("^database$|database_name|database_identifier", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  sc_col    <- grep("best_search_engine_score|score", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  al_col    <- grep("alignment_score|match_score|rt_similarity", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  sn_col    <- grep("signal_to_noise|s_n|sn_ratio", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  mz_col    <- grep("exp_mass_to_charge|calc_mass_to_charge", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  rt_col    <- grep("retention_time", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  form_col  <- grep("chemical_formula", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  inchi_col <- grep("inchikey|inchi_key", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  add_col   <- grep("adduct_ions", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  
  raw_col_vals <- first_pipe(df_sml[[name_col]])
  raw_db_vals  <- if (!is.na(db_col)) first_pipe(df_sml[[db_col]]) else rep(NA_character_, n_rows)
  mz_vals      <- if (!is.na(mz_col)) suppressWarnings(as.numeric(first_pipe(df_sml[[mz_col]]))) else rep(0.0, n_rows)
  rt_vals      <- if (!is.na(rt_col)) suppressWarnings(as.numeric(first_pipe(df_sml[[rt_col]]))) / 60.0 else rep(0.0, n_rows)
  
  mtd_default_db <- gsub("\\[|\\]", "", mtd_map[["database[1]-prefix"]] %||% mtd_map[["database[1]"]] %||% "")
  
  has_colon_name <- !is.na(raw_col_vals) & grepl(":", raw_col_vals, fixed = TRUE)
  pref_name <- ifelse(has_colon_name, trimws(sub(":.*$", "", raw_col_vals)), "")
  rest_name <- ifelse(has_colon_name, trimws(sub("^[^:]+:", "", raw_col_vals)), raw_col_vals)
  is_known_pref <- toupper(pref_name) %in% KNOWN_DB_PREFIXES
  
  clean_names <- ifelse(is_known_pref & !grepl("^\\d+$", rest_name), rest_name, raw_col_vals)
  db_part <- ifelse(!is.na(raw_db_vals) & nzchar(raw_db_vals), raw_db_vals,
                    ifelse(is_known_pref, pref_name, mtd_default_db))
  db_part <- ifelse(grepl(":", db_part, fixed = TRUE), trimws(sub(":.*$", "", db_part)), db_part)
  db_part[!nzchar(db_part) | is.na(db_part)] <- "N/A"
  
  is_unk <- is.na(clean_names) | tolower(trimws(clean_names)) %in% c("", "null", "none", "nan", "unknown")
  raw_names_vec <- ifelse(is_unk, NA_character_, clean_names)
  mz_suffix <- ifelse(!is.na(mz_vals) & mz_vals > 0, sprintf("_mz%.4f", mz_vals), "")
  clean_names <- ifelse(is_unk, paste0("Unknown_SML", sml_ids, mz_suffix), clean_names)
  
  if (!is.na(sc_col)) {
    sml_sc <- suppressWarnings(as.numeric(first_pipe(df_sml[[sc_col]])))
    score_vec <- dplyr::coalesce(score_vec, sml_sc)
  }
  score_vec[is.na(score_vec)] <- 0.0
  
  if (!is.na(al_col)) {
    sml_al <- suppressWarnings(as.numeric(first_pipe(df_sml[[al_col]])))
    align_vec <- dplyr::coalesce(align_vec, sml_al)
  }
  align_vec[is.na(align_vec)] <- 1.0
  
  has_explicit_sn <- any(!is.na(sn_vec))
  if (!is.na(sn_col)) {
    sml_sn <- suppressWarnings(as.numeric(first_pipe(df_sml[[sn_col]])))
    if (any(!is.na(sml_sn))) has_explicit_sn <- TRUE
    sn_vec <- dplyr::coalesce(sn_vec, sml_sn)
  }
  
  assay_to_sv <- list()
  for (k in names(mtd_map)) {
    if (grepl("^study_variable\\[\\d+\\]-assay_refs$", k)) {
      sv_idx <- sub("^study_variable\\[(\\d+)\\]-assay_refs$", "\\1", k)
      sv_desc <- mtd_map[[paste0("study_variable[", sv_idx, "]-description")]] %||%
        mtd_map[[paste0("study_variable[", sv_idx, "]-name")]] %||% paste0("StudyVar_", sv_idx)
      for (r in unlist(regmatches(mtd_map[[k]], gregexpr("assay\\[\\d+\\]", mtd_map[[k]])))) assay_to_sv[[r]] <- sv_desc
    }
  }
  
  abund_cols <- colnames(df_sml)[
    grepl("abundance", colnames(df_sml), ignore.case = TRUE) &
      !grepl("study_variable|stdev|std_error", colnames(df_sml), ignore.case = TRUE)
  ]
  if (length(abund_cols) == 0) stop("No assay abundance columns found in mzTab-M.")
  
  assay_meta_list <- vector("list", length(abund_cols))
  raw_labels <- character(length(abund_cols))
  for (i in seq_along(abund_cols)) {
    col <- abund_cols[i]
    if (grepl("assay\\[\\d+\\]", col)) {
      idx <- sub(".*assay\\[(\\d+)\\].*", "\\1", col)
      assay_key <- paste0("assay[", idx, "]")
      ms_run_ref <- mtd_map[[paste0(assay_key, "-ms_run_ref")]] %||% paste0("ms_run[", idx, "]")
      run_idx <- sub(".*ms_run\\[(\\d+)\\].*", "\\1", ms_run_ref)
      raw_loc <- mtd_map[[paste0("ms_run[", run_idx, "]-location")]] %||% ""
      cands <- c(clean_run_location(raw_loc), mtd_map[[paste0(assay_key, "-description")]] %||% "", mtd_map[[paste0(assay_key, "-name")]] %||% "")
      valid <- cands[!tolower(trimws(cands)) %in% c("", "null", "none", "n/a", paste0("assay ", idx), paste0("assay_", idx))]
      lbl <- if (length(valid) > 0) valid[1] else paste0("Assay_", idx)
      sv_grp <- assay_to_sv[[assay_key]] %||% "Unassigned"
    } else {
      idx <- as.character(i); raw_loc <- ""; sv_grp <- "Unassigned"; lbl <- col
    }
    raw_labels[i] <- lbl
    assay_meta_list[[i]] <- tibble(
      Ion_Mode = ion_mode_label %||% "Single", Assay_ID = paste0("Assay_", idx),
      Resolved_Sample_Name = lbl, Original_File_Location = ifelse(raw_loc == "", "N/A", raw_loc),
      mzTab_Study_Variable = sv_grp
    )
  }
  renamed_abund <- make.unique(raw_labels, sep = "_")
  
  abund_mat <- sapply(abund_cols, function(col) {
    num <- suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(df_sml[[col]])))))
    num[is.na(num)] <- 0.0
    num
  })
  if (!is.matrix(abund_mat)) abund_mat <- matrix(abund_mat, nrow = n_rows)
  colnames(abund_mat) <- renamed_abund
  
  if (has_explicit_sn) {
    sn_vec[is.na(sn_vec)] <- 100.0
  } else {
    blk_cols <- renamed_abund[grepl("blank|blk", renamed_abund, ignore.case = TRUE)]
    sn_vec <- compute_matrix_sn_ratio(abund_mat, blank_cols = blk_cols, sample_cols = setdiff(renamed_abund, blk_cols))
  }
  
  feat_ids <- paste0(if (!is.null(ion_mode_label)) paste0(ion_mode_label, "_") else "", "Feat_", seq_len(n_rows))
  rownames(abund_mat) <- feat_ids
  
  meta_df <- tibble(
    Feature_ID = feat_ids, Ion_Mode = ion_mode_label %||% "Single", Database = db_part,
    Database_ID = ifelse(is.na(raw_db_vals), "N/A", raw_db_vals),
    Metabolite_Name = make.unique(clean_names, sep = "_"), RawName = raw_names_vec,
    Formula = if (!is.na(form_col)) first_pipe(df_sml[[form_col]]) else NA_character_,
    InChIKey = if (!is.na(inchi_col)) first_pipe(df_sml[[inchi_col]]) else NA_character_,
    Adduct = if (!is.na(add_col)) first_pipe(df_sml[[add_col]]) else NA_character_,
    mz = round(mz_vals, 4), RT_min = round(rt_vals, 3),
    ID_Score = round(score_vec, 3), Alignment_Score = round(align_vec, 3), SN_Ratio = sn_vec
  )
  
  list(meta_df = meta_df, abund_mat = abund_mat, assay_meta = bind_rows(assay_meta_list))
}

normalize_sample_stem <- function(col_name) {
  s <- trimws(as.character(col_name))
  s <- gsub("(^|[\\s_\\-\\.])(esi[\\+\\-]|pos|positive|neg|negative)([\\s_\\-\\.]|$)", "\\1\\3", s, ignore.case = TRUE)
  s <- gsub("[\\s_\\-\\.]+", "_", s)
  s <- gsub("^_+|_+$", "", s)
  ifelse(nchar(s) > 0, s, trimws(as.character(col_name)))
}

merge_dual_polarity_mztab <- function(pos_res, neg_res) {
  p_samples <- colnames(pos_res$abund_mat)
  n_samples <- colnames(neg_res$abund_mat)
  
  p_stems <- make.unique(normalize_sample_stem(p_samples), sep = "_")
  n_stems <- make.unique(normalize_sample_stem(n_samples), sep = "_")
  
  colnames(pos_res$abund_mat) <- p_stems
  colnames(neg_res$abund_mat) <- n_stems
  
  pos_res$meta_df <- pos_res$meta_df %>%
    mutate(
      Ion_Mode = "POS",
      Metabolite_Name = ifelse(grepl("\\[POS\\]$", Metabolite_Name), Metabolite_Name, paste0(Metabolite_Name, " [POS]"))
    )
  neg_res$meta_df <- neg_res$meta_df %>%
    mutate(
      Ion_Mode = "NEG",
      Metabolite_Name = ifelse(grepl("\\[NEG\\]$", Metabolite_Name), Metabolite_Name, paste0(Metabolite_Name, " [NEG]"))
    )
  
  all_samples <- unique(c(p_stems, n_stems))
  align_mat <- function(mat, target_cols) {
    out <- matrix(0.0, nrow = nrow(mat), ncol = length(target_cols), dimnames = list(rownames(mat), target_cols))
    shared <- intersect(colnames(mat), target_cols)
    out[, shared] <- mat[, shared, drop = FALSE]
    out
  }
  
  merged_abund <- rbind(align_mat(pos_res$abund_mat, all_samples), align_mat(neg_res$abund_mat, all_samples))
  merged_meta  <- bind_rows(pos_res$meta_df, neg_res$meta_df)
  
  pos_res$assay_meta$Resolved_Sample_Name <- p_stems
  neg_res$assay_meta$Resolved_Sample_Name <- n_stems
  merged_assay_meta <- bind_rows(pos_res$assay_meta, neg_res$assay_meta)
  
  matched_n <- length(intersect(p_stems, n_stems))
  list(
    meta_df    = merged_meta,
    abund_mat  = merged_abund,
    assay_meta = merged_assay_meta,
    matched_n  = matched_n,
    total_n    = length(all_samples)
  )
}

build_initial_sample_mapping <- function(sample_cols, assay_meta_df) {
  sv_lookup <- list()
  if (!is.null(assay_meta_df) && nrow(assay_meta_df) > 0) {
    for (i in seq_len(nrow(assay_meta_df))) {
      sv_lookup[[assay_meta_df$Resolved_Sample_Name[i]]] <- assay_meta_df$mzTab_Study_Variable[i]
    }
  }
  
  s_types <- case_when(
    grepl("qc|pool|quality", sample_cols, ignore.case = TRUE) ~ "QC",
    grepl("blank|blk|solvent|wash|meoh|acn", sample_cols, ignore.case = TRUE) ~ "Blank",
    grepl("std|standard|cal", sample_cols, ignore.case = TRUE) ~ "Standard",
    TRUE ~ "Sample"
  )
  
  sex_vals <- sapply(seq_along(sample_cols), function(i) {
    if (s_types[i] != "Sample") return("Unassigned")
    s_low <- tolower(sample_cols[i])
    if (grepl("(^|[\\s_\\-\\.])(f|female)([\\s_\\-\\.]|$)", s_low)) return("Female")
    if (grepl("(^|[\\s_\\-\\.])(m|male)([\\s_\\-\\.]|$)", s_low)) return("Male")
    "Unassigned"
  })
  
  groups <- sapply(seq_along(sample_cols), function(i) {
    if (s_types[i] != "Sample") return("Excluded")
    sv <- sv_lookup[[sample_cols[i]]]
    if (!is.null(sv) && !(sv %in% c("Unassigned", "", "null"))) return(sv)
    c_low <- tolower(sample_cols[i])
    if (grepl("ctrl|control|healthy", c_low)) return("Control")
    if (grepl("case|disease|treat", c_low)) return("Disease")
    paste0("Group_", ((i - 1) %% 2) + 1)
  })
  
  tibble(
    Include            = rep(TRUE, length(sample_cols)),
    Raw_Header         = sample_cols,
    Custom_Sample_Name = sample_cols,
    Sample_Type        = s_types,
    Assigned_Group     = groups,
    Sex                = sex_vals,
    Batch              = rep("Batch_1", length(sample_cols)),
    Injection_Order    = seq_along(sample_cols)
  )
}

get_characteristic_cols <- function(df) {
  setdiff(colnames(df), SYSTEM_SAMPLE_COLS)
}

# ==============================================================================
# 3. WEBR-COMPATIBLE MULTI-OMICS ENGINE (Base R Fetch + Domain Knowledge Base)
# ==============================================================================

api_cache <- new.env(parent = emptyenv())

build_query_url <- function(url, query = NULL) {
  if (is.null(query) || length(query) == 0) return(url)
  qs <- paste(
    vapply(names(query), function(k) {
      paste0(URLencode(k, reserved = TRUE), "=", URLencode(as.character(query[[k]]), reserved = TRUE))
    }, character(1)),
    collapse = "&"
  )
  paste0(url, ifelse(grepl("\\?", url), "&", "?"), qs)
}

safe_get_json <- function(url, query = NULL) {
  full_url <- build_query_url(url, query)
  tryCatch({
    con <- url(full_url, open = "rb")
    on.exit(close(con), add = TRUE)
    raw_txt <- paste(readLines(con, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    if (nzchar(raw_txt)) return(jsonlite::fromJSON(raw_txt, simplifyVector = FALSE))
    NULL
  }, error = function(e) NULL)
}

safe_get_text <- function(url) {
  tryCatch({
    con <- url(url, open = "rb")
    on.exit(close(con), add = TRUE)
    raw_txt <- paste(readLines(con, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    if (nzchar(raw_txt)) return(raw_txt)
    NULL
  }, error = function(e) NULL)
}

query_kegg_full <- function(met_name) {
  key <- paste0("kegg_", met_name)
  if (exists(key, envir = api_cache)) return(get(key, envir = api_cache))
  res <- list(kegg_id = NULL, pathways = character(0), enzymes = character(0))
  
  txt <- safe_get_text(paste0("https://rest.kegg.jp/find/compound/", URLencode(met_name)))
  if (!is.null(txt) && nzchar(trimws(txt))) {
    first_line <- strsplit(trimws(txt), "\n")[[1]][1]
    cpd_id <- trimws(sub("^cpd:", "", strsplit(first_line, "\t")[[1]][1]))
    res$kegg_id <- cpd_id
    
    pw_txt <- safe_get_text(paste0("https://rest.kegg.jp/link/pathway/", cpd_id))
    if (!is.null(pw_txt) && nzchar(trimws(pw_txt))) {
      pw_lines <- head(strsplit(trimws(pw_txt), "\n")[[1]], 4)
      map_ids <- sapply(pw_lines, function(l) trimws(sub("^path:", "", strsplit(l, "\t")[[1]][2])))
      map_ids <- map_ids[grepl("^map", map_ids)]
      if (length(map_ids) > 0) {
        t_txt <- safe_get_text(paste0("https://rest.kegg.jp/list/", paste(map_ids, collapse = "+")))
        if (!is.null(t_txt) && nzchar(trimws(t_txt))) {
          res$pathways <- sapply(strsplit(trimws(t_txt), "\n")[[1]], function(l) trimws(strsplit(l, "\t")[[1]][2]))
        }
      }
    }
    
    ec_txt <- safe_get_text(paste0("https://rest.kegg.jp/link/enzyme/", cpd_id))
    if (!is.null(ec_txt) && nzchar(trimws(ec_txt))) {
      ec_lines <- head(strsplit(trimws(ec_txt), "\n")[[1]], 5)
      ecs <- sapply(ec_lines, function(l) trimws(sub("^ec:", "", strsplit(l, "\t")[[1]][2])))
      for (ec in ecs) {
        mg <- safe_get_json("https://mygene.info/v3/query", list(q = paste0("ec:", ec), species = "human", fields = "symbol", size = 2))
        if (!is.null(mg) && length(mg$hits) > 0) {
          for (h in mg$hits) {
            if (!is.null(h$symbol)) res$enzymes <- unique(c(res$enzymes, h$symbol))
          }
        }
      }
    }
  }
  assign(key, res, envir = api_cache)
  res
}

query_pubchem_full <- function(met_name, inchikey = NA) {
  key <- paste0("pc_", met_name, "_", inchikey)
  if (exists(key, envir = api_cache)) return(get(key, envir = api_cache))
  info <- list(cid = NULL, hmdb_id = NULL, chebi_id = NULL)
  
  url <- if (!is.na(inchikey) && nchar(trimws(inchikey)) >= 14) {
    paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/", URLencode(trimws(inchikey)), "/cids/JSON")
  } else {
    paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/", URLencode(met_name), "/cids/JSON")
  }
  js <- safe_get_json(url)
  cids <- unlist(js$IdentifierList$CID)
  if (length(cids) > 0) {
    cid <- as.character(cids[1])
    info$cid <- paste0("CID:", cid)
    sjs <- safe_get_json(paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/", cid, "/synonyms/JSON"))
    syns <- head(unlist(sjs$InformationList$Information[[1]]$Synonym), 80)
    hmdb_hit <- grep("^HMDB\\d{5,7}$", toupper(trimws(syns)), value = TRUE)
    chebi_hit <- grep("^CHEBI:\\d+$", toupper(trimws(syns)), value = TRUE)
    if (length(hmdb_hit) > 0) info$hmdb_id <- hmdb_hit[1]
    if (length(chebi_hit) > 0) info$chebi_id <- chebi_hit[1]
  }
  assign(key, info, envir = api_cache)
  info
}

query_lipidmaps_full <- function(met_name, inchikey = NA) {
  key <- paste0("lm_", met_name, "_", inchikey)
  if (exists(key, envir = api_cache)) return(get(key, envir = api_cache))
  info <- list(lm_id = NULL, category = NULL, main_class = NULL, hmdb_id = NULL)
  
  urls <- if (!is.na(inchikey) && nchar(trimws(inchikey)) >= 14) {
    c(paste0("https://www.lipidmaps.org/rest/compound/inchi_key/", URLencode(trimws(inchikey)), "/all/json"))
  } else {
    c(
      paste0("https://www.lipidmaps.org/rest/compound/abbrev/", URLencode(met_name), "/all/json"),
      paste0("https://www.lipidmaps.org/rest/compound/name/", URLencode(met_name), "/all/json")
    )
  }
  for (u in urls) {
    js <- safe_get_json(u)
    if (!is.null(js) && length(js) > 0) {
      rec <- if (!is.null(js$lm_id)) js else js[[1]]
      if (is.list(rec) && !is.null(rec$lm_id)) {
        info$lm_id <- rec$lm_id
        info$category <- rec$category
        info$main_class <- rec$main_class
        info$hmdb_id <- rec$hmdb_id
        break
      }
    }
  }
  assign(key, info, envir = api_cache)
  info
}

query_chebi_ols <- function(met_name) {
  js <- safe_get_json("https://www.ebi.ac.uk/ols4/api/search", list(q = met_name, ontology = "chebi", rows = 1))
  docs <- js$response$docs
  if (length(docs) > 0 && grepl("^CHEBI:", docs[[1]]$obo_id %||% "")) return(docs[[1]]$obo_id)
  NULL
}

query_reactome <- function(chebi_id, species = "9606") {
  if (is.null(chebi_id) || chebi_id == "N/A") return("N/A")
  clean_id <- sub("^CHEBI:", "", trimws(chebi_id))
  js <- safe_get_json(paste0("https://reactome.org/ContentService/data/mapping/CHEBI/", clean_id, "/pathways"), list(species = species))
  if (length(js) > 0 && !is.null(js[[1]]$displayName)) return(js[[1]]$displayName)
  "N/A"
}

query_string_protein <- function(symbol, species = 9606) {
  key <- paste0("str_", species, "_", symbol)
  if (exists(key, envir = api_cache)) return(get(key, envir = api_cache))
  out <- list(string_id = "N/A", pref_name = symbol, annot = "Regulating metabolic enzyme / transporter", top_score = 0.85)
  
  js <- safe_get_json("https://string-db.org/api/json/get_string_ids", list(identifiers = symbol, species = species, limit = 1))
  if (length(js) > 0) {
    d0 <- js[[1]]
    out$string_id <- d0$stringId %||% "N/A"
    out$pref_name <- d0$preferredName %||% symbol
    out$annot     <- d0$annotation %||% out$annot
    if (out$string_id != "N/A") {
      net <- safe_get_json("https://string-db.org/api/json/interaction_partners", list(identifiers = out$string_id, species = species, limit = 1))
      if (length(net) > 0 && !is.null(net[[1]]$score)) {
        out$top_score <- round(as.numeric(net[[1]]$score), 3)
      }
    }
  }
  assign(key, out, envir = api_cache)
  out
}

query_enzyme_disease_evidence <- function(gene_symbol, condition_name) {
  if (is.null(condition_name) || trimws(condition_name) == "") {
    return(list(lit_score = 0.0, gen_score = 0.0, pmids = "N/A"))
  }
  key <- paste0("ev_", gene_symbol, "_", trimws(condition_name))
  if (exists(key, envir = api_cache)) return(get(key, envir = api_cache))
  
  lit_score <- 0.0; gen_score <- 0.0; pmids_str <- "None found"
  
  pm_q <- sprintf("(%s[Title/Abstract]) AND (%s[Title/Abstract])", gene_symbol, trimws(condition_name))
  pm_js <- safe_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", list(db = "pubmed", term = pm_q, retmode = "json", retmax = 3))
  id_list <- unlist(pm_js$esearchresult$idlist)
  if (length(id_list) > 0) {
    pmids_str <- paste0("PMID:", id_list, collapse = ", ")
    lit_score <- round(min(0.95, 0.35 + 0.2 * length(id_list)), 3)
  }
  
  res <- list(lit_score = lit_score, gen_score = gen_score, pmids = pmids_str)
  assign(key, res, envir = api_cache)
  res
}

search_live_databases <- function(name_clean, inchikey = NA) {
  kegg_d <- query_kegg_full(name_clean)
  lm_d   <- query_lipidmaps_full(name_clean, inchikey)
  pc_d   <- query_pubchem_full(name_clean, inchikey)
  chebi  <- pc_d$chebi_id %||% query_chebi_ols(name_clean) %||% "N/A"
  
  hmdb_id <- lm_d$hmdb_id %||% pc_d$hmdb_id %||% "Not in API"
  kegg_id <- kegg_d$kegg_id %||% "Not in API"
  ext_id  <- lm_d$lm_id %||% pc_d$cid %||% kegg_id
  
  live_pw <- if (length(kegg_d$pathways) > 0) paste(head(kegg_d$pathways, 2), collapse = "; ") else (lm_d$main_class %||% "")
  enzymes <- kegg_d$enzymes
  
  class_rules <- list(
    list("\\b(NAE|Anandamide|AEA|OEA|PEA|N-acylethanolamine)\\b", "Endocannabinoid & N-acylethanolamine signaling", c("NAPEPLD", "FAAH", "NAAA", "CNR1", "ABHD4")),
    list("\\b(TG|TAG|Triacylglycerol|Triglyceride|DG|DAG|Diacylglycerol)\\b", "Glycerolipid metabolism & Lipolysis", c("DGAT1", "DGAT2", "PNPLA2", "LIPE", "LPL")),
    list("\\b(PC|Phosphatidylcholine|LysoPC|LPC)\\b", "Glycerophospholipid metabolism (Lands cycle)", c("PLA2G4A", "LPCAT1", "LPCAT3", "CHPT1", "PCYT1A")),
    list("\\b(PE|Phosphatidylethanolamine|LysoPE|LPE)\\b", "Glycerophospholipid metabolism (PE remodeling)", c("PEMT", "ETNK1", "PCYT2", "PLA2G6", "LPEAT1")),
    list("\\b(PS|Phosphatidylserine|PI|Phosphatidylinositol|PG|Phosphatidylglycerol|LPI|LPS)\\b", "Phosphoinositide & Glycerophospholipid signaling", c("PTDSS1", "PTDSS2", "CDIPT", "PIK3CA", "MBOAT7")),
    list("\\b(Cer|Ceramide|HexCer|GlcCer|LacCer|Sphingomyelin|SM|Sphingosine)\\b", "Sphingolipid metabolism & Ceramide rheostat", c("SPTLC1", "CERS2", "CERS5", "SMPD1", "UGCG")),
    list("\\b(CE|Cholesteryl|Cholesterol ester)\\b", "Steroid & Cholesteryl ester homeostasis", c("SOAT1", "SOAT2", "LCAT", "LIPA", "CETP")),
    list("\\b(FA|Fatty acid|Palmitic|Stearic|Oleic|Linoleic|Arachidonic|DHA|EPA|HETE|Prostaglandin)\\b", "Fatty acid desaturation & eicosanoid synthesis", c("FADS1", "FADS2", "ELOVL5", "ACSL4", "PTGS2")),
    list("\\b(CAR|Carnitine|Palmitoylcarnitine|Acetylcarnitine|Propionylcarnitine|Octanoylcarnitine)\\b", "Mitochondrial fatty acid beta-oxidation & Carnitine shuttle", c("CPT1A", "CPT2", "SLC22A5", "CRAT", "ACADM")),
    list("\\b(Glutamine|Glutamate|Tryptophan|Kynurenine|Arginine|Leucine|Isoleucine|Valine|Tyrosine|Phenylalanine|Alanine|Serine|Glycine|Proline)\\b", "Amino acid & Kynurenine metabolism", c("GLS", "IDO1", "TDO2", "ASS1", "BCAT1")),
    list("\\b(Citric|Citrate|Succinic|Succinate|Malic|Malate|Fumaric|Fumarate|Pyruvic|Pyruvate|Lactic|Lactate|Ketoglutarate|Glucose)\\b", "Citrate cycle (TCA cycle) & Glycolysis", c("CS", "IDH1", "SDHA", "FH", "LDHA")),
    list("\\b(Uric|Hypoxanthine|Xanthine|Inosine|Adenosine|Guanosine|Uridine|Cytidine|AMP|ADP|ATP)\\b", "Purine & Nucleotide metabolism", c("XDH", "HPRT1", "ADA", "PNP", "NT5E")),
    list("\\b(Cholic|Taurocholic|Glycocholic|Deoxycholic|Chenodeoxycholic|Lithocholic|Cholesterol)\\b", "Primary bile acid biosynthesis", c("CYP7A1", "CYP8B1", "BAAT", "SLC10A1", "NR1H4"))
  )
  
  matched_pw <- live_pw
  for (rule in class_rules) {
    if (grepl(rule[[1]], name_clean, ignore.case = TRUE)) {
      if (matched_pw == "") matched_pw <- rule[[2]]
      enzymes <- unique(c(enzymes, rule[[3]]))
      break
    }
  }
  
  if (matched_pw == "") matched_pw <- "Unmapped / General Metabolic Pathway"
  if (length(enzymes) == 0) enzymes <- c("FASN", "SCD", "ACACA", "PPARG")
  
  list(
    hmdb_id = hmdb_id,
    kegg_id = kegg_id,
    ext_id = ifelse(ext_id != "Not in API", ext_id, kegg_id),
    chebi_id = chebi,
    pathway = matched_pw,
    enzymes = head(enzymes, 6)
  )
}

# ==============================================================================
# 4. LLM CONSORTIUM ENGINE (WebR-Safe Handler)
# ==============================================================================

call_selected_llm <- function(provider, model_id, api_key, prompt) {
  if (!nzchar(trimws(api_key))) {
    stop(sprintf("Please enter a valid %s API key.", provider))
  }
  stop(
    "Direct browser-to-LLM HTTP POST requests require a server proxy or local R session (Shinylive runs inside a static WebAssembly browser sandbox). Run shinyMZParseR locally in RStudio to execute live LLM synthesis, or copy the exported CSV tables into your preferred LLM."
  )
}

plotExportUI <- function(id, label = "Export Figure") {
  ns <- NS(id)
  tagList(
    hr(),
    div(class = "section-kicker", icon("download"), " ", label),
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      selectInput(ns("fmt"), "Format", choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg", "TIFF" = "tiff")),
      numericInput(ns("width"), "Width", value = 9, min = 2, max = 30, step = 0.5),
      numericInput(ns("height"), "Height", value = 6.5, min = 2, max = 30, step = 0.5),
      numericInput(ns("dpi"), "DPI", value = 300, min = 72, max = 600, step = 50)
    ),
    downloadButton(ns("download_plot"), "Download High-Res Figure", class = "btn-primary btn-sm w-100")
  )
}

plotExportServer <- function(id, plot_reactive, filename_prefix = "figure", is_pheatmap = FALSE) {
  moduleServer(id, function(input, output, session) {
    output$download_plot <- downloadHandler(
      filename = function() paste0(filename_prefix, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".", input$fmt),
      content = function(file) {
        p <- plot_reactive()
        req(p)
        if (is_pheatmap) {
          if (input$fmt == "pdf") pdf(file, width = input$width, height = input$height)
          else if (input$fmt == "svg") svglite::svglite(file, width = input$width, height = input$height)
          else if (input$fmt == "tiff") tiff(file, width = input$width, height = input$height, units = "in", res = input$dpi, compression = "lzw")
          else png(file, width = input$width, height = input$height, units = "in", res = input$dpi)
          grid::grid.newpage()
          grid::grid.draw(p$gtable)
          dev.off()
        } else {
          ggsave(file, plot = p, device = input$fmt, width = input$width, height = input$height, units = "in", dpi = input$dpi)
        }
      }
    )
  })
}

# ==============================================================================
# 5. INSTITUTIONAL SCIENTIFIC DESIGN SYSTEM & SHINY UI (shinyMZParseR)
# ==============================================================================

scientific_theme <- bs_theme(
  version = 5,
  primary = "#1D4ED8",
  secondary = "#475569",
  success = "#15803D",
  info = "#0369A1",
  warning = "#B45309",
  danger = "#BE123C",
  base_font = "Inter, -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif",
  heading_font = "Inter, -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif",
  code_font = "'IBM Plex Mono', 'Fira Code', Menlo, Monaco, Consolas, monospace",
  "border-radius" = "0.5rem",
  "navbar-bg" = "#0F172A",
  "navbar-dark-color" = "#CBD5E1",
  "navbar-dark-hover-color" = "#FFFFFF",
  "navbar-dark-active-color" = "#FFFFFF"
)

ui <- page_navbar(
  title = tags$div(
    class = "brand-lockup",
    SHINYMZPARSER_LOGO_SVG,
    tags$span(
      class = "brand-wordmark",
      tags$span(class = "brand-prefix", "shiny"),
      tags$span(class = "brand-main", "MZParse"),
      tags$span(class = "brand-suffix", "R")
    )
  ),
  window_title = "shinyMZParseR — LC-MS mzTab-M Multi-Omics Analysis R App",
  id = "main_nav",
  theme = scientific_theme,
  bg = "#0F172A",
  inverse = TRUE,
  fillable = FALSE,
  
  header = tags$head(
    tags$link(
      rel = "icon",
      type = "image/svg+xml",
      href = "data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 36 36'%3E%3Cpolygon points='18,3 31,10.5 31,25.5 18,33 5,25.5 5,10.5' fill='%230F172A' stroke='%2338BDF8' stroke-width='2.5'/%3E%3Cpath d='M9.5 22.5H13L15.2 15L18 25L20.8 11L23.2 22.5H26.5' fill='none' stroke='%23F8FAFC' stroke-width='2.5' stroke-linecap='round' stroke-linejoin='round'/%3E%3C/svg%3E"
    ),
    tags$style(HTML("
      :root, [data-bs-theme='light'] {
        --mzp-bg: #F8FAFC;
        --mzp-surface: #FFFFFF;
        --mzp-surface-alt: #F1F5F9;
        --mzp-border: #CBD5E1;
        --mzp-border-subtle: #E2E8F0;
        --mzp-text: #0F172A;
        --mzp-muted: #475569;
        --mzp-accent: #1D4ED8;
        --mzp-accent-soft: #EFF6FF;
        --mzp-accent-border: #BFDBFE;
        --mzp-shadow: 0 1px 3px rgba(15, 23, 42, 0.06);
      }
      [data-bs-theme='dark'] {
        --mzp-bg: #0B1120;
        --mzp-surface: #111827;
        --mzp-surface-alt: #1E293B;
        --mzp-border: #334155;
        --mzp-border-subtle: #1F2937;
        --mzp-text: #F1F5F9;
        --mzp-muted: #94A3B8;
        --mzp-accent: #38BDF8;
        --mzp-accent-soft: rgba(56, 189, 248, 0.12);
        --mzp-accent-border: rgba(56, 189, 248, 0.30);
        --mzp-shadow: 0 2px 6px rgba(0, 0, 0, 0.35);
      }
      body {
        background-color: var(--mzp-bg) !important;
        color: var(--mzp-text) !important;
        -webkit-font-smoothing: antialiased;
        transition: background-color 0.2s ease, color 0.2s ease;
      }
      .navbar {
        background-color: #0F172A !important;
        border-bottom: 1px solid #1E293B;
        padding-top: 0.55rem;
        padding-bottom: 0.55rem;
        box-shadow: 0 2px 8px rgba(15, 23, 42, 0.18);
      }
      .brand-lockup {
        display: inline-flex;
        align-items: center;
        gap: 10px;
        user-select: none;
      }
      .brand-wordmark {
        display: inline-flex;
        align-items: baseline;
        letter-spacing: -0.02em;
        font-size: 1.22rem;
      }
      .brand-prefix {
        font-weight: 500;
        color: #94A3B8;
        margin-right: 1px;
      }
      .brand-main {
        font-weight: 800;
        color: #F8FAFC;
      }
      .brand-suffix {
        font-weight: 800;
        color: #38BDF8;
      }
      .navbar-nav .nav-link {
        font-size: 0.84rem;
        font-weight: 600;
        padding: 0.45rem 0.85rem !important;
        border-radius: 0.4rem;
        margin: 0 2px;
        transition: background-color 0.15s ease, color 0.15s ease;
      }
      .navbar-nav .nav-link:hover {
        background-color: rgba(255, 255, 255, 0.08) !important;
        color: #FFFFFF !important;
      }
      .navbar-nav .nav-link.active {
        background-color: #1D4ED8 !important;
        color: #FFFFFF !important;
      }
      .navbar .bslib-input-dark-mode {
        color: #E2E8F0 !important;
        padding: 0.36rem 0.62rem;
        border-radius: 0.4rem;
        border: 1px solid #334155;
        background: #1E293B;
        display: inline-flex;
        align-items: center;
      }
      .navbar .bslib-input-dark-mode:hover {
        border-color: #64748B;
        color: #FFFFFF !important;
      }
      .telemetry-strip {
        background: var(--mzp-surface);
        border-bottom: 1px solid var(--mzp-border-subtle);
        padding: 9px 24px;
        display: flex;
        justify-content: space-between;
        align-items: center;
        flex-wrap: wrap;
        gap: 12px;
      }
      .telemetry-left {
        display: flex;
        align-items: center;
        gap: 10px;
        flex-wrap: wrap;
      }
      .status-dot {
        width: 8px;
        height: 8px;
        border-radius: 50%;
        background: #16A34A;
      }
      .telemetry-label {
        font-weight: 700;
        font-size: 0.86rem;
        color: var(--mzp-text);
        letter-spacing: -0.01em;
      }
      .telemetry-pill {
        font-family: 'IBM Plex Mono', monospace;
        font-size: 0.74rem;
        background: var(--mzp-surface-alt);
        color: var(--mzp-muted);
        border: 1px solid var(--mzp-border-subtle);
        border-radius: 4px;
        padding: 3px 10px;
      }
      .telemetry-pill-active {
        background: var(--mzp-accent-soft);
        color: var(--mzp-accent);
        border-color: var(--mzp-accent-border);
        font-weight: 600;
      }
      .card {
        border: 1px solid var(--mzp-border-subtle);
        border-radius: 0.55rem;
        background: var(--mzp-surface);
        margin-bottom: 16px;
        box-shadow: var(--mzp-shadow);
      }
      .card-header {
        background: var(--mzp-surface-alt);
        border-bottom: 1px solid var(--mzp-border-subtle);
        font-weight: 700;
        font-size: 0.88rem;
        color: var(--mzp-text);
        padding: 11px 16px;
      }
      .section-kicker {
        font-size: 0.74rem;
        font-weight: 700;
        text-transform: uppercase;
        letter-spacing: 0.05em;
        color: var(--mzp-muted);
        margin-bottom: 8px;
      }
      .bslib-sidebar-layout > .sidebar {
        background-color: var(--mzp-surface) !important;
        border-right: 1px solid var(--mzp-border-subtle) !important;
      }
      .btn {
        font-weight: 600;
        font-size: 0.84rem;
        border-radius: 0.42rem;
        padding: 0.45rem 0.92rem;
        display: inline-flex;
        align-items: center;
        justify-content: center;
        gap: 6px;
      }
      .btn-sm {
        padding: 0.32rem 0.72rem;
        font-size: 0.79rem;
      }
      .inline-form-row .shiny-input-container {
        margin-bottom: 0 !important;
      }
      .inline-form-row .btn {
        height: 38px;
        width: 100%;
      }
      .upload-status-box {
        background: var(--mzp-accent-soft);
        border: 1px solid var(--mzp-accent-border);
        color: var(--mzp-accent);
        border-radius: 0.42rem;
        padding: 8px 11px;
        font-family: 'IBM Plex Mono', monospace;
        font-size: 0.75rem;
        font-weight: 600;
        margin-top: 10px;
      }
      .bslib-value-box {
        border: 1px solid var(--mzp-border-subtle) !important;
        border-radius: 0.55rem !important;
        box-shadow: var(--mzp-shadow);
      }
      .bslib-value-box .value-box-value {
        font-family: 'IBM Plex Mono', monospace;
        font-weight: 700;
        font-size: 1.38rem;
      }
      .nav-pills {
        background: var(--mzp-surface);
        padding: 4px;
        border-radius: 0.5rem;
        border: 1px solid var(--mzp-border-subtle);
        display: inline-flex;
        margin-bottom: 12px;
      }
      .nav-pills .nav-link {
        font-size: 0.83rem;
        font-weight: 600;
        color: var(--mzp-muted);
        border-radius: 0.38rem;
        padding: 0.4rem 0.88rem;
      }
      .nav-pills .nav-link.active {
        background-color: #1D4ED8 !important;
        color: #FFFFFF !important;
      }
    ")),
    div(
      class = "telemetry-strip",
      div(
        class = "telemetry-left",
        span(class = "status-dot"),
        span("shinyMZParseR — LC-MS mzTab-M Multi-Omics Analysis R App", class = "telemetry-label"),
        span(textOutput("header_status_text", inline = TRUE), class = "telemetry-pill telemetry-pill-active")
      ),
      div(
        style = "display:flex; align-items:center; gap:8px;",
        span("MS-DIAL mzTab-M • KEGG • LIPID MAPS • Reactome • STRING • PubMed", class = "telemetry-pill d-none d-lg-inline-block")
      )
    )
  ),
  
  # ============================================================================
  # PAGE 1: File Upload & Cohort Setting
  # ============================================================================
  nav_panel(
    "File Upload & Cohort Setting",
    icon = icon("layer-group"),
    layout_sidebar(
      sidebar = sidebar(
        width = 330,
        div(class = "section-kicker", "mzTab File Upload"),
        fileInput("file_pos", "Primary mzTab File (or POS)", accept = c(".mztab", ".txt", ".tsv")),
        fileInput("file_neg", "Secondary mzTab File (NEG)", accept = c(".mztab", ".txt", ".tsv")),
        actionButton("load_demo", "Load Demo Dual-Polarity Cohort", icon = icon("flask"), class = "btn-outline-primary w-100"),
        div(textOutput("upload_feedback_text"), class = "upload-status-box"),
        hr(),
        div(class = "section-kicker", "Additional Information"),
        textInput("study_condition", "Disease / Phenotype:", placeholder = "e.g., Schizophrenia, NAFLD, Aging"),
        selectInput("study_tissue", "Biofluid / Tissue Matrix:",
                    choices = c("Blood Plasma", "Blood Serum", "Whole Blood", "Urine",
                                "Cerebrospinal Fluid (CSF)", "Liver Tissue", "Brain Tissue",
                                "Skeletal Muscle", "Adipose Tissue", "Tumor Biopsy",
                                "Feces / Gut Microbiome", "Cell Culture / Extract", "Other")),
        selectInput("study_organism", "Organism:",
                    choices = c("Homo sapiens (Human)", "Mus musculus (Mouse)", "Rattus norvegicus (Rat)", "Other")),
        textInput("study_notes", "Cohort Notes:", placeholder = "e.g., Fasting, drug-naive...")
      ),
      uiOutput("summary_boxes_ui"),
      layout_columns(
        col_widths = c(5, 7),
        card(
          card_header("Add Custom Sample Characteristic"),
          div(
            class = "inline-form-row",
            layout_columns(
              col_widths = c(5, 4, 3),
              class = "align-items-end",
              textInput("new_char_name", "Column Name", placeholder = "e.g., Region"),
              textInput("new_char_default", "Default Value", value = "Unassigned"),
              actionButton("add_char_col_btn", "Add", icon = icon("plus"), class = "btn-secondary")
            )
          )
        ),
        card(
          card_header("Bulk Assign Characteristic Values"),
          div(
            class = "inline-form-row",
            layout_columns(
              col_widths = c(4, 3, 3, 2),
              class = "align-items-end",
              selectizeInput("bulk_samples", "Select Samples", choices = NULL, multiple = TRUE),
              selectInput("bulk_target_col", "Column", choices = c("Sample_Type", "Assigned_Group", "Sex", "Batch")),
              textInput("bulk_target_val", "Value", value = "Control"),
              actionButton("apply_bulk_btn", "Apply", icon = icon("check"), class = "btn-primary")
            )
          )
        )
      ),
      card(
        card_header("Sample Metadata & Stratification Matrix (Double-Click Cells to Edit)"),
        rHandsontableOutput("sample_hot")
      ),
      card(
        card_header("mzTab Assay & MS Run Provenance"),
        DTOutput("assay_meta_dt")
      )
    )
  ),
  
  # ============================================================================
  # PAGE 2: Quality Control & Peak Area Normalization
  # ============================================================================
  nav_panel(
    "QC & Normalization",
    icon = icon("sliders-h"),
    layout_sidebar(
      sidebar = sidebar(
        width = 330,
        div(class = "section-kicker", "Spectral Filtering"),
        radioButtons("polarity_filter", "Ionization Polarity:", choices = c("All (POS + NEG)", "POS Only", "NEG Only"), inline = TRUE),
        sliderInput("min_id_score", "Min Identification Score", min = 0, max = 1, value = 0, step = 0.05),
        sliderInput("min_align_score", "Min Alignment Score", min = 0, max = 1, value = 0, step = 0.05),
        numericInput("min_sn_ratio", "Min S/N Ratio (0 = disabled)", value = 0, min = 0, max = 10000, step = 1),
        checkboxInput("exclude_zero", "Drop All-Zero Peak Area Features", value = TRUE),
        checkboxInput("keep_unknowns", "Retain Unannotated Features", value = TRUE),
        hr(),
        div(class = "section-kicker", "Imputation & Scaling"),
        selectInput("zero_handling", "Missing / Zero Peak Area Imputation",
                    choices = c("Half-minimum imputation" = "halfmin", "Pseudocount (+1)" = "pseudo", "Keep as 0" = "zero")),
        selectInput("transform_method", "Peak Area Transformation",
                    choices = c("Log2 transformation" = "log2", "Log10 transformation" = "log10", "None (Raw Peak Area)" = "none")),
        selectInput("norm_method", "Sample Peak Area Normalization",
                    choices = c("Median normalization" = "median", "Total Peak Area (Sum)" = "tic", "Quantile" = "quantile", "None" = "none"))
      ),
      layout_columns(
        col_widths = c(4, 4, 4),
        card(card_header("QC Precision Threshold"), sliderInput("cv_cutoff", "Max Allowable QC CV (%)", min = 5, max = 50, value = 30, step = 5)),
        card(card_header("Cohort Completeness"), sliderInput("cov_cutoff", "Min Sample Coverage (%)", min = 10, max = 100, value = 50, step = 10)),
        value_box("Features Passing QC", textOutput("qc_retained_metric"), showcase = icon("check-circle"), theme = "primary")
      ),
      card(
        card_header("QC Pooled Sample Peak Area CV (%) Distribution"),
        withSpinner(plotlyOutput("qc_cv_plotly", height = "400px"))
      ),
      card(
        card_header("Feature-Level Quality & Coverage Metrics"),
        DTOutput("qc_table_dt")
      )
    )
  ),
  
  # ============================================================================
  # PAGE 3: PCA / PLSDA & Batch Correction
  # ============================================================================
  nav_panel(
    "PCA / PLSDA",
    icon = icon("project-diagram"),
    layout_sidebar(
      sidebar = sidebar(
        width = 320,
        div(class = "section-kicker", "Cohort Subset"),
        uiOutput("pca_dynamic_filters_ui"),
        hr(),
        div(class = "section-kicker", "Batch Correction"),
        checkboxInput("enable_batch_corr", "Enable Batch Effect Correction", value = FALSE),
        selectInput("batch_method", "Algorithm",
                    choices = c("Median Batch Centering" = "median_center",
                                "Mean Batch Centering" = "mean_center")),
        checkboxInput("include_qc_in_pca", "Project Pooled QC Samples", value = FALSE),
        hr(),
        div(class = "section-kicker", "Projection Aesthetics"),
        radioButtons("multivar_algo", "Method:", choices = c("PCA (Unsupervised)", "PLS-DA (Supervised)"), inline = TRUE),
        selectInput("pca_color_by", "Color By", choices = c("Assigned_Group", "Sex", "Batch", "Sample_Type")),
        selectInput("pca_shape_by", "Shape By", choices = c("None", "Sex", "Batch", "Assigned_Group", "Sample_Type"), selected = "Sex"),
        checkboxInput("pca_ellipse", "95% Confidence Ellipses", value = TRUE),
        checkboxInput("pca_labels", "Sample Labels", value = TRUE),
        sliderInput("pca_pt_size", "Marker Size", min = 1.5, max = 8, value = 3.8, step = 0.5),
        selectInput("pca_palette", "Color Palette", choices = c("Set1", "Dark2", "Set2", "Paired", "Viridis")),
        plotExportUI("export_pca", "Export PCA / PLSDA")
      ),
      card(
        card_header("PCA / PLS-DA Score Projection"),
        withSpinner(plotOutput("pca_plot", height = "640px"))
      )
    )
  ),
  
  # ============================================================================
  # PAGE 4: Differential Lipidomics & Subgroup Combinatorics
  # ============================================================================
  nav_panel(
    "Differential Analysis",
    icon = icon("chart-bar"),
    layout_sidebar(
      sidebar = sidebar(
        width = 330,
        div(class = "section-kicker", "Cohort Subset"),
        uiOutput("stats_dynamic_filters_ui"),
        hr(),
        div(class = "section-kicker", "Contrast & Hypothesis"),
        selectInput("stat_contrast_mode", "Stratification Factor:",
                    choices = c("Assigned_Group" = "Assigned_Group",
                                "Sex" = "Sex",
                                "Assigned_Group x Sex (Subgroups)" = "GROUP_X_SEX",
                                "Custom Combination..." = "CUSTOM_COMBO")),
        conditionalPanel(
          condition = "input.stat_contrast_mode == 'CUSTOM_COMBO'",
          selectizeInput("stat_combo_cols", "Combine Factors:", choices = c("Assigned_Group", "Sex", "Batch"), selected = c("Assigned_Group", "Sex"), multiple = TRUE)
        ),
        selectInput("grp_ctrl", "Reference Group (Denominator):", choices = NULL),
        selectInput("grp_case", "Target Group (Numerator):", choices = NULL),
        selectInput("stat_test", "Hypothesis Test",
                    choices = c("Welch's t-test (Vectorized)" = "ttest",
                                "Wilcoxon Rank-Sum" = "wilcox",
                                "One-Way ANOVA (All Active Strata)" = "anova",
                                "Kruskal-Wallis (All Active Strata)" = "kruskal")),
        selectInput("pval_adj", "FDR / Multiple Testing",
                    choices = c("Benjamini-Hochberg (FDR)" = "BH", "Bonferroni" = "bonferroni", "Holm" = "holm", "None" = "none")),
        layout_columns(
          col_widths = c(6, 6),
          numericInput("p_cutoff", "FDR Cutoff", value = 0.05, min = 0.0001, max = 1, step = 0.01),
          numericInput("fc_cutoff", "|Log2FC| Cutoff", value = 1.0, min = 0, max = 10, step = 0.25)
        ),
        actionButton("run_stats_btn", "Run Differential Test", icon = icon("play"), class = "btn-primary w-100"),
        hr(),
        selectizeInput("manual_target_features", "Pin Features for Pathway Mapping:", choices = NULL, multiple = TRUE),
        conditionalPanel(
          condition = "input.stat_subtab == 'Volcano Plot'",
          numericInput("volc_top_n", "Annotate Top N Hits", value = 15, min = 0, max = 50),
          plotExportUI("export_volcano", "Export Volcano")
        ),
        conditionalPanel(
          condition = "input.stat_subtab == 'Expression Heatmap'",
          numericInput("heatmap_top_n", "Top N Features", value = 30, min = 5, max = 120),
          selectInput("hm_group_by", "Group Columns By:", choices = c("Assigned_Group", "Sex", "Batch")),
          selectizeInput("hm_annot_cols", "Annotation Tracks:", choices = c("Assigned_Group", "Sex", "Batch"), selected = c("Assigned_Group", "Sex"), multiple = TRUE),
          checkboxInput("hm_cluster_cols", "Cluster Within Groups", value = TRUE),
          selectInput("hm_palette", "Color Scale", choices = c("RdBu (Reversed)" = "RdBu", "Viridis" = "viridis", "YlOrRd" = "YlOrRd")),
          plotExportUI("export_heatmap", "Export Heatmap")
        ),
        conditionalPanel(
          condition = "input.stat_subtab == 'Correlation Scatter'",
          uiOutput("corr_feature_selectors"),
          selectInput("corr_method", "Correlation", choices = c("Pearson" = "pearson", "Spearman" = "spearman")),
          plotExportUI("export_corr", "Export Scatter")
        )
      ),
      navset_pill(
        id = "stat_subtab",
        nav_panel("Volcano Plot", card(withSpinner(plotOutput("volcano_plot", height = "600px")))),
        nav_panel("Expression Heatmap", card(withSpinner(plotOutput("heatmap_plot", height = "640px")))),
        nav_panel("Correlation Scatter", card(withSpinner(plotOutput("corr_plot", height = "580px")))),
        nav_panel(
          "Feature Inspector",
          card(
            selectInput("inspect_feature_select", "Inspect Lipid / Metabolite Peak Area:", choices = NULL, width = "460px"),
            withSpinner(plotlyOutput("feature_bar_plot", height = "480px"))
          )
        ),
        nav_panel(
          "Statistics Table",
          card(
            card_header(
              div(style = "display:flex; justify-content:space-between; align-items:center;",
                  span("Differential Peak Area Results"),
                  downloadButton("download_stats_csv", "Export CSV", class = "btn-outline-primary btn-sm"))
            ),
            DTOutput("diff_stats_dt")
          )
        )
      )
    )
  ),
  
  # ============================================================================
  # PAGE 5: Pathway & Enzyme Mapping
  # ============================================================================
  nav_panel(
    "Pathway & Enzymes",
    icon = icon("dna"),
    card(
      card_header("Multi-Database Knowledge Graph Mapping"),
      div(
        class = "inline-form-row",
        layout_columns(
          col_widths = c(7, 3, 2),
          class = "align-items-end",
          p("Maps differential lipids/metabolites to KEGG, LIPID MAPS, PubChem, ChEBI, Reactome pathways, regulating enzymes, STRING interaction scores, and PubMed PMIDs.", style = "margin-bottom:0; opacity:0.85;"),
          numericInput("max_api_features", "Max Query Features", value = 25, min = 5, max = 100),
          actionButton("run_multiomics_btn", "Map Pathways", icon = icon("cloud-download-alt"), class = "btn-primary")
        )
      )
    ),
    card(
      card_header(
        div(style = "display:flex; justify-content:space-between; align-items:center;",
            span("Lipid / Metabolite Identifiers, Pathways & Regulating Enzymes"),
            downloadButton("download_t1_csv", "Export CSV", class = "btn-outline-primary btn-sm"))
      ),
      withSpinner(DTOutput("table1_dt"))
    ),
    card(
      card_header(
        div(style = "display:flex; justify-content:space-between; align-items:center;",
            span("Regulating Enzymes -> STRING Interactions & Disease Evidence"),
            downloadButton("download_t2_csv", "Export CSV", class = "btn-outline-primary btn-sm"))
      ),
      withSpinner(DTOutput("table2_dt"))
    )
  ),
  
  # ============================================================================
  # PAGE 6: 3-Layer Multi-Omics Network Map
  # ============================================================================
  nav_panel(
    "Regulatory Network",
    icon = icon("share-alt"),
    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        div(class = "section-kicker", "Topology Controls"),
        sliderInput("net_min_conf", "Min STRING Confidence Score", min = 0.0, max = 0.99, value = 0.40, step = 0.05),
        sliderInput("net_node_scale", "Node Diameter Scale", min = 16, max = 44, value = 28, step = 2),
        plotExportUI("export_multiomics_net", "Export Network")
      ),
      navset_pill(
        nav_panel("Publication 3-Layer Map", card(withSpinner(plotOutput("multiomics_ggplot", height = "650px")))),
        nav_panel("Interactive Graph Explorer", card(withSpinner(visNetworkOutput("multiomics_visnet", height = "650px"))))
      )
    )
  ),
  
  # ============================================================================
  # PAGE 7: 3-Agent AI Synthesis & Report
  # ============================================================================
  nav_panel(
    "Literature Synthesis",
    icon = icon("file-medical-alt"),
    card(
      card_header("Hierarchical 3-Agent Multi-Omics & Literature Synthesis"),
      layout_columns(
        col_widths = c(3, 3, 3, 3),
        selectInput("llm_provider", "LLM Provider", choices = names(LLM_MODEL_CATALOG)),
        selectInput("llm_version", "Model Version", choices = LLM_MODEL_CATALOG[["Google Gemini"]]),
        textInput("llm_custom_model", "Custom Model ID", placeholder = "Optional custom ID"),
        passwordInput("llm_api_key", "API Key")
      ),
      div(
        style = "display:flex; gap:10px; flex-wrap:wrap;",
        actionButton("run_llm_btn", "Run 3-Agent Synthesis", icon = icon("play"), class = "btn-primary"),
        downloadButton("download_report_btn", "Download Full Markdown Report (.md)", class = "btn-outline-secondary")
      )
    ),
    navset_pill(
      nav_panel("Agent 1: Lipidomics & Literature", card(uiOutput("agent1_md"))),
      nav_panel("Agent 2: Enzymology & Pathways", card(uiOutput("agent2_md"))),
      nav_panel("Agent 3: Integrated Synthesis", card(uiOutput("agent3_md"))),
      nav_panel("Full Export Preview", card(uiOutput("full_report_md")))
    )
  ),
  
  nav_spacer(),
  nav_item(input_dark_mode(id = "color_mode", mode = "light"))
)

# ==============================================================================
# 6. SERVER LOGIC
# ==============================================================================

server <- function(input, output, session) {
  
  rv <- reactiveValues(
    raw_meta = NULL,
    raw_abund = NULL,
    assay_meta = tibble(),
    data_origin = "No dataset loaded",
    upload_status = "Upload mzTab-M file(s) or load demo cohort.",
    sample_mapping = tibble(),
    stats_results = NULL,
    table1 = tibble(),
    table2 = tibble(),
    llm_out = list()
  )
  
  is_dark_mode <- reactive({
    identical(input$color_mode, "dark")
  })
  
  observeEvent(input$llm_provider, {
    models <- LLM_MODEL_CATALOG[[input$llm_provider]] %||% c("Custom Model ID...")
    updateSelectInput(session, "llm_version", choices = models, selected = models[1])
  })
  
  observeEvent(list(input$file_pos, input$file_neg), {
    f1 <- input$file_pos
    f2 <- input$file_neg
    if (is.null(f1) && is.null(f2)) return()
    
    withProgress(message = "Parsing mzTab-M file(s)...", value = 0.2, {
      tryCatch({
        if (!is.null(f1) && !is.null(f2)) {
          pos_res <- parse_mztab_matrix(f1$datapath, ion_mode_label = "POS")
          incProgress(0.4, detail = "Merging POS & NEG polarities...")
          neg_res <- parse_mztab_matrix(f2$datapath, ion_mode_label = "NEG")
          merged <- merge_dual_polarity_mztab(pos_res, neg_res)
          rv$raw_meta <- merged$meta_df
          rv$raw_abund <- merged$abund_mat
          rv$assay_meta <- merged$assay_meta
          rv$data_origin <- sprintf("POS + NEG (%d matched runs)", merged$matched_n)
          rv$upload_status <- sprintf("Loaded %d features across %d samples (%d matched).", nrow(merged$meta_df), merged$total_n, merged$matched_n)
        } else {
          sf <- if (!is.null(f1)) f1 else f2
          res <- parse_mztab_matrix(sf$datapath, ion_mode_label = NULL)
          rv$raw_meta <- res$meta_df
          rv$raw_abund <- res$abund_mat
          rv$assay_meta <- res$assay_meta
          rv$data_origin <- sf$name
          rv$upload_status <- sprintf("Loaded %d features across %d samples.", nrow(res$meta_df), ncol(res$abund_mat))
        }
        
        s_cols <- colnames(rv$raw_abund)
        rv$sample_mapping <- build_initial_sample_mapping(s_cols, rv$assay_meta)
        updateSelectizeInput(session, "bulk_samples", choices = s_cols, server = TRUE)
        rv$stats_results <- NULL; rv$table1 <- tibble(); rv$table2 <- tibble(); rv$llm_out <- list()
        showNotification(rv$upload_status, type = "message")
      }, error = function(e) {
        rv$upload_status <- paste("Upload Error:", e$message)
        showNotification(rv$upload_status, type = "error", duration = 10)
      })
    })
  })
  
  observeEvent(input$load_demo, {
    set.seed(42)
    mets <- c(
      "PC 16:0_18:1 [POS]", "PC 18:0_20:4 [POS]", "PE 16:0_22:6 [POS]", "TG 16:0_18:1_18:1 [POS]",
      "SM d18:1/16:0 [POS]", "Cer d18:1/16:0 [POS]", "LPC 16:0 [POS]", "Palmitoylcarnitine [POS]",
      "Anandamide [POS]", "Sphingosine [POS]", "Palmitic acid [NEG]", "Oleic acid [NEG]",
      "Arachidonic acid [NEG]", "Docosahexaenoic acid [NEG]", "PI 18:0_20:4 [NEG]", "PS 18:0_18:1 [NEG]",
      "Cholic acid [NEG]", "Kynurenine [POS]", "Glutamine [POS]", "Citric acid [NEG]"
    )
    n_f <- length(mets)
    samples <- c("Blank_1", "QC_Pool_1", "Ctrl_f_01", "Ctrl_f_02", "Ctrl_m_03", "Ctrl_m_04",
                 "QC_Pool_2", "Disease_f_01", "Disease_f_02", "Disease_m_03", "Disease_m_04", "QC_Pool_3")
    mat <- matrix(rnorm(n_f * length(samples), mean = 1e6, sd = 1.5e5), nrow = n_f)
    rownames(mat) <- paste0("Feat_", seq_len(n_f))
    colnames(mat) <- samples
    mat[1:6, 8:11]   <- mat[1:6, 8:11] * 2.5
    mat[11:16, 8:11] <- mat[11:16, 8:11] * 0.38
    mat[, 7:12] <- mat[, 7:12] * 1.2
    mat[, 1] <- mat[, 1] * 0.02
    mat <- abs(mat)
    
    rv$raw_abund <- mat
    rv$raw_meta <- tibble(
      Feature_ID      = rownames(mat),
      Ion_Mode        = ifelse(grepl("\\[POS\\]", mets), "POS", "NEG"),
      Database        = ifelse(grepl("\\[POS\\]", mets), "LipidBlast", "MassBank"),
      Database_ID     = paste0("DB:", 1000 + seq_len(n_f)),
      Metabolite_Name = mets,
      RawName         = sub("\\s*\\[(POS|NEG)\\]$", "", mets),
      Formula         = "C40H78NO8P",
      InChIKey        = NA_character_,
      Adduct          = ifelse(grepl("\\[POS\\]", mets), "[M+H]+", "[M-H]-"),
      mz              = round(runif(n_f, 200, 900), 4),
      RT_min          = round(runif(n_f, 1.0, 15.0), 2),
      ID_Score        = round(runif(n_f, 0.72, 0.98), 2),
      Alignment_Score = round(runif(n_f, 0.80, 0.99), 2),
      SN_Ratio        = compute_matrix_sn_ratio(mat, "Blank_1", samples[-1])
    )
    smap <- build_initial_sample_mapping(samples, tibble())
    smap$Batch <- c(rep("Batch_1", 6), rep("Batch_2", 6))
    smap$Region <- c("Unassigned", "Unassigned", "CCa", "CCp", "CCa", "CCp", "Unassigned", "CCa", "CCp", "CCa", "CCp", "Unassigned")
    rv$sample_mapping <- smap
    rv$data_origin <- "Demo Dual-Polarity POS+NEG (20 Features)"
    rv$upload_status <- sprintf("Loaded %d features across %d samples.", n_f, length(samples))
    rv$stats_results <- NULL
    updateSelectizeInput(session, "bulk_samples", choices = samples, server = TRUE)
    showNotification(rv$upload_status, type = "message")
  })
  
  output$upload_feedback_text <- renderText({ rv$upload_status })
  output$header_status_text <- renderText({ rv$data_origin })
  
  observeEvent(input$add_char_col_btn, {
    req(nrow(rv$sample_mapping) > 0)
    col_clean <- make.names(trimws(input$new_char_name))
    if (!nzchar(col_clean) || col_clean == "X") {
      showNotification("Please enter a valid characteristic name.", type = "warning")
      return()
    }
    if (col_clean %in% colnames(rv$sample_mapping)) {
      showNotification(sprintf("Column '%s' already exists.", col_clean), type = "warning")
      return()
    }
    def_val <- ifelse(nzchar(trimws(input$new_char_default)), trimws(input$new_char_default), "Unassigned")
    df <- rv$sample_mapping
    df[[col_clean]] <- rep(def_val, nrow(df))
    rv$sample_mapping <- df
    updateTextInput(session, "new_char_name", value = "")
    showNotification(sprintf("Added characteristic column '%s'.", col_clean), type = "message")
  })
  
  observe({
    req(nrow(rv$sample_mapping) > 0)
    char_cols <- get_characteristic_cols(rv$sample_mapping)
    editable_cols <- c("Sample_Type", char_cols)
    
    updateSelectInput(session, "bulk_target_col", choices = editable_cols, selected = isolate(input$bulk_target_col) %||% "Assigned_Group")
    updateSelectInput(session, "pca_color_by", choices = c(char_cols, "Sample_Type"), selected = if ((isolate(input$pca_color_by) %||% "") %in% c(char_cols, "Sample_Type")) isolate(input$pca_color_by) else "Assigned_Group")
    updateSelectInput(session, "pca_shape_by", choices = c("None", char_cols, "Sample_Type"), selected = if ((isolate(input$pca_shape_by) %||% "") %in% c("None", char_cols, "Sample_Type")) isolate(input$pca_shape_by) else "Sex")
    updateSelectInput(session, "hm_group_by", choices = char_cols, selected = if ((isolate(input$hm_group_by) %||% "") %in% char_cols) isolate(input$hm_group_by) else "Assigned_Group")
    updateSelectizeInput(session, "hm_annot_cols", choices = char_cols, selected = intersect(isolate(input$hm_annot_cols) %||% c("Assigned_Group", "Sex"), char_cols))
    updateSelectizeInput(session, "stat_combo_cols", choices = char_cols, selected = intersect(isolate(input$stat_combo_cols) %||% c("Assigned_Group", "Sex"), char_cols))
  })
  
  output$sample_hot <- renderRHandsontable({
    req(nrow(rv$sample_mapping) > 0)
    tbl_h <- min(620, max(440, nrow(rv$sample_mapping) * 28 + 60))
    ht <- rhandsontable(rv$sample_mapping, rowHeaders = TRUE, stretchH = "all", height = tbl_h) %>%
      hot_col("Raw_Header", readOnly = TRUE) %>%
      hot_col("Sample_Type", type = "dropdown", source = c("Sample", "QC", "Blank", "Standard"))
    if ("Sex" %in% colnames(rv$sample_mapping)) {
      ht <- ht %>% hot_col("Sex", type = "dropdown", source = c("Unassigned", "Male", "Female"))
    }
    ht
  })
  
  observeEvent(input$sample_hot, {
    req(input$sample_hot)
    df <- hot_to_r(input$sample_hot)
    df$Custom_Sample_Name <- make.unique(as.character(df$Custom_Sample_Name))
    if (!identical(df, rv$sample_mapping)) {
      rv$sample_mapping <- df
      updateSelectizeInput(session, "bulk_samples", choices = df$Custom_Sample_Name, server = TRUE)
    }
  })
  
  observeEvent(input$apply_bulk_btn, {
    req(nrow(rv$sample_mapping) > 0, length(input$bulk_samples) > 0, input$bulk_target_col)
    df <- rv$sample_mapping
    mask <- df$Custom_Sample_Name %in% input$bulk_samples
    col <- input$bulk_target_col
    val <- trimws(input$bulk_target_val)
    df[[col]][mask] <- val
    if (col == "Sample_Type" && val != "Sample") {
      df$Assigned_Group[mask] <- "Excluded"
    }
    rv$sample_mapping <- df
    showNotification(sprintf("Updated '%s' to '%s' for %d samples.", col, val, sum(mask)), type = "message")
  })
  
  output$assay_meta_dt <- renderDT({
    req(nrow(rv$assay_meta) > 0)
    datatable(rv$assay_meta, options = list(pageLength = 8, scrollX = TRUE), rownames = FALSE)
  })
  
  filtered_data <- reactive({
    req(rv$raw_meta, rv$raw_abund, nrow(rv$sample_mapping) > 0)
    meta <- rv$raw_meta
    mat  <- rv$raw_abund
    smap <- rv$sample_mapping
    
    keep_f <- rep(TRUE, nrow(meta))
    if ((input$polarity_filter %||% "All (POS + NEG)") != "All (POS + NEG)" && "Ion_Mode" %in% colnames(meta)) {
      t_mode <- ifelse(grepl("POS", input$polarity_filter), "POS", "NEG")
      if (t_mode %in% meta$Ion_Mode) keep_f <- keep_f & (meta$Ion_Mode == t_mode)
    }
    if (!isTRUE(input$keep_unknowns)) {
      keep_f <- keep_f & !is.na(meta$RawName) & !grepl("^Unknown", meta$Metabolite_Name, ignore.case = TRUE)
    }
    keep_f <- keep_f & (meta$ID_Score >= (input$min_id_score %||% 0))
    keep_f <- keep_f & (meta$Alignment_Score >= (input$min_align_score %||% 0))
    if (!is.null(input$min_sn_ratio) && !is.na(input$min_sn_ratio) && input$min_sn_ratio > 0) {
      keep_f <- keep_f & (meta$SN_Ratio >= input$min_sn_ratio)
    }
    
    active_s <- smap %>% filter(Include == TRUE)
    req(nrow(active_s) >= 2)
    mat <- mat[keep_f, active_s$Raw_Header, drop = FALSE]
    colnames(mat) <- active_s$Custom_Sample_Name
    meta <- meta[keep_f, , drop = FALSE]
    
    if (isTRUE(input$exclude_zero)) {
      nz <- rowSums(mat, na.rm = TRUE) > 0
      mat <- mat[nz, , drop = FALSE]
      meta <- meta[nz, , drop = FALSE]
    }
    
    raw_mat_sub <- mat
    
    mat[mat <= 0] <- NA
    z_hand <- input$zero_handling %||% "halfmin"
    if (z_hand == "halfmin") {
      row_mins <- apply(mat, 1, function(r) {
        m <- suppressWarnings(min(r, na.rm = TRUE))
        if (is.finite(m)) m / 2 else 0.5
      })
      na_idx <- which(is.na(mat), arr.ind = TRUE)
      if (nrow(na_idx) > 0) mat[na_idx] <- row_mins[na_idx[, 1]]
    } else if (z_hand == "pseudo") {
      mat[is.na(mat)] <- 0; mat <- mat + 1
    } else {
      mat[is.na(mat)] <- 0
    }
    
    t_meth <- input$transform_method %||% "log2"
    if (t_meth == "log2") mat <- log2(pmax(mat, 1e-6))
    else if (t_meth == "log10") mat <- log10(pmax(mat, 1e-6))
    
    n_meth <- input$norm_method %||% "median"
    if (n_meth == "median") {
      cmeds <- apply(mat, 2, median, na.rm = TRUE)
      mat <- sweep(mat, 2, cmeds - median(cmeds, na.rm = TRUE), "-")
    } else if (n_meth == "tic") {
      csums <- colSums(mat, na.rm = TRUE)
      mat <- sweep(mat, 2, csums / median(csums, na.rm = TRUE), "/")
    } else if (n_meth == "quantile") {
      mat <- quantile_normalize_mat(mat)
    }
    
    list(meta = meta, mat = mat, raw_mat = raw_mat_sub, smap = active_s)
  })
  
  output$summary_boxes_ui <- renderUI({
    req(rv$raw_meta, nrow(rv$sample_mapping) > 0)
    fd <- tryCatch(filtered_data(), error = function(e) NULL)
    n_feat <- if (!is.null(fd)) nrow(fd$meta) else nrow(rv$raw_meta)
    bio_df <- rv$sample_mapping %>% filter(Include == TRUE, Sample_Type == "Sample")
    n_bio  <- nrow(bio_df)
    n_m    <- sum(bio_df$Sex == "Male", na.rm = TRUE)
    n_f    <- sum(bio_df$Sex == "Female", na.rm = TRUE)
    n_exc  <- sum(!rv$sample_mapping$Include | rv$sample_mapping$Sample_Type %in% c("QC", "Blank"))
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      value_box("Active Features", sprintf("%d / %d", n_feat, nrow(rv$raw_meta)), showcase = icon("atom"), theme = "primary"),
      value_box("Biological Cohort", n_bio, showcase = icon("users"), theme = "success"),
      value_box("Sex Split (M / F)", sprintf("%dM / %dF", n_m, n_f), showcase = icon("venus-mars"), theme = "info"),
      value_box("QC & Blank Runs", n_exc, showcase = icon("filter"), theme = "secondary")
    )
  })
  
  observe({
    fd <- tryCatch(filtered_data(), error = function(e) NULL)
    req(fd)
    mets <- unique(fd$meta$Metabolite_Name)
    updateSelectizeInput(session, "inspect_feature_select", choices = mets, selected = mets[1], server = TRUE)
    updateSelectizeInput(session, "manual_target_features", choices = mets, server = TRUE)
  })
  
  build_dynamic_filter_ui <- function(prefix) {
    req(nrow(rv$sample_mapping) > 0)
    char_cols <- get_characteristic_cols(rv$sample_mapping)
    bio_df <- rv$sample_mapping %>% filter(Include == TRUE, Sample_Type == "Sample")
    lapply(char_cols, function(col) {
      vals <- unique(as.character(bio_df[[col]]))
      vals <- vals[!is.na(vals) & nzchar(vals) & vals != "Excluded"]
      selectizeInput(
        inputId = paste0(prefix, "_", col),
        label   = sprintf("Filter %s:", col),
        choices = vals,
        selected = vals,
        multiple = TRUE,
        options = list(plugins = list("remove_button"))
      )
    })
  }
  
  output$pca_dynamic_filters_ui   <- renderUI({ build_dynamic_filter_ui("pca_flt") })
  output$stats_dynamic_filters_ui <- renderUI({ build_dynamic_filter_ui("stat_flt") })
  
  apply_dynamic_sample_filters <- function(smeta, prefix) {
    char_cols <- get_characteristic_cols(smeta)
    for (col in char_cols) {
      sel <- input[[paste0(prefix, "_", col)]]
      if (!is.null(sel) && length(sel) > 0) {
        smeta <- smeta %>% filter(Sample_Type != "Sample" | as.character(.data[[col]]) %in% sel)
      }
    }
    smeta
  }
  
  qc_metrics_df <- reactive({
    fd <- filtered_data()
    qc_cols <- fd$smap$Custom_Sample_Name[fd$smap$Sample_Type == "QC"]
    bio_cols <- fd$smap$Custom_Sample_Name[fd$smap$Sample_Type == "Sample"]
    
    df <- fd$meta %>% select(Feature_ID, Ion_Mode, Database, Metabolite_Name, ID_Score, Alignment_Score, SN_Ratio)
    if (length(qc_cols) > 0) {
      qmat <- fd$raw_mat[, qc_cols, drop = FALSE]
      qmean <- rowMeans(qmat, na.rm = TRUE)
      qsd   <- apply(qmat, 1, sd, na.rm = TRUE)
      df$QC_CV_Percent <- round(ifelse(qmean > 0, (qsd / qmean) * 100, NA_real_), 2)
    } else {
      df$QC_CV_Percent <- NA_real_
    }
    if (length(bio_cols) > 0) {
      bmat <- fd$raw_mat[, bio_cols, drop = FALSE]
      df$Coverage_Percent <- round((rowSums(bmat > 0, na.rm = TRUE) / length(bio_cols)) * 100, 1)
    } else {
      df$Coverage_Percent <- 100.0
    }
    df
  })
  
  output$qc_retained_metric <- renderText({
    qdf <- qc_metrics_df()
    passed <- sum((is.na(qdf$QC_CV_Percent) | qdf$QC_CV_Percent <= (input$cv_cutoff %||% 30)) & qdf$Coverage_Percent >= (input$cov_cutoff %||% 50))
    sprintf("%d / %d", passed, nrow(qdf))
  })
  
  output$qc_cv_plotly <- renderPlotly({
    qdf <- qc_metrics_df() %>% filter(!is.na(QC_CV_Percent))
    if (nrow(qdf) == 0) return(plotly_empty(type = "scatter", mode = "markers") %>% layout(title = "No QC samples assigned"))
    fg_col <- if (is_dark_mode()) "#F1F5F9" else "#0F172A"
    grid_col <- if (is_dark_mode()) "#1E293B" else "#E2E8F0"
    cv_cut <- input$cv_cutoff %||% 30
    plot_ly(qdf, x = ~QC_CV_Percent, color = ~Ion_Mode, colors = c("#1D4ED8", "#0284C7"), type = "histogram", nbinsx = 35, alpha = 0.85) %>%
      layout(
        barmode = "overlay",
        font = list(color = fg_col),
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        xaxis = list(title = "QC Peak Area CV (%)", gridcolor = grid_col),
        yaxis = list(title = "Feature Count", gridcolor = grid_col),
        shapes = list(list(type = "line", x0 = cv_cut, x1 = cv_cut, y0 = 0, y1 = 1, yref = "paper", line = list(color = "#BE123C", dash = "dash", width = 2)))
      )
  })
  
  output$qc_table_dt <- renderDT({
    datatable(qc_metrics_df(), options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE)
  })
  
  analysis_matrix <- reactive({
    fd <- filtered_data()
    smeta <- fd$smap
    mat <- fd$mat
    
    if (!isTRUE(input$include_qc_in_pca)) {
      keep <- smeta$Sample_Type == "Sample" & smeta$Assigned_Group != "Excluded"
      smeta <- smeta[keep, , drop = FALSE]
      mat <- mat[, keep, drop = FALSE]
    } else {
      keep <- smeta$Sample_Type != "Blank"
      smeta <- smeta[keep, , drop = FALSE]
      mat <- mat[, keep, drop = FALSE]
    }
    
    if (isTRUE(input$enable_batch_corr) && length(unique(smeta$Batch)) > 1) {
      b_meth <- input$batch_method %||% "median_center"
      global_ref <- if (b_meth == "mean_center") rowMeans(mat, na.rm = TRUE) else apply(mat, 1, median, na.rm = TRUE)
      for (b in unique(smeta$Batch)) {
        b_idx <- which(smeta$Batch == b)
        if (length(b_idx) > 0) {
          b_loc <- if (b_meth == "mean_center") rowMeans(mat[, b_idx, drop = FALSE], na.rm = TRUE) else apply(mat[, b_idx, drop = FALSE], 1, median, na.rm = TRUE)
          mat[, b_idx] <- sweep(mat[, b_idx, drop = FALSE], 1, b_loc - global_ref, "-")
        }
      }
    }
    list(mat = mat, smeta = smeta)
  })
  
  pca_plot_obj <- reactive({
    am <- analysis_matrix()
    smeta_pca <- apply_dynamic_sample_filters(am$smeta, "pca_flt")
    validate(need(nrow(smeta_pca) >= 3, "At least 3 active samples are required for PCA / PLS-DA."))
    
    mat <- am$mat[, smeta_pca$Custom_Sample_Name, drop = FALSE]
    mat <- mat[complete.cases(mat), , drop = FALSE]
    row_vars <- apply(mat, 1, var, na.rm = TRUE)
    mat <- mat[is.finite(row_vars) & row_vars > 1e-8, , drop = FALSE]
    validate(need(nrow(mat) >= 3 && ncol(mat) >= 3, "Insufficient variable features (>=3 required) after filtering."))
    
    X <- scale(t(mat), center = TRUE, scale = TRUE)
    X[, !is.finite(colSums(X))] <- 0
    
    algo_lbl <- as.character(input$multivar_algo %||% "PCA (Unsupervised)")[1]
    if (algo_lbl == "PCA (Unsupervised)") {
      pca <- prcomp(X, center = FALSE, scale. = FALSE)
      ve <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
      scores <- as.data.frame(pca$x[, 1:2, drop = FALSE]) %>%
        setNames(c("Comp1", "Comp2")) %>%
        rownames_to_column("Custom_Sample_Name") %>%
        left_join(smeta_pca, by = "Custom_Sample_Name")
      xl <- sprintf("PC1 (%.1f%% variance)", ve[1])
      yl <- sprintf("PC2 (%.1f%% variance)", ve[2])
    } else {
      grps <- factor(smeta_pca$Assigned_Group)
      validate(need(nlevels(grps) >= 2, "PLS-DA requires at least 2 distinct Assigned_Group classes."))
      Y <- scale(model.matrix(~ grps - 1), center = TRUE, scale = FALSE)
      svd_res <- svd(crossprod(X, Y))
      t1 <- X %*% svd_res$u[, 1]
      X_def <- X - tcrossprod(t1, crossprod(X, t1) / drop(crossprod(t1)))
      svd_res2 <- svd(crossprod(X_def, Y))
      t2 <- X_def %*% svd_res2$u[, 1]
      scores <- tibble(Custom_Sample_Name = rownames(X), Comp1 = as.numeric(t1), Comp2 = as.numeric(t2)) %>%
        left_join(smeta_pca, by = "Custom_Sample_Name")
      xl <- "PLS-DA Latent Component 1"
      yl <- "PLS-DA Latent Component 2"
    }
    
    col_var <- if (!is.null(input$pca_color_by) && input$pca_color_by %in% colnames(scores)) input$pca_color_by else "Assigned_Group"
    shp_var <- if (!is.null(input$pca_shape_by) && input$pca_shape_by %in% colnames(scores)) input$pca_shape_by else "None"
    scores[[col_var]] <- as.factor(scores[[col_var]])
    if (shp_var != "None") scores[[shp_var]] <- as.factor(scores[[shp_var]])
    
    aes_m <- if (shp_var == "None") {
      aes(x = Comp1, y = Comp2, color = .data[[col_var]])
    } else {
      aes(x = Comp1, y = Comp2, color = .data[[col_var]], shape = .data[[shp_var]])
    }
    
    batch_tag <- if (isTRUE(input$enable_batch_corr)) " • Batch-Corrected" else ""
    pal_choice <- as.character(input$pca_palette %||% "Set1")[1]
    
    p <- ggplot(scores, aes_m) +
      geom_point(size = input$pca_pt_size %||% 3.8, alpha = 0.92) +
      labs(
        title = paste0(algo_lbl, " Score Projection", batch_tag),
        subtitle = sprintf("n = %d samples | %d lipid/metabolite features", nrow(scores), nrow(mat)),
        x = xl, y = yl
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", color = "#0F172A"),
        plot.subtitle = element_text(color = "#475569", size = 10.5),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "#CBD5E1", fill = NA, linewidth = 0.8),
        legend.position = "right"
      )
    if (isTRUE(input$pca_ellipse)) {
      p <- tryCatch(p + stat_ellipse(aes(group = .data[[col_var]]), linetype = "dashed", linewidth = 0.7), error = function(e) p)
    }
    if (isTRUE(input$pca_labels)) {
      p <- p + geom_text_repel(aes(label = Custom_Sample_Name), size = 3.2, show.legend = FALSE)
    }
    if (pal_choice == "Viridis") {
      p <- p + scale_color_viridis_d()
    } else {
      p <- p + scale_color_brewer(palette = pal_choice)
    }
    p
  })
  
  output$pca_plot <- renderPlot({ pca_plot_obj() })
  plotExportServer("export_pca", pca_plot_obj, "shinyMZParseR_PCA_PLSDA_Plot")
  
  stats_filtered_cohort <- reactive({
    am <- analysis_matrix()
    bio_s <- am$smeta %>% filter(Sample_Type == "Sample", Assigned_Group != "Excluded")
    bio_s <- apply_dynamic_sample_filters(bio_s, "stat_flt")
    req(nrow(bio_s) >= 2)
    
    mode <- input$stat_contrast_mode %||% "Assigned_Group"
    if (mode == "GROUP_X_SEX") {
      bio_s$Contrast_Stratum <- paste(bio_s$Assigned_Group, bio_s$Sex, sep = " | ")
    } else if (mode == "CUSTOM_COMBO") {
      cols <- intersect(input$stat_combo_cols, colnames(bio_s))
      if (length(cols) == 0) cols <- "Assigned_Group"
      bio_s$Contrast_Stratum <- apply(bio_s[, cols, drop = FALSE], 1, paste, collapse = " | ")
    } else if (mode %in% colnames(bio_s)) {
      bio_s$Contrast_Stratum <- as.character(bio_s[[mode]])
    } else {
      bio_s$Contrast_Stratum <- as.character(bio_s$Assigned_Group)
    }
    
    list(smeta = bio_s, mat = am$mat[, bio_s$Custom_Sample_Name, drop = FALSE])
  })
  
  observe({
    sc <- tryCatch(stats_filtered_cohort(), error = function(e) NULL)
    req(sc)
    strata <- unique(sc$smeta$Contrast_Stratum)
    if (length(strata) > 0) {
      cur_ctrl <- isolate(input$grp_ctrl)
      cur_case <- isolate(input$grp_case)
      sel_ctrl <- if (!is.null(cur_ctrl) && cur_ctrl %in% strata) cur_ctrl else strata[1]
      sel_case <- if (!is.null(cur_case) && cur_case %in% strata && cur_case != sel_ctrl) cur_case else strata[min(2, length(strata))]
      updateSelectInput(session, "grp_ctrl", choices = strata, selected = sel_ctrl)
      updateSelectInput(session, "grp_case", choices = strata, selected = sel_case)
    }
  })
  
  observeEvent(input$run_stats_btn, {
    fd <- filtered_data()
    sc <- stats_filtered_cohort()
    bio_s <- sc$smeta
    mat   <- sc$mat
    
    req(input$grp_case, input$grp_ctrl)
    if (input$grp_case == input$grp_ctrl && input$stat_test %in% c("ttest", "wilcox")) {
      showNotification("Select two distinct subgroups for Reference and Target groups.", type = "warning")
      return()
    }
    
    g1 <- which(bio_s$Contrast_Stratum == input$grp_case)
    g2 <- which(bio_s$Contrast_Stratum == input$grp_ctrl)
    if (length(g1) < 2 || length(g2) < 2) {
      showNotification(sprintf("Insufficient replicates: '%s' (n=%d) vs '%s' (n=%d). Need >=2 per group.", input$grp_case, length(g1), input$grp_ctrl, length(g2)), type = "warning")
      return()
    }
    
    withProgress(message = "Computing differential Peak Area statistics...", value = 0.4, {
      if (input$stat_test == "ttest") {
        m1 <- mat[, g1, drop = FALSE]; m2 <- mat[, g2, drop = FALSE]
        n1 <- rowSums(!is.na(m1)); n2 <- rowSums(!is.na(m2))
        mu1 <- rowMeans(m1, na.rm = TRUE); mu2 <- rowMeans(m2, na.rm = TRUE)
        v1 <- apply(m1, 1, var, na.rm = TRUE); v2 <- apply(m2, 1, var, na.rm = TRUE)
        se2 <- (v1 / n1) + (v2 / n2)
        t_stat <- (mu1 - mu2) / sqrt(pmax(se2, 1e-12))
        df_w <- (se2^2) / (((v1 / n1)^2 / pmax(n1 - 1, 1)) + ((v2 / n2)^2 / pmax(n2 - 1, 1)))
        pvals <- 2 * pt(-abs(t_stat), df = pmax(df_w, 1))
        log2fc <- if (input$transform_method == "log2") mu1 - mu2 else if (input$transform_method == "log10") (mu1 - mu2) / log10(2) else log2((mu1 + 1e-6) / (mu2 + 1e-6))
      } else {
        pvals <- numeric(nrow(mat))
        log2fc <- numeric(nrow(mat))
        for (i in seq_len(nrow(mat))) {
          v1 <- mat[i, g1]; v2 <- mat[i, g2]
          log2fc[i] <- if (input$transform_method == "log2") mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE)
          else if (input$transform_method == "log10") (mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE)) / log10(2)
          else log2((mean(v1, na.rm = TRUE) + 1e-6) / (mean(v2, na.rm = TRUE) + 1e-6))
          
          pvals[i] <- tryCatch({
            if (input$stat_test == "wilcox") wilcox.test(v1, v2)$p.value
            else if (input$stat_test == "anova") summary(aov(mat[i, ] ~ factor(bio_s$Contrast_Stratum)))[[1]][["Pr(>F)"]][1]
            else kruskal.test(mat[i, ] ~ factor(bio_s$Contrast_Stratum))$p.value
          }, error = function(e) 1.0)
        }
      }
      
      pvals[is.na(pvals)] <- 1.0
      padj <- p.adjust(pvals, method = input$pval_adj)
      
      rv$stats_results <- fd$meta %>%
        mutate(
          Comparison  = sprintf("%s vs %s", input$grp_case, input$grp_ctrl),
          Log2_FC     = round(log2fc, 4),
          Fold_Change = round(2^log2fc, 3),
          p_value     = pvals,
          FDR         = padj,
          Status      = case_when(
            FDR < input$p_cutoff & Log2_FC >= input$fc_cutoff  ~ "Upregulated",
            FDR < input$p_cutoff & Log2_FC <= -input$fc_cutoff ~ "Downregulated",
            TRUE ~ "Not Significant"
          )
        ) %>%
        arrange(FDR, p_value)
    })
    showNotification(sprintf("Completed: %s vs %s (%d significant features).", input$grp_case, input$grp_ctrl, sum(rv$stats_results$Status != "Not Significant")), type = "message")
  })
  
  volcano_plot_obj <- reactive({
    req(rv$stats_results)
    df <- rv$stats_results %>% mutate(negLog10P = -log10(pmax(FDR, 1e-300)))
    top_lbl <- df %>% filter(Status != "Not Significant") %>% slice_head(n = input$volc_top_n)
    ggplot(df, aes(x = Log2_FC, y = negLog10P, color = Status)) +
      geom_point(alpha = 0.85, size = 2.8) +
      scale_color_manual(values = c("Upregulated" = "#BE123C", "Downregulated" = "#1D4ED8", "Not Significant" = "#94A3B8")) +
      geom_vline(xintercept = c(-input$fc_cutoff, input$fc_cutoff), linetype = "dashed", color = "#64748B") +
      geom_hline(yintercept = -log10(input$p_cutoff), linetype = "dashed", color = "#64748B") +
      geom_text_repel(data = top_lbl, aes(label = Metabolite_Name), size = 3.3, max.overlaps = 20, show.legend = FALSE) +
      labs(
        title = sprintf("Differential Analysis (%s): %s vs %s", input$study_tissue, input$grp_case, input$grp_ctrl),
        subtitle = sprintf("FDR < %.3g & |Log2FC| >= %.2f", input$p_cutoff, input$fc_cutoff),
        x = sprintf("Log2 Fold Change Peak Area (%s / %s)", input$grp_case, input$grp_ctrl),
        y = sprintf("-Log10 Adjusted P-value (%s)", input$pval_adj)
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", color = "#0F172A"),
        plot.subtitle = element_text(color = "#475569", size = 10.5),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "#CBD5E1", fill = NA, linewidth = 0.8)
      )
  })
  output$volcano_plot <- renderPlot({ volcano_plot_obj() })
  plotExportServer("export_volcano", volcano_plot_obj, "shinyMZParseR_Volcano_Plot")
  
  heatmap_plot_obj <- reactive({
    req(rv$stats_results)
    df <- rv$stats_results
    sc <- stats_filtered_cohort()
    bio_s <- sc$smeta
    
    grp_col <- input$hm_group_by %||% "Assigned_Group"
    if (grp_col %in% colnames(bio_s)) {
      bio_s <- bio_s %>% arrange(.data[[grp_col]], Injection_Order)
    }
    
    top_ids <- head(df$Feature_ID, input$heatmap_top_n)
    sub_mat <- sc$mat[top_ids, bio_s$Custom_Sample_Name, drop = FALSE]
    rownames(sub_mat) <- df$Metabolite_Name[match(top_ids, df$Feature_ID)]
    
    annot_cols <- intersect(input$hm_annot_cols %||% grp_col, colnames(bio_s))
    if (length(annot_cols) == 0) annot_cols <- grp_col
    ann_col <- bio_s %>% select(Custom_Sample_Name, all_of(annot_cols)) %>% column_to_rownames("Custom_Sample_Name")
    
    gaps_c <- NULL
    if (grp_col %in% colnames(bio_s) && length(unique(bio_s[[grp_col]])) > 1) {
      rle_g <- rle(as.character(bio_s[[grp_col]]))
      if (length(rle_g$lengths) > 1) {
        gaps_c <- cumsum(rle_g$lengths)[-length(rle_g$lengths)]
      }
    }
    
    pal <- if (input$hm_palette == "RdBu") colorRampPalette(rev(brewer.pal(9, "RdBu")))(100)
    else if (input$hm_palette == "viridis") viridis::viridis(100)
    else colorRampPalette(brewer.pal(9, "YlOrRd"))(100)
    
    pheatmap::pheatmap(
      sub_mat,
      scale = "row",
      color = pal,
      annotation_col = ann_col,
      cluster_cols = isTRUE(input$hm_cluster_cols) && is.null(gaps_c),
      gaps_col = gaps_c,
      main = sprintf("Top %d Differential Features • Grouped by %s", nrow(sub_mat), grp_col),
      fontsize_row = 8.5,
      border_color = NA,
      silent = TRUE
    )
  })
  output$heatmap_plot <- renderPlot({ hm <- heatmap_plot_obj(); grid::grid.newpage(); grid::grid.draw(hm$gtable) })
  plotExportServer("export_heatmap", heatmap_plot_obj, "shinyMZParseR_Expression_Heatmap", is_pheatmap = TRUE)
  
  output$corr_feature_selectors <- renderUI({
    fd <- filtered_data()
    ch <- setNames(fd$meta$Feature_ID, fd$meta$Metabolite_Name)
    tagList(
      selectInput("corr_x", "Feature X:", choices = ch, selected = ch[1]),
      selectInput("corr_y", "Feature Y:", choices = ch, selected = ch[min(2, length(ch))])
    )
  })
  
  corr_plot_obj <- reactive({
    fd <- filtered_data(); sc <- stats_filtered_cohort()
    req(input$corr_x, input$corr_y)
    bio_s <- sc$smeta
    df <- tibble(
      Custom_Sample_Name = bio_s$Custom_Sample_Name,
      X = as.numeric(sc$mat[input$corr_x, bio_s$Custom_Sample_Name]),
      Y = as.numeric(sc$mat[input$corr_y, bio_s$Custom_Sample_Name])
    ) %>% left_join(bio_s, by = "Custom_Sample_Name")
    ct <- cor.test(df$X, df$Y, method = input$corr_method)
    nx <- fd$meta$Metabolite_Name[fd$meta$Feature_ID == input$corr_x]
    ny <- fd$meta$Metabolite_Name[fd$meta$Feature_ID == input$corr_y]
    ggplot(df, aes(x = X, y = Y, color = Contrast_Stratum)) +
      geom_point(size = 3.6, alpha = 0.9) +
      geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "#0F172A", linetype = "dashed") +
      labs(
        title = sprintf("%s vs %s", nx, ny),
        subtitle = sprintf("%s r = %.3f (p = %.3g)", input$corr_method, ct$estimate, ct$p.value),
        x = paste(nx, "(Peak Area)"),
        y = paste(ny, "(Peak Area)")
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", color = "#0F172A"),
        panel.border = element_rect(color = "#CBD5E1", fill = NA, linewidth = 0.8)
      )
  })
  output$corr_plot <- renderPlot({ corr_plot_obj() })
  plotExportServer("export_corr", corr_plot_obj, "shinyMZParseR_Correlation_Scatter")
  
  output$feature_bar_plot <- renderPlotly({
    fd <- filtered_data()
    feat <- input$inspect_feature_select
    req(feat, feat %in% fd$meta$Metabolite_Name)
    fid <- fd$meta$Feature_ID[fd$meta$Metabolite_Name == feat][1]
    s_sub <- apply_dynamic_sample_filters(fd$smap, "stat_flt")
    vals <- as.numeric(fd$raw_mat[fid, s_sub$Custom_Sample_Name])
    grp_lbl <- paste(s_sub$Assigned_Group, s_sub$Sex, sep = " | ")
    fg_col <- if (is_dark_mode()) "#F1F5F9" else "#0F172A"
    grid_col <- if (is_dark_mode()) "#1E293B" else "#E2E8F0"
    plot_ly(x = s_sub$Custom_Sample_Name, y = vals, color = grp_lbl, type = "bar") %>%
      layout(
        title = sprintf("Raw Peak Area (%s): %s", input$study_tissue, feat),
        font = list(color = fg_col),
        paper_bgcolor = "rgba(0,0,0,0)",
        plot_bgcolor = "rgba(0,0,0,0)",
        xaxis = list(title = "Sample"),
        yaxis = list(title = "Peak Area", gridcolor = grid_col)
      )
  })
  
  output$diff_stats_dt <- renderDT({
    req(rv$stats_results)
    datatable(rv$stats_results, options = list(pageLength = 15, scrollX = TRUE), rownames = FALSE) %>%
      formatSignif(columns = c("p_value", "FDR"), digits = 3)
  })
  output$download_stats_csv <- downloadHandler(
    filename = function() paste0("shinyMZParseR_Differential_Stats_", Sys.Date(), ".csv"),
    content = function(file) write.csv(rv$stats_results, file, row.names = FALSE)
  )
  
  # Page 5: Multi-Database Knowledge Graph Mapping
  observeEvent(input$run_multiomics_btn, {
    base_df <- rv$stats_results %||% filtered_data()$meta
    req(base_df)
    pinned <- input$manual_target_features
    target_df <- if (!is.null(pinned) && length(pinned) > 0) {
      base_df %>% filter(Metabolite_Name %in% pinned)
    } else if ("Status" %in% colnames(base_df)) {
      sig <- base_df %>% filter(Status != "Not Significant")
      if (nrow(sig) > 0) sig else head(base_df, 20)
    } else {
      head(base_df, 20)
    }
    target_df <- head(target_df, input$max_api_features)
    
    t1_list <- list(); t2_list <- list(); seen_genes <- character(0)
    cond_str <- input$study_condition %||% ""
    
    withProgress(message = "Mapping pathways & regulating enzymes...", value = 0, {
      for (i in seq_len(nrow(target_df))) {
        incProgress(1 / nrow(target_df), detail = target_df$Metabolite_Name[i])
        raw_lbl <- target_df$Metabolite_Name[i]
        clean_nm <- trimws(sub("\\s*\\[(POS|NEG)\\]$", "", raw_lbl))
        if (grepl("^Unknown_", clean_nm)) next
        
        db_info <- search_live_databases(clean_nm, target_df$InChIKey[i])
        r_pw    <- query_reactome(db_info$chebi_id)
        
        t1_list[[length(t1_list) + 1]] <- tibble(
          Ion_Mode           = target_df$Ion_Mode[i],
          Database           = target_df$Database[i],
          Metabolite_Lipid   = raw_lbl,
          External_DB_ID     = db_info$ext_id,
          HMDB_ID            = db_info$hmdb_id,
          ChEBI_ID           = db_info$chebi_id,
          Associated_Pathway = db_info$pathway,
          Reactome_Pathway   = r_pw,
          Regulating_Enzymes = paste(db_info$enzymes, collapse = ", "),
          Log2_FC            = if ("Log2_FC" %in% colnames(target_df)) target_df$Log2_FC[i] else 0.0,
          Status             = if ("Status" %in% colnames(target_df)) target_df$Status[i] else "Selected"
        )
        
        for (gene in db_info$enzymes) {
          if (!(gene %in% seen_genes)) {
            seen_genes <- c(seen_genes, gene)
            st_info <- query_string_protein(gene)
            ev_info <- query_enzyme_disease_evidence(gene, cond_str)
            t2_list[[length(t2_list) + 1]] <- tibble(
              Enzyme_Protein       = gene,
              Gene_Symbol          = st_info$pref_name,
              Associated_Pathway   = db_info$pathway,
              STRING_ID            = st_info$string_id,
              STRING_Top_Score     = st_info$top_score,
              Disease_Lit_Score    = ev_info$lit_score,
              Disease_GWAS_Score   = ev_info$gen_score,
              PubMed_Citations     = ev_info$pmids,
              Biochemical_Function = st_info$annot,
              Linked_Metabolite    = raw_lbl
            )
          }
        }
      }
    })
    
    rv$table1 <- bind_rows(t1_list)
    rv$table2 <- bind_rows(t2_list)
    showNotification(sprintf("Integrated %d lipids/metabolites and %d regulating enzymes.", nrow(rv$table1), nrow(rv$table2)), type = "message")
  })
  
  output$table1_dt <- renderDT({ req(nrow(rv$table1) > 0); datatable(rv$table1, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) })
  output$table2_dt <- renderDT({ req(nrow(rv$table2) > 0); datatable(rv$table2, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) })
  output$download_t1_csv <- downloadHandler(filename = function() "shinyMZParseR_Pathways.csv", content = function(f) write.csv(rv$table1, f, row.names = FALSE))
  output$download_t2_csv <- downloadHandler(filename = function() "shinyMZParseR_Enzymes_STRING.csv", content = function(f) write.csv(rv$table2, f, row.names = FALSE))
  
  # Page 6: 3-Layer Multi-Omics Map
  multiomics_ggplot_obj <- reactive({
    req(nrow(rv$table1) > 0, nrow(rv$table2) > 0)
    t1 <- rv$table1
    t2 <- rv$table2 %>% filter(STRING_Top_Score >= input$net_min_conf)
    
    mets <- t1 %>% distinct(Metabolite_Lipid, Log2_FC, Status) %>%
      mutate(id = paste0("MET::", Metabolite_Lipid), layer = -1.0,
             color = ifelse(Log2_FC > 0, "#BE123C", ifelse(Log2_FC < 0, "#1D4ED8", "#64748B")),
             y = if (n() > 1) seq(0.88, -0.88, length.out = n()) else 0)
    
    paths <- t1 %>% distinct(Associated_Pathway) %>%
      mutate(id = paste0("PATH::", Associated_Pathway), layer = 0.0, color = "#B45309",
             y = if (n() > 1) seq(0.88, -0.88, length.out = n()) else 0)
    
    genes <- t2 %>% distinct(Gene_Symbol, STRING_Top_Score, Disease_Lit_Score, PubMed_Citations) %>%
      mutate(id = paste0("GENE::", Gene_Symbol), layer = 1.0,
             color = ifelse(Disease_Lit_Score > 0 | PubMed_Citations != "None found", "#15803D", "#0369A1"),
             y = if (n() > 1) seq(0.88, -0.88, length.out = n()) else 0)
    
    nodes <- bind_rows(
      mets %>% transmute(id, label = Metabolite_Lipid, x = layer, y, color, Category = "Differential Lipid / Metabolite"),
      paths %>% transmute(id, label = Associated_Pathway, x = layer, y, color, Category = "Metabolic Pathway"),
      genes %>% transmute(id, label = Gene_Symbol, x = layer, y, color, Category = "Regulating Enzyme / Gene")
    )
    
    e1 <- t1 %>% transmute(from = paste0("MET::", Metabolite_Lipid), to = paste0("PATH::", Associated_Pathway))
    e2 <- t2 %>% transmute(from = paste0("PATH::", Associated_Pathway), to = paste0("GENE::", Gene_Symbol))
    edges <- bind_rows(e1, e2) %>%
      inner_join(nodes %>% select(from = id, x0 = x, y0 = y), by = "from") %>%
      inner_join(nodes %>% select(to = id, x1 = x, y1 = y), by = "to")
    
    ggplot() +
      geom_segment(data = edges, aes(x = x0, y = y0, xend = x1, yend = y1), color = "#CBD5E1", linewidth = 0.75) +
      geom_point(data = nodes, aes(x = x, y = y, fill = Category), shape = 21, size = input$net_node_scale / 4.5, color = "#0F172A", stroke = 1) +
      geom_text(data = nodes %>% filter(x == -1), aes(x = x - 0.05, y = y, label = label), hjust = 1, size = 3.2, color = "#0F172A") +
      geom_text(data = nodes %>% filter(x == 0),  aes(x = x, y = y + 0.04, label = label), hjust = 0.5, size = 3.1, fontface = "bold", color = "#0F172A") +
      geom_text(data = nodes %>% filter(x == 1),  aes(x = x + 0.05, y = y, label = label), hjust = 0, size = 3.2, color = "#0F172A") +
      scale_fill_manual(values = c("Differential Lipid / Metabolite" = "#BE123C", "Metabolic Pathway" = "#B45309", "Regulating Enzyme / Gene" = "#15803D")) +
      xlim(-1.55, 1.45) + ylim(-1.05, 1.05) +
      labs(title = "shinyMZParseR Regulatory Topology: Lipids / Metabolites -> Pathways -> Regulating Enzymes") +
      theme_void(base_size = 13) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, color = "#0F172A"), legend.position = "top")
  })
  
  output$multiomics_ggplot <- renderPlot({ multiomics_ggplot_obj() })
  plotExportServer("export_multiomics_net", multiomics_ggplot_obj, "shinyMZParseR_3Layer_Network")
  
  output$multiomics_visnet <- renderVisNetwork({
    req(nrow(rv$table1) > 0, nrow(rv$table2) > 0)
    t1 <- rv$table1
    t2 <- rv$table2 %>% filter(STRING_Top_Score >= input$net_min_conf)
    
    n_met <- t1 %>% distinct(Metabolite_Lipid, Log2_FC) %>%
      transmute(id = paste0("MET::", Metabolite_Lipid), label = Metabolite_Lipid, group = "Lipid/Metabolite",
                color = ifelse(Log2_FC > 0, "#BE123C", "#1D4ED8"))
    n_pth <- t1 %>% distinct(Associated_Pathway) %>%
      transmute(id = paste0("PATH::", Associated_Pathway), label = Associated_Pathway, group = "Pathway", color = "#B45309")
    n_gen <- t2 %>% distinct(Gene_Symbol) %>%
      transmute(id = paste0("GENE::", Gene_Symbol), label = Gene_Symbol, group = "Enzyme/Gene", color = "#15803D")
    
    nodes <- bind_rows(n_met, n_pth, n_gen) %>% distinct(id, .keep_all = TRUE)
    edges <- bind_rows(
      t1 %>% transmute(from = paste0("MET::", Metabolite_Lipid), to = paste0("PATH::", Associated_Pathway)),
      t2 %>% transmute(from = paste0("PATH::", Associated_Pathway), to = paste0("GENE::", Gene_Symbol))
    ) %>% distinct()
    
    visNetwork(nodes, edges) %>%
      visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE) %>%
      visLayout(hierarchical = list(enabled = TRUE, direction = "LR", sortMethod = "directed"))
  })
  
  # Page 7: 3-Agent Hierarchical LLM Synthesis
  observeEvent(input$run_llm_btn, {
    req(nrow(rv$table1) > 0, nrow(rv$table2) > 0)
    model_id <- if (input$llm_version == "Custom Model ID...") trimws(input$llm_custom_model) else input$llm_version
    req(nzchar(model_id))
    
    t1_txt <- paste(capture.output(print(as.data.frame(head(rv$table1, 20)))), collapse = "\n")
    t2_txt <- paste(capture.output(print(as.data.frame(head(rv$table2, 20)))), collapse = "\n")
    ctx <- sprintf("- Condition: %s\n- Organism: %s\n- Tissue/Matrix: %s\n- Comparison: %s vs %s\n- Notes: %s",
                   input$study_condition, input$study_organism, input$study_tissue, input$grp_case, input$grp_ctrl, input$study_notes)
    
    tryCatch({
      withProgress(message = "Executing 3-Agent Multi-Omics Consortium...", value = 0.2, {
        p1 <- sprintf("You are Agent 1: Lipidomics & Clinical Metabolomics Specialist.\nStudy Context:\n%s\nData:\n%s\nAnalyze lipid/metabolite Peak Area shifts, acyl-chain remodeling, subgroup/sex-specific effects if applicable, and evaluate peer-reviewed literature support (citing PMIDs where established) using Markdown tables and concise bullets.", ctx, t1_txt)
        a1 <- call_selected_llm(input$llm_provider, model_id, input$llm_api_key, p1)
        incProgress(0.35, detail = "Agent 2: Enzymology & Pathway Integration...")
        
        p2 <- sprintf("You are Agent 2: Metabolic Enzymology & Pathway Integration Specialist.\nStudy Context:\n%s\nEnzymes & Evidence:\n%s\nExplain how dysregulation of these mapped enzymes accounts for the Log2FC Peak Area shifts and summarize genetic/literature links to the condition.", ctx, t2_txt)
        a2 <- call_selected_llm(input$llm_provider, model_id, input$llm_api_key, p2)
        incProgress(0.35, detail = "Agent 3: Chief Multi-Omics Synthesis...")
        
        p3 <- sprintf("You are Agent 3: Chief Multi-Omics Integration Lead. Synthesize Agent 1 and Agent 2 into a cohesive report with an ASCII Pathway Map ([Differential Lipids/Metabolites] <-> [Enriched Pathways] <-> [Regulating Enzymes/Genes] <-> [Phenotype]) and a Literature Concordance Table.\nAgent 1:\n%s\nAgent 2:\n%s", a1, a2)
        a3 <- call_selected_llm(input$llm_provider, model_id, input$llm_api_key, p3)
        
        rv$llm_out <- list(agent1 = a1, agent2 = a2, agent3 = a3)
      })
      showNotification("3-Agent Synthesis completed!", type = "message")
    }, error = function(e) showNotification(paste("Notice:", e$message), type = "warning", duration = 10))
  })
  
  render_safe_md <- function(txt) {
    tryCatch(
      shiny::markdown(txt),
      error = function(e) tags$pre(style = "white-space: pre-wrap; font-family: inherit;", txt)
    )
  }
  
  output$agent1_md <- renderUI({ render_safe_md(rv$llm_out$agent1 %||% "_Run synthesis above to generate Agent 1 analysis._") })
  output$agent2_md <- renderUI({ render_safe_md(rv$llm_out$agent2 %||% "_Run synthesis above to generate Agent 2 analysis._") })
  output$agent3_md <- renderUI({ render_safe_md(rv$llm_out$agent3 %||% "_Run synthesis above to generate Agent 3 synthesis._") })
  
  build_full_report <- reactive({
    a3 <- rv$llm_out$agent3 %||% "_3-Agent LLM synthesis not executed yet._"
    sprintf("# shinyMZParseR — LC-MS mzTab-M Multi-Omics Integration Report\n\n## Study & Cohort Context\n- **Condition:** %s\n- **Matrix / Tissue:** %s\n- **Organism:** %s\n- **Comparison:** %s vs %s\n- **Notes:** %s\n\n---\n\n## Integrated Multi-Omics & Literature Synthesis\n%s\n",
            input$study_condition, input$study_tissue, input$study_organism, input$grp_case %||% "Case", input$grp_ctrl %||% "Control", input$study_notes, a3)
  })
  
  output$full_report_md <- renderUI({ render_safe_md(build_full_report()) })
  output$download_report_btn <- downloadHandler(
    filename = function() "shinyMZParseR_MultiOmics_Report.md",
    content = function(file) writeLines(build_full_report(), file)
  )
}

shinyApp(ui, server)