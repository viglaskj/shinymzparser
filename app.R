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
library(httr2)

options(shiny.maxRequestSize = 300 * 1024^2)

# ==============================================================================
# 1. CONSTANTS, DOMAIN CATALOGS & MSP/LIPID CLASSIFIER
# ==============================================================================

`%||%` <- function(a, b) if (!is.null(a)) a else b

SYSTEM_SAMPLE_COLS <- c("Include", "Raw_Header", "Custom_Sample_Name", "Sample_Type", "Injection_Order")

KNOWN_DB_PREFIXES <- c(
  "HMDB", "CHEBI", "KEGG", "LM", "LIPIDMAPS", "PUBCHEM", "CID", "SID",
  "CAS", "INCHIKEY", "METLIN", "MASSBANK", "GNPS", "MSDIAL", "REFMET",
  "SWISSLIPIDS", "SLM", "FOODB", "YMDB", "ECMDB", "BMDB"
)

LIPID_HEADGROUP_MAP <- c(
  "^LPC\\b" = "Lysophosphatidylcholine",
  "^LPE\\b" = "Lysophosphatidylethanolamine",
  "^PC\\b"  = "Phosphatidylcholine",
  "^PE\\b"  = "Phosphatidylethanolamine",
  "^PS\\b"  = "Phosphatidylserine",
  "^PI\\b"  = "Phosphatidylinositol",
  "^PG\\b"  = "Phosphatidylglycerol",
  "^PA\\b"  = "Phosphatidate",
  "^SM\\b"  = "Sphingomyelin",
  "^Cer\\b" = "Ceramide",
  "^TG\\b|^TAG\\b" = "Triacylglycerol",
  "^DG\\b|^DAG\\b" = "Diacylglycerol",
  "^CE\\b"  = "Cholesterol ester"
)

canonicalize_metabolite_name <- function(raw_names, fallback_names = NULL) {
  nm <- ifelse(!is.na(raw_names) & nzchar(trimws(raw_names)), as.character(raw_names), as.character(fallback_names %||% raw_names))
  nm <- trimws(nm)
  # Strip polarity tags & confidence prefixes
  nm <- sub("\\s*\\[(POS|NEG|Single|POS\\+NEG)\\]$", "", nm, ignore.case = TRUE)
  nm <- sub("^low score:\\s*", "", nm, ignore.case = TRUE)
  # Strip trailing make.unique suffixes (_1, _2, .1) that are not lipid chain lengths (:1)
  nm <- sub("([_\\.])\\d+$", "", nm)
  # Strip trailing inline adduct annotations e.g. [M+H]+, [M-H]-, [M+NH4]+
  nm <- sub("\\s*\\[M[+-][^\\]]+\\][+-]?$", "", nm, ignore.case = TRUE)
  # Standardize common lipid headgroup aliases and separators
  nm <- sub("^LysoPC\\b", "LPC", nm, ignore.case = TRUE)
  nm <- sub("^LysoPE\\b", "LPE", nm, ignore.case = TRUE)
  nm <- sub("^LysoPI\\b", "LPI", nm, ignore.case = TRUE)
  nm <- sub("^LysoPS\\b", "LPS", nm, ignore.case = TRUE)
  nm <- sub("^TAG\\b", "TG", nm, ignore.case = TRUE)
  nm <- sub("^DAG\\b", "DG", nm, ignore.case = TRUE)
  nm <- sub("^MAG\\b", "MG", nm, ignore.case = TRUE)
  
  is_lipid <- grepl("^(LPC|LPE|LPI|LPS|LPG|LPA|PC|PE|PS|PI|PG|PA|CL|SM|HexCer|GlcCer|GalCer|LacCer|Cer|TG|DG|MG|CE|CAR)\\b", nm, ignore.case = TRUE)
  nm[is_lipid] <- gsub("[\\(\\)]", " ", nm[is_lipid])
  nm[is_lipid] <- gsub("/", "_", nm[is_lipid], fixed = TRUE)
  
  # Normalize ALL-CAPS polar metabolite names (e.g., "CREATININE" -> "Creatinine") so case variants collapse
  is_all_caps <- !is_lipid & grepl("[A-Z]", nm) & !grepl("[a-z]", nm) & nchar(nm) >= 4
  nm[is_all_caps] <- paste0(toupper(substr(nm[is_all_caps], 1, 1)), tolower(substring(nm[is_all_caps], 2)))
  
  nm <- gsub("\\s+", " ", trimws(nm))
  nm
}

classify_chemical_feature <- function(met_names, ontology_vals = NULL) {
  n <- length(met_names)
  out_class <- rep(NA_character_, n)
  out_super <- rep(NA_character_, n)
  
  if (!is.null(ontology_vals)) {
    ont <- trimws(as.character(ontology_vals))
    valid_ont <- !is.na(ont) & !(tolower(ont) %in% c("", "null", "none", "nan", "na", "unknown"))
    out_class[valid_ont] <- ont[valid_ont]
  }
  
  for (i in seq_len(n)) {
    nm_clean <- trimws(sub("^low score:\\s*", "", sub("\\s*\\[(POS|NEG|Single|POS\\+NEG)\\]$", "", met_names[i]), ignore.case = TRUE))
    
    if (grepl("^Unknown_", nm_clean, ignore.case = TRUE)) {
      out_class[i] <- "Unidentified / Unknown"
      out_super[i] <- "Unknown"
      next
    }
    
    cls <- out_class[i]
    if (is.na(cls)) {
      cls <- dplyr::case_when(
        grepl("^(LPC|LysoPC)\\b", nm_clean, ignore.case = TRUE)                  ~ "Lysophosphatidylcholine (LPC)",
        grepl("^(LPE|LysoPE)\\b", nm_clean, ignore.case = TRUE)                  ~ "Lysophosphatidylethanolamine (LPE)",
        grepl("^(LPI|LPS|LPG|LPA)\\b", nm_clean, ignore.case = TRUE)             ~ "Other Lysophospholipids",
        grepl("^PC\\s*[OP]-", nm_clean, ignore.case = TRUE)                      ~ "Ether Phosphatidylcholine (PC-O/P)",
        grepl("^PE\\s*[OP]-", nm_clean, ignore.case = TRUE)                      ~ "Plasmalogen / Ether PE (PE-O/P)",
        grepl("^PC\\b", nm_clean, ignore.case = TRUE)                            ~ "Phosphatidylcholine (PC)",
        grepl("^PE\\b", nm_clean, ignore.case = TRUE)                            ~ "Phosphatidylethanolamine (PE)",
        grepl("^PS\\b", nm_clean, ignore.case = TRUE)                            ~ "Phosphatidylserine (PS)",
        grepl("^PI\\b", nm_clean, ignore.case = TRUE)                            ~ "Phosphatidylinositol (PI)",
        grepl("^PG\\b", nm_clean, ignore.case = TRUE)                            ~ "Phosphatidylglycerol (PG)",
        grepl("^PA\\b", nm_clean, ignore.case = TRUE)                            ~ "Phosphatidic Acid (PA)",
        grepl("^CL\\b|Cardiolipin", nm_clean, ignore.case = TRUE)                ~ "Cardiolipin (CL)",
        grepl("^SM\\b|Sphingomyelin", nm_clean, ignore.case = TRUE)              ~ "Sphingomyelin (SM)",
        grepl("^(HexCer|GlcCer|GalCer|LacCer)\\b", nm_clean, ignore.case = TRUE) ~ "Glycosphingolipids (HexCer)",
        grepl("^Cer\\b|Ceramide", nm_clean, ignore.case = TRUE)                  ~ "Ceramides (Cer)",
        grepl("Sphingosine|Sphinganine|S1P", nm_clean, ignore.case = TRUE)       ~ "Sphingoid Bases",
        grepl("^(TG|TAG)\\b", nm_clean, ignore.case = TRUE)                      ~ "Triacylglycerols (TG)",
        grepl("^(DG|DAG)\\b", nm_clean, ignore.case = TRUE)                      ~ "Diacylglycerols (DG)",
        grepl("^(MG|MAG)\\b", nm_clean, ignore.case = TRUE)                      ~ "Monoacylglycerols (MG)",
        grepl("^CE\\b|Cholesteryl", nm_clean, ignore.case = TRUE)                ~ "Cholesteryl Esters (CE)",
        grepl("^CAR\\b|carnitine", nm_clean, ignore.case = TRUE)                 ~ "Acylcarnitines (CAR)",
        grepl("^FA\\b|\\b(palmitic|oleic|linoleic|arachidonic|docosahexaenoic|eicosapentaenoic|stearic|myristic)\\s+acid\\b", nm_clean, ignore.case = TRUE) ~ "Free Fatty Acids (FA)",
        grepl("cholic|deoxycholic|chenodeoxycholic|ursodeoxycholic|lithocholic|bile", nm_clean, ignore.case = TRUE) ~ "Bile Acids & Derivatives",
        grepl("cortisol|corticosterone|testosterone|progesterone|estradiol|cholesterol|sterol", nm_clean, ignore.case = TRUE) ~ "Steroids & Sterols",
        grepl("anandamide|amide|ethanolamine$", nm_clean, ignore.case = TRUE)    ~ "Endocannabinoids & Fatty Amides",
        grepl("\\b(glycine|alanine|valine|leucine|isoleucine|proline|phenylalanine|tyrosine|tryptophan|serine|threonine|cysteine|methionine|asparagine|glutamine|aspartate|glutamate|lysine|arginine|histidine|taurine|creatine|creatinine|citrulline|ornithine|kynurenine)\\b", nm_clean, ignore.case = TRUE) ~ "Amino Acids & Related",
        grepl("\\b(citric|malic|succinic|fumaric|pyruvic|lactic|ketoglutaric|aconitic|isocitric)\\s+acid\\b|lactate|pyruvate|succinate|citrate|malate", nm_clean, ignore.case = TRUE) ~ "TCA & Organic Acids",
        grepl("adenosine|guanosine|inosine|uridine|cytidine|xanthine|hypoxanthine|uric acid|AMP|ADP|ATP|GMP|NAD|caffeine|theophylline|theobromine", nm_clean, ignore.case = TRUE) ~ "Nucleotides, Purines & Xanthines",
        grepl("glucose|fructose|galactose|sucrose|lactose|maltose|ribose|mannose|hexose", nm_clean, ignore.case = TRUE) ~ "Carbohydrates",
        TRUE ~ "Other Annotated Metabolites"
      )
    }
    
    sup <- dplyr::case_when(
      grepl("Phosphatidyl|Lysophosphatidyl|Lysophospholipid|Ether|Plasmalogen|Phosphatidic|Cardiolipin", cls, ignore.case = TRUE) ~ "Glycerophospholipids",
      grepl("Sphingomyelin|Ceramide|Sphingoid|Glycosphingolipid", cls, ignore.case = TRUE) ~ "Sphingolipids",
      grepl("acylglycerol", cls, ignore.case = TRUE) ~ "Glycerolipids",
      grepl("Cholesteryl|Steroid|Bile Acid", cls, ignore.case = TRUE) ~ "Sterol Lipids",
      grepl("Fatty Acid|Acylcarnitine|Endocannabinoid", cls, ignore.case = TRUE) ~ "Fatty Acyls",
      cls == "Unidentified / Unknown" ~ "Unknown",
      TRUE ~ "Polar & Primary Metabolites"
    )
    
    out_class[i] <- cls
    out_super[i] <- sup
  }
  
  tibble(Chemical_Class = out_class, Chemical_Superclass = out_super)
}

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
  sn_vec    <- rep(NA_real_, n_rows)
  
  if (!is.null(df_sme)) {
    sml_col_sme <- grep("sml_id|sma_id", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    sc_col_sme  <- grep("best_id_confidence_value|best_search_engine_score|score", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    sn_col_sme  <- grep("signal_to_noise|s_n|sn_ratio", colnames(df_sme), ignore.case = TRUE, value = TRUE)[1]
    
    if (!is.na(sml_col_sme)) {
      sme_ids <- trimws(as.character(df_sme[[sml_col_sme]]))
      m_idx <- match(sml_ids, sme_ids)
      if (!is.na(sc_col_sme)) score_vec <- suppressWarnings(as.numeric(first_pipe(df_sme[[sc_col_sme]])))[m_idx]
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
  
  db_col     <- grep("^database$|database_name|database_identifier", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  sc_col     <- grep("best_id_confidence_value|best_search_engine_score|score", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  sn_col     <- grep("signal_to_noise|s_n|sn_ratio", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  mz_col     <- grep("exp_mass_to_charge|calc_mass_to_charge", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  rt_col     <- grep("retention_time", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  form_col   <- grep("chemical_formula", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  inchi_col  <- grep("inchikey|inchi_key", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  add_col    <- grep("adduct_ions", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  rel_col    <- grep("^reliability$", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  spec_col   <- grep("opt_global_spectrum_matched", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  ms2_col    <- grep("opt_global_ms2_presence", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  ont_col    <- grep("opt_global_ontology|opt_global_compound_class|ontology", colnames(df_sml), ignore.case = TRUE, value = TRUE)[1]
  
  raw_col_vals <- first_pipe(df_sml[[name_col]])
  raw_db_vals  <- if (!is.na(db_col)) first_pipe(df_sml[[db_col]]) else rep(NA_character_, n_rows)
  mz_vals      <- if (!is.na(mz_col)) suppressWarnings(as.numeric(first_pipe(df_sml[[mz_col]]))) else rep(0.0, n_rows)
  rt_vals      <- if (!is.na(rt_col)) suppressWarnings(as.numeric(first_pipe(df_sml[[rt_col]]))) / 60.0 else rep(0.0, n_rows)
  ont_vals     <- if (!is.na(ont_col)) first_pipe(df_sml[[ont_col]]) else NULL
  
  rel_vals  <- if (!is.na(rel_col)) trimws(as.character(df_sml[[rel_col]])) else rep(NA_character_, n_rows)
  spec_vals <- if (!is.na(spec_col)) tolower(trimws(as.character(df_sml[[spec_col]]))) == "true" else rep(NA, n_rows)
  ms2_vals  <- if (!is.na(ms2_col)) tolower(trimws(as.character(df_sml[[ms2_col]]))) == "true" else rep(TRUE, n_rows)
  ms2_vals[is.na(ms2_vals)] <- FALSE
  
  is_low_score_pref <- !is.na(raw_col_vals) & grepl("^low score:\\s*", raw_col_vals, ignore.case = TRUE)
  raw_col_vals_stripped <- ifelse(is_low_score_pref, trimws(sub("^low score:\\s*", "", raw_col_vals, ignore.case = TRUE)), raw_col_vals)
  
  mtd_default_db <- gsub("\\[|\\]", "", mtd_map[["database[1]-prefix"]] %||% mtd_map[["database[1]"]] %||% "")
  
  has_colon_name <- !is.na(raw_col_vals_stripped) & grepl(":", raw_col_vals_stripped, fixed = TRUE)
  pref_name <- ifelse(has_colon_name, trimws(sub(":.*$", "", raw_col_vals_stripped)), "")
  rest_name <- ifelse(has_colon_name, trimws(sub("^[^:]+:", "", raw_col_vals_stripped)), raw_col_vals_stripped)
  is_known_pref <- toupper(pref_name) %in% KNOWN_DB_PREFIXES
  
  clean_names <- ifelse(is_known_pref & !grepl("^\\d+$", rest_name), rest_name, raw_col_vals_stripped)
  db_part <- ifelse(!is.na(raw_db_vals) & nzchar(raw_db_vals), raw_db_vals,
                    ifelse(is_known_pref, pref_name, mtd_default_db))
  db_part <- ifelse(grepl(":", db_part, fixed = TRUE), trimws(sub(":.*$", "", db_part)), db_part)
  db_part[!nzchar(db_part) | is.na(db_part)] <- "N/A"
  
  is_unk <- is.na(clean_names) | tolower(trimws(clean_names)) %in% c("", "null", "none", "nan", "unknown") | rel_vals %in% c("999")
  raw_names_vec <- ifelse(is_unk, NA_character_, clean_names)
  mz_suffix <- ifelse(!is.na(mz_vals) & mz_vals > 0, sprintf("_mz%.4f", mz_vals), "")
  clean_names <- ifelse(is_unk, paste0("Unknown_SML", sml_ids, mz_suffix), clean_names)
  
  class_df <- classify_chemical_feature(clean_names, ont_vals)
  
  is_ref_matched <- case_when(
    !is.na(spec_vals) ~ spec_vals,
    !is.na(rel_vals)  ~ rel_vals == "430",
    TRUE              ~ !is_unk & !is_low_score_pref
  )
  
  id_conf_level <- case_when(
    is_unk                                ~ "Unknown",
    rel_vals == "530" | is_low_score_pref ~ "Low score",
    is_ref_matched | rel_vals == "430"    ~ "Ref. matched",
    TRUE                                  ~ "Ref. matched"
  )
  
  if (!is.na(sc_col)) {
    sml_sc <- suppressWarnings(as.numeric(first_pipe(df_sml[[sc_col]])))
    score_vec <- dplyr::coalesce(sml_sc, score_vec)
  }
  score_vec[is.na(score_vec)] <- 0.0
  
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
      
      custom_batch_raw <- mtd_map[[paste0(assay_key, "-custom[1]")]] %||% ""
      batch_lbl <- if (grepl("batch label", custom_batch_raw, ignore.case = TRUE)) {
        b_val <- trimws(sub("^.*,([^,\\]]+)\\]?$", "\\1", custom_batch_raw))
        if (nzchar(b_val)) paste0("Batch_", b_val) else "Batch_1"
      } else {
        "Batch_1"
      }
    } else {
      idx <- as.character(i); raw_loc <- ""; sv_grp <- "Unassigned"; lbl <- col; batch_lbl <- "Batch_1"
    }
    raw_labels[i] <- lbl
    assay_meta_list[[i]] <- tibble(
      Ion_Mode = ion_mode_label %||% "Single", Assay_ID = paste0("Assay_", idx),
      Resolved_Sample_Name = lbl, Original_File_Location = ifelse(raw_loc == "", "N/A", raw_loc),
      mzTab_Study_Variable = sv_grp, mzTab_Batch = batch_lbl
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
    Feature_ID           = feat_ids,
    Ion_Mode             = ion_mode_label %||% "Single",
    Database             = db_part,
    Database_ID          = ifelse(is.na(raw_db_vals), "N/A", raw_db_vals),
    Metabolite_Name      = make.unique(clean_names, sep = "_"),
    RawName              = raw_names_vec,
    Chemical_Superclass  = class_df$Chemical_Superclass,
    Chemical_Class       = class_df$Chemical_Class,
    Reliability_Code     = ifelse(is.na(rel_vals), "N/A", rel_vals),
    ID_Confidence_Level  = id_conf_level,
    Is_Reference_Matched = is_ref_matched,
    MS2_Present          = ms2_vals,
    Formula              = if (!is.na(form_col)) first_pipe(df_sml[[form_col]]) else NA_character_,
    InChIKey             = if (!is.na(inchi_col)) first_pipe(df_sml[[inchi_col]]) else NA_character_,
    Adduct               = if (!is.na(add_col)) first_pipe(df_sml[[add_col]]) else NA_character_,
    mz                   = round(mz_vals, 4),
    RT_min               = round(rt_vals, 3),
    ID_Score             = round(score_vec, 3),
    SN_Ratio             = sn_vec,
    Collapsed_Count      = 1L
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
  batch_lookup <- list()
  if (!is.null(assay_meta_df) && nrow(assay_meta_df) > 0) {
    for (i in seq_len(nrow(assay_meta_df))) {
      sname <- assay_meta_df$Resolved_Sample_Name[i]
      sv_lookup[[sname]] <- assay_meta_df$mzTab_Study_Variable[i]
      if ("mzTab_Batch" %in% colnames(assay_meta_df)) {
        batch_lookup[[sname]] <- assay_meta_df$mzTab_Batch[i]
      }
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
  
  batches <- sapply(sample_cols, function(sc) batch_lookup[[sc]] %||% "Batch_1")
  
  tibble(
    Include            = rep(TRUE, length(sample_cols)),
    Raw_Header         = sample_cols,
    Custom_Sample_Name = sample_cols,
    Sample_Type        = s_types,
    Assigned_Group     = groups,
    Sex                = sex_vals,
    Batch              = batches,
    Injection_Order    = seq_along(sample_cols)
  )
}

get_characteristic_cols <- function(df) {
  setdiff(colnames(df), SYSTEM_SAMPLE_COLS)
}

# ==============================================================================
# 3. HIGH-SPEED CONCURRENT MULTI-OMICS ENGINE (httr2 Parallel Batching + Cache)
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

batch_get_text <- function(urls, timeout_sec = 10, max_active = 12) {
  urls <- as.character(urls)
  n <- length(urls)
  if (n == 0) return(list())
  
  out <- vector("list", n)
  names(out) <- urls
  
  uncached_urls <- character(0)
  for (u in unique(urls)) {
    ckey <- paste0("http::", u)
    if (exists(ckey, envir = api_cache)) {
      out[[u]] <- get(ckey, envir = api_cache)
    } else {
      uncached_urls <- c(uncached_urls, u)
    }
  }
  
  if (length(uncached_urls) > 0) {
    if (!identical(R.version$os, "emscripten")) {
      reqs <- lapply(uncached_urls, function(u) {
        httr2::request(u) |>
          httr2::req_headers(
            "User-Agent" = "shinyMZParseR/2.0 (R; Multi-Omics Research Client)",
            "Accept" = "application/json, text/plain, */*"
          ) |>
          httr2::req_timeout(timeout_sec)
      })
      resps <- tryCatch(
        httr2::req_perform_parallel(reqs, on_error = "continue", progress = FALSE, max_active = max_active),
        error = function(e) lapply(reqs, function(r) tryCatch(httr2::req_perform(r), error = function(e2) NULL))
      )
      for (i in seq_along(uncached_urls)) {
        u <- uncached_urls[i]
        r <- resps[[i]]
        txt <- NULL
        if (inherits(r, "httr2_response") && httr2::resp_status(r) >= 200 && httr2::resp_status(r) < 300) {
          body_s <- tryCatch(httr2::resp_body_string(r, encoding = "UTF-8"), error = function(e) "")
          if (nzchar(trimws(body_s))) txt <- body_s
        }
        assign(paste0("http::", u), txt, envir = api_cache)
        out[[u]] <- txt
      }
    } else {
      for (u in uncached_urls) {
        txt <- tryCatch({
          con <- url(u, open = "rb")
          on.exit(close(con), add = TRUE)
          raw_txt <- paste(readLines(con, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
          if (nzchar(trimws(raw_txt))) raw_txt else NULL
        }, error = function(e) NULL)
        assign(paste0("http::", u), txt, envir = api_cache)
        out[[u]] <- txt
      }
    }
  }
  
  lapply(urls, function(u) out[[u]])
}

safe_get_text <- function(url, query = NULL, timeout_sec = 10) {
  full_url <- build_query_url(url, query)
  res <- batch_get_text(full_url, timeout_sec = timeout_sec)
  if (length(res) > 0) res[[1]] else NULL
}

safe_parse_json <- function(raw_txt) {
  if (is.null(raw_txt) || !nzchar(trimws(raw_txt))) return(NULL)
  tryCatch(jsonlite::fromJSON(raw_txt, simplifyVector = FALSE), error = function(e) NULL)
}

check_api_connectivity <- function() {
  txt <- safe_get_text("https://rest.kegg.jp/info/cpd", timeout_sec = 6)
  !is.null(txt) && nzchar(trimws(txt))
}

extract_lm_rec <- function(js) {
  if (is.null(js) || !is.list(js) || length(js) == 0) return(NULL)
  if (!is.null(js$lm_id)) return(js)
  for (item in js) {
    if (is.list(item) && !is.null(item$lm_id)) return(item)
  }
  NULL
}

batch_resolve_metabolites <- function(met_names, inchikeys) {
  n <- length(met_names)
  results <- vector("list", n)
  
  lm_primary_urls <- character(n)
  lm_alt_urls     <- character(n)
  pc_urls         <- character(n)
  kegg_urls       <- character(n)
  
  for (i in seq_len(n)) {
    nm  <- trimws(sub("^low score:\\s*", "", met_names[i], ignore.case = TRUE))
    ik  <- inchikeys[i]
    clean_base <- trimws(gsub("/0:0|_0:0", "", nm))
    paren_form <- sub("^([A-Za-z0-9-]+)\\s+(.+)$", "\\1(\\2)", clean_base)
    
    if (!is.na(ik) && nchar(trimws(ik)) >= 14) {
      lm_primary_urls[i] <- paste0("https://www.lipidmaps.org/rest/compound/inchi_key/", URLencode(trimws(ik), reserved = TRUE), "/all/json")
      pc_urls[i]         <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/", URLencode(trimws(ik), reserved = TRUE), "/cids/JSON")
    } else if (grepl("^(PC|PE|PS|PI|PG|PA|LPC|LPE|SM|Cer|TG|TAG|DG|DAG|CE)\\b", nm, ignore.case = TRUE)) {
      lm_primary_urls[i] <- paste0("https://www.lipidmaps.org/rest/compound/abbrev/", URLencode(paren_form, reserved = TRUE), "/all/json")
      pc_urls[i]         <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/", URLencode(paren_form, reserved = TRUE), "/cids/JSON")
    } else {
      lm_primary_urls[i] <- paste0("https://www.lipidmaps.org/rest/compound/name/", URLencode(clean_base, reserved = TRUE), "/all/json")
      pc_urls[i]         <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/", URLencode(clean_base, reserved = TRUE), "/cids/JSON")
    }
    
    lm_alt_urls[i] <- paste0("https://www.lipidmaps.org/rest/compound/abbrev_chains/", URLencode(gsub("_", "/", paren_form, fixed = TRUE), reserved = TRUE), "/all/json")
    
    k_term <- clean_base
    for (pat in names(LIPID_HEADGROUP_MAP)) {
      if (grepl(pat, nm, ignore.case = TRUE)) {
        k_term <- LIPID_HEADGROUP_MAP[[pat]]
        break
      }
    }
    kegg_urls[i] <- paste0("https://rest.kegg.jp/find/compound/", URLencode(k_term, reserved = TRUE))
  }
  
  all_w1 <- unique(c(lm_primary_urls, lm_alt_urls, pc_urls, kegg_urls))
  w1_res <- setNames(batch_get_text(all_w1, timeout_sec = 10, max_active = 14), all_w1)
  
  pc_syn_urls <- character(0)
  kegg_pw_urls <- character(0)
  parsed_w1 <- vector("list", n)
  
  for (i in seq_len(n)) {
    rec <- extract_lm_rec(safe_parse_json(w1_res[[lm_primary_urls[i]]]))
    if (is.null(rec)) rec <- extract_lm_rec(safe_parse_json(w1_res[[lm_alt_urls[i]]]))
    
    lm_id      <- if (!is.null(rec$lm_id)) as.character(rec$lm_id) else NULL
    lm_class   <- if (!is.null(rec$main_class)) as.character(rec$main_class) else NULL
    hmdb_id    <- if (!is.null(rec$hmdb_id) && nzchar(as.character(rec$hmdb_id))) as.character(rec$hmdb_id) else NULL
    kegg_id    <- if (!is.null(rec$kegg_id) && nzchar(as.character(rec$kegg_id))) as.character(rec$kegg_id) else NULL
    chebi_id   <- NULL
    if (!is.null(rec$chebi_id) && nzchar(as.character(rec$chebi_id))) {
      cid_raw <- as.character(rec$chebi_id)
      chebi_id <- ifelse(grepl("^CHEBI:", cid_raw, ignore.case = TRUE), toupper(cid_raw), paste0("CHEBI:", cid_raw))
    }
    
    pc_js <- safe_parse_json(w1_res[[pc_urls[i]]])
    cids  <- unlist(pc_js$IdentifierList$CID)
    pc_cid <- if (length(cids) > 0) as.character(cids[1]) else NULL
    syn_u  <- if (!is.null(pc_cid) && (is.null(hmdb_id) || is.null(chebi_id))) {
      paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/", pc_cid, "/synonyms/JSON")
    } else ""
    if (nzchar(syn_u)) pc_syn_urls <- c(pc_syn_urls, syn_u)
    
    if (is.null(kegg_id)) {
      k_txt <- w1_res[[kegg_urls[i]]]
      if (!is.null(k_txt) && nzchar(trimws(k_txt))) {
        first_l <- strsplit(trimws(k_txt), "\n")[[1]][1]
        kegg_id <- trimws(sub("^cpd:", "", strsplit(first_l, "\t")[[1]][1]))
      }
    }
    kpw_u <- if (!is.null(kegg_id) && nzchar(kegg_id)) paste0("https://rest.kegg.jp/link/pathway/", kegg_id) else ""
    if (nzchar(kpw_u)) kegg_pw_urls <- c(kegg_pw_urls, kpw_u)
    
    parsed_w1[[i]] <- list(
      lm_id = lm_id, lm_class = lm_class, hmdb_id = hmdb_id,
      chebi_id = chebi_id, pc_cid = pc_cid, syn_u = syn_u,
      kegg_id = kegg_id, kpw_u = kpw_u
    )
  }
  
  all_w2 <- unique(c(pc_syn_urls, kegg_pw_urls))
  w2_res <- if (length(all_w2) > 0) setNames(batch_get_text(all_w2, timeout_sec = 10, max_active = 14), all_w2) else list()
  
  all_map_ids <- character(0)
  per_item_maps <- vector("list", n)
  for (i in seq_len(n)) {
    p <- parsed_w1[[i]]
    if (nzchar(p$syn_u)) {
      sjs <- safe_parse_json(w2_res[[p$syn_u]])
      syns <- head(unlist(sjs$InformationList$Information[[1]]$Synonym), 60)
      if (is.null(p$hmdb_id)) {
        hh <- grep("^HMDB\\d{5,7}$", toupper(trimws(syns)), value = TRUE)
        if (length(hh) > 0) p$hmdb_id <- hh[1]
      }
      if (is.null(p$chebi_id)) {
        ch <- grep("^CHEBI:\\d+$", toupper(trimws(syns)), value = TRUE)
        if (length(ch) > 0) p$chebi_id <- ch[1]
      }
    }
    
    m_ids <- character(0)
    if (nzchar(p$kpw_u)) {
      pw_txt <- w2_res[[p$kpw_u]]
      if (!is.null(pw_txt) && nzchar(trimws(pw_txt))) {
        pw_lines <- head(strsplit(trimws(pw_txt), "\n")[[1]], 4)
        m_raw <- vapply(pw_lines, function(l) trimws(sub("^path:", "", strsplit(l, "\t")[[1]][2])), character(1))
        m_ids <- m_raw[grepl("^map", m_raw)]
      }
    }
    per_item_maps[[i]] <- m_ids
    all_map_ids <- unique(c(all_map_ids, m_ids))
    parsed_w1[[i]] <- p
  }
  
  pw_title_map <- list()
  pw_genes_map <- list()
  if (length(all_map_ids) > 0) {
    title_url <- paste0("https://rest.kegg.jp/list/", paste(all_map_ids, collapse = "+"))
    hsa_pws   <- sub("^map", "hsa", all_map_ids)
    hsa_urls  <- paste0("https://rest.kegg.jp/link/hsa/", hsa_pws)
    w3_res    <- setNames(batch_get_text(unique(c(title_url, hsa_urls)), timeout_sec = 10, max_active = 12), unique(c(title_url, hsa_urls)))
    
    t_txt <- w3_res[[title_url]]
    if (!is.null(t_txt) && nzchar(trimws(t_txt))) {
      for (l in strsplit(trimws(t_txt), "\n")[[1]]) {
        pts <- strsplit(l, "\t")[[1]]
        if (length(pts) >= 2) pw_title_map[[trimws(sub("^path:", "", pts[1]))]] <- trimws(pts[2])
      }
    }
    
    all_hsa_ids <- character(0)
    per_pw_hsa  <- list()
    for (idx_m in seq_along(all_map_ids)) {
      mid <- all_map_ids[idx_m]
      lk_txt <- w3_res[[hsa_urls[idx_m]]]
      if (!is.null(lk_txt) && nzchar(trimws(lk_txt))) {
        hids <- unique(vapply(strsplit(trimws(lk_txt), "\n")[[1]], function(l) {
          pts <- strsplit(l, "\t")[[1]]
          if (length(pts) >= 2) trimws(pts[2]) else ""
        }, character(1)))
        hids <- head(hids[grepl("^hsa:\\d+$", hids)], 6)
        per_pw_hsa[[mid]] <- hids
        all_hsa_ids <- unique(c(all_hsa_ids, hids))
      }
    }
    
    hsa_sym_lookup <- list()
    if (length(all_hsa_ids) > 0) {
      chunks <- split(all_hsa_ids, ceiling(seq_along(all_hsa_ids) / 40))
      chunk_urls <- vapply(chunks, function(ch) paste0("https://rest.kegg.jp/list/", paste(ch, collapse = "+")), character(1))
      w4_res <- batch_get_text(chunk_urls, timeout_sec = 10, max_active = 8)
      for (info_txt in w4_res) {
        if (!is.null(info_txt) && nzchar(trimws(info_txt))) {
          for (il in strsplit(trimws(info_txt), "\n")[[1]]) {
            pts <- strsplit(il, "\t")[[1]]
            hid <- trimws(pts[1])
            desc_part <- pts[length(pts)]
            sym_block <- trimws(strsplit(desc_part, ";")[[1]][1])
            primary_sym <- trimws(strsplit(sym_block, ",")[[1]][1])
            if (grepl("^[A-Za-z0-9-]+$", primary_sym)) {
              hsa_sym_lookup[[hid]] <- primary_sym
            }
          }
        }
      }
    }
    
    for (mid in names(per_pw_hsa)) {
      syms <- unique(unlist(hsa_sym_lookup[per_pw_hsa[[mid]]]))
      pw_genes_map[[mid]] <- head(syms[nzchar(syms)], 6)
    }
  }
  
  for (i in seq_len(n)) {
    p <- parsed_w1[[i]]
    m_ids <- per_item_maps[[i]]
    pw_names <- unique(unlist(pw_title_map[m_ids]))
    enzymes  <- head(unique(unlist(pw_genes_map[m_ids])), 6)
    
    pw_parts <- character(0)
    if (!is.null(p$lm_class) && nzchar(p$lm_class)) pw_parts <- c(pw_parts, paste0("LIPID MAPS: ", p$lm_class))
    if (length(pw_names) > 0) pw_parts <- c(pw_parts, paste0("KEGG: ", paste(head(pw_names, 2), collapse = "; ")))
    
    results[[i]] <- list(
      lm_id    = p$lm_id %||% "Not in LMSD",
      ext_id   = p$lm_id %||% (if (!is.null(p$pc_cid)) paste0("CID:", p$pc_cid) else (p$kegg_id %||% "Not in API")),
      hmdb_id  = p$hmdb_id %||% "Not in API",
      chebi_id = p$chebi_id %||% "Not in API",
      pathway  = if (length(pw_parts) > 0) paste(pw_parts, collapse = " | ") else "Not found in API",
      enzymes  = enzymes
    )
  }
  
  results
}

batch_resolve_genes <- function(genes, condition_name = "") {
  genes <- unique(genes[nzchar(genes)])
  if (length(genes) == 0) return(list())
  
  mg_urls   <- vapply(genes, function(g) build_query_url("https://mygene.info/v3/query", list(q = sprintf("symbol:%s", g), species = "human", fields = "symbol,name,entrezgene,ensembl.gene,uniprot.Swiss-Prot,cytoband", size = 1)), character(1))
  lmpd_urls <- vapply(genes, function(g) paste0("https://www.lipidmaps.org/rest/protein/gene_symbol/", URLencode(g, reserved = TRUE), "/all/json"), character(1))
  str_urls  <- vapply(genes, function(g) build_query_url("https://string-db.org/api/json/get_string_ids", list(identifiers = g, species = 9606, limit = 1)), character(1))
  snp_urls  <- vapply(genes, function(g) build_query_url("https://myvariant.info/v1/query", list(q = sprintf("dbnsfp.genename:%s AND _exists_:dbsnp.rsid", g), fields = "dbsnp.rsid,dbsnp.vartype,clinvar.rcv.clinical_significance,cadd.phred,cadd.consequence,chrom,hg19.start", size = 4)), character(1))
  
  has_cond <- !is.null(condition_name) && nzchar(trimws(condition_name))
  pm_urls <- if (has_cond) {
    vapply(genes, function(g) build_query_url("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", list(db = "pubmed", term = sprintf("(%s[Title/Abstract]) AND (%s[Title/Abstract])", g, trimws(condition_name)), retmode = "json", retmax = 3)), character(1))
  } else character(0)
  
  w1_all <- unique(c(mg_urls, lmpd_urls, str_urls, snp_urls, pm_urls))
  w1_res <- setNames(batch_get_text(w1_all, timeout_sec = 10, max_active = 14), w1_all)
  
  react_urls <- character(length(genes))
  str_net_urls <- character(length(genes))
  parsed_g <- vector("list", length(genes))
  
  for (i in seq_along(genes)) {
    g <- genes[i]
    mg_js <- safe_parse_json(w1_res[[mg_urls[i]]])
    entrez <- "Not in API"; ens_id <- "Not in API"; up_id <- NULL; locus <- "Not in API"
    if (!is.null(mg_js) && length(mg_js$hits) > 0) {
      h <- mg_js$hits[[1]]
      entrez <- as.character(h$entrezgene %||% "Not in API")
      locus  <- h$cytoband %||% "Not in API"
      if (is.list(h$ensembl)) {
        ens_id <- if (!is.null(h$ensembl$gene)) h$ensembl$gene else if (length(h$ensembl) > 0 && !is.null(h$ensembl[[1]]$gene)) h$ensembl[[1]]$gene else "Not in API"
      }
      up <- h$uniprot$`Swiss-Prot`
      if (!is.null(up)) up_id <- if (is.list(up)) as.character(up[[1]]) else as.character(up[1])
    }
    
    lmp_id <- "Not in LMPD"; lmp_name <- "Not in LMPD"
    lmp_js <- safe_parse_json(w1_res[[lmpd_urls[i]]])
    if (!is.null(lmp_js) && is.list(lmp_js) && length(lmp_js) > 0) {
      recs <- if (!is.null(lmp_js$lmp_id)) list(lmp_js) else lmp_js
      chosen <- NULL
      for (r in recs) {
        if (is.list(r) && !is.null(r$lmp_id)) {
          if (as.character(r$tax_id %||% "") == "9606") { chosen <- r; break }
          if (is.null(chosen)) chosen <- r
        }
      }
      if (!is.null(chosen)) {
        lmp_id   <- as.character(chosen$lmp_id %||% "Not in LMPD")
        lmp_name <- as.character(chosen$protein_name %||% chosen$gene_name %||% "Not in LMPD")
      }
    }
    
    str_id <- "Not in API"; pref_name <- g; annot <- "Not in API"
    str_js <- safe_parse_json(w1_res[[str_urls[i]]])
    if (length(str_js) > 0) {
      d0 <- str_js[[1]]
      str_id    <- d0$stringId %||% "Not in API"
      pref_name <- d0$preferredName %||% g
      annot     <- d0$annotation %||% "Not in API"
    }
    
    react_urls[i]   <- if (!is.null(up_id) && nzchar(up_id)) build_query_url(paste0("https://reactome.org/ContentService/data/mapping/UniProt/", URLencode(up_id, reserved = TRUE), "/pathways"), list(species = "9606")) else ""
    str_net_urls[i] <- if (str_id != "Not in API") build_query_url("https://string-db.org/api/json/interaction_partners", list(identifiers = str_id, species = 9606, limit = 1)) else ""
    
    parsed_g[[i]] <- list(
      symbol = g, pref_name = pref_name, entrez = entrez, ens_id = ens_id,
      up_id = up_id %||% "Not in API", locus = locus, lmp_id = lmp_id,
      lmp_name = lmp_name, str_id = str_id, annot = annot,
      snp_raw = w1_res[[snp_urls[i]]],
      pm_raw  = if (has_cond) w1_res[[pm_urls[i]]] else NULL
    )
  }
  
  w2_all <- unique(c(react_urls[nzchar(react_urls)], str_net_urls[nzchar(str_net_urls)]))
  w2_res <- if (length(w2_all) > 0) setNames(batch_get_text(w2_all, timeout_sec = 10, max_active = 14), w2_all) else list()
  
  out_map <- list()
  for (i in seq_along(genes)) {
    pg <- parsed_g[[i]]
    
    r_pw <- "Not found in API"
    if (nzchar(react_urls[i])) {
      rjs <- safe_parse_json(w2_res[[react_urls[i]]])
      if (!is.null(rjs) && length(rjs) > 0) {
        pwn <- unique(vapply(head(rjs, 3), function(x) x$displayName %||% "", character(1)))
        pwn <- pwn[nzchar(pwn)]
        if (length(pwn) > 0) r_pw <- paste(pwn, collapse = "; ")
      }
    }
    
    top_score <- NA_real_
    if (nzchar(str_net_urls[i])) {
      njs <- safe_parse_json(w2_res[[str_net_urls[i]]])
      if (length(njs) > 0 && !is.null(njs[[1]]$score)) top_score <- round(as.numeric(njs[[1]]$score), 3)
    }
    
    lit_score <- 0.0; pmids_str <- if (has_cond) "None found" else "No condition specified"
    if (!is.null(pg$pm_raw)) {
      pm_js <- safe_parse_json(pg$pm_raw)
      id_list <- unlist(pm_js$esearchresult$idlist)
      if (length(id_list) > 0) {
        pmids_str <- paste0("PMID:", id_list, collapse = ", ")
        lit_score <- round(min(0.95, 0.35 + 0.2 * length(id_list)), 3)
      }
    }
    
    snp_js <- safe_parse_json(pg$snp_raw)
    snp_rows <- list()
    if (!is.null(snp_js) && length(snp_js$hits) > 0) {
      for (h in snp_js$hits) {
        rsid <- h$dbsnp$rsid %||% NA_character_
        if (is.na(rsid)) next
        clin_sig <- "Not reported"
        if (!is.null(h$clinvar$rcv)) {
          rcv <- h$clinvar$rcv
          if (is.list(rcv) && !is.null(rcv$clinical_significance)) {
            clin_sig <- paste(unique(unlist(rcv$clinical_significance)), collapse = "; ")
          } else if (is.list(rcv) && length(rcv) > 0) {
            sigs <- unique(unlist(lapply(rcv, function(x) x$clinical_significance)))
            if (length(sigs) > 0) clin_sig <- paste(sigs, collapse = "; ")
          }
        }
        cadd_phred <- if (!is.null(h$cadd$phred)) round(as.numeric(h$cadd$phred), 2) else NA_real_
        conseq <- if (!is.null(h$cadd$consequence)) paste(unique(unlist(h$cadd$consequence)), collapse = "; ") else (h$dbsnp$vartype %||% "SNV")
        locus_pos <- if (!is.null(h$chrom) && !is.null(h$hg19$start)) paste0("chr", h$chrom, ":", h$hg19$start) else "N/A"
        snp_rows[[length(snp_rows) + 1]] <- tibble(
          rsID = rsid, Genomic_Pos_hg19 = locus_pos, Consequence = conseq,
          CADD_Phred = cadd_phred, ClinVar_Significance = clin_sig
        )
      }
    }
    snp_df <- if (length(snp_rows) > 0) distinct(bind_rows(snp_rows), rsID, .keep_all = TRUE) else tibble()
    
    pg$reactome  <- r_pw
    pg$top_score <- top_score
    pg$lit_score <- lit_score
    pg$pmids     <- pmids_str
    pg$snp_df    <- snp_df
    out_map[[pg$symbol]] <- pg
  }
  
  out_map
}

# ==============================================================================
# 4. LLM CONSORTIUM ENGINE, GRAPHICAL LAYOUT STUDIO & EXPORT MODULES
# ==============================================================================

call_selected_llm <- function(provider, model_id, api_key, prompt) {
  key <- trimws(api_key)
  if (!nzchar(key)) stop(sprintf("Please enter a valid %s API key.", provider))
  
  if (identical(R.version$os, "emscripten")) {
    stop("Direct browser-to-LLM HTTP POST requests are blocked inside the Shinylive WebAssembly sandbox. Run shinyMZParseR locally in RStudio to execute live LLM synthesis.")
  }
  
  if (provider == "Google Gemini") {
    url <- sprintf(
      "https://generativelanguage.googleapis.com/v1beta/models/%s:generateContent?key=%s",
      URLencode(model_id, reserved = TRUE),
      URLencode(key, reserved = TRUE)
    )
    resp <- httr2::request(url) |>
      httr2::req_headers("Content-Type" = "application/json") |>
      httr2::req_body_json(list(contents = list(list(parts = list(list(text = prompt)))))) |>
      httr2::req_error(is_error = function(resp) FALSE) |>
      httr2::req_perform()
    
    body <- httr2::resp_body_json(resp, simplifyVector = FALSE)
    if (httr2::resp_status(resp) >= 400) stop(body$error$message %||% sprintf("Gemini API HTTP %d error.", httr2::resp_status(resp)))
    return(body$candidates[[1]]$content$parts[[1]]$text %||% "No text returned by Gemini.")
  }
  
  if (provider == "Anthropic Claude") {
    resp <- httr2::request("https://api.anthropic.com/v1/messages") |>
      httr2::req_headers(
        "x-api-key" = key,
        "anthropic-version" = "2023-06-01",
        "Content-Type" = "application/json"
      ) |>
      httr2::req_body_json(list(
        model = model_id,
        max_tokens = 4096L,
        messages = list(list(role = "user", content = prompt))
      )) |>
      httr2::req_error(is_error = function(resp) FALSE) |>
      httr2::req_perform()
    
    body <- httr2::resp_body_json(resp, simplifyVector = FALSE)
    if (httr2::resp_status(resp) >= 400) stop(body$error$message %||% sprintf("Anthropic API HTTP %d error.", httr2::resp_status(resp)))
    return(body$content[[1]]$text %||% "No text returned by Claude.")
  }
  
  endpoint <- if (provider == "OpenAI") "https://api.openai.com/v1/chat/completions" else "https://openrouter.ai/api/v1/chat/completions"
  resp <- httr2::request(endpoint) |>
    httr2::req_headers("Authorization" = paste("Bearer", key), "Content-Type" = "application/json") |>
    httr2::req_body_json(list(model = model_id, messages = list(list(role = "user", content = prompt)))) |>
    httr2::req_error(is_error = function(resp) FALSE) |>
    httr2::req_perform()
  
  body <- httr2::resp_body_json(resp, simplifyVector = FALSE)
  if (httr2::resp_status(resp) >= 400) stop(body$error$message %||% sprintf("%s API HTTP %d error.", provider, httr2::resp_status(resp)))
  body$choices[[1]]$message$content %||% "No text returned by provider."
}

plotLayoutUI <- function(id, default_title_size = 15, default_axis_size = 12,
                         default_theme = "minimal", default_legend = "right",
                         show_axes = TRUE, show_grid = TRUE) {
  ns <- NS(id)
  tagList(
    hr(),
    div(class = "section-kicker", icon("palette"), " Graphical Layout, Labels & Background"),
    layout_columns(
      col_widths = if (show_axes) c(4, 4, 4) else c(12),
      textInput(ns("custom_title"), "Graph Title (blank = auto)", placeholder = "Auto-generated title"),
      if (show_axes) textInput(ns("custom_xlab"), "X-Axis Name (blank = auto)", placeholder = "Auto X-axis label"),
      if (show_axes) textInput(ns("custom_ylab"), "Y-Axis Name (blank = auto)", placeholder = "Auto Y-axis label")
    ),
    layout_columns(
      col_widths = c(3, 3, 2, 2, 2),
      selectInput(ns("bg_mode"), "Canvas Background",
                  choices = c("Disabled / Transparent" = "transparent",
                              "Solid White (#FFFFFF)" = "white",
                              "Dark Slate (#0F172A)" = "dark"),
                  selected = "white"),
      selectInput(ns("theme_style"), "Theme Style",
                  choices = c("Minimal" = "minimal",
                              "Classic (Axes Only)" = "classic",
                              "Black & White Box" = "bw",
                              "Light" = "light",
                              "Void (No Axes/Grid)" = "void"),
                  selected = default_theme),
      selectInput(ns("legend_pos"), "Legend Position",
                  choices = c("Right" = "right", "Top" = "top", "Bottom" = "bottom", "Left" = "left", "Hidden" = "none"),
                  selected = default_legend),
      numericInput(ns("title_size"), "Title Size (pt)", value = default_title_size, min = 8, max = 30, step = 1),
      numericInput(ns("axis_size"), "Axis Size (pt)", value = default_axis_size, min = 6, max = 24, step = 1)
    ),
    div(
      style = "display:flex; gap:22px; flex-wrap:wrap; margin-top:4px;",
      checkboxInput(ns("show_subtitle"), "Show Subtitle", value = TRUE),
      if (show_grid) checkboxInput(ns("show_grid"), "Show Major Gridlines", value = TRUE),
      if (show_axes) checkboxInput(ns("show_border"), "Show Panel Border", value = TRUE)
    )
  )
}

resolve_bg_color <- function(input, prefix) {
  mode <- input[[paste0(prefix, "-bg_mode")]] %||% "white"
  switch(mode, "transparent" = "transparent", "dark" = "#0F172A", "#FFFFFF")
}

apply_ggplot_layout <- function(p, input, prefix, is_network = FALSE, x_angle = NULL) {
  c_title  <- trimws(input[[paste0(prefix, "-custom_title")]] %||% "")
  c_xlab   <- trimws(input[[paste0(prefix, "-custom_xlab")]] %||% "")
  c_ylab   <- trimws(input[[paste0(prefix, "-custom_ylab")]] %||% "")
  bg_mode  <- input[[paste0(prefix, "-bg_mode")]] %||% "white"
  th_style <- input[[paste0(prefix, "-theme_style")]] %||% (if (is_network) "void" else "minimal")
  leg_pos  <- input[[paste0(prefix, "-legend_pos")]] %||% "right"
  t_sz     <- input[[paste0(prefix, "-title_size")]] %||% 15
  a_sz     <- input[[paste0(prefix, "-axis_size")]] %||% 12
  show_sub <- isTRUE(input[[paste0(prefix, "-show_subtitle")]] %||% TRUE)
  show_grd <- isTRUE(input[[paste0(prefix, "-show_grid")]] %||% TRUE)
  show_brd <- isTRUE(input[[paste0(prefix, "-show_border")]] %||% TRUE)
  
  if (nzchar(c_title)) p <- p + labs(title = c_title)
  if (nzchar(c_xlab))  p <- p + labs(x = c_xlab)
  if (nzchar(c_ylab))  p <- p + labs(y = c_ylab)
  if (!show_sub)       p <- p + labs(subtitle = NULL)
  
  is_dark  <- identical(bg_mode, "dark")
  fg_col   <- if (is_dark) "#F8FAFC" else "#0F172A"
  sub_col  <- if (is_dark) "#CBD5E1" else "#475569"
  brd_col  <- if (is_dark) "#334155" else "#CBD5E1"
  grd_col  <- if (is_dark) "#1E293B" else "#E2E8F0"
  bg_fill  <- switch(bg_mode, "transparent" = "transparent", "dark" = "#0F172A", "#FFFFFF")
  
  base_th <- switch(
    th_style,
    "classic" = theme_classic(base_size = a_sz),
    "bw"      = theme_bw(base_size = a_sz),
    "light"   = theme_light(base_size = a_sz),
    "void"    = theme_void(base_size = a_sz),
    theme_minimal(base_size = a_sz)
  )
  
  p <- p + base_th + theme(
    plot.title        = element_text(face = "bold", size = t_sz, color = fg_col, hjust = if (is_network) 0.5 else 0),
    plot.subtitle     = element_text(size = max(8, a_sz * 0.88), color = sub_col, hjust = if (is_network) 0.5 else 0),
    legend.position   = leg_pos,
    legend.title      = element_text(face = "bold", size = max(8, a_sz * 0.92), color = fg_col),
    legend.text       = element_text(size = max(7, a_sz * 0.88), color = fg_col),
    plot.background   = element_rect(fill = bg_fill, color = NA),
    panel.background  = element_rect(fill = bg_fill, color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA),
    strip.text        = element_text(face = "bold", size = max(8, a_sz * 0.95), color = fg_col),
    strip.background  = element_rect(fill = if (bg_mode == "transparent") "transparent" else if (is_dark) "#1E293B" else "#F1F5F9", color = brd_col)
  )
  
  if (th_style != "void") {
    p <- p + theme(
      axis.title       = element_text(face = "bold", size = a_sz, color = fg_col),
      axis.text.y      = element_text(size = max(7, a_sz * 0.9), color = fg_col),
      axis.text.x      = if (!is.null(x_angle)) {
        element_text(angle = x_angle, hjust = if (x_angle > 0) 1 else 0.5, size = max(7, a_sz * 0.9), color = fg_col)
      } else {
        element_text(size = max(7, a_sz * 0.9), color = fg_col)
      },
      panel.grid.major = if (show_grd) element_line(color = grd_col, linewidth = 0.45) else element_blank(),
      panel.grid.minor = element_blank(),
      panel.border     = if (show_brd && th_style != "classic") element_rect(color = brd_col, fill = NA, linewidth = 0.8) else element_blank()
    )
  }
  p
}

plotExportUI <- function(id, label = "High-Resolution Figure Export") {
  ns <- NS(id)
  div(
    class = "export-strip",
    div(class = "section-kicker", icon("download"), " ", label),
    layout_columns(
      col_widths = c(2, 2, 2, 2, 4),
      class = "align-items-end",
      selectInput(ns("fmt"), "Format", choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg", "TIFF" = "tiff")),
      numericInput(ns("width"), "Width (in)", value = 9, min = 2, max = 30, step = 0.5),
      numericInput(ns("height"), "Height (in)", value = 6.5, min = 2, max = 30, step = 0.5),
      numericInput(ns("dpi"), "DPI", value = 300, min = 72, max = 600, step = 50),
      downloadButton(ns("download_plot"), "Download Publication Figure", class = "btn-primary w-100", style = "height: 38px;")
    )
  )
}

plotExportServer <- function(id, plot_reactive, filename_prefix = "figure",
                             is_pheatmap = FALSE, bg_reactive = reactive("white")) {
  moduleServer(id, function(input, output, session) {
    output$download_plot <- downloadHandler(
      filename = function() paste0(filename_prefix, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".", input$fmt),
      content = function(file) {
        p <- plot_reactive()
        req(p)
        bg_val <- bg_reactive() %||% "white"
        if (is_pheatmap) {
          if (input$fmt == "pdf") pdf(file, width = input$width, height = input$height, bg = bg_val)
          else if (input$fmt == "svg") svglite::svglite(file, width = input$width, height = input$height, bg = bg_val)
          else if (input$fmt == "tiff") tiff(file, width = input$width, height = input$height, units = "in", res = input$dpi, compression = "lzw", bg = bg_val)
          else png(file, width = input$width, height = input$height, units = "in", res = input$dpi, bg = bg_val)
          grid::grid.newpage()
          grid::grid.draw(p$gtable)
          dev.off()
        } else {
          ggsave(file, plot = p, device = input$fmt, width = input$width, height = input$height, units = "in", dpi = input$dpi, bg = bg_val)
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
  window_title = "shinyMZParseR - LC-MS mzTab-M Multi-Omics Analysis R App",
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
      .brand-lockup { display: inline-flex; align-items: center; gap: 10px; user-select: none; }
      .brand-wordmark { display: inline-flex; align-items: baseline; letter-spacing: -0.02em; font-size: 1.22rem; }
      .brand-prefix { font-weight: 500; color: #94A3B8; margin-right: 1px; }
      .brand-main { font-weight: 800; color: #F8FAFC; }
      .brand-suffix { font-weight: 800; color: #38BDF8; }
      .navbar-nav .nav-link {
        font-size: 0.84rem;
        font-weight: 600;
        padding: 0.45rem 0.85rem !important;
        border-radius: 0.4rem;
        margin: 0 2px;
        transition: background-color 0.15s ease, color 0.15s ease;
      }
      .navbar-nav .nav-link:hover { background-color: rgba(255, 255, 255, 0.08) !important; color: #FFFFFF !important; }
      .navbar-nav .nav-link.active { background-color: #1D4ED8 !important; color: #FFFFFF !important; }
      .navbar .bslib-input-dark-mode {
        color: #E2E8F0 !important;
        padding: 0.36rem 0.62rem;
        border-radius: 0.4rem;
        border: 1px solid #334155;
        background: #1E293B;
        display: inline-flex;
        align-items: center;
      }
      .navbar .bslib-input-dark-mode:hover { border-color: #64748B; color: #FFFFFF !important; }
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
      .telemetry-left { display: flex; align-items: center; gap: 10px; flex-wrap: wrap; }
      .status-dot { width: 8px; height: 8px; border-radius: 50%; background: #16A34A; }
      .telemetry-label { font-weight: 700; font-size: 0.86rem; color: var(--mzp-text); letter-spacing: -0.01em; }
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
      .plot-studio-accordion .accordion-item {
        border: 1px solid var(--mzp-border-subtle) !important;
        border-radius: 0.55rem !important;
        background: var(--mzp-surface) !important;
        box-shadow: var(--mzp-shadow);
        margin-bottom: 16px;
      }
      .plot-studio-accordion .accordion-button {
        font-size: 0.86rem !important;
        font-weight: 700 !important;
        padding: 0.72rem 1rem !important;
        background-color: var(--mzp-surface-alt) !important;
        color: var(--mzp-text) !important;
        border-radius: 0.5rem !important;
      }
      .plot-studio-accordion .accordion-body {
        padding: 1rem 1.15rem !important;
      }
      .transparent-plot-checker .shiny-plot-output {
        background-image: linear-gradient(45deg, rgba(148,163,184,0.14) 25%, transparent 25%),
                          linear-gradient(-45deg, rgba(148,163,184,0.14) 25%, transparent 25%),
                          linear-gradient(45deg, transparent 75%, rgba(148,163,184,0.14) 75%),
                          linear-gradient(-45deg, transparent 75%, rgba(148,163,184,0.14) 75%);
        background-size: 16px 16px;
        background-position: 0 0, 0 8px, 8px -8px, -8px 0;
        border-radius: 0.4rem;
      }
      .export-strip {
        background: var(--mzp-surface-alt);
        border: 1px solid var(--mzp-border-subtle);
        border-radius: 0.48rem;
        padding: 12px 14px;
        margin-top: 12px;
      }
      .export-strip .shiny-input-container { margin-bottom: 0 !important; }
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
      .btn-sm { padding: 0.32rem 0.72rem; font-size: 0.79rem; }
      .inline-form-row .shiny-input-container { margin-bottom: 0 !important; }
      .inline-form-row .btn { height: 38px; width: 100%; }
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
      .bslib-value-box .value-box-value { font-family: 'IBM Plex Mono', monospace; font-weight: 700; font-size: 1.38rem; }
      .nav-pills {
        background: var(--mzp-surface);
        padding: 4px;
        border-radius: 0.5rem;
        border: 1px solid var(--mzp-border-subtle);
        display: inline-flex;
        flex-wrap: wrap;
        margin-bottom: 12px;
      }
      .nav-pills .nav-link { font-size: 0.83rem; font-weight: 600; color: var(--mzp-muted); border-radius: 0.38rem; padding: 0.4rem 0.88rem; }
      .nav-pills .nav-link.active { background-color: #1D4ED8 !important; color: #FFFFFF !important; }
      input[type='color'].form-control { height: 38px; padding: 2px 4px; cursor: pointer; }
    ")),
    div(
      class = "telemetry-strip",
      div(
        class = "telemetry-left",
        span(class = "status-dot"),
        span("shinyMZParseR - LC-MS mzTab-M Multi-Omics Analysis R App", class = "telemetry-label"),
        span(textOutput("header_status_text", inline = TRUE), class = "telemetry-pill telemetry-pill-active")
      ),
      div(
        style = "display:flex; align-items:center; gap:8px;",
        span("MS-DIAL mzTab-M | LIPID MAPS (LMSD/LMPD) | KEGG | Reactome | STRING | MyVariant | PubMed", class = "telemetry-pill d-none d-lg-inline-block")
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
        div(class = "section-kicker", "MS-DIAL Identification & Spectral QC"),
        radioButtons("polarity_filter", "Ionization Polarity:", choices = c("All (POS + NEG)", "POS Only", "NEG Only"), inline = TRUE),
        checkboxGroupInput(
          "id_confidence_filter",
          "Include Annotation Classes:",
          choices = c(
            "Ref. matched"           = "Ref. matched",
            "Low score"              = "Low score",
            "Unidentified / Unknown" = "Unknown"
          ),
          selected = c("Ref. matched", "Low score", "Unknown")
        ),
        sliderInput("min_id_score", "Min MS-DIAL Matching Score", min = 0, max = 2.0, value = 0, step = 0.05),
        numericInput("min_sn_ratio", "Min S/N Ratio (0 = disabled)", value = 0, min = 0, max = 10000, step = 1),
        checkboxInput("require_ms2", "Require MS2 Spectrum (opt_global_ms2_presence)", value = FALSE),
        checkboxInput("exclude_zero", "Drop All-Zero Peak Area Features", value = TRUE),
        hr(),
        div(class = "section-kicker", "Canonical Metabolite Aggregation"),
        checkboxInput("collapse_redundant", "Collapse Redundant Spectra / Adducts (Sum Peak Areas & Drop Unknowns)", value = FALSE),
        conditionalPanel(
          condition = "input.collapse_redundant == true",
          checkboxInput("collapse_across_polarities", "Merge POS & NEG Polarities per Canonical Name", value = FALSE)
        ),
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
        withSpinner(plotlyOutput("qc_cv_plotly", height = "420px"))
      ),
      accordion(
        class = "plot-studio-accordion",
        open = NULL,
        accordion_panel(
          "Customize QC CV Histogram Layout, Colors & Labels",
          icon = icon("sliders-h"),
          layout_columns(
            col_widths = c(4, 4, 4),
            textInput("qccv_title", "Graph Title", placeholder = "Auto (QC Peak Area CV Distribution)"),
            textInput("qccv_xlab", "X-Axis Label", placeholder = "QC Peak Area CV (%)"),
            textInput("qccv_ylab", "Y-Axis Label", placeholder = "Feature Count")
          ),
          layout_columns(
            col_widths = c(3, 2, 2, 2, 3),
            selectInput("qccv_bg_mode", "Canvas Background",
                        choices = c("Disabled / Transparent" = "transparent",
                                    "Solid White (#FFFFFF)" = "white",
                                    "Dark Slate (#0F172A)" = "dark")),
            tags$div(tags$label("POS Bar Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "qccv_col_pos", type = "color", value = "#1D4ED8", class = "form-control")),
            tags$div(tags$label("NEG Bar Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "qccv_col_neg", type = "color", value = "#0284C7", class = "form-control")),
            tags$div(tags$label("Cutoff Line", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "qccv_col_cut", type = "color", value = "#BE123C", class = "form-control")),
            numericInput("qccv_font_size", "Font Size (pt)", value = 12, min = 8, max = 22, step = 1)
          ),
          div(
            style = "display:flex; gap:24px; flex-wrap:wrap;",
            checkboxInput("qccv_show_grid", "Show Gridlines", value = TRUE),
            checkboxInput("qccv_show_legend", "Show Legend", value = TRUE),
            checkboxInput("qccv_show_cutoff", "Show QC CV Cutoff Line", value = TRUE)
          )
        )
      ),
      card(
        card_header("Feature-Level Quality, Chemical Class & MS-DIAL Confidence Metrics"),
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
        width = 310,
        div(class = "section-kicker", "Cohort Subset"),
        uiOutput("pca_dynamic_filters_ui"),
        hr(),
        div(class = "section-kicker", "Model & Batch Correction"),
        radioButtons("multivar_algo", "Method:", choices = c("PCA (Unsupervised)", "PLS-DA (Supervised)"), inline = TRUE),
        checkboxInput("enable_batch_corr", "Enable Batch Effect Correction", value = FALSE),
        selectInput("batch_method", "Batch Algorithm",
                    choices = c("Median Batch Centering" = "median_center",
                                "Mean Batch Centering" = "mean_center")),
        checkboxInput("include_qc_in_pca", "Project Pooled QC Samples", value = FALSE),
        selectInput("pca_color_by", "Color By", choices = c("Assigned_Group", "Sex", "Batch", "Sample_Type", "Injection_Order")),
        selectInput("pca_shape_by", "Shape By", choices = c("None", "Sex", "Batch", "Assigned_Group", "Sample_Type"), selected = "Sex")
      ),
      card(
        card_header("PCA / PLS-DA Score Projection"),
        div(class = "transparent-plot-checker", withSpinner(plotOutput("pca_plot", height = "600px")))
      ),
      accordion(
        class = "plot-studio-accordion",
        open = "Customize PCA / PLS-DA Layout, Colors & Export Figure",
        accordion_panel(
          "Customize PCA / PLS-DA Layout, Colors & Export Figure",
          icon = icon("sliders-h"),
          layout_columns(
            col_widths = c(4, 8),
            selectInput("pca_palette", "Color Palette (Discrete)", choices = c("Set1", "Dark2", "Set2", "Paired", "Viridis", "Okabe-Ito")),
            selectizeInput("pca_highlight_samples", "Highlight Specific Samples (Halo + Label):", choices = NULL, multiple = TRUE)
          ),
          conditionalPanel(
            condition = "input.pca_color_by == 'Injection_Order'",
            layout_columns(
              col_widths = c(4, 8),
              selectInput("pca_grad_palette", "Injection Order Gradient:",
                          choices = c("Viridis (Purple -> Yellow)" = "viridis",
                                      "Plasma (Blue -> Orange)" = "plasma",
                                      "Cividis (Blue -> Gold)" = "cividis",
                                      "Magma (Black -> Cream)" = "magma",
                                      "Blue -> Yellow -> Red" = "byr")),
              div(style = "padding-top: 30px; font-size: 0.82rem; color: var(--mzp-muted);",
                  icon("info-circle"), " Continuous injection sequence gradient active; categorical 95% confidence ellipses are automatically omitted.")
            )
          ),
          layout_columns(
            col_widths = c(2, 2, 2, 2, 4),
            sliderInput("pca_pt_size", "Marker Size", min = 1.5, max = 10, value = 4.0, step = 0.5),
            sliderInput("pca_pt_alpha", "Opacity", min = 0.2, max = 1.0, value = 0.92, step = 0.05),
            numericInput("pca_lbl_font", "Sample Label Size", value = 3.4, min = 1.5, max = 8.0, step = 0.2),
            tags$div(
              tags$label("Highlight Color", class = "form-label", style = "font-size:0.82rem;"),
              tags$input(id = "pca_hl_col", type = "color", value = "#F59E0B", class = "form-control")
            ),
            div(
              style = "display:flex; gap:18px; flex-wrap:wrap; padding-top:26px;",
              checkboxInput("pca_ellipse", "95% Ellipses", value = TRUE),
              checkboxInput("pca_labels", "Sample Labels", value = TRUE)
            )
          ),
          plotLayoutUI("pca_lay", default_title_size = 15, default_axis_size = 12, default_theme = "minimal", default_legend = "right"),
          plotExportUI("export_pca", "Export PCA / PLS-DA Figure")
        )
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
        width = 320,
        div(class = "section-kicker", "Cohort Subset"),
        uiOutput("stats_dynamic_filters_ui"),
        hr(),
        div(class = "section-kicker", "Contrast & Hypothesis"),
        selectInput("stat_contrast_mode", "Stratification Factor:",
                    choices = c("Assigned_Group" = "Assigned_Group",
                                "Sex" = "Sex",
                                "Batch" = "Batch",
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
        selectizeInput("manual_target_features", "Pin Features for Pathway Mapping:", choices = NULL, multiple = TRUE)
      ),
      navset_pill(
        id = "stat_subtab",
        
        nav_panel(
          "Volcano Plot",
          card(div(class = "transparent-plot-checker", withSpinner(plotOutput("volcano_plot", height = "600px")))),
          accordion(
            class = "plot-studio-accordion",
            open = "Customize Volcano Plot Layout, Colors & Export Figure",
            accordion_panel(
              "Customize Volcano Plot Layout, Colors & Export Figure",
              icon = icon("sliders-h"),
              selectizeInput("volc_highlight_feats", "Highlight & Callout Specific Features:", choices = NULL, multiple = TRUE),
              layout_columns(
                col_widths = c(2, 2, 2, 2, 2, 2),
                tags$div(tags$label("Upregulated", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "volc_col_up", type = "color", value = "#BE123C", class = "form-control")),
                tags$div(tags$label("Downregulated", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "volc_col_down", type = "color", value = "#1D4ED8", class = "form-control")),
                tags$div(tags$label("Not Significant", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "volc_col_ns", type = "color", value = "#94A3B8", class = "form-control")),
                tags$div(tags$label("Highlight Fill", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "volc_col_hl", type = "color", value = "#FBBF24", class = "form-control")),
                sliderInput("volc_pt_size", "Marker Size", min = 1, max = 9, value = 2.8, step = 0.2),
                sliderInput("volc_pt_alpha", "Opacity", min = 0.2, max = 1, value = 0.85, step = 0.05)
              ),
              layout_columns(
                col_widths = c(3, 3, 6),
                numericInput("volc_top_n", "Auto-Label Top N Hits", value = 15, min = 0, max = 60, step = 1),
                numericInput("volc_lbl_font", "Feature Label Size", value = 3.5, min = 1.5, max = 8.0, step = 0.2),
                div(
                  style = "display:flex; gap:18px; flex-wrap:wrap; padding-top:26px;",
                  checkboxInput("volc_show_cutoffs", "Show Cutoff Lines", value = TRUE),
                  checkboxInput("volc_box_labels", "Boxed Highlight Labels", value = TRUE)
                )
              ),
              plotLayoutUI("volc_lay", default_title_size = 15, default_axis_size = 12, default_theme = "minimal", default_legend = "right"),
              plotExportUI("export_volcano", "Export Volcano Figure")
            )
          )
        ),
        
        nav_panel(
          "Class & Group Analysis",
          card(
            card_header("Lipid / Metabolite Class Pool Distribution & Statistical Comparison"),
            div(class = "transparent-plot-checker", withSpinner(plotOutput("class_group_plot", height = "620px")))
          ),
          accordion(
            class = "plot-studio-accordion",
            open = "Customize Lipid / Metabolite Class Plot, Statistics & Export Figure",
            accordion_panel(
              "Customize Lipid / Metabolite Class Plot, Statistics & Export Figure",
              icon = icon("sliders-h"),
              layout_columns(
                col_widths = c(4, 4, 4),
                selectInput("cls_level", "Classification Hierarchy:",
                            choices = c("Detailed Class (e.g., PC, PE, SM, TG)" = "Chemical_Class",
                                        "Superclass (e.g., Glycerophospholipids)" = "Chemical_Superclass")),
                selectInput("cls_plot_type", "Visualization Mode:",
                            choices = c("Class Replicates & Stats (Faceted)" = "rep_facet",
                                        "Class Log2FC Dot & Range Plot" = "fc_forest",
                                        "Differential Hit Composition (Up/Down)" = "hit_stack"),
                            selected = "rep_facet"),
                selectInput("cls_agg_fun", "Sample Class Pool Aggregation:",
                            choices = c("Sum of Peak Areas (Total Pool)" = "sum",
                                        "Mean Peak Area" = "mean",
                                        "Median Peak Area" = "median"))
              ),
              conditionalPanel(
                condition = "input.cls_plot_type == 'rep_facet'",
                layout_columns(
                  col_widths = c(6, 3, 3),
                  selectizeInput("cls_selected_classes", "Select Class(es) to Display:", choices = NULL, multiple = TRUE, options = list(maxItems = 12)),
                  selectInput("cls_scale_mode", "Class Pool Scale:",
                              choices = c("Log2 Class Pool" = "log2", "Log10 Class Pool" = "log10", "Raw Peak Area Sum" = "raw")),
                  selectInput("cls_geom_style", "Summary Layer:",
                              choices = c("Boxplot + Replicates" = "boxplot",
                                          "Mean ± SD Bar + Replicates" = "bar_sd",
                                          "Mean ± SEM Bar + Replicates" = "bar_sem",
                                          "Replicates + Mean Crossbar" = "points_only"),
                              selected = "boxplot")
                ),
                layout_columns(
                  col_widths = c(3, 3, 3, 3),
                  checkboxInput("cls_show_stats", "Show Statistical Difference in Plot", value = TRUE),
                  selectInput("cls_stat_method", "In-Plot Statistical Test:",
                              choices = c("Pairwise Welch's t-test" = "ttest",
                                          "Pairwise Wilcoxon Rank-Sum" = "wilcox",
                                          "Global One-Way ANOVA" = "anova",
                                          "Global Kruskal-Wallis" = "kruskal")),
                  selectInput("cls_stat_display", "P-Value Annotation Format:",
                              choices = c("Stars (*, **, ***, ns)" = "stars",
                                          "Exact Adjusted P-value" = "pval",
                                          "Both (Stars + P-value)" = "both")),
                  checkboxInput("cls_only_sig", "Hide Non-Significant Brackets (ns)", value = TRUE)
                )
              ),
              layout_columns(
                col_widths = c(3, 2, 2, 2, 3),
                selectInput("cls_palette", "Group Palette", choices = c("Set1", "Dark2", "Set2", "Paired", "Viridis", "Okabe-Ito")),
                sliderInput("cls_pt_size", "Marker Size", min = 1.5, max = 9, value = 3.4, step = 0.2),
                numericInput("cls_facet_ncol", "Facet Columns", value = 3, min = 1, max = 6, step = 1),
                numericInput("cls_x_angle", "X-Label Angle", value = 30, min = 0, max = 90, step = 15),
                div(
                  style = "display:flex; gap:14px; flex-wrap:wrap; padding-top:26px;",
                  checkboxInput("cls_exclude_unk", "Exclude Unknowns", value = TRUE),
                  checkboxInput("cls_free_y", "Free Y Scales", value = TRUE),
                  checkboxInput("cls_show_labels", "Label Samples", value = FALSE)
                )
              ),
              plotLayoutUI("cls_lay", default_title_size = 15, default_axis_size = 12, default_theme = "minimal", default_legend = "top"),
              plotExportUI("export_class_plot", "Export Class / Lipid Group Figure")
            )
          ),
          card(
            card_header(
              div(style = "display:flex; justify-content:space-between; align-items:center;",
                  span("Class-Level Differential Statistics Table (Aggregated Sample Pools)"),
                  downloadButton("download_class_stats_csv", "Export Class CSV", class = "btn-outline-primary btn-sm"))
            ),
            DTOutput("class_stats_dt")
          )
        ),
        
        nav_panel(
          "Group Replicates Plot",
          card(div(class = "transparent-plot-checker", withSpinner(plotOutput("group_rep_plot", height = "620px")))),
          accordion(
            class = "plot-studio-accordion",
            open = "Customize Replicates Plot Layout, Statistics & Export Figure",
            accordion_panel(
              "Customize Replicates Plot Layout, Statistics & Export Figure",
              icon = icon("sliders-h"),
              layout_columns(
                col_widths = c(6, 3, 3),
                selectizeInput("rep_features", "Select Metabolite(s) / Lipid(s):", choices = NULL, multiple = TRUE, options = list(maxItems = 12)),
                selectInput("rep_scale_mode", "Peak Area Scale:",
                            choices = c("Normalized / Transformed" = "norm", "Raw Peak Area" = "raw")),
                selectInput("rep_geom_style", "Summary Layer:",
                            choices = c("Mean ± SD Bar + Replicates" = "bar_sd",
                                        "Mean ± SEM Bar + Replicates" = "bar_sem",
                                        "Boxplot + Replicates" = "boxplot",
                                        "Replicates + Mean Crossbar" = "points_only"))
              ),
              layout_columns(
                col_widths = c(3, 3, 3, 3),
                checkboxInput("rep_show_stats", "Show Statistical Difference in Plot", value = TRUE),
                selectInput("rep_stat_method", "In-Plot Statistical Test:",
                            choices = c("Pairwise Welch's t-test" = "ttest",
                                        "Pairwise Wilcoxon Rank-Sum" = "wilcox",
                                        "Global One-Way ANOVA" = "anova",
                                        "Global Kruskal-Wallis" = "kruskal")),
                selectInput("rep_stat_display", "P-Value Annotation Format:",
                            choices = c("Stars (*, **, ***, ns)" = "stars",
                                        "Exact Adjusted P-value" = "pval",
                                        "Both (Stars + P-value)" = "both")),
                checkboxInput("rep_only_sig", "Hide Non-Significant Brackets (ns)", value = FALSE)
              ),
              layout_columns(
                col_widths = c(3, 2, 2, 2, 3),
                selectInput("rep_palette", "Group Palette", choices = c("Set1", "Dark2", "Set2", "Paired", "Viridis", "Okabe-Ito")),
                sliderInput("rep_pt_size", "Point Size", min = 1.5, max = 8, value = 3.4, step = 0.2),
                numericInput("rep_facet_ncol", "Facet Columns", value = 3, min = 1, max = 6, step = 1),
                numericInput("rep_x_angle", "X-Label Angle", value = 30, min = 0, max = 90, step = 15),
                div(
                  style = "display:flex; gap:14px; flex-wrap:wrap; padding-top:26px;",
                  checkboxInput("rep_show_labels", "Label Replicates", value = FALSE),
                  checkboxInput("rep_free_y", "Free Y Scales", value = TRUE)
                )
              ),
              plotLayoutUI("rep_lay", default_title_size = 15, default_axis_size = 12, default_theme = "minimal", default_legend = "top"),
              plotExportUI("export_group_rep", "Export Replicates Figure")
            )
          )
        ),
        
        nav_panel(
          "Expression Heatmap",
          card(div(class = "transparent-plot-checker", withSpinner(plotOutput("heatmap_plot", height = "630px")))),
          accordion(
            class = "plot-studio-accordion",
            open = "Customize Heatmap Layout, Background & Export Figure",
            accordion_panel(
              "Customize Heatmap Layout, Background & Export Figure",
              icon = icon("sliders-h"),
              layout_columns(
                col_widths = c(4, 4, 4),
                textInput("hm_custom_title", "Graph Title (blank = auto)", placeholder = "e.g., Top Differential Features"),
                selectizeInput("hm_highlight_feats", "Pin & Star Features at Top (★):", choices = NULL, multiple = TRUE),
                selectInput("hm_palette", "Color Scale",
                            choices = c("RdBu (Reversed)" = "RdBu", "Viridis" = "viridis", "Plasma" = "plasma",
                                        "Cividis" = "cividis", "Blue-White-Red" = "bwr", "YlOrRd" = "YlOrRd"))
              ),
              layout_columns(
                col_widths = c(2, 3, 3, 2, 2),
                numericInput("heatmap_top_n", "Top N Features", value = 30, min = 5, max = 150, step = 5),
                selectInput("hm_group_by", "Group Columns By:", choices = c("Assigned_Group", "Sex", "Batch")),
                selectizeInput("hm_annot_cols", "Annotation Tracks:", choices = c("Assigned_Group", "Sex", "Batch"), selected = c("Assigned_Group", "Sex"), multiple = TRUE),
                sliderInput("hm_z_clip", "Z-Score Clip (±)", min = 1.0, max = 5.0, value = 2.5, step = 0.5),
                selectInput("hm_bg_mode", "Export Background",
                            choices = c("Solid White (#FFFFFF)" = "white",
                                        "Disabled / Transparent" = "transparent",
                                        "Soft Slate (#F8FAFC)" = "slate"))
              ),
              layout_columns(
                col_widths = c(2, 2, 2, 2, 2, 2),
                numericInput("hm_title_font", "Title Size (pt)", value = 13, min = 6, max = 26, step = 1),
                numericInput("hm_row_font", "Feature Size (pt)", value = 9.0, min = 4, max = 20, step = 0.5),
                numericInput("hm_col_font", "Sample Size (pt)", value = 9.0, min = 4, max = 20, step = 0.5),
                numericInput("hm_num_font", "Cell Number (pt)", value = 7.0, min = 4, max = 16, step = 0.5),
                selectInput("hm_col_angle", "Sample Angle", choices = c("45°" = "45", "90°" = "90", "0°" = "0"), selected = "45"),
                checkboxInput("hm_show_legend", "Show Colorbar", value = TRUE)
              ),
              div(
                style = "display:flex; gap:24px; flex-wrap:wrap;",
                checkboxInput("hm_cluster_cols", "Cluster Within Groups", value = TRUE),
                checkboxInput("hm_show_rownames", "Show Feature Names", value = TRUE),
                checkboxInput("hm_show_colnames", "Show Sample Names", value = TRUE),
                checkboxInput("hm_show_numbers", "Display Z-Score Numbers in Cells", value = FALSE),
                checkboxInput("hm_show_borders", "Show Cell Borders", value = FALSE)
              ),
              plotExportUI("export_heatmap", "Export Heatmap Figure")
            )
          )
        ),
        
        nav_panel(
          "Correlation Scatter",
          card(div(class = "transparent-plot-checker", withSpinner(plotOutput("corr_plot", height = "580px")))),
          accordion(
            class = "plot-studio-accordion",
            open = "Customize Correlation Scatter Layout, Colors & Export Figure",
            accordion_panel(
              "Customize Correlation Scatter Layout, Colors & Export Figure",
              icon = icon("sliders-h"),
              layout_columns(
                col_widths = c(8, 4),
                uiOutput("corr_feature_selectors"),
                selectizeInput("corr_highlight_samples", "Highlight Specific Samples (Halo + Label):", choices = NULL, multiple = TRUE)
              ),
              layout_columns(
                col_widths = c(3, 3, 2, 2, 2),
                selectInput("corr_method", "Correlation Method", choices = c("Pearson" = "pearson", "Spearman" = "spearman")),
                selectInput("corr_palette", "Group Palette", choices = c("Set1", "Dark2", "Set2", "Paired", "Viridis")),
                sliderInput("corr_pt_size", "Marker Size", min = 1.5, max = 9, value = 3.8, step = 0.3),
                tags$div(tags$label("Fit Line Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "corr_line_col", type = "color", value = "#0F172A", class = "form-control")),
                div(
                  style = "display:flex; flex-direction:column; gap:4px; padding-top:14px;",
                  checkboxInput("corr_show_se", "95% CI Band", value = TRUE),
                  checkboxInput("corr_show_labels", "Label Samples", value = FALSE)
                )
              ),
              plotLayoutUI("corr_lay", default_title_size = 15, default_axis_size = 12, default_theme = "minimal", default_legend = "right"),
              plotExportUI("export_corr", "Export Correlation Scatter Figure")
            )
          )
        ),
        
        nav_panel(
          "Feature Inspector",
          card(
            selectInput("inspect_feature_select", "Inspect Lipid / Metabolite Peak Area:", choices = NULL, width = "460px"),
            withSpinner(plotlyOutput("feature_bar_plot", height = "480px"))
          ),
          accordion(
            class = "plot-studio-accordion",
            open = NULL,
            accordion_panel(
              "Customize Feature Inspector Layout, Background & Labels",
              icon = icon("sliders-h"),
              layout_columns(
                col_widths = c(4, 4, 4),
                textInput("insp_title", "Graph Title", placeholder = "Auto (Raw Peak Area)"),
                textInput("insp_xlab", "X-Axis Label", placeholder = "Sample"),
                textInput("insp_ylab", "Y-Axis Label", placeholder = "Peak Area")
              ),
              layout_columns(
                col_widths = c(3, 3, 3, 3),
                selectInput("insp_bg_mode", "Canvas Background",
                            choices = c("Disabled / Transparent" = "transparent",
                                        "Solid White (#FFFFFF)" = "white",
                                        "Dark Slate (#0F172A)" = "dark")),
                numericInput("insp_font_size", "Font Size (pt)", value = 12, min = 8, max = 22, step = 1),
                numericInput("insp_x_angle", "X-Label Angle", value = -35, min = -90, max = 0, step = 5),
                div(
                  style = "display:flex; gap:16px; flex-wrap:wrap; padding-top:26px;",
                  checkboxInput("insp_show_grid", "Gridlines", value = TRUE),
                  checkboxInput("insp_show_legend", "Legend", value = TRUE)
                )
              )
            )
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
  # PAGE 5: Pathway, Enzyme & SNP Mapping
  # ============================================================================
  nav_panel(
    "Pathway, Enzymes & SNPs",
    icon = icon("dna"),
    card(
      card_header("Live Multi-Database Knowledge Graph Mapping (Parallel Concurrent Engine)"),
      div(
        class = "inline-form-row",
        layout_columns(
          col_widths = c(7, 3, 2),
          class = "align-items-end",
          p("Concurrently queries live REST APIs (LIPID MAPS LMSD & LMPD, KEGG, PubChem, ChEBI, UniProt, Reactome, STRING, MyGene.info, MyVariant.info, PubMed).", style = "margin-bottom:0; opacity:0.85;"),
          numericInput("max_api_features", "Max Query Features", value = 25, min = 5, max = 100),
          actionButton("run_multiomics_btn", "Query Live APIs", icon = icon("bolt"), class = "btn-primary")
        )
      )
    ),
    card(
      card_header(
        div(style = "display:flex; justify-content:space-between; align-items:center;",
            span("Table 1: Metabolite / Lipid Identifiers & LIPID MAPS / KEGG Pathways"),
            downloadButton("download_t1_csv", "Export CSV", class = "btn-outline-primary btn-sm"))
      ),
      withSpinner(DTOutput("table1_dt"))
    ),
    card(
      card_header(
        div(style = "display:flex; justify-content:space-between; align-items:center;",
            span("Table 2: Identified Proteins (LIPID MAPS LMPD & UniProt) -> Reactome Pathways, STRING & Disease Evidence"),
            downloadButton("download_t2_csv", "Export CSV", class = "btn-outline-primary btn-sm"))
      ),
      withSpinner(DTOutput("table2_dt"))
    ),
    card(
      card_header(
        div(style = "display:flex; justify-content:space-between; align-items:center;",
            span("Table 3: Regulating Genes & Associated SNPs (MyGene.info & MyVariant.info / dbSNP)"),
            downloadButton("download_t3_csv", "Export CSV", class = "btn-outline-primary btn-sm"))
      ),
      withSpinner(DTOutput("table3_dt"))
    )
  ),
  
  # ============================================================================
  # PAGE 6: 3-Layer Multi-Omics Network Map
  # ============================================================================
  nav_panel(
    "Regulatory Network",
    icon = icon("share-alt"),
    navset_pill(
      nav_panel(
        "Publication 3-Layer Map",
        card(div(class = "transparent-plot-checker", withSpinner(plotOutput("multiomics_ggplot", height = "620px")))),
        accordion(
          class = "plot-studio-accordion",
          open = "Customize 3-Layer Network Layout, Colors & Export Figure",
          accordion_panel(
            "Customize 3-Layer Network Layout, Colors & Export Figure",
            icon = icon("sliders-h"),
            layout_columns(
              col_widths = c(4, 8),
              sliderInput("net_min_conf", "Min STRING Confidence Score", min = 0.0, max = 0.99, value = 0.40, step = 0.05),
              selectizeInput("net_highlight_nodes", "Highlight Nodes (Halo Ring):", choices = NULL, multiple = TRUE)
            ),
            layout_columns(
              col_widths = c(2, 2, 2, 2, 2, 2),
              tags$div(tags$label("Metabolite Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "net_col_met", type = "color", value = "#BE123C", class = "form-control")),
              tags$div(tags$label("Pathway Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "net_col_path", type = "color", value = "#B45309", class = "form-control")),
              tags$div(tags$label("Enzyme Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "net_col_gene", type = "color", value = "#15803D", class = "form-control")),
              tags$div(tags$label("Edge Color", class = "form-label", style = "font-size:0.80rem;"), tags$input(id = "net_col_edge", type = "color", value = "#CBD5E1", class = "form-control")),
              sliderInput("net_node_scale", "Node Diameter", min = 16, max = 48, value = 28, step = 2),
              sliderInput("net_edge_width", "Edge Width", min = 0.3, max = 2.5, value = 0.8, step = 0.1)
            ),
            layout_columns(
              col_widths = c(3, 3, 6),
              numericInput("net_lbl_font", "Node Label Font Size", value = 3.4, min = 2.0, max = 7.0, step = 0.2),
              sliderInput("net_x_pad", "Horizontal Label Margin", min = 1.1, max = 2.4, value = 1.55, step = 0.05),
              div(style = "padding-top: 26px;", checkboxInput("net_show_layer_headers", "Show Layer Column Headers", value = FALSE))
            ),
            plotLayoutUI("net_lay", default_title_size = 15, default_axis_size = 12, default_theme = "void", default_legend = "top", show_axes = FALSE, show_grid = FALSE),
            plotExportUI("export_multiomics_net", "Export 3-Layer Network Figure")
          )
        )
      ),
      nav_panel("Interactive Graph Explorer", card(withSpinner(visNetworkOutput("multiomics_visnet", height = "650px"))))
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
      nav_panel("Agent 2: Enzymology, Reactome & SNPs", card(uiOutput("agent2_md"))),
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
    table3 = tibble(),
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
        updateSelectizeInput(session, "pca_highlight_samples", choices = s_cols, server = TRUE)
        updateSelectizeInput(session, "corr_highlight_samples", choices = s_cols, server = TRUE)
        rv$stats_results <- NULL; rv$table1 <- tibble(); rv$table2 <- tibble(); rv$table3 <- tibble(); rv$llm_out <- list()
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
      "Cholic acid [NEG]", "Unknown_SML18_mz412.2810 [POS]", "Unknown_SML19_mz528.3105 [NEG]", "Unknown_SML20_mz615.4022 [POS]"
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
    
    conf_lvls <- c(rep("Ref. matched", 13), rep("Low score", 4), rep("Unknown", 3))
    is_ref    <- conf_lvls == "Ref. matched"
    rel_codes <- case_when(conf_lvls == "Ref. matched" ~ "430", conf_lvls == "Low score" ~ "530", TRUE ~ "999")
    class_df  <- classify_chemical_feature(mets)
    
    rv$raw_abund <- mat
    rv$raw_meta <- tibble(
      Feature_ID           = rownames(mat),
      Ion_Mode             = ifelse(grepl("\\[POS\\]", mets), "POS", "NEG"),
      Database             = ifelse(conf_lvls == "Unknown", "N/A", ifelse(grepl("\\[POS\\]", mets), "LipidBlast", "MassBank")),
      Database_ID          = ifelse(conf_lvls == "Unknown", "N/A", paste0("DB:", 1000 + seq_len(n_f))),
      Metabolite_Name      = mets,
      RawName              = ifelse(conf_lvls == "Unknown", NA_character_, sub("\\s*\\[(POS|NEG)\\]$", "", mets)),
      Chemical_Superclass  = class_df$Chemical_Superclass,
      Chemical_Class       = class_df$Chemical_Class,
      Reliability_Code     = rel_codes,
      ID_Confidence_Level  = conf_lvls,
      Is_Reference_Matched = is_ref,
      MS2_Present          = rep(TRUE, n_f),
      Formula              = ifelse(conf_lvls == "Unknown", NA_character_, "C40H78NO8P"),
      InChIKey             = NA_character_,
      Adduct               = ifelse(grepl("\\[POS\\]", mets), "[M+H]+", "[M-H]-"),
      mz                   = round(runif(n_f, 200, 900), 4),
      RT_min               = round(runif(n_f, 1.0, 15.0), 2),
      ID_Score             = round(case_when(conf_lvls == "Ref. matched" ~ runif(n_f, 1.60, 1.98), conf_lvls == "Low score" ~ runif(n_f, 0.85, 1.45), TRUE ~ 0.0), 3),
      SN_Ratio             = compute_matrix_sn_ratio(mat, "Blank_1", samples[-1]),
      Collapsed_Count      = 1L
    )
    smap <- build_initial_sample_mapping(samples, tibble())
    smap$Batch <- c(rep("Batch_1", 6), rep("Batch_2", 6))
    smap$Region <- c("Unassigned", "Unassigned", "CCa", "CCp", "CCa", "CCp", "Unassigned", "CCa", "CCp", "CCa", "CCp", "Unassigned")
    rv$sample_mapping <- smap
    rv$data_origin <- "Demo Dual-Polarity POS+NEG (20 Features)"
    rv$upload_status <- sprintf("Loaded %d features across %d samples.", n_f, length(samples))
    rv$stats_results <- NULL; rv$table1 <- tibble(); rv$table2 <- tibble(); rv$table3 <- tibble(); rv$llm_out <- list()
    updateSelectizeInput(session, "bulk_samples", choices = samples, server = TRUE)
    updateSelectizeInput(session, "pca_highlight_samples", choices = samples, server = TRUE)
    updateSelectizeInput(session, "corr_highlight_samples", choices = samples, server = TRUE)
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
    updateSelectInput(session, "pca_color_by", choices = c(char_cols, "Sample_Type", "Injection_Order"), selected = if ((isolate(input$pca_color_by) %||% "") %in% c(char_cols, "Sample_Type", "Injection_Order")) isolate(input$pca_color_by) else "Assigned_Group")
    updateSelectInput(session, "pca_shape_by", choices = c("None", char_cols, "Sample_Type"), selected = if ((isolate(input$pca_shape_by) %||% "") %in% c("None", char_cols, "Sample_Type")) isolate(input$pca_shape_by) else "Sex")
    updateSelectInput(session, "hm_group_by", choices = char_cols, selected = if ((isolate(input$hm_group_by) %||% "") %in% char_cols) isolate(input$hm_group_by) else "Assigned_Group")
    updateSelectizeInput(session, "hm_annot_cols", choices = char_cols, selected = intersect(isolate(input$hm_annot_cols) %||% c("Assigned_Group", "Sex"), char_cols))
    
    stat_choices <- c(
      setNames(char_cols, char_cols),
      "Assigned_Group x Sex (Subgroups)" = "GROUP_X_SEX",
      "Custom Combination..." = "CUSTOM_COMBO"
    )
    cur_stat_mode <- isolate(input$stat_contrast_mode) %||% "Assigned_Group"
    sel_stat_mode <- if (cur_stat_mode %in% unname(stat_choices)) cur_stat_mode else "Assigned_Group"
    updateSelectInput(session, "stat_contrast_mode", choices = stat_choices, selected = sel_stat_mode)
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
      updateSelectizeInput(session, "pca_highlight_samples", choices = df$Custom_Sample_Name, server = TRUE)
      updateSelectizeInput(session, "corr_highlight_samples", choices = df$Custom_Sample_Name, server = TRUE)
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
    
    selected_conf <- input$id_confidence_filter %||% character(0)
    keep_f <- keep_f & (meta$ID_Confidence_Level %in% selected_conf)
    
    if (isTRUE(input$require_ms2) && "MS2_Present" %in% colnames(meta)) {
      keep_f <- keep_f & (!is.na(meta$MS2_Present) & meta$MS2_Present)
    }
    
    keep_f <- keep_f & (meta$ID_Score >= (input$min_id_score %||% 0))
    if (!is.null(input$min_sn_ratio) && !is.na(input$min_sn_ratio) && input$min_sn_ratio > 0) {
      keep_f <- keep_f & (meta$SN_Ratio >= input$min_sn_ratio)
    }
    
    active_s <- smap %>% filter(Include == TRUE)
    req(nrow(active_s) >= 2)
    mat <- mat[keep_f, active_s$Raw_Header, drop = FALSE]
    colnames(mat) <- active_s$Custom_Sample_Name
    meta <- meta[keep_f, , drop = FALSE]
    
    if (isTRUE(input$exclude_zero) && nrow(mat) > 0) {
      nz <- rowSums(mat, na.rm = TRUE) > 0
      mat <- mat[nz, , drop = FALSE]
      meta <- meta[nz, , drop = FALSE]
    }
    
    if (isTRUE(input$collapse_redundant) && nrow(mat) > 0) {
      is_known <- !(meta$ID_Confidence_Level %in% c("Unknown", "Unidentified / Unknown")) &
        !is.na(meta$RawName) &
        !(tolower(trimws(as.character(meta$RawName))) %in% c("", "null", "none", "nan", "na", "unknown")) &
        !grepl("^Unknown_", meta$Metabolite_Name, ignore.case = TRUE)
      
      mat  <- mat[is_known, , drop = FALSE]
      meta <- meta[is_known, , drop = FALSE]
      req(nrow(mat) > 0)
      
      canon_nm <- canonicalize_metabolite_name(meta$RawName, meta$Metabolite_Name)
      merge_pol <- isTRUE(input$collapse_across_polarities)
      
      group_key <- if (merge_pol) {
        canon_nm
      } else {
        paste0(canon_nm, " [", meta$Ion_Mode, "]")
      }
      
      mat_clean <- mat
      mat_clean[is.na(mat_clean)] <- 0.0
      summed_mat <- rowsum(mat_clean, group = group_key, reorder = FALSE)
      
      meta <- meta %>%
        mutate(
          .grp_key   = group_key,
          .canon_nm  = canon_nm,
          .conf_rank = ifelse(Is_Reference_Matched, 1L, 2L)
        )
      
      collapsed_meta <- meta %>%
        arrange(.conf_rank, desc(ID_Score), desc(SN_Ratio)) %>%
        group_by(.grp_key) %>%
        summarise(
          Feature_ID           = dplyr::first(Feature_ID),
          Ion_Mode             = if (dplyr::n_distinct(Ion_Mode) > 1) "POS+NEG" else dplyr::first(Ion_Mode),
          Database             = paste(unique(Database[Database != "N/A"]), collapse = "; ") %>% { ifelse(. == "", "N/A", .) },
          Database_ID          = dplyr::first(Database_ID),
          Metabolite_Name      = dplyr::first(.grp_key),
          RawName              = dplyr::first(.canon_nm),
          Chemical_Superclass  = dplyr::first(Chemical_Superclass),
          Chemical_Class       = dplyr::first(Chemical_Class),
          Reliability_Code     = dplyr::first(Reliability_Code),
          ID_Confidence_Level  = dplyr::first(ID_Confidence_Level),
          Is_Reference_Matched = any(Is_Reference_Matched, na.rm = TRUE),
          MS2_Present          = any(MS2_Present, na.rm = TRUE),
          Formula              = dplyr::first(na.omit(Formula)) %||% NA_character_,
          InChIKey             = dplyr::first(na.omit(InChIKey)) %||% NA_character_,
          Adduct               = paste(unique(na.omit(Adduct)), collapse = "; ") %>% { ifelse(. == "", NA_character_, .) },
          mz                   = dplyr::first(mz),
          RT_min               = round(mean(RT_min, na.rm = TRUE), 3),
          ID_Score             = max(ID_Score, na.rm = TRUE),
          SN_Ratio             = max(SN_Ratio, na.rm = TRUE),
          Collapsed_Count      = dplyr::n(),
          .groups              = "drop"
        )
      
      collapsed_meta <- collapsed_meta[match(rownames(summed_mat), collapsed_meta$.grp_key), , drop = FALSE]
      collapsed_meta$.grp_key <- NULL
      rownames(summed_mat) <- collapsed_meta$Feature_ID
      
      mat  <- summed_mat
      meta <- collapsed_meta
    }
    
    req(nrow(mat) > 0)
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
    n_feat <- if (!is.null(fd)) nrow(fd$meta) else 0L
    n_ref  <- if (!is.null(fd)) sum(fd$meta$Is_Reference_Matched, na.rm = TRUE) else 0L
    bio_df <- rv$sample_mapping %>% filter(Include == TRUE, Sample_Type == "Sample")
    n_bio  <- nrow(bio_df)
    n_m    <- sum(bio_df$Sex == "Male", na.rm = TRUE)
    n_f    <- sum(bio_df$Sex == "Female", na.rm = TRUE)
    n_exc  <- sum(!rv$sample_mapping$Include | rv$sample_mapping$Sample_Type %in% c("QC", "Blank"))
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      value_box("Active Features", sprintf("%d / %d (%d Ref. matched)", n_feat, nrow(rv$raw_meta), n_ref), showcase = icon("atom"), theme = "primary"),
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
    updateSelectizeInput(session, "volc_highlight_feats", choices = mets, server = TRUE)
    updateSelectizeInput(session, "hm_highlight_feats", choices = mets, server = TRUE)
    
    cur_rep <- isolate(input$rep_features)
    valid_rep <- intersect(cur_rep %||% character(0), mets)
    if (length(valid_rep) == 0 && length(mets) > 0) {
      valid_rep <- head(mets, min(6, length(mets)))
    }
    updateSelectizeInput(session, "rep_features", choices = mets, selected = valid_rep, server = TRUE)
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
    
    df <- fd$meta %>% select(
      Feature_ID, Ion_Mode, Database, Metabolite_Name, Collapsed_Count,
      Chemical_Superclass, Chemical_Class,
      ID_Confidence_Level, Is_Reference_Matched, MS2_Present,
      ID_Score, SN_Ratio
    )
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
    
    bg_mode  <- input$qccv_bg_mode %||% "transparent"
    is_dark  <- if (bg_mode == "transparent") is_dark_mode() else identical(bg_mode, "dark")
    fg_col   <- if (is_dark) "#F8FAFC" else "#0F172A"
    grid_col <- if (isTRUE(input$qccv_show_grid %||% TRUE)) (if (is_dark) "#1E293B" else "#E2E8F0") else "rgba(0,0,0,0)"
    bg_hex   <- switch(bg_mode, "white" = "#FFFFFF", "dark" = "#0F172A", "rgba(0,0,0,0)")
    
    col_pos  <- input$qccv_col_pos %||% "#1D4ED8"
    col_neg  <- input$qccv_col_neg %||% "#0284C7"
    col_cut  <- input$qccv_col_cut %||% "#BE123C"
    f_sz     <- input$qccv_font_size %||% 12
    cv_cut   <- input$cv_cutoff %||% 30
    
    t_txt <- if (nzchar(trimws(input$qccv_title %||% ""))) trimws(input$qccv_title) else ""
    x_txt <- if (nzchar(trimws(input$qccv_xlab %||% ""))) trimws(input$qccv_xlab) else "QC Peak Area CV (%)"
    y_txt <- if (nzchar(trimws(input$qccv_ylab %||% ""))) trimws(input$qccv_ylab) else "Feature Count"
    
    shp_list <- if (isTRUE(input$qccv_show_cutoff %||% TRUE)) {
      list(list(type = "line", x0 = cv_cut, x1 = cv_cut, y0 = 0, y1 = 1, yref = "paper",
                line = list(color = col_cut, dash = "dash", width = 2)))
    } else list()
    
    plot_ly(qdf, x = ~QC_CV_Percent, color = ~Ion_Mode,
            colors = c("POS" = col_pos, "NEG" = col_neg, "Single" = col_pos, "POS+NEG" = "#15803D"),
            type = "histogram", nbinsx = 35, alpha = 0.85) %>%
      layout(
        title = list(text = t_txt, font = list(size = f_sz * 1.2)),
        barmode = "overlay",
        showlegend = isTRUE(input$qccv_show_legend %||% TRUE),
        font = list(color = fg_col, size = f_sz),
        paper_bgcolor = bg_hex,
        plot_bgcolor = bg_hex,
        xaxis = list(title = x_txt, gridcolor = grid_col, showgrid = isTRUE(input$qccv_show_grid %||% TRUE)),
        yaxis = list(title = y_txt, gridcolor = grid_col, showgrid = isTRUE(input$qccv_show_grid %||% TRUE)),
        shapes = shp_list
      )
  })
  
  output$qc_table_dt <- renderDT({
    datatable(qc_metrics_df(), options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE)
  })
  
  analysis_matrix <- reactive({
    fd <- filtered_data()
    smeta <- fd$smap
    mat <- fd$mat
    raw_mat <- fd$raw_mat
    
    if (!isTRUE(input$include_qc_in_pca)) {
      keep <- smeta$Sample_Type == "Sample" & smeta$Assigned_Group != "Excluded"
      smeta <- smeta[keep, , drop = FALSE]
      mat <- mat[, keep, drop = FALSE]
      raw_mat <- raw_mat[, keep, drop = FALSE]
    } else {
      keep <- smeta$Sample_Type != "Blank"
      smeta <- smeta[keep, , drop = FALSE]
      mat <- mat[, keep, drop = FALSE]
      raw_mat <- raw_mat[, keep, drop = FALSE]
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
    list(mat = mat, raw_mat = raw_mat, smeta = smeta)
  })
  
  # ============================================================================
  # PAGE 3 PLOT: PCA / PLS-DA
  # ============================================================================
  pca_plot_obj <- reactive({
    am <- analysis_matrix()
    req(is.list(am), is.data.frame(am$smeta), is.matrix(am$mat))
    
    smeta_pca <- apply_dynamic_sample_filters(am$smeta, "pca_flt")
    if (is.null(smeta_pca) || nrow(smeta_pca) < 3) {
      return(ggplot() + annotate("text", x = 0, y = 0, label = "At least 3 active samples are required for PCA / PLS-DA.", size = 5, color = "#475569") + theme_void())
    }
    
    valid_samples <- intersect(as.character(smeta_pca$Custom_Sample_Name), colnames(am$mat))
    if (length(valid_samples) < 3) {
      return(ggplot() + annotate("text", x = 0, y = 0, label = "Fewer than 3 matched sample columns in intensity matrix.", size = 5, color = "#475569") + theme_void())
    }
    
    mat <- am$mat[, valid_samples, drop = FALSE]
    mat <- mat[complete.cases(mat), , drop = FALSE]
    if (nrow(mat) < 3 || ncol(mat) < 3) {
      return(ggplot() + annotate("text", x = 0, y = 0, label = "Insufficient complete features (>=3 required) after filtering.", size = 5, color = "#475569") + theme_void())
    }
    
    row_vars <- vapply(seq_len(nrow(mat)), function(i) var(mat[i, ], na.rm = TRUE), numeric(1))
    keep_var <- is.finite(row_vars) & (row_vars > 1e-8)
    mat <- mat[keep_var, , drop = FALSE]
    if (nrow(mat) < 3 || ncol(mat) < 3) {
      return(ggplot() + annotate("text", x = 0, y = 0, label = "Insufficient variable features (>=3 required) after zero-variance filtering.", size = 5, color = "#475569") + theme_void())
    }
    
    X <- scale(t(mat), center = TRUE, scale = TRUE)
    X[!is.finite(X)] <- 0
    
    algo_lbl <- as.character(input$multivar_algo %||% "PCA (Unsupervised)")[1]
    if (identical(algo_lbl, "PCA (Unsupervised)")) {
      pca <- prcomp(X, center = FALSE, scale. = FALSE)
      tot_var <- sum(pca$sdev^2)
      ve <- if (is.finite(tot_var) && tot_var > 0) round(100 * (pca$sdev^2 / tot_var), 1) else c(0, 0)
      n_comp <- min(2L, ncol(pca$x))
      comp_mat <- pca$x[, seq_len(n_comp), drop = FALSE]
      if (ncol(comp_mat) == 1L) comp_mat <- cbind(comp_mat, 0)
      scores <- tibble(
        Custom_Sample_Name = rownames(comp_mat),
        Comp1 = as.numeric(comp_mat[, 1]),
        Comp2 = as.numeric(comp_mat[, 2])
      ) %>% left_join(smeta_pca, by = "Custom_Sample_Name")
      xl <- paste0("PC1 (", ve[1], "% variance)")
      yl <- paste0("PC2 (", ve[2], "% variance)")
    } else {
      grps <- factor(smeta_pca$Assigned_Group)
      if (nlevels(grps) < 2) {
        return(ggplot() + annotate("text", x = 0, y = 0, label = "PLS-DA requires at least 2 distinct Assigned_Group classes.", size = 5, color = "#475569") + theme_void())
      }
      Y <- scale(model.matrix(~ grps - 1), center = TRUE, scale = FALSE)
      svd_res <- svd(crossprod(X, Y))
      t1 <- X %*% svd_res$u[, 1]
      denom1 <- drop(crossprod(t1))
      X_def <- if (is.finite(denom1) && denom1 > 1e-12) X - tcrossprod(t1, crossprod(X, t1) / denom1) else X
      svd_res2 <- svd(crossprod(X_def, Y))
      t2 <- X_def %*% svd_res2$u[, 1]
      scores <- tibble(
        Custom_Sample_Name = rownames(X),
        Comp1 = as.numeric(t1),
        Comp2 = as.numeric(t2)
      ) %>% left_join(smeta_pca, by = "Custom_Sample_Name")
      xl <- "PLS-DA Latent Component 1"
      yl <- "PLS-DA Latent Component 2"
    }
    
    col_var <- if (!is.null(input$pca_color_by) && input$pca_color_by %in% colnames(scores)) input$pca_color_by else "Assigned_Group"
    shp_var <- if (!is.null(input$pca_shape_by) && input$pca_shape_by %in% colnames(scores)) input$pca_shape_by else "None"
    
    is_continuous_col <- identical(col_var, "Injection_Order")
    if (is_continuous_col) {
      scores[[col_var]] <- suppressWarnings(as.numeric(scores[[col_var]]))
    } else {
      scores[[col_var]] <- as.factor(scores[[col_var]])
    }
    if (shp_var != "None") scores[[shp_var]] <- as.factor(scores[[shp_var]])
    
    aes_m <- if (shp_var == "None") {
      aes(x = Comp1, y = Comp2, color = .data[[col_var]])
    } else {
      aes(x = Comp1, y = Comp2, color = .data[[col_var]], shape = .data[[shp_var]])
    }
    
    batch_tag  <- if (isTRUE(input$enable_batch_corr)) " - Batch-Corrected" else ""
    pal_choice <- as.character(input$pca_palette %||% "Set1")[1]
    pt_sz      <- input$pca_pt_size %||% 4.0
    pt_al      <- input$pca_pt_alpha %||% 0.92
    lbl_fs     <- input$pca_lbl_font %||% 3.4
    hl_col     <- input$pca_hl_col %||% "#F59E0B"
    is_dark_bg <- identical(input[["pca_lay-bg_mode"]], "dark")
    txt_col    <- if (is_dark_bg) "#F8FAFC" else "#0F172A"
    
    p <- ggplot(scores, aes_m) +
      geom_point(size = pt_sz, alpha = pt_al) +
      labs(
        title = paste0(algo_lbl, " Score Projection", batch_tag),
        subtitle = paste0("n = ", nrow(scores), " samples | ", nrow(mat), " lipid/metabolite features"),
        x = xl, y = yl,
        color = if (is_continuous_col) "Injection Order" else col_var
      )
    
    if (isTRUE(input$pca_ellipse) && !is_continuous_col) {
      p <- tryCatch(p + stat_ellipse(aes(group = .data[[col_var]]), linetype = "dashed", linewidth = 0.75), error = function(e) p)
    }
    
    hl_s <- input$pca_highlight_samples %||% character(0)
    hl_df <- scores %>% filter(Custom_Sample_Name %in% hl_s)
    if (nrow(hl_df) > 0) {
      p <- p +
        geom_point(data = hl_df, aes(x = Comp1, y = Comp2), shape = 21, size = pt_sz + 3.8, stroke = 1.8, fill = NA, color = hl_col, inherit.aes = FALSE) +
        geom_label_repel(data = hl_df, aes(x = Comp1, y = Comp2, label = Custom_Sample_Name), size = lbl_fs + 0.5, fontface = "bold", color = "#0F172A", fill = "#FEF3C7", inherit.aes = FALSE)
    }
    
    if (isTRUE(input$pca_labels)) {
      non_hl <- scores %>% filter(!(Custom_Sample_Name %in% hl_s))
      if (nrow(non_hl) > 0) {
        p <- p + geom_text_repel(data = non_hl, aes(label = Custom_Sample_Name), size = lbl_fs, color = txt_col, show.legend = FALSE)
      }
    }
    
    if (is_continuous_col) {
      grad_opt <- input$pca_grad_palette %||% "viridis"
      if (identical(grad_opt, "byr")) {
        p <- p + scale_color_gradientn(colors = c("#1D4ED8", "#FACC15", "#BE123C"))
      } else {
        p <- p + scale_color_viridis_c(option = grad_opt)
      }
    } else if (identical(pal_choice, "Viridis")) {
      p <- p + scale_color_viridis_d()
    } else if (identical(pal_choice, "Okabe-Ito")) {
      okabe_cols <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
      p <- p + scale_color_manual(values = rep(okabe_cols, length.out = nlevels(scores[[col_var]])))
    } else {
      p <- p + scale_color_brewer(palette = pal_choice)
    }
    
    apply_ggplot_layout(p, input, "pca_lay")
  })
  
  output$pca_plot <- renderPlot({
    tryCatch(
      print(pca_plot_obj()),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
      }
    )
  }, bg = "transparent")
  plotExportServer("export_pca", pca_plot_obj, "shinyMZParseR_PCA_PLSDA_Plot",
                   bg_reactive = reactive(resolve_bg_color(input, "pca_lay")))
  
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
    
    list(
      smeta   = bio_s,
      mat     = am$mat[, bio_s$Custom_Sample_Name, drop = FALSE],
      raw_mat = am$raw_mat[, bio_s$Custom_Sample_Name, drop = FALSE]
    )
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
      
      strat_lbl <- if ((input$stat_contrast_mode %||% "") == "CUSTOM_COMBO") {
        paste(input$stat_combo_cols, collapse = " x ")
      } else {
        input$stat_contrast_mode %||% "Assigned_Group"
      }
      
      rv$stats_results <- fd$meta %>%
        mutate(
          Stratified_By = strat_lbl,
          Comparison    = sprintf("%s vs %s", input$grp_case, input$grp_ctrl),
          Log2_FC       = round(log2fc, 4),
          Fold_Change   = round(2^log2fc, 3),
          p_value       = pvals,
          FDR           = padj,
          Status        = case_when(
            FDR < input$p_cutoff & Log2_FC >= input$fc_cutoff  ~ "Upregulated",
            FDR < input$p_cutoff & Log2_FC <= -input$fc_cutoff ~ "Downregulated",
            TRUE ~ "Not Significant"
          )
        ) %>%
        arrange(FDR, p_value)
      
      top_hits <- head(rv$stats_results$Metabolite_Name, 6)
      if (length(top_hits) > 0) {
        updateSelectizeInput(session, "rep_features", choices = unique(fd$meta$Metabolite_Name), selected = top_hits, server = TRUE)
      }
    })
    showNotification(sprintf("Completed (%s): %s vs %s (%d significant features).", input$stat_contrast_mode, input$grp_case, input$grp_ctrl, sum(rv$stats_results$Status != "Not Significant")), type = "message")
  })
  
  # ============================================================================
  # SHARED HELPER FOR IN-PLOT SIGNIFICANCE BADGES
  # ============================================================================
  format_stat_badge <- function(padj, disp_mode) {
    stars <- case_when(
      is.na(padj)  ~ "ns",
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ "ns"
    )
    p_str <- ifelse(is.na(padj), "NA", ifelse(padj < 0.001, sprintf("p=%.2e", padj), sprintf("p=%.3f", padj)))
    if (disp_mode == "stars") stars
    else if (disp_mode == "pval") p_str
    else sprintf("%s (%s)", stars, p_str)
  }
  
  # ============================================================================
  # PAGE 4 PLOT 1: VOLCANO PLOT
  # ============================================================================
  volcano_plot_obj <- reactive({
    req(rv$stats_results)
    df <- rv$stats_results %>% mutate(negLog10P = -log10(pmax(FDR, 1e-300)))
    
    hl_feats <- input$volc_highlight_feats %||% character(0)
    top_lbl <- df %>%
      filter(Status != "Not Significant", !(Metabolite_Name %in% hl_feats)) %>%
      slice_head(n = input$volc_top_n %||% 15)
    hl_df <- df %>% filter(Metabolite_Name %in% hl_feats)
    
    col_up     <- input$volc_col_up %||% "#BE123C"
    col_down   <- input$volc_col_down %||% "#1D4ED8"
    col_ns     <- input$volc_col_ns %||% "#94A3B8"
    col_hl     <- input$volc_col_hl %||% "#FBBF24"
    pt_sz      <- input$volc_pt_size %||% 2.8
    pt_al      <- input$volc_pt_alpha %||% 0.85
    lbl_fs     <- input$volc_lbl_font %||% 3.5
    is_dark_bg <- identical(input[["volc_lay-bg_mode"]], "dark")
    txt_col    <- if (is_dark_bg) "#F8FAFC" else "#0F172A"
    
    p <- ggplot(df, aes(x = Log2_FC, y = negLog10P, color = Status)) +
      geom_point(alpha = pt_al, size = pt_sz) +
      scale_color_manual(values = c("Upregulated" = col_up, "Downregulated" = col_down, "Not Significant" = col_ns)) +
      geom_text_repel(data = top_lbl, aes(label = Metabolite_Name), size = lbl_fs, color = txt_col, max.overlaps = 25, show.legend = FALSE) +
      labs(
        title = sprintf("Differential Analysis (%s): %s vs %s", input$study_tissue, input$grp_case, input$grp_ctrl),
        subtitle = sprintf("FDR < %.3g & |Log2FC| >= %.2f", input$p_cutoff, input$fc_cutoff),
        x = sprintf("Log2 Fold Change Peak Area (%s / %s)", input$grp_case, input$grp_ctrl),
        y = sprintf("-Log10 Adjusted P-value (%s)", input$pval_adj)
      )
    
    if (isTRUE(input$volc_show_cutoffs)) {
      p <- p +
        geom_vline(xintercept = c(-input$fc_cutoff, input$fc_cutoff), linetype = "dashed", color = "#64748B") +
        geom_hline(yintercept = -log10(input$p_cutoff), linetype = "dashed", color = "#64748B")
    }
    
    if (nrow(hl_df) > 0) {
      p <- p +
        geom_point(data = hl_df, aes(x = Log2_FC, y = negLog10P), shape = 21, size = pt_sz + 3.4, stroke = 1.7, fill = col_hl, color = "#0F172A", inherit.aes = FALSE)
      if (isTRUE(input$volc_box_labels)) {
        p <- p + geom_label_repel(data = hl_df, aes(x = Log2_FC, y = negLog10P, label = Metabolite_Name), size = lbl_fs + 0.5, fontface = "bold", color = "#0F172A", fill = "#FEF3C7", max.overlaps = 50, inherit.aes = FALSE)
      } else {
        p <- p + geom_text_repel(data = hl_df, aes(x = Log2_FC, y = negLog10P, label = Metabolite_Name), size = lbl_fs + 0.5, fontface = "bold", color = txt_col, max.overlaps = 50, inherit.aes = FALSE)
      }
    }
    apply_ggplot_layout(p, input, "volc_lay")
  })
  output$volcano_plot <- renderPlot({
    tryCatch(
      print(volcano_plot_obj()),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
      }
    )
  }, bg = "transparent")
  plotExportServer("export_volcano", volcano_plot_obj, "shinyMZParseR_Volcano_Plot",
                   bg_reactive = reactive(resolve_bg_color(input, "volc_lay")))
  
  # ============================================================================
  # PAGE 4 TAB 2: LIPID / METABOLITE CLASS AGGREGATION & FACETED REPLICATE PLOTS
  # ============================================================================
  class_analysis_res <- reactive({
    fd <- filtered_data()
    sc <- stats_filtered_cohort()
    req(input$grp_case, input$grp_ctrl)
    
    lvl_col <- input$cls_level %||% "Chemical_Class"
    meta <- fd$meta
    if (!(lvl_col %in% colnames(meta))) {
      cls_tbl <- classify_chemical_feature(meta$Metabolite_Name)
      meta <- bind_cols(meta, cls_tbl)
    }
    
    if (isTRUE(input$cls_exclude_unk)) {
      meta <- meta %>% filter(!(Chemical_Class %in% c("Unidentified / Unknown", "Unknown")))
    }
    req(nrow(meta) > 0)
    
    bio_s <- sc$smeta
    raw_sub <- sc$raw_mat[meta$Feature_ID, bio_s$Custom_Sample_Name, drop = FALSE]
    classes <- unique(meta[[lvl_col]])
    agg_fun <- input$cls_agg_fun %||% "sum"
    
    cls_raw_mat <- sapply(classes, function(cl) {
      fids <- meta$Feature_ID[meta[[lvl_col]] == cl]
      sub_m <- raw_sub[fids, , drop = FALSE]
      if (agg_fun == "mean") colMeans(sub_m, na.rm = TRUE)
      else if (agg_fun == "median") apply(sub_m, 2, median, na.rm = TRUE)
      else colSums(sub_m, na.rm = TRUE)
    })
    if (!is.matrix(cls_raw_mat)) cls_raw_mat <- matrix(cls_raw_mat, nrow = nrow(bio_s))
    cls_raw_mat <- t(cls_raw_mat)
    rownames(cls_raw_mat) <- classes
    colnames(cls_raw_mat) <- bio_s$Custom_Sample_Name
    
    cls_log2_mat  <- log2(pmax(cls_raw_mat, 1e-6))
    cls_log10_mat <- log10(pmax(cls_raw_mat, 1e-6))
    
    g1 <- which(bio_s$Contrast_Stratum == input$grp_case)
    g2 <- which(bio_s$Contrast_Stratum == input$grp_ctrl)
    
    stat_rows <- lapply(classes, function(cl) {
      n_feat <- sum(meta[[lvl_col]] == cl)
      v1 <- cls_log2_mat[cl, g1]
      v2 <- cls_log2_mat[cl, g2]
      l2fc <- mean(v1, na.rm = TRUE) - mean(v2, na.rm = TRUE)
      pval <- if (length(g1) >= 2 && length(g2) >= 2) {
        tryCatch({
          if ((input$stat_test %||% "ttest") == "wilcox") wilcox.test(v1, v2)$p.value
          else t.test(v1, v2)$p.value
        }, error = function(e) 1.0)
      } else NA_real_
      
      tibble(
        Class_Group   = cl,
        Feature_Count = n_feat,
        Comparison    = sprintf("%s vs %s", input$grp_case, input$grp_ctrl),
        Log2_FC       = round(l2fc, 4),
        Fold_Change   = round(2^l2fc, 3),
        p_value       = ifelse(is.na(pval), 1.0, pval)
      )
    }) %>% bind_rows() %>%
      mutate(
        FDR = p.adjust(p_value, method = input$pval_adj %||% "BH"),
        Sig_Label = case_when(FDR < 0.001 ~ "***", FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ "")
      ) %>%
      arrange(FDR, desc(abs(Log2_FC)))
    
    list(
      stats     = stat_rows,
      log2_mat  = cls_log2_mat,
      log10_mat = cls_log10_mat,
      raw_mat   = cls_raw_mat,
      smeta     = bio_s,
      meta      = meta
    )
  })
  
  observe({
    ca <- tryCatch(class_analysis_res(), error = function(e) NULL)
    req(ca)
    all_cls <- ca$stats$Class_Group
    cur_sel <- isolate(input$cls_selected_classes)
    valid_sel <- intersect(cur_sel %||% character(0), all_cls)
    if (length(valid_sel) == 0 && length(all_cls) > 0) {
      valid_sel <- head(all_cls, min(6, length(all_cls)))
    }
    updateSelectizeInput(session, "cls_selected_classes", choices = all_cls, selected = valid_sel, server = TRUE)
  })
  
  class_group_plot_obj <- reactive({
    ca <- class_analysis_res()
    st <- ca$stats
    ptype <- input$cls_plot_type %||% "rep_facet"
    pt_sz <- input$cls_pt_size %||% 3.4
    x_ang <- input$cls_x_angle %||% 30
    pal_choice <- input$cls_palette %||% "Set1"
    is_dark_bg <- identical(input[["cls_lay-bg_mode"]], "dark")
    txt_col <- if (is_dark_bg) "#F8FAFC" else "#0F172A"
    brk_col <- if (is_dark_bg) "#CBD5E1" else "#334155"
    
    # --------------------------------------------------------------------------
    # MODE 1: FACETED REPLICATES + BOXPLOT/BAR + SIGNIFICANCE BRACKETS (Default)
    # --------------------------------------------------------------------------
    if (ptype == "rep_facet") {
      sel_cls <- input$cls_selected_classes %||% head(st$Class_Group, min(6, nrow(st)))
      sel_cls <- intersect(sel_cls, rownames(ca$log2_mat))
      if (length(sel_cls) == 0) {
        return(ggplot() + annotate("text", x = 0, y = 0, label = "Select one or more lipid / metabolite classes to display.", size = 4.8, color = "#475569") + theme_void())
      }
      
      scale_mode <- input$cls_scale_mode %||% "log2"
      src_mat <- switch(scale_mode, "log10" = ca$log10_mat, "raw" = ca$raw_mat, ca$log2_mat)
      y_lbl <- switch(
        scale_mode,
        "log10" = sprintf("Log10 Class %s Peak Area", tools::toTitleCase(input$cls_agg_fun %||% "sum")),
        "raw"   = sprintf("Raw Class %s Peak Area", tools::toTitleCase(input$cls_agg_fun %||% "sum")),
        sprintf("Log2 Class %s Peak Area", tools::toTitleCase(input$cls_agg_fun %||% "sum"))
      )
      
      bio_s <- ca$smeta
      cnt_lookup <- setNames(st$Feature_Count, st$Class_Group)
      panel_labels <- setNames(sprintf("%s (n=%d)", sel_cls, cnt_lookup[sel_cls]), sel_cls)
      
      long_df <- lapply(sel_cls, function(cl) {
        tibble(
          Class_Panel        = factor(panel_labels[[cl]], levels = unname(panel_labels)),
          Custom_Sample_Name = bio_s$Custom_Sample_Name,
          Group              = factor(bio_s$Contrast_Stratum),
          Peak_Area          = as.numeric(src_mat[cl, bio_s$Custom_Sample_Name])
        )
      }) %>% bind_rows() %>% filter(!is.na(Peak_Area))
      
      req(nrow(long_df) > 0)
      
      summary_df <- long_df %>%
        group_by(Class_Panel, Group) %>%
        summarise(
          n    = n(),
          Mean = mean(Peak_Area, na.rm = TRUE),
          SD   = ifelse(n() > 1, sd(Peak_Area, na.rm = TRUE), 0),
          SEM  = ifelse(n() > 1, sd(Peak_Area, na.rm = TRUE) / sqrt(n()), 0),
          .groups = "drop"
        )
      
      geom_style <- input$cls_geom_style %||% "boxplot"
      n_cols     <- max(1L, as.integer(input$cls_facet_ncol %||% 3))
      use_raw    <- identical(scale_mode, "raw")
      
      p <- ggplot(long_df, aes(x = Group, y = Peak_Area, color = Group, fill = Group))
      
      if (geom_style %in% c("bar_sd", "bar_sem")) {
        summary_df <- summary_df %>%
          mutate(
            err  = if (geom_style == "bar_sd") SD else SEM,
            ymin = if (use_raw) pmax(0, Mean - err) else Mean - err,
            ymax = Mean + err
          )
        p <- p +
          geom_col(data = summary_df, aes(x = Group, y = Mean, fill = Group), alpha = 0.25, width = 0.58, linewidth = 0.7) +
          geom_errorbar(data = summary_df, aes(x = Group, y = Mean, ymin = ymin, ymax = ymax, color = Group), width = 0.22, linewidth = 0.75)
      } else if (geom_style == "boxplot") {
        p <- p +
          geom_boxplot(alpha = 0.22, width = 0.52, outlier.shape = NA, linewidth = 0.7)
      } else {
        p <- p +
          geom_crossbar(data = summary_df, aes(x = Group, y = Mean, ymin = Mean, ymax = Mean, color = Group), width = 0.48, linewidth = 0.8)
      }
      
      p <- p +
        geom_jitter(width = 0.16, height = 0, size = pt_sz, alpha = 0.92, shape = 21, color = txt_col, stroke = 0.6) +
        facet_wrap(~ Class_Panel, scales = if (isTRUE(input$cls_free_y)) "free_y" else "fixed", ncol = n_cols) +
        labs(
          title = sprintf("Replicate Class Pool Distribution Across %s", input$stat_contrast_mode %||% "Groups"),
          subtitle = sprintf("Individual replicates shown (n = %d samples across %d groups | %s aggregation)", nrow(bio_s), nlevels(long_df$Group), input$cls_agg_fun %||% "sum"),
          x = NULL,
          y = y_lbl
        )
      
      if (isTRUE(input$cls_show_stats) && nlevels(long_df$Group) >= 2) {
        stat_meth <- input$cls_stat_method %||% "ttest"
        disp_mode <- input$cls_stat_display %||% "stars"
        only_sig  <- isTRUE(input$cls_only_sig)
        grp_lvls  <- levels(long_df$Group)
        
        y_ranges <- long_df %>%
          group_by(Class_Panel) %>%
          summarise(
            y_min = min(Peak_Area, na.rm = TRUE),
            y_max = max(Peak_Area, na.rm = TRUE),
            .groups = "drop"
          ) %>%
          left_join(
            summary_df %>% group_by(Class_Panel) %>% summarise(err_max = max(Mean + SD, na.rm = TRUE), .groups = "drop"),
            by = "Class_Panel"
          ) %>%
          mutate(
            top_y = pmax(y_max, err_max, na.rm = TRUE),
            span  = pmax(top_y - y_min, abs(top_y) * 0.15, 1e-6)
          )
        
        if (stat_meth %in% c("anova", "kruskal")) {
          global_rows <- lapply(levels(long_df$Class_Panel), function(cp) {
            sub_d <- long_df %>% filter(Class_Panel == cp)
            pval <- tryCatch({
              if (stat_meth == "anova") summary(aov(Peak_Area ~ Group, data = sub_d))[[1]][["Pr(>F)"]][1]
              else kruskal.test(Peak_Area ~ Group, data = sub_d)$p.value
            }, error = function(e) NA_real_)
            tibble(Class_Panel = factor(cp, levels = unname(panel_labels)), p_raw = pval)
          }) %>% bind_rows() %>%
            mutate(p_adj = p.adjust(p_raw, method = input$pval_adj %||% "BH")) %>%
            left_join(y_ranges, by = "Class_Panel") %>%
            mutate(
              test_name = if (stat_meth == "anova") "ANOVA" else "Kruskal",
              label = paste0(test_name, ": ", format_stat_badge(p_adj, disp_mode)),
              y_pos = top_y + span * 0.12
            )
          
          if (only_sig) global_rows <- global_rows %>% filter(!is.na(p_adj) & p_adj < (input$p_cutoff %||% 0.05))
          if (nrow(global_rows) > 0) {
            p <- p +
              geom_text(
                data = global_rows,
                aes(x = (length(grp_lvls) + 1) / 2, y = y_pos, label = label),
                inherit.aes = FALSE, fontface = "bold", size = 3.4, color = txt_col
              ) +
              scale_y_continuous(expand = expansion(mult = c(0.06, 0.22)))
          }
        } else {
          pairs_idx <- combn(seq_along(grp_lvls), 2, simplify = FALSE)
          if (length(pairs_idx) > 6) pairs_idx <- head(pairs_idx, 6)
          
          pw_list <- list()
          for (cp in levels(long_df$Class_Panel)) {
            sub_d <- long_df %>% filter(Class_Panel == cp)
            for (pr in pairs_idx) {
              g_a <- grp_lvls[pr[1]]; g_b <- grp_lvls[pr[2]]
              va <- sub_d$Peak_Area[sub_d$Group == g_a]
              vb <- sub_d$Peak_Area[sub_d$Group == g_b]
              pval <- if (length(va) >= 2 && length(vb) >= 2) {
                tryCatch({
                  if (stat_meth == "ttest") t.test(va, vb)$p.value else wilcox.test(va, vb)$p.value
                }, error = function(e) NA_real_)
              } else NA_real_
              pw_list[[length(pw_list) + 1]] <- tibble(
                Class_Panel = factor(cp, levels = unname(panel_labels)),
                x1 = pr[1], x2 = pr[2], xmid = (pr[1] + pr[2]) / 2,
                p_raw = pval
              )
            }
          }
          pw_df <- bind_rows(pw_list) %>%
            group_by(Class_Panel) %>%
            mutate(p_adj = p.adjust(p_raw, method = input$pval_adj %||% "BH")) %>%
            ungroup()
          
          if (only_sig) pw_df <- pw_df %>% filter(!is.na(p_adj) & p_adj < (input$p_cutoff %||% 0.05))
          
          if (nrow(pw_df) > 0) {
            pw_df <- pw_df %>%
              left_join(y_ranges, by = "Class_Panel") %>%
              group_by(Class_Panel) %>%
              mutate(
                step_idx = row_number(),
                y_bar    = top_y + span * (0.09 + 0.14 * (step_idx - 1)),
                y_tick   = y_bar - span * 0.03,
                y_lbl    = y_bar + span * 0.035,
                label    = format_stat_badge(p_adj, disp_mode)
              ) %>%
              ungroup()
            
            max_tiers <- max(pw_df$step_idx, na.rm = TRUE)
            p <- p +
              geom_segment(data = pw_df, aes(x = x1, xend = x2, y = y_bar, yend = y_bar), inherit.aes = FALSE, color = brk_col, linewidth = 0.55) +
              geom_segment(data = pw_df, aes(x = x1, xend = x1, y = y_tick, yend = y_bar), inherit.aes = FALSE, color = brk_col, linewidth = 0.55) +
              geom_segment(data = pw_df, aes(x = x2, xend = x2, y = y_tick, yend = y_bar), inherit.aes = FALSE, color = brk_col, linewidth = 0.55) +
              geom_text(data = pw_df, aes(x = xmid, y = y_lbl, label = label), inherit.aes = FALSE, fontface = "bold", size = 3.2, color = txt_col) +
              scale_y_continuous(expand = expansion(mult = c(0.06, 0.12 + 0.13 * max_tiers)))
          }
        }
      }
      
      if (isTRUE(input$cls_show_labels)) {
        p <- p + geom_text_repel(aes(label = Custom_Sample_Name), size = 2.8, color = txt_col, max.overlaps = 30, show.legend = FALSE)
      }
      
      if (identical(pal_choice, "Viridis")) {
        p <- p + scale_color_viridis_d() + scale_fill_viridis_d()
      } else if (identical(pal_choice, "Okabe-Ito")) {
        okabe_cols <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
        vals <- rep(okabe_cols, length.out = nlevels(long_df$Group))
        p <- p + scale_color_manual(values = vals) + scale_fill_manual(values = vals)
      } else {
        p <- p + scale_color_brewer(palette = pal_choice) + scale_fill_brewer(palette = pal_choice)
      }
      return(apply_ggplot_layout(p, input, "cls_lay", x_angle = x_ang))
    }
    
    # --------------------------------------------------------------------------
    # MODE 2: CLASS LOG2FC DOT & RANGE PLOT
    # --------------------------------------------------------------------------
    if (ptype == "fc_forest") {
      df_p <- st %>%
        mutate(
          Direction = case_when(
            FDR < (input$p_cutoff %||% 0.05) & Log2_FC > 0 ~ "Enriched (Sig.)",
            FDR < (input$p_cutoff %||% 0.05) & Log2_FC < 0 ~ "Depleted (Sig.)",
            TRUE ~ "Not Significant"
          ),
          Class_Display = sprintf("%s (n=%d) %s", Class_Group, Feature_Count, Sig_Label)
        ) %>%
        arrange(Log2_FC) %>%
        mutate(Class_Display = factor(Class_Display, levels = Class_Display))
      
      p <- ggplot(df_p, aes(x = Log2_FC, y = Class_Display, color = Direction)) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.7) +
        geom_segment(aes(x = 0, xend = Log2_FC, y = Class_Display, yend = Class_Display), linewidth = 1.1, alpha = 0.75) +
        geom_point(aes(size = Feature_Count), alpha = 0.95) +
        scale_color_manual(values = c("Enriched (Sig.)" = "#BE123C", "Depleted (Sig.)" = "#1D4ED8", "Not Significant" = "#94A3B8")) +
        scale_size_continuous(range = c(pt_sz * 0.8, pt_sz * 2.1), name = "Features in Class") +
        labs(
          title = sprintf("Lipid / Metabolite Class Shifts: %s vs %s", input$grp_case, input$grp_ctrl),
          subtitle = sprintf("Aggregated via %s peak area | * FDR < 0.05, ** < 0.01, *** < 0.001", input$cls_agg_fun),
          x = sprintf("Class Log2 Fold Change (%s / %s)", input$grp_case, input$grp_ctrl),
          y = NULL
        )
      return(apply_ggplot_layout(p, input, "cls_lay"))
    }
    
    # --------------------------------------------------------------------------
    # MODE 3: DIFFERENTIAL HIT COMPOSITION (UP / DOWN STACKED BAR)
    # --------------------------------------------------------------------------
    req(rv$stats_results)
    lvl_col <- input$cls_level %||% "Chemical_Class"
    df_hits <- rv$stats_results
    if (!(lvl_col %in% colnames(df_hits))) {
      df_hits <- bind_cols(df_hits, classify_chemical_feature(df_hits$Metabolite_Name))
    }
    if (isTRUE(input$cls_exclude_unk)) {
      df_hits <- df_hits %>% filter(!(Chemical_Class %in% c("Unidentified / Unknown", "Unknown")))
    }
    comp_df <- df_hits %>%
      count(Class_Group = .data[[lvl_col]], Status) %>%
      group_by(Class_Group) %>%
      mutate(Total = sum(n)) %>%
      ungroup() %>%
      arrange(Total) %>%
      mutate(Class_Group = factor(Class_Group, levels = unique(Class_Group)))
    
    p <- ggplot(comp_df, aes(x = n, y = Class_Group, fill = Status)) +
      geom_col(width = 0.72, alpha = 0.9) +
      scale_fill_manual(values = c("Upregulated" = "#BE123C", "Downregulated" = "#1D4ED8", "Not Significant" = "#CBD5E1")) +
      labs(
        title = sprintf("Differential Feature Breakdown by Class (%s vs %s)", input$grp_case, input$grp_ctrl),
        subtitle = sprintf("Count of Upregulated / Downregulated features at FDR < %.3g & |Log2FC| >= %.2f", input$p_cutoff, input$fc_cutoff),
        x = "Number of Features",
        y = NULL
      )
    apply_ggplot_layout(p, input, "cls_lay")
  })
  
  output$class_group_plot <- renderPlot({
    tryCatch(print(class_group_plot_obj()), error = function(e) {
      plot.new(); text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
    })
  }, bg = "transparent")
  
  plotExportServer("export_class_plot", class_group_plot_obj, "shinyMZParseR_Class_Group_Plot",
                   bg_reactive = reactive(resolve_bg_color(input, "cls_lay")))
  
  output$class_stats_dt <- renderDT({
    ca <- class_analysis_res()
    datatable(ca$stats, options = list(pageLength = 12, scrollX = TRUE), rownames = FALSE) %>%
      formatSignif(columns = c("p_value", "FDR"), digits = 3)
  })
  
  output$download_class_stats_csv <- downloadHandler(
    filename = function() paste0("shinyMZParseR_Class_Stats_", Sys.Date(), ".csv"),
    content = function(file) write.csv(class_analysis_res()$stats, file, row.names = FALSE)
  )
  
  # ============================================================================
  # PAGE 4 PLOT 3: GROUP REPLICATES & IN-PLOT STATISTICAL SIGNIFICANCE
  # ============================================================================
  group_rep_plot_obj <- reactive({
    fd <- filtered_data()
    sc <- stats_filtered_cohort()
    sel_mets <- input$rep_features %||% character(0)
    if (length(sel_mets) == 0) {
      return(ggplot() + annotate("text", x = 0, y = 0, label = "Select one or more metabolites below to view replicate peak areas across groups.", size = 4.8, color = "#475569") + theme_void())
    }
    
    sub_meta <- fd$meta %>% filter(Metabolite_Name %in% sel_mets)
    req(nrow(sub_meta) > 0)
    
    use_raw <- identical(input$rep_scale_mode %||% "norm", "raw")
    src_mat <- if (use_raw) sc$raw_mat else sc$mat
    bio_s   <- sc$smeta
    
    long_df <- lapply(seq_len(nrow(sub_meta)), function(i) {
      fid <- sub_meta$Feature_ID[i]
      mnm <- sub_meta$Metabolite_Name[i]
      tibble(
        Metabolite_Name    = factor(mnm, levels = sel_mets),
        Custom_Sample_Name = bio_s$Custom_Sample_Name,
        Group              = factor(bio_s$Contrast_Stratum),
        Peak_Area          = as.numeric(src_mat[fid, bio_s$Custom_Sample_Name])
      )
    }) %>% bind_rows() %>% filter(!is.na(Peak_Area))
    
    req(nrow(long_df) > 0)
    
    summary_df <- long_df %>%
      group_by(Metabolite_Name, Group) %>%
      summarise(
        n    = n(),
        Mean = mean(Peak_Area, na.rm = TRUE),
        SD   = ifelse(n() > 1, sd(Peak_Area, na.rm = TRUE), 0),
        SEM  = ifelse(n() > 1, sd(Peak_Area, na.rm = TRUE) / sqrt(n()), 0),
        .groups = "drop"
      )
    
    geom_style <- input$rep_geom_style %||% "bar_sd"
    pt_sz      <- input$rep_pt_size %||% 3.4
    pal_choice <- input$rep_palette %||% "Set1"
    n_cols     <- max(1L, as.integer(input$rep_facet_ncol %||% 3))
    x_ang      <- input$rep_x_angle %||% 30
    is_dark_bg <- identical(input[["rep_lay-bg_mode"]], "dark")
    txt_col    <- if (is_dark_bg) "#F8FAFC" else "#0F172A"
    brk_col    <- if (is_dark_bg) "#CBD5E1" else "#334155"
    
    y_lbl <- if (use_raw) {
      "Raw Peak Area"
    } else {
      t_lbl <- switch(input$transform_method %||% "log2", "log2" = "Log2", "log10" = "Log10", "Raw")
      n_lbl <- switch(input$norm_method %||% "median", "median" = "Median-Normalized", "tic" = "TIC-Normalized", "quantile" = "Quantile-Normalized", "Unnormalized")
      sprintf("%s %s Peak Area", t_lbl, n_lbl)
    }
    
    p <- ggplot(long_df, aes(x = Group, y = Peak_Area, color = Group, fill = Group))
    
    if (geom_style %in% c("bar_sd", "bar_sem")) {
      summary_df <- summary_df %>%
        mutate(
          err  = if (geom_style == "bar_sd") SD else SEM,
          ymin = if (use_raw) pmax(0, Mean - err) else Mean - err,
          ymax = Mean + err
        )
      p <- p +
        geom_col(data = summary_df, aes(x = Group, y = Mean, fill = Group), alpha = 0.25, width = 0.58, linewidth = 0.7) +
        geom_errorbar(data = summary_df, aes(x = Group, y = Mean, ymin = ymin, ymax = ymax, color = Group), width = 0.22, linewidth = 0.75)
    } else if (geom_style == "boxplot") {
      p <- p +
        geom_boxplot(alpha = 0.22, width = 0.52, outlier.shape = NA, linewidth = 0.7)
    } else {
      p <- p +
        geom_crossbar(data = summary_df, aes(x = Group, y = Mean, ymin = Mean, ymax = Mean, color = Group), width = 0.48, linewidth = 0.8)
    }
    
    p <- p +
      geom_jitter(width = 0.16, height = 0, size = pt_sz, alpha = 0.92, shape = 21, color = txt_col, stroke = 0.6) +
      facet_wrap(~ Metabolite_Name, scales = if (isTRUE(input$rep_free_y)) "free_y" else "fixed", ncol = n_cols) +
      labs(
        title = sprintf("Replicate Peak Area Distribution Across %s", input$stat_contrast_mode %||% "Groups"),
        subtitle = sprintf("Individual replicates shown (n = %d samples across %d groups)", nrow(bio_s), nlevels(long_df$Group)),
        x = NULL,
        y = y_lbl
      )
    
    if (isTRUE(input$rep_show_stats) && nlevels(long_df$Group) >= 2) {
      stat_meth <- input$rep_stat_method %||% "ttest"
      disp_mode <- input$rep_stat_display %||% "stars"
      only_sig  <- isTRUE(input$rep_only_sig)
      grp_lvls  <- levels(long_df$Group)
      
      y_ranges <- long_df %>%
        group_by(Metabolite_Name) %>%
        summarise(
          y_min = min(Peak_Area, na.rm = TRUE),
          y_max = max(Peak_Area, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        left_join(
          summary_df %>% group_by(Metabolite_Name) %>% summarise(err_max = max(Mean + SD, na.rm = TRUE), .groups = "drop"),
          by = "Metabolite_Name"
        ) %>%
        mutate(
          top_y = pmax(y_max, err_max, na.rm = TRUE),
          span  = pmax(top_y - y_min, abs(top_y) * 0.15, 1e-6)
        )
      
      if (stat_meth %in% c("anova", "kruskal")) {
        global_rows <- lapply(levels(long_df$Metabolite_Name), function(mnm) {
          sub_d <- long_df %>% filter(Metabolite_Name == mnm)
          pval <- tryCatch({
            if (stat_meth == "anova") summary(aov(Peak_Area ~ Group, data = sub_d))[[1]][["Pr(>F)"]][1]
            else kruskal.test(Peak_Area ~ Group, data = sub_d)$p.value
          }, error = function(e) NA_real_)
          tibble(Metabolite_Name = factor(mnm, levels = sel_mets), p_raw = pval)
        }) %>% bind_rows() %>%
          mutate(p_adj = p.adjust(p_raw, method = input$pval_adj %||% "BH")) %>%
          left_join(y_ranges, by = "Metabolite_Name") %>%
          mutate(
            test_name = if (stat_meth == "anova") "ANOVA" else "Kruskal",
            label = paste0(test_name, ": ", format_stat_badge(p_adj, disp_mode)),
            y_pos = top_y + span * 0.12
          )
        
        if (only_sig) global_rows <- global_rows %>% filter(!is.na(p_adj) & p_adj < (input$p_cutoff %||% 0.05))
        if (nrow(global_rows) > 0) {
          p <- p +
            geom_text(
              data = global_rows,
              aes(x = (length(grp_lvls) + 1) / 2, y = y_pos, label = label),
              inherit.aes = FALSE, fontface = "bold", size = 3.4, color = txt_col
            ) +
            scale_y_continuous(expand = expansion(mult = c(0.06, 0.22)))
        }
      } else {
        pairs_idx <- combn(seq_along(grp_lvls), 2, simplify = FALSE)
        if (length(pairs_idx) > 6) pairs_idx <- head(pairs_idx, 6)
        
        pw_list <- list()
        for (mnm in levels(long_df$Metabolite_Name)) {
          sub_d <- long_df %>% filter(Metabolite_Name == mnm)
          for (pr in pairs_idx) {
            g_a <- grp_lvls[pr[1]]; g_b <- grp_lvls[pr[2]]
            va <- sub_d$Peak_Area[sub_d$Group == g_a]
            vb <- sub_d$Peak_Area[sub_d$Group == g_b]
            pval <- if (length(va) >= 2 && length(vb) >= 2) {
              tryCatch({
                if (stat_meth == "ttest") t.test(va, vb)$p.value else wilcox.test(va, vb)$p.value
              }, error = function(e) NA_real_)
            } else NA_real_
            pw_list[[length(pw_list) + 1]] <- tibble(
              Metabolite_Name = factor(mnm, levels = sel_mets),
              x1 = pr[1], x2 = pr[2], xmid = (pr[1] + pr[2]) / 2,
              p_raw = pval
            )
          }
        }
        pw_df <- bind_rows(pw_list) %>%
          group_by(Metabolite_Name) %>%
          mutate(p_adj = p.adjust(p_raw, method = input$pval_adj %||% "BH")) %>%
          ungroup()
        
        if (only_sig) pw_df <- pw_df %>% filter(!is.na(p_adj) & p_adj < (input$p_cutoff %||% 0.05))
        
        if (nrow(pw_df) > 0) {
          pw_df <- pw_df %>%
            left_join(y_ranges, by = "Metabolite_Name") %>%
            group_by(Metabolite_Name) %>%
            mutate(
              step_idx = row_number(),
              y_bar    = top_y + span * (0.09 + 0.14 * (step_idx - 1)),
              y_tick   = y_bar - span * 0.03,
              y_lbl    = y_bar + span * 0.035,
              label    = format_stat_badge(p_adj, disp_mode)
            ) %>%
            ungroup()
          
          max_tiers <- max(pw_df$step_idx, na.rm = TRUE)
          p <- p +
            geom_segment(data = pw_df, aes(x = x1, xend = x2, y = y_bar, yend = y_bar), inherit.aes = FALSE, color = brk_col, linewidth = 0.55) +
            geom_segment(data = pw_df, aes(x = x1, xend = x1, y = y_tick, yend = y_bar), inherit.aes = FALSE, color = brk_col, linewidth = 0.55) +
            geom_segment(data = pw_df, aes(x = x2, xend = x2, y = y_tick, yend = y_bar), inherit.aes = FALSE, color = brk_col, linewidth = 0.55) +
            geom_text(data = pw_df, aes(x = xmid, y = y_lbl, label = label), inherit.aes = FALSE, fontface = "bold", size = 3.2, color = txt_col) +
            scale_y_continuous(expand = expansion(mult = c(0.06, 0.12 + 0.13 * max_tiers)))
        }
      }
    }
    
    if (isTRUE(input$rep_show_labels)) {
      p <- p + geom_text_repel(aes(label = Custom_Sample_Name), size = 2.8, color = txt_col, max.overlaps = 30, show.legend = FALSE)
    }
    
    if (identical(pal_choice, "Viridis")) {
      p <- p + scale_color_viridis_d() + scale_fill_viridis_d()
    } else if (identical(pal_choice, "Okabe-Ito")) {
      okabe_cols <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
      vals <- rep(okabe_cols, length.out = nlevels(long_df$Group))
      p <- p + scale_color_manual(values = vals) + scale_fill_manual(values = vals)
    } else {
      p <- p + scale_color_brewer(palette = pal_choice) + scale_fill_brewer(palette = pal_choice)
    }
    apply_ggplot_layout(p, input, "rep_lay", x_angle = x_ang)
  })
  
  output$group_rep_plot <- renderPlot({
    tryCatch(
      print(group_rep_plot_obj()),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
      }
    )
  }, bg = "transparent")
  plotExportServer("export_group_rep", group_rep_plot_obj, "shinyMZParseR_Group_Replicates_Plot",
                   bg_reactive = reactive(resolve_bg_color(input, "rep_lay")))
  
  # ============================================================================
  # PAGE 4 PLOT 4: EXPRESSION HEATMAP
  # ============================================================================
  hm_resolved_bg <- reactive({
    switch(input$hm_bg_mode %||% "white", "transparent" = "transparent", "slate" = "#F8FAFC", "#FFFFFF")
  })
  
  heatmap_plot_obj <- reactive({
    req(rv$stats_results)
    df <- rv$stats_results
    sc <- stats_filtered_cohort()
    bio_s <- sc$smeta
    
    grp_col <- input$hm_group_by %||% "Assigned_Group"
    if (grp_col %in% colnames(bio_s)) {
      bio_s <- bio_s %>% arrange(.data[[grp_col]], Injection_Order)
    }
    
    hl_feats <- input$hm_highlight_feats %||% character(0)
    hl_ids   <- df$Feature_ID[df$Metabolite_Name %in% hl_feats]
    top_ids  <- unique(c(hl_ids, head(df$Feature_ID, input$heatmap_top_n %||% 30)))
    
    sub_mat <- sc$mat[top_ids, bio_s$Custom_Sample_Name, drop = FALSE]
    row_lbls <- df$Metabolite_Name[match(top_ids, df$Feature_ID)]
    row_lbls <- ifelse(row_lbls %in% hl_feats, paste0("★ ", row_lbls), row_lbls)
    rownames(sub_mat) <- row_lbls
    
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
    
    gaps_r <- if (length(hl_ids) > 0 && length(hl_ids) < nrow(sub_mat)) length(hl_ids) else NULL
    
    pal <- switch(
      input$hm_palette %||% "RdBu",
      "RdBu"    = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
      "viridis" = viridis::viridis(100),
      "plasma"  = viridis::plasma(100),
      "cividis" = viridis::cividis(100),
      "bwr"     = colorRampPalette(c("#1D4ED8", "#FFFFFF", "#BE123C"))(100),
      colorRampPalette(brewer.pal(9, "YlOrRd"))(100)
    )
    
    z_lim <- input$hm_z_clip %||% 2.5
    breaks_vec <- seq(-z_lim, z_lim, length.out = 101)
    
    title_txt <- if (nzchar(trimws(input$hm_custom_title %||% ""))) {
      trimws(input$hm_custom_title)
    } else {
      sprintf("Top %d Differential Features - Grouped by %s", nrow(sub_mat), grp_col)
    }
    
    pheatmap::pheatmap(
      sub_mat,
      scale = "row",
      color = pal,
      breaks = breaks_vec,
      annotation_col = ann_col,
      cluster_rows = is.null(gaps_r),
      cluster_cols = isTRUE(input$hm_cluster_cols) && is.null(gaps_c),
      gaps_col = gaps_c,
      gaps_row = gaps_r,
      main = title_txt,
      fontsize = input$hm_title_font %||% 13,
      fontsize_row = input$hm_row_font %||% 9.0,
      fontsize_col = input$hm_col_font %||% 9.0,
      fontsize_number = input$hm_num_font %||% 7.0,
      display_numbers = isTRUE(input$hm_show_numbers),
      number_format = "%.1f",
      angle_col = as.character(input$hm_col_angle %||% "45"),
      legend = isTRUE(input$hm_show_legend %||% TRUE),
      show_rownames = isTRUE(input$hm_show_rownames),
      show_colnames = isTRUE(input$hm_show_colnames),
      border_color = if (isTRUE(input$hm_show_borders)) "#CBD5E1" else NA,
      silent = TRUE
    )
  })
  output$heatmap_plot <- renderPlot({
    tryCatch({
      hm <- heatmap_plot_obj()
      grid::grid.newpage()
      if (hm_resolved_bg() != "transparent") {
        grid::grid.rect(gp = grid::gpar(fill = hm_resolved_bg(), col = NA))
      }
      grid::grid.draw(hm$gtable)
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
    })
  }, bg = "transparent")
  plotExportServer("export_heatmap", heatmap_plot_obj, "shinyMZParseR_Expression_Heatmap",
                   is_pheatmap = TRUE, bg_reactive = hm_resolved_bg)
  
  # ============================================================================
  # PAGE 4 PLOT 5: CORRELATION SCATTER
  # ============================================================================
  output$corr_feature_selectors <- renderUI({
    fd <- filtered_data()
    ch <- setNames(fd$meta$Feature_ID, fd$meta$Metabolite_Name)
    layout_columns(
      col_widths = c(6, 6),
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
    
    pt_sz      <- input$corr_pt_size %||% 3.8
    line_col   <- input$corr_line_col %||% "#0F172A"
    pal_choice <- input$corr_palette %||% "Set1"
    is_dark_bg <- identical(input[["corr_lay-bg_mode"]], "dark")
    txt_col    <- if (is_dark_bg) "#F8FAFC" else "#0F172A"
    
    p <- ggplot(df, aes(x = X, y = Y, color = Contrast_Stratum)) +
      geom_point(size = pt_sz, alpha = 0.9) +
      geom_smooth(aes(group = 1), method = "lm", se = isTRUE(input$corr_show_se), color = line_col, linetype = "dashed") +
      labs(
        title = sprintf("%s vs %s", nx, ny),
        subtitle = sprintf("%s r = %.3f (p = %.3g)", input$corr_method, ct$estimate, ct$p.value),
        x = paste(nx, "(Peak Area)"),
        y = paste(ny, "(Peak Area)")
      )
    
    if (identical(pal_choice, "Viridis")) {
      p <- p + scale_color_viridis_d()
    } else {
      p <- p + scale_color_brewer(palette = pal_choice)
    }
    
    hl_s <- input$corr_highlight_samples %||% character(0)
    hl_df <- df %>% filter(Custom_Sample_Name %in% hl_s)
    if (nrow(hl_df) > 0) {
      p <- p +
        geom_point(data = hl_df, aes(x = X, y = Y), shape = 21, size = pt_sz + 3.5, stroke = 1.7, fill = NA, color = "#F59E0B", inherit.aes = FALSE) +
        geom_label_repel(data = hl_df, aes(x = X, y = Y, label = Custom_Sample_Name), size = 3.6, fontface = "bold", color = "#0F172A", fill = "#FEF3C7", inherit.aes = FALSE)
    }
    if (isTRUE(input$corr_show_labels)) {
      non_hl <- df %>% filter(!(Custom_Sample_Name %in% hl_s))
      if (nrow(non_hl) > 0) p <- p + geom_text_repel(data = non_hl, aes(label = Custom_Sample_Name), size = 3.2, color = txt_col, show.legend = FALSE)
    }
    apply_ggplot_layout(p, input, "corr_lay")
  })
  output$corr_plot <- renderPlot({
    tryCatch(
      print(corr_plot_obj()),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
      }
    )
  }, bg = "transparent")
  plotExportServer("export_corr", corr_plot_obj, "shinyMZParseR_Correlation_Scatter",
                   bg_reactive = reactive(resolve_bg_color(input, "corr_lay")))
  
  output$feature_bar_plot <- renderPlotly({
    fd <- filtered_data()
    feat <- input$inspect_feature_select
    req(feat, feat %in% fd$meta$Metabolite_Name)
    fid <- fd$meta$Feature_ID[fd$meta$Metabolite_Name == feat][1]
    s_sub <- apply_dynamic_sample_filters(fd$smap, "stat_flt")
    vals <- as.numeric(fd$raw_mat[fid, s_sub$Custom_Sample_Name])
    grp_lbl <- paste(s_sub$Assigned_Group, s_sub$Sex, sep = " | ")
    
    bg_mode  <- input$insp_bg_mode %||% "transparent"
    is_dark  <- if (bg_mode == "transparent") is_dark_mode() else identical(bg_mode, "dark")
    fg_col   <- if (is_dark) "#F8FAFC" else "#0F172A"
    grid_col <- if (isTRUE(input$insp_show_grid %||% TRUE)) (if (is_dark) "#1E293B" else "#E2E8F0") else "rgba(0,0,0,0)"
    bg_hex   <- switch(bg_mode, "white" = "#FFFFFF", "dark" = "#0F172A", "rgba(0,0,0,0)")
    f_sz     <- input$insp_font_size %||% 12
    x_ang    <- input$insp_x_angle %||% -35
    
    t_txt <- if (nzchar(trimws(input$insp_title %||% ""))) trimws(input$insp_title) else sprintf("Raw Peak Area (%s): %s", input$study_tissue, feat)
    x_txt <- if (nzchar(trimws(input$insp_xlab %||% ""))) trimws(input$insp_xlab) else "Sample"
    y_txt <- if (nzchar(trimws(input$insp_ylab %||% ""))) trimws(input$insp_ylab) else "Peak Area"
    
    plot_ly(x = s_sub$Custom_Sample_Name, y = vals, color = grp_lbl, type = "bar") %>%
      layout(
        title = list(text = t_txt, font = list(size = f_sz * 1.15)),
        showlegend = isTRUE(input$insp_show_legend %||% TRUE),
        font = list(color = fg_col, size = f_sz),
        paper_bgcolor = bg_hex,
        plot_bgcolor = bg_hex,
        xaxis = list(title = x_txt, tickangle = x_ang, showgrid = FALSE),
        yaxis = list(title = y_txt, gridcolor = grid_col, showgrid = isTRUE(input$insp_show_grid %||% TRUE))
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
  
  # ============================================================================
  # PAGE 5: CONCURRENT MULTI-DATABASE KNOWLEDGE GRAPH MAPPING
  # ============================================================================
  observeEvent(input$run_multiomics_btn, {
    if (!check_api_connectivity()) {
      rv$table1 <- tibble(); rv$table2 <- tibble(); rv$table3 <- tibble()
      showNotification("Offline or external APIs unreachable: Check internet connection.", type = "error", duration = 10)
      return()
    }
    
    fd <- filtered_data()
    pinned <- input$manual_target_features
    if (!is.null(rv$stats_results) && nrow(rv$stats_results) > 0) {
      sig_df <- rv$stats_results %>% filter(Status != "Not Significant", !is.na(RawName))
      if (nrow(sig_df) == 0) sig_df <- rv$stats_results %>% filter(!is.na(RawName))
      target_df <- bind_rows(fd$meta %>% filter(Metabolite_Name %in% pinned), sig_df) %>%
        distinct(Feature_ID, .keep_all = TRUE) %>%
        slice_head(n = input$max_api_features)
    } else {
      target_df <- bind_rows(fd$meta %>% filter(Metabolite_Name %in% pinned), fd$meta %>% filter(!is.na(RawName))) %>%
        distinct(Feature_ID, .keep_all = TRUE) %>%
        slice_head(n = input$max_api_features)
    }
    req(nrow(target_df) > 0)
    
    withProgress(message = "Concurrently querying LIPID MAPS, KEGG, Reactome, STRING & MyVariant...", value = 0.2, {
      met_res_list <- batch_resolve_metabolites(target_df$RawName, target_df$InChIKey)
      incProgress(0.45, detail = "Assembling Table 1 & batch-querying gene/SNP APIs...")
      
      t1_list <- vector("list", nrow(target_df))
      gene_to_mets <- list()
      all_genes <- character(0)
      
      for (i in seq_len(nrow(target_df))) {
        row_m <- target_df[i, ]
        m_api <- met_res_list[[i]]
        l2fc_val <- if ("Log2_FC" %in% colnames(row_m)) row_m$Log2_FC else NA_real_
        fdr_val  <- if ("FDR" %in% colnames(row_m)) row_m$FDR else NA_real_
        
        t1_list[[i]] <- tibble(
          Metabolite_Name     = row_m$Metabolite_Name,
          Ion_Mode            = row_m$Ion_Mode,
          LIPID_MAPS_ID       = m_api$lm_id,
          External_DB_ID      = m_api$ext_id,
          HMDB_ID             = m_api$hmdb_id,
          ChEBI_ID            = m_api$chebi_id,
          Log2_FC             = l2fc_val,
          FDR                 = fdr_val,
          Associated_Pathways = m_api$pathway,
          Regulating_Genes    = if (length(m_api$enzymes) > 0) paste(m_api$enzymes, collapse = ", ") else "None found in API"
        )
        
        if (length(m_api$enzymes) > 0) {
          all_genes <- unique(c(all_genes, m_api$enzymes))
          for (g in m_api$enzymes) {
            gene_to_mets[[g]] <- unique(c(gene_to_mets[[g]], row_m$Metabolite_Name))
          }
        }
      }
      rv$table1 <- bind_rows(t1_list)
      
      if (length(all_genes) == 0) {
        rv$table2 <- tibble(Message = "No enzyme-gene links returned from KEGG for the selected metabolites.")
        rv$table3 <- tibble(Message = "No regulating genes available for variant lookup.")
        return()
      }
      
      gene_info_map <- batch_resolve_genes(all_genes, input$study_condition)
      incProgress(0.3, detail = "Finalizing protein & variant tables...")
      
      t2_list <- list()
      t3_list <- list()
      for (g in names(gene_info_map)) {
        gi <- gene_info_map[[g]]
        linked_mets <- paste(gene_to_mets[[g]], collapse = "; ")
        t2_list[[length(t2_list) + 1]] <- tibble(
          Gene_Symbol           = gi$symbol,
          LMPD_Protein_ID       = gi$lmp_id,
          LMPD_Protein_Name     = gi$lmp_name,
          UniProt_ID            = gi$up_id,
          STRING_ID             = gi$str_id,
          Top_STRING_Score      = gi$top_score,
          Linked_Metabolites    = linked_mets,
          Reactome_Pathways     = gi$reactome,
          Disease_Context       = ifelse(nzchar(trimws(input$study_condition)), input$study_condition, "Not specified"),
          Literature_Score      = gi$lit_score,
          PubMed_Evidence_PMIDs = gi$pmids
        )
        
        if (nrow(gi$snp_df) > 0) {
          t3_list[[length(t3_list) + 1]] <- gi$snp_df %>%
            mutate(
              Gene_Symbol      = gi$symbol,
              Entrez_ID        = gi$entrez,
              Ensembl_ID       = gi$ens_id,
              Cytogenetic_Band = gi$locus,
              Linked_Pathways  = gi$reactome
            ) %>%
            select(Gene_Symbol, Entrez_ID, Ensembl_ID, Cytogenetic_Band, rsID, Genomic_Pos_hg19, Consequence, CADD_Phred, ClinVar_Significance, Linked_Pathways)
        } else {
          t3_list[[length(t3_list) + 1]] <- tibble(
            Gene_Symbol = gi$symbol, Entrez_ID = gi$entrez, Ensembl_ID = gi$ens_id,
            Cytogenetic_Band = gi$locus, rsID = "None found in API", Genomic_Pos_hg19 = "N/A",
            Consequence = "N/A", CADD_Phred = NA_real_, ClinVar_Significance = "N/A", Linked_Pathways = gi$reactome
          )
        }
      }
      rv$table2 <- bind_rows(t2_list)
      rv$table3 <- bind_rows(t3_list)
    })
    showNotification(sprintf("Concurrently mapped %d metabolites, %d proteins, and %d variants.", nrow(rv$table1), nrow(rv$table2), nrow(rv$table3)), type = "message")
  })
  
  output$table1_dt <- renderDT({ req(nrow(rv$table1) > 0); datatable(rv$table1, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) })
  output$table2_dt <- renderDT({ req(nrow(rv$table2) > 0); datatable(rv$table2, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) })
  output$table3_dt <- renderDT({ req(nrow(rv$table3) > 0); datatable(rv$table3, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE) })
  
  output$download_t1_csv <- downloadHandler(filename = function() "Table1_Metabolites_LIPIDMAPS.csv", content = function(f) write.csv(rv$table1, f, row.names = FALSE))
  output$download_t2_csv <- downloadHandler(filename = function() "Table2_Proteins_LMPD_Reactome_STRING.csv", content = function(f) write.csv(rv$table2, f, row.names = FALSE))
  output$download_t3_csv <- downloadHandler(filename = function() "Table3_Genes_SNPs_dbSNP.csv", content = function(f) write.csv(rv$table3, f, row.names = FALSE))
  
  # ============================================================================
  # PAGE 6: 3-LAYER NETWORK VISUALIZATION
  # ============================================================================
  network_elements <- reactive({
    req(nrow(rv$table1) > 0, nrow(rv$table2) > 0, "Gene_Symbol" %in% colnames(rv$table2))
    t1 <- rv$table1
    t2 <- rv$table2 %>% filter(is.na(Top_STRING_Score) | Top_STRING_Score >= input$net_min_conf)
    req(nrow(t2) > 0)
    
    nodes_list <- list(); edges_list <- list()
    mets <- unique(head(t1$Metabolite_Name, 12))
    for (m in mets) nodes_list[[m]] <- tibble(id = m, label = m, layer = 1, type = "Metabolite")
    
    pws <- unique(unlist(lapply(head(t2$Reactome_Pathways, 12), function(x) {
      if (x %in% c("Not found in API", "N/A")) return(character(0))
      trimws(strsplit(x, ";")[[1]][1])
    })))
    pws <- head(pws[nzchar(pws)], 8)
    if (length(pws) == 0) pws <- "Lipid & Small Molecule Metabolism"
    for (pw in pws) nodes_list[[pw]] <- tibble(id = pw, label = stringr::str_wrap(pw, 26), layer = 2, type = "Pathway")
    
    genes <- unique(head(t2$Gene_Symbol, 12))
    for (g in genes) nodes_list[[g]] <- tibble(id = g, label = g, layer = 3, type = "Gene")
    
    for (i in seq_len(nrow(t2))) {
      g <- t2$Gene_Symbol[i]
      if (!(g %in% genes)) next
      lmets <- intersect(trimws(strsplit(t2$Linked_Metabolites[i], ";")[[1]]), mets)
      pw1 <- trimws(strsplit(t2$Reactome_Pathways[i], ";")[[1]][1])
      if (!(pw1 %in% pws)) pw1 <- pws[1]
      for (m in lmets) edges_list[[length(edges_list) + 1]] <- tibble(from = m, to = pw1)
      edges_list[[length(edges_list) + 1]] <- tibble(from = pw1, to = g)
    }
    
    nodes_df <- bind_rows(nodes_list) %>%
      group_by(layer) %>%
      mutate(y = seq(from = 1, to = -1, length.out = n()), x = layer) %>%
      ungroup()
    edges_df <- bind_rows(edges_list) %>%
      distinct() %>%
      left_join(nodes_df %>% select(id, x, y), by = c("from" = "id")) %>%
      left_join(nodes_df %>% select(id, xend = x, yend = y), by = c("to" = "id"))
    
    list(nodes = nodes_df, edges = edges_df)
  })
  
  observe({
    ne <- tryCatch(network_elements(), error = function(e) NULL)
    req(ne)
    updateSelectizeInput(session, "net_highlight_nodes", choices = ne$nodes$id, server = TRUE)
  })
  
  multiomics_ggplot_obj <- reactive({
    ne <- network_elements()
    nodes_df <- ne$nodes
    edges_df <- ne$edges
    
    col_met    <- input$net_col_met %||% "#BE123C"
    col_path   <- input$net_col_path %||% "#B45309"
    col_gene   <- input$net_col_gene %||% "#15803D"
    col_edge   <- input$net_col_edge %||% "#CBD5E1"
    node_sz    <- input$net_node_scale %||% 28
    edge_w     <- input$net_edge_width %||% 0.8
    lbl_fs     <- input$net_lbl_font %||% 3.4
    x_pad      <- input$net_x_pad %||% 1.55
    is_dark_bg <- identical(input[["net_lay-bg_mode"]], "dark")
    txt_col    <- if (is_dark_bg) "#F8FAFC" else "#0F172A"
    
    hl_nodes <- input$net_highlight_nodes %||% character(0)
    hl_df    <- nodes_df %>% filter(id %in% hl_nodes)
    
    p <- ggplot() +
      geom_segment(data = edges_df, aes(x = x, y = y, xend = xend, yend = yend), color = col_edge, linewidth = edge_w) +
      geom_point(data = nodes_df, aes(x = x, y = y, fill = type), shape = 21, size = node_sz, color = "#FFFFFF", stroke = 1.6) +
      geom_text(data = nodes_df %>% filter(layer == 1), aes(x = x - 0.14, y = y, label = label), hjust = 1, size = lbl_fs, fontface = "bold", color = txt_col) +
      geom_text(data = nodes_df %>% filter(layer == 2), aes(x = x, y = y + 0.14, label = label), hjust = 0.5, size = lbl_fs * 0.92, fontface = "bold", color = txt_col) +
      geom_text(data = nodes_df %>% filter(layer == 3), aes(x = x + 0.14, y = y, label = label), hjust = 0, size = lbl_fs, fontface = "bold", color = txt_col) +
      scale_fill_manual(values = c("Metabolite" = col_met, "Pathway" = col_path, "Gene" = col_gene), name = "Biological Layer") +
      xlim(1 - (x_pad - 1), 3 + (x_pad - 1)) + ylim(-1.25, 1.32) +
      labs(
        title = sprintf("Multi-Omics Regulatory Architecture: %s (%s)",
                        ifelse(nzchar(input$study_condition), input$study_condition, "Phenotype"),
                        input$study_tissue)
      )
    
    if (isTRUE(input$net_show_layer_headers)) {
      hdr_df <- tibble(
        x = c(1, 2, 3),
        y = c(1.22, 1.22, 1.22),
        lbl = c("1. Metabolites / Lipids", "2. Reactome Pathways", "3. Regulating Enzymes")
      )
      p <- p + geom_text(data = hdr_df, aes(x = x, y = y, label = lbl), size = lbl_fs + 0.5, fontface = "bold", color = txt_col)
    }
    
    if (nrow(hl_df) > 0) {
      p <- p + geom_point(data = hl_df, aes(x = x, y = y), shape = 21, size = node_sz + 5, fill = NA, color = "#F59E0B", stroke = 2.4)
    }
    apply_ggplot_layout(p, input, "net_lay", is_network = TRUE)
  })
  
  output$multiomics_ggplot <- renderPlot({
    tryCatch(
      print(multiomics_ggplot_obj()),
      error = function(e) {
        plot.new()
        text(0.5, 0.5, paste("Plot Error:", conditionMessage(e)), cex = 1.1, col = "#BE123C")
      }
    )
  }, bg = "transparent")
  plotExportServer("export_multiomics_net", multiomics_ggplot_obj, "shinyMZParseR_3Layer_Network",
                   bg_reactive = reactive(resolve_bg_color(input, "net_lay")))
  
  output$multiomics_visnet <- renderVisNetwork({
    ne <- network_elements()
    vn_nodes <- ne$nodes %>%
      mutate(
        group = type,
        color = case_when(type == "Metabolite" ~ "#BE123C", type == "Pathway" ~ "#B45309", TRUE ~ "#15803D"),
        font.color = if (is_dark_mode()) "#F8FAFC" else "#0F172A"
      )
    visNetwork(vn_nodes, ne$edges) %>%
      visEdges(arrows = "to", smooth = TRUE) %>%
      visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE) %>%
      visLayout(randomSeed = 42)
  })
  
  # ============================================================================
  # PAGE 7: 3-AGENT LITERATURE & MULTI-OMICS SYNTHESIS
  # ============================================================================
  observeEvent(input$run_llm_btn, {
    req(nrow(rv$table1) > 0)
    chosen_model <- if (nzchar(trimws(input$llm_custom_model))) trimws(input$llm_custom_model) else input$llm_version
    
    withProgress(message = sprintf("Executing 3-Agent Consortium via %s (%s)...", input$llm_provider, chosen_model), value = 0.15, {
      tryCatch({
        t1_json <- toJSON(head(rv$table1, 15), auto_unbox = TRUE)
        t2_json <- toJSON(head(rv$table2, 15), auto_unbox = TRUE)
        t3_json <- toJSON(head(rv$table3, 20), auto_unbox = TRUE)
        ctx <- sprintf("Condition: %s | Tissue/Biofluid: %s | Organism: %s | Notes: %s",
                       input$study_condition, input$study_tissue, input$study_organism, input$study_notes)
        
        p1 <- sprintf("You are Agent 1 (Senior LC-MS Lipidomics & Clinical Metabolomics Scientist). Analyze ONLY the structured JSON data below. Do NOT fabricate IDs, fold changes, or PMIDs.\nContext: %s\nTable 1 (Metabolites/Lipids): %s\nProvide a rigorous mechanistic interpretation of the altered lipids/metabolites (including LIPID MAPS classes, saturation/chain-length shifts, and biofluid relevance).", ctx, t1_json)
        a1 <- call_selected_llm(input$llm_provider, chosen_model, input$llm_api_key, p1)
        incProgress(0.35, detail = "Agent 2 analyzing LMPD enzymes, Reactome & SNPs...")
        
        p2 <- sprintf("You are Agent 2 (Molecular Enzymologist & Statistical Geneticist). Analyze ONLY the structured JSON data below.\nContext: %s\nTable 2 (LMPD/UniProt Proteins, Reactome, STRING, PubMed): %s\nTable 3 (Genes & dbSNP Variants): %s\nExplain how the regulating enzymes, Reactome pathways, and dbSNP variants govern the metabolite/lipid changes.", ctx, t2_json, t3_json)
        a2 <- call_selected_llm(input$llm_provider, chosen_model, input$llm_api_key, p2)
        incProgress(0.35, detail = "Agent 3 synthesizing final manuscript report...")
        
        p3 <- sprintf("You are Agent 3 (Principal Investigator & Systems Biologist). Synthesize Agent 1 and Agent 2 into a cohesive, publication-grade multi-omics mechanistic model with testable wet-lab validation hypotheses.\nContext: %s\n--- AGENT 1 ---\n%s\n--- AGENT 2 ---\n%s", ctx, a1, a2)
        a3 <- call_selected_llm(input$llm_provider, chosen_model, input$llm_api_key, p3)
        
        rv$llm_out <- list(a1 = a1, a2 = a2, a3 = a3, model_used = paste(input$llm_provider, "-", chosen_model))
        showNotification("3-Agent Synthesis complete.", type = "message")
      }, error = function(e) {
        showNotification(paste("LLM Error:", e$message), type = "error", duration = 12)
      })
    })
  })
  
  output$agent1_md <- renderUI({ req(rv$llm_out$a1); markdown(rv$llm_out$a1) })
  output$agent2_md <- renderUI({ req(rv$llm_out$a2); markdown(rv$llm_out$a2) })
  output$agent3_md <- renderUI({ req(rv$llm_out$a3); markdown(rv$llm_out$a3) })
  
  full_markdown_report <- reactive({
    req(rv$llm_out$a3)
    paste0(
      "# shinyMZParseR Multi-Omics & Lipidomics Report\n",
      "**Model:** ", rv$llm_out$model_used, " | **Condition:** ", input$study_condition, " | **Matrix:** ", input$study_tissue, "\n\n",
      "## 1. Lipidomics & Metabolite Findings (Agent 1)\n", rv$llm_out$a1, "\n\n",
      "## 2. Enzymology, Reactome & Genetic Variants (Agent 2)\n", rv$llm_out$a2, "\n\n",
      "## 3. Integrated Mechanistic Synthesis (Agent 3)\n", rv$llm_out$a3
    )
  })
  
  output$full_report_md <- renderUI({ req(full_markdown_report()); markdown(full_markdown_report()) })
  output$download_report_btn <- downloadHandler(
    filename = function() paste0("shinyMZParseR_Report_", Sys.Date(), ".md"),
    content = function(file) writeLines(full_markdown_report(), file)
  )
}

shinyApp(ui, server)