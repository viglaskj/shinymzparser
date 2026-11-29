# shinyMZParseR

An R Shiny app for parsing, cleaning, and analyzing LC-MS metabolomics and lipidomics data in **mzTab 2.0.0-M** format (including MS-DIAL exports).

I built this to bridge the gap between raw mzTab exports and downstream biological interpretation without having to constantly jump between different tools or write one-off scripts for every dataset. You can run it directly in your browser without installing anything, or run it locally in RStudio.

---

## Try It Online (via Shinylive)

The app is live and runs completely in your browser via WebAssembly (no R installation required):

**[https://viglaskj.github.io/shinymzparser/](https://viglaskj.github.io/shinymzparser/)**

> **Note:** Because the browser version runs inside a static WebAssembly sandbox, direct browser-to-LLM API calls in the Literature Synthesis tab are blocked by CORS. To use the 3-Agent LLM synthesis with an API key, run the app locally in RStudio.

---

## Running Locally in R / RStudio

### 1. System Requirements
* **R** 4.6.2
* **RStudio** (recommended, though any R console works)
* An active internet connection if you want to query KEGG, LIPID MAPS, PubChem, ChEBI, Reactome, STRING, PubMed, or LLM APIs.

### 2. Install Required R Packages

Run the following command in your R console to install all required CRAN dependencies:

```r
install.packages(c(
  "shiny", "bslib", "DT", "rhandsontable", "tidyverse", "data.table",
  "ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "viridis",
  "jsonlite", "visNetwork", "svglite", "shinycssloaders", "plotly"
))
```

### 3. Download `shinymzparser.R` and Launch

Download `shinymzparser.R` from this repository (or clone the repo), set your working directory to the folder containing the file, and run:

```r
shiny::runApp("shinymzparser.R")
```

---

## What It Does

* **mzTab-M Parsing & Dual-Polarity Merging:** Upload a single `.mztab` file or drop in both positive (`POS`) and negative (`NEG`) mode files at once. The parser extracts metadata from `MTD`, `SMH`/`SML`, and `SEH`/`SME` blocks, cleans up MS run file paths, and aligns matching sample stems across polarities. There is also a built-in 20-feature demo dataset so you can test the workflow right away.
* **Interactive Cohort Setup:** Edit sample names, sample types (`Sample`, `QC`, `Blank`, `Standard`), groups, sex, and batch assignments directly in an editable table (`rhandsontable`). You can also add custom metadata columns (like tissue region or timepoint) and bulk-assign values.
* **QC & Normalization:** Filter features by polarity, ID score, alignment score, or S/N ratio. Handle zeros via half-minimum imputation or pseudocounts, apply log2 or log10 transformations, normalize (median, TIC, or quantile), and inspect pooled QC CV distributions and sample coverage.
* **PCA & PLS-DA:** Run unsupervised PCA or supervised PLS-DA (implemented via base SVD so it does not depend on heavy external packages) with optional median/mean batch centering, 95% confidence ellipses, and high-res figure exports (`PNG`, `PDF`, `SVG`, `TIFF`).
* **Differential Analysis:** Run Welch's *t*-test, Wilcoxon Rank-Sum, One-Way ANOVA, or Kruskal-Wallis across single factors or interaction subgroups (e.g., `Assigned_Group × Sex`). Includes Volcano plots, clustered heatmaps (`pheatmap`), pairwise feature correlation plots, and per-feature peak area bar charts.
* **Pathway, Enzyme & Network Mapping:** Queries public APIs (**KEGG**, **LIPID MAPS**, **PubChem**, **ChEBI**, **Reactome**, **MyGene.info**, **STRING**, and **PubMed**) to map significant hits to pathways, regulating enzymes, interaction scores, and literature PMIDs, then renders both a static 3-layer topology plot and an interactive `visNetwork` graph.

---

## Input File Notes

* Accepts `.mztab`, `.tsv`, or `.txt` files following the **mzTab 2.0.0-M** standard.
* Needs at least the `MTD` and `SMH`/`SML` sections; if `SEH`/`SME` evidence tables are missing, S/N ratios are estimated automatically from blank runs or baseline quantiles.
* Upload limit is set to `300 MB` per file.

---

## License

MIT
