# =============================================================================
# run_all.R : runs the full analysis described in the manuscript
#   Silene vulgaris / Veronica beccabunga, floating system, H vs H/2
# Outputs (folder 'output'):
#   Statistics_Silene_Veronica.xlsx                 (all test results, for the authors)
#   Tables_manuscript.xlsx                          (Tables 1a-7, formatted as in the paper)
#   Figure1-Figure4 (.png, 600 dpi)
# Required packages: readxl, car, multcompView, openxlsx, ggplot2, ggrepel, patchwork
# =============================================================================
# Run from the root folder of the repository:  Rscript script/run_all.R
# (or set the environment variable SILENE_PROJ to the path of the repository)
PROJ <- Sys.getenv('SILENE_PROJ', getwd())
if (!file.exists(file.path(PROJ, 'data', 'Dati_Silene_Veronica4R_new.xlsx')))
  stop('Data file not found: set the working directory to the root of the repository')
SCR  <- file.path(PROJ, 'script')
set.seed(1)
source(file.path(SCR, '00_functions.R'), encoding = 'UTF-8')
source(file.path(SCR, '01_univariate.R'), encoding = 'UTF-8')
source(file.path(SCR, '02_pca.R'), encoding = 'UTF-8')
source(file.path(SCR, '03_plsda.R'), encoding = 'UTF-8')
source(file.path(SCR, '04_figures.R'), encoding = 'UTF-8')
 
# restore special characters in column headers (kept ASCII in the code for portability)
TAB <- lapply(TAB, function(d) { names(d) <- sub('TIMES', '\u00d7', sub('DELTA', '\u0394', names(d))); d })
names(S1) <- sub('delta%', '\u0394%', names(S1))
 
# ---- Statistics workbook (for the authors, not part of the manuscript) ----------------------------------------------------
wb <- createWorkbook(); hs <- createStyle(textDecoration = 'bold')
add <- function(name, df, start = 1) {
  if (!name %in% names(wb)) addWorksheet(wb, name)
  writeData(wb, name, df, startRow = start, headerStyle = hs); setColWidths(wb, name, 1:ncol(df), 'auto') }
add('Univariate+assumptions', S1)
add('PCA summary', S3)
add('PCA loadings', S4)
add('PLS-DA VIP', S5a)
writeData(wb, 'PLS-DA VIP', S5b, startRow = nrow(S5a) + 3, headerStyle = hs)
writeData(wb, 'PLS-DA VIP', data.frame(Note = paste(
  'VIP scores are interpretable only for models with a significant permutation test (chemical_S, chemical_V).',
  'Direction = treatment with the higher group mean.')), startRow = nrow(S5a) + nrow(S5b) + 5)
saveWorkbook(wb, file.path(OUT, 'Statistics_Silene_Veronica.xlsx'), overwrite = TRUE)
 
wt <- createWorkbook()
for (n in names(TAB)) { addWorksheet(wt, n); writeData(wt, n, TAB[[n]], headerStyle = hs); setColWidths(wt, n, 1:ncol(TAB[[n]]), 'auto') }
saveWorkbook(wt, file.path(OUT, 'Tables_manuscript.xlsx'), overwrite = TRUE)
 
writeLines(capture.output(sessionInfo()), file.path(OUT, 'sessionInfo.txt'))
cat('Done. Results in', OUT, '\n')
