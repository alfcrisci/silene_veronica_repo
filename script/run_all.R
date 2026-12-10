# =============================================================================
# run_all.R : runs the full analysis described in the manuscript
#   Silene vulgaris / Veronica beccabunga, floating system, H vs H/2
# Outputs (folder 'output'):
#   Supplementary_statistics_Silene_Veronica.xlsx  (S1-S5)
#   Tables_manuscript.xlsx                          (Tables 1a-13, formatted as in the paper)
#   Figure1-Figure4 + FigureS1 (.png, 600 dpi)
# Required packages: readxl, car, multcompView, openxlsx, ggplot2, ggrepel, patchwork
# =============================================================================
PROJ <- Sys.getenv('SILENE_PROJ', 'C:/aaa_lavori/lav_truschi_silene_last')   # project folder (edit if needed)
SCR  <- file.path(PROJ, 'script')
set.seed(1)
source(file.path(SCR, '00_functions.R'), encoding = 'UTF-8')
source(file.path(SCR, '01_univariate.R'), encoding = 'UTF-8')
source(file.path(SCR, '02_pca.R'), encoding = 'UTF-8')
source(file.path(SCR, '03_plsda.R'), encoding = 'UTF-8')
source(file.path(SCR, '04_figures.R'), encoding = 'UTF-8')
 
# restore special characters in column headers (kept ASCII in the code for portability)
TAB <- lapply(TAB, function(d) { names(d) <- sub('TIMES', '\u00d7', sub('DELTA', '\u0394', names(d))); d })
names(S1) <- sub('delta%', '\u0394%', names(S1)); names(S2) <- sub('delta%', '\u0394%', names(S2))
 
# ---- Supplementary workbook ----------------------------------------------------
wb <- createWorkbook(); hs <- createStyle(textDecoration = 'bold')
add <- function(name, df, start = 1) {
  if (!name %in% names(wb)) addWorksheet(wb, name)
  writeData(wb, name, df, startRow = start, headerStyle = hs); setColWidths(wb, name, 1:ncol(df), 'auto') }
add('S1 univariate+assumptions', S1)
add('S2 total content per plant', S2)
add('S3 PCA summary', S3)
add('S4 PCA loadings', S4)
add('S5 PLS-DA VIP', S5a)
writeData(wb, 'S5 PLS-DA VIP', S5b, startRow = nrow(S5a) + 3, headerStyle = hs)
writeData(wb, 'S5 PLS-DA VIP', data.frame(Note = paste(
  'VIP scores are interpretable only for models with a significant permutation test (chem_S, chem_V).',
  'Direction = treatment with the higher group mean.')), startRow = nrow(S5a) + nrow(S5b) + 5)
saveWorkbook(wb, file.path(OUT, 'Supplementary_statistics_Silene_Veronica.xlsx'), overwrite = TRUE)
 
wt <- createWorkbook()
for (n in names(TAB)) { addWorksheet(wt, n); writeData(wt, n, TAB[[n]], headerStyle = hs); setColWidths(wt, n, 1:ncol(TAB[[n]]), 'auto') }
saveWorkbook(wt, file.path(OUT, 'Tables_manuscript.xlsx'), overwrite = TRUE)
 
writeLines(capture.output(sessionInfo()), file.path(OUT, 'sessionInfo.txt'))
cat('Done. Results in', OUT, '\n')
