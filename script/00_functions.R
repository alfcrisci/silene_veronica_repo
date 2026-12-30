# =============================================================================
# Silene vulgaris / Veronica beccabunga - floating system, H vs H/2
# 00_functions.R : data loading, means of biological replicates, shared statistical functions
# Implements the procedures described in Section 2.4 of the manuscript (see README.md)
# =============================================================================
suppressPackageStartupMessages({
  library(readxl); library(car); library(multcompView)
  library(openxlsx); library(ggplot2); library(ggrepel); library(patchwork)
})
 
DATA_FILE <- file.path(PROJ, 'data', 'Dati_Silene_Veronica4R_new.xlsx')
OUT <- file.path(PROJ, 'output'); dir.create(OUT, showWarnings = FALSE)
 
GR  <- c('S H', 'S H/2', 'V H', 'V H/2')               # species x treatment groups
SPN <- c(S = 'S. vulgaris', V = 'V. beccabunga')
COL <- c(S = '#1b9e77', V = '#d95f02')                  # species colours (Figures 1-3)
 
# ---- variables -------------------------------------------------------------
MORPHO <- c(leaf_number = 'Leaf number', height_plant = 'Plant height', leaf_area = 'Leaf area',
            fresh_weight = 'Fresh weight', dry_weight = 'Dry weight', dry_weight_perc = 'Dry matter',
            SPAD = 'SPAD', SLA = 'SLA')
MORPHO_SHORT <- c(leaf_number = 'Leaf no.', height_plant = 'Height', leaf_area = 'Leaf area', fresh_weight = 'FW',
                  dry_weight = 'DW', dry_weight_perc = 'DM%', SPAD = 'SPAD', SLA = 'SLA')
MORPHO_UNIT <- c(leaf_number = '(n)', height_plant = '(cm)', leaf_area = '(cm\u00b2)', fresh_weight = '(g)',
                 dry_weight = '(g)', dry_weight_perc = '(%)', SPAD = '(units)', SLA = '(m\u00b2 kg\u207b\u00b9)')
 
# chemical parameters: column, label, short label, unit (as reported by the laboratory), manuscript table
CHEM_DEF <- read.table(header = TRUE, sep = '|', strip.white = TRUE, quote = '', stringsAsFactors = FALSE, text = '
var            | label              | short       | unit                                         | table
chlorofill_A   | Chlorophyll a      | Chl a       | mg kg\u207b\u00b9 FW                         | 2
chlorofill_B   | Chlorophyll b      | Chl b       | mg kg\u207b\u00b9 FW                         | 2
chlorofill_tot | Chlorophyll a+b    | Chl tot     | mg kg\u207b\u00b9 FW                         | 2
carotenoids    | Carotenoids        | Carotenoids | mg kg\u207b\u00b9 FW                         | 2
phenols        | Total phenolics    | Phenolics   | mg GAE kg\u207b\u00b9 FW                     | 2
flav           | Total flavonoids   | Flavonoids  | mg QE kg\u207b\u00b9 FW                      | 2
proteins       | Proteins           | Proteins    | g 100 g\u207b\u00b9 FW                       | 3
sugars         | Soluble sugars     | Sugars      | g kg\u207b\u00b9 FW                          | 3
nitrats        | Nitrate            | Nitrate     | mg kg\u207b\u00b9 FW                         | 4
ca             | Ca                 | Ca          | mg kg\u207b\u00b9 FW                         | 5
k              | K                  | K           | mg kg\u207b\u00b9 FW                         | 5
mg             | Mg                 | Mg          | mg kg\u207b\u00b9 FW                         | 5
na             | Na                 | Na          | mg kg\u207b\u00b9 FW                         | 5
p              | P                  | P           | mg kg\u207b\u00b9 FW                         | 5
cu             | Cu                 | Cu          | mg kg\u207b\u00b9 FW                         | 6
fe             | Fe                 | Fe          | mg kg\u207b\u00b9 FW                         | 6
mn             | Mn                 | Mn          | mg kg\u207b\u00b9 FW                         | 6
mo             | Mo                 | Mo          | mg kg\u207b\u00b9 FW                         | 6
zn             | Zn                 | Zn          | mg kg\u207b\u00b9 FW                         | 6
Vit C          | Vitamin C          | Vit C       | mg kg\u207b\u00b9 FW                         | 7
VitB1          | Vitamin B1         | Vit B1      | mg kg\u207b\u00b9 FW                         | 7
VitB2          | Vitamin B2         | Vit B2      | mg kg\u207b\u00b9 FW                         | 7
VitB3          | Vitamin B3         | Vit B3      | mg kg\u207b\u00b9 FW                         | 7
VitB9          | Vitamin B9         | Vit B9      | mg kg\u207b\u00b9 FW                         | 7
')
CHEM <- CHEM_DEF$var
CHEM_SHORT <- setNames(CHEM_DEF$short, CHEM)
# Parameters below the limit of the method in all S. vulgaris samples (laboratory file: "<1.6")
LOD <- c(VitB3 = '<1.6')
 
# ---- data ------------------------------------------------------------------
prep <- function(d) {
  names(d) <- trimws(names(d))
  d$sp  <- factor(substr(d$species, 1, 1), levels = c('S', 'V'))
  d$tr  <- factor(d$terrain, levels = c('H', 'H/2'))
  d$grp <- factor(paste(d$sp, d$tr), levels = GR)
  d
}
M_plants <- prep(as.data.frame(read_excel(DATA_FILE, 'morpho')))   # 60 plants (3 per biological replicate)
CH       <- prep(as.data.frame(read_excel(DATA_FILE, 'chem')))     # 18 pooled samples (one outlier per species, H/2 replicate 6, excluded)
HV       <- prep(as.data.frame(read_excel(DATA_FILE, 'rese')))     # 20 biological replicates
CH$VitB3 <- as.numeric(CH$VitB3)
CH$VitB3[CH$sp == 'S'] <- NA                                       # < 1.6 mg/kg FW: not quantifiable
 
# Biological replicate (column "plate" of the data file) = experimental unit:
# tests use the mean of the three plants of each replicate (n = 5 per group)
M <- aggregate(M_plants[, names(MORPHO)],
               by = list(species = M_plants$species, plate = M_plants$plate, terrain = M_plants$terrain), FUN = mean)
M <- prep(M[order(M$species, M$plate), ])
 
stopifnot(nrow(M) == 20, all(table(M$grp) == 5), nrow(CH) == 18, nrow(HV) == 20)
 
# ---- statistics --------------------------------------------------------------
# Welch's t-test, H vs H/2 within species (NA when both groups are constant)
welch_p <- function(h, h2) {
  h <- na.omit(h); h2 <- na.omit(h2)
  if (length(h) < 2 || length(h2) < 2 || (sd(h) == 0 && sd(h2) == 0)) return(NA_real_)
  t.test(h2, h, var.equal = FALSE)$p.value
}
 
# Games-Howell pairwise p-values (same formulas as rstatix::games_howell_test)
games_howell <- function(y, g) {
  g <- droplevels(g); lv <- levels(g); k <- length(lv); cmb <- combn(lv, 2); p <- c()
  for (i in seq_len(ncol(cmb))) {
    a <- y[g == cmb[1, i]]; b <- y[g == cmb[2, i]]
    va <- var(a) / length(a); vb <- var(b) / length(b); se <- sqrt(va + vb)
    if (se == 0) pv <- ifelse(mean(a) == mean(b), 1, 0) else {
      t  <- abs(mean(a) - mean(b)) / se
      df <- (va + vb)^2 / (va^2 / (length(a) - 1) + vb^2 / (length(b) - 1))
      pv <- ptukey(t * sqrt(2), k, df, lower.tail = FALSE)
    }
    p[paste(cmb[1, i], cmb[2, i], sep = '-')] <- pv
  }
  p
}
 
# Compact letter display from Games-Howell; 'a' = group with the HIGHEST mean
# (set decreasing = FALSE to give 'a' to the lowest mean)
cld_gh <- function(y, g, decreasing = TRUE) {
  ok <- !is.na(y); y <- y[ok]; g <- droplevels(g[ok])
  if (nlevels(g) < 4) return(setNames(rep(NA_character_, 4), GR))
  L <- multcompLetters(games_howell(y, g), threshold = 0.05)$Letters
  ord  <- names(sort(tapply(y, g, mean), decreasing = decreasing))
  sp   <- strsplit(L[ord], '')                          # letters of each group, groups ordered by mean
  lets <- unique(unlist(sp))
  # rank letters by the groups that carry them, from the first group in 'ord' to the last
  key  <- sapply(lets, function(l) paste(ifelse(sapply(sp, function(z) l %in% z), 0, 1), collapse = ''))
  map  <- setNames(letters[seq_along(lets)], lets[order(key)])
  sapply(GR, function(x) paste(sort(map[strsplit(L[x], '')[[1]]]), collapse = ''))
}
 
# Two-way ANOVA, type II SS, sum-to-zero contrasts; residual Shapiro-Wilk; Brown-Forsythe
anova2 <- function(d, v) {
  dd <- data.frame(y = d[[v]], sp = d$sp, tr = d$tr, grp = d$grp); dd <- dd[!is.na(dd$y), ]
  if (length(unique(dd$sp)) < 2) return(c(sp = NA, tr = NA, int = NA, SW = NA, BF = NA))
  fit <- lm(y ~ sp * tr, dd, contrasts = list(sp = contr.sum, tr = contr.sum))
  a   <- Anova(fit, type = 2)
  c(sp = a['sp', 'Pr(>F)'], tr = a['tr', 'Pr(>F)'], int = a['sp:tr', 'Pr(>F)'],
    SW = shapiro.test(residuals(fit))$p.value,
    BF = leveneTest(y ~ grp, dd, center = median)[1, 'Pr(>F)'])
}
 
# Full univariate summary for one variable
# d = data used for the tests; desc = data used for mean, SD and n (default: same as d).
# For growth parameters desc = single plants (n = 15), d = means of biological replicates (n = 5).
univariate <- function(d, v, block, desc = d) {
  y <- d[[v]]; g <- d$grp
  yd <- desc[[v]]; gd <- desc$grp
  s <- lapply(GR, function(x) { z <- na.omit(yd[gd == x]); c(mean = if (length(z)) mean(z) else NA,
                                                         sd = if (length(z)) sd(z) else NA, n = length(z)) })
  names(s) <- GR
  cl <- cld_gh(y, g); an <- anova2(d, v)
  out <- data.frame(block = block, variable = v, stringsAsFactors = FALSE)
  for (x in GR) { out[[paste('mean', x)]] <- s[[x]]['mean']; out[[paste('SD', x)]] <- s[[x]]['sd']
                  out[[paste('n', x)]] <- s[[x]]['n']; out[[paste('CLD', x)]] <- cl[[x]] }
  out$`delta% S` <- 100 * (s[['S H/2']]['mean'] - s[['S H']]['mean']) / s[['S H']]['mean']
  out$`delta% V` <- 100 * (s[['V H/2']]['mean'] - s[['V H']]['mean']) / s[['V H']]['mean']
  out$`Welch p S` <- welch_p(y[g == 'S H'], y[g == 'S H/2'])
  out$`Welch p V` <- welch_p(y[g == 'V H'], y[g == 'V H/2'])
  out$`ANOVA p species` <- an['sp']; out$`ANOVA p treatment` <- an['tr']; out$`ANOVA p interaction` <- an['int']
  out$`Shapiro-Wilk p (residuals)` <- an['SW']; out$`Brown-Forsythe p` <- an['BF']
  out
}
 
# ---- formatting helpers for manuscript tables --------------------------------
f3   <- function(x) sapply(x, function(z) if (is.na(z)) '\u2013' else {
          s <- formatC(signif(z, 3), digits = 3, format = 'fg', flag = '#'); sub('\\.$', '', s) })
fpct <- function(x) ifelse(is.na(x), '\u2013', sprintf('%s%.1f%%', ifelse(x >= 0, '+', '\u2212'), abs(x)))
fp   <- function(x, d = 4) ifelse(is.na(x), '\u2013', ifelse(x < 0.001, '<0.001', sprintf(paste0('%.', d, 'f'), x)))
msd  <- function(m, s, l = NULL) { r <- ifelse(is.na(m), '\u2013', paste(f3(m), '\u00b1', f3(s)))
  if (!is.null(l)) r <- ifelse(is.na(l) | l == '', r, paste(r, l)); r }
