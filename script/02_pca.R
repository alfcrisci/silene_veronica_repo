# =============================================================================
# 02_pca.R : PCA on standardized variables (correlation matrix)
#   morphological traits on plate means (n = 20) and chemical variables except FRAP (n = 18);
#   combined + species-stratified PCAs; tests on PC1/PC2 scores:
#   two-way ANOVA (type II) for combined, Welch's t-test H vs H/2 for stratified
#   -> Figure 2 (morpho), Figure 3 (chem), Supplementary S3, S4
# =============================================================================
GCOL <- c('S. vulgaris H' = '#1b9e77', 'S. vulgaris H/2' = '#9ad9c4', 'V. beccabunga H' = '#d95f02', 'V. beccabunga H/2' = '#f7c09a')
GSHP <- c('S. vulgaris H' = 21, 'S. vulgaris H/2' = 21, 'V. beccabunga H' = 24, 'V. beccabunga H/2' = 24)
glab <- function(d) factor(paste(SPN[as.character(d$sp)], d$tr), levels = names(GCOL))
 
PCA_RES <- list(); PCA_LOAD <- list()
run_pca <- function(d, labels, title, key, nlab) {
  X <- d[, names(labels)]; keep <- sapply(X, function(z) sd(z) > 0)
  X <- X[, keep]; labs <- labels[keep]
  pc <- prcomp(X, center = TRUE, scale. = TRUE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  sc <- data.frame(pc$x[, 1:2], sp = d$sp, tr = d$tr, grp = glab(d))
  tst <- list()
  for (p in c('PC1', 'PC2')) {
    if (length(unique(sc$sp)) > 1) {
      a <- Anova(lm(as.formula(paste(p, '~ sp * tr')), sc, contrasts = list(sp = contr.sum, tr = contr.sum)), type = 2)
      tst[[p]] <- c(sp = a['sp', 'Pr(>F)'], tr = a['tr', 'Pr(>F)'], int = a['sp:tr', 'Pr(>F)'])
    } else tst[[p]] <- c(sp = NA, tr = t.test(sc[[p]][sc$tr == 'H/2'], sc[[p]][sc$tr == 'H'])$p.value, int = NA)
  }
  ld <- data.frame(pc$rotation[, 1:2], lab = labs)
  ld$contrib <- ld$PC1^2 * ve[1] + ld$PC2^2 * ve[2]
  ld <- ld[order(-ld$contrib), ]
  PCA_RES[[key]] <<- data.frame(PCA = key, n = nrow(X), `n variables` = ncol(X),
    excluded = if (any(!keep)) paste(names(labels)[!keep], collapse = ', ') else NA,
    `VE PC1 %` = ve[1], `VE PC2 %` = ve[2], `VE PC3 %` = ve[3],
    `PC1 p sp` = tst$PC1['sp'], `PC1 p tr` = tst$PC1['tr'], `PC1 p int` = tst$PC1['int'],
    `PC2 p sp` = tst$PC2['sp'], `PC2 p tr` = tst$PC2['tr'], `PC2 p int` = tst$PC2['int'], check.names = FALSE)
  PCA_LOAD[[key]] <<- data.frame(PCA = key, variable = ld$lab, PC1 = ld$PC1, PC2 = ld$PC2)
 
  ldp <- head(ld, nlab)
  k <- 0.85 * max(abs(sc$PC1), abs(sc$PC2)) / max(abs(c(ldp$PC1, ldp$PC2)))
  hull <- do.call(rbind, lapply(split(sc, sc$grp, drop = TRUE), function(s) s[chull(s$PC1, s$PC2), ]))
  ggplot(sc, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = 'grey85') + geom_vline(xintercept = 0, colour = 'grey85') +
    geom_polygon(data = hull, aes(fill = grp, colour = grp), alpha = 0.12, linewidth = 0.3, show.legend = FALSE) +
    geom_segment(data = ldp, aes(x = 0, y = 0, xend = PC1 * k, yend = PC2 * k),
                 arrow = arrow(length = unit(1.5, 'mm')), colour = 'grey40', linewidth = 0.35) +
    geom_text_repel(data = ldp, aes(x = PC1 * k, y = PC2 * k, label = lab), size = 2.6, colour = 'grey25',
                    segment.size = 0.2, max.overlaps = 30, seed = 1) +
    geom_point(aes(fill = grp, shape = grp), size = 2.3, colour = 'black', stroke = 0.3) +
    scale_fill_manual(values = GCOL, name = NULL, limits = names(GCOL), drop = FALSE) +
    scale_colour_manual(values = GCOL, limits = names(GCOL), guide = 'none') +
    scale_shape_manual(values = GSHP, name = NULL, limits = names(GCOL), drop = FALSE) +
    labs(title = title, x = sprintf('PC1 (%.1f%%)', ve[1]), y = sprintf('PC2 (%.1f%%)', ve[2])) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), plot.title = element_text(size = 9, face = 'bold'), legend.position = 'bottom')
}
 
CV <- setdiff(CHEM, 'frap')                     # FRAP not measured in S. vulgaris
CV_LAB <- CHEM_SHORT[CV]
m1 <- run_pca(M, MORPHO_SHORT, '(A) Both species', 'morpho_all', 8)
m2 <- run_pca(M[M$sp == 'S', ], MORPHO_SHORT, '(B) S. vulgaris', 'morpho_S', 8)
m3 <- run_pca(M[M$sp == 'V', ], MORPHO_SHORT, '(C) V. beccabunga', 'morpho_V', 8)
c1 <- run_pca(CH, CV_LAB, '(A) Both species', 'chem_all', 10)
c2 <- run_pca(CH[CH$sp == 'S', ], CV_LAB, '(B) S. vulgaris', 'chem_S', 10)     # Vit B3 constant -> dropped
c3 <- run_pca(CH[CH$sp == 'V', ], CV_LAB, '(C) V. beccabunga', 'chem_V', 10)
 
lay <- function(a, b, c) (a | b | c) + plot_layout(guides = 'collect') &
  theme(legend.position = 'bottom', legend.text = element_text(face = 'italic'))
ggsave(file.path(OUT, 'Figure2_PCA_morpho.png'), lay(m1, m2, m3), width = 180, height = 78, units = 'mm', dpi = 600)
ggsave(file.path(OUT, 'Figure3_PCA_chem.png'),   lay(c1, c2, c3), width = 180, height = 78, units = 'mm', dpi = 600)
 
S3 <- do.call(rbind, PCA_RES); rownames(S3) <- NULL
S4 <- do.call(rbind, PCA_LOAD); rownames(S4) <- NULL
