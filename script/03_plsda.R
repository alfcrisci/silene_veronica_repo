# =============================================================================
# 03_plsda.R : within-species PLS-DA (H = 0, H/2 = 1), standardized variables,
#   two-component PLS1 fitted with NIPALS (base R), VIP (Wold et al., 2001),
#   leave-one-out Q2 and classification accuracy (threshold 0.5),
#   exact permutation test on Q2 over all assignments of samples to treatments
#   -> Figure 4
# =============================================================================
pls1_nipals <- function(Z, y, A = 2) {
  E <- Z; f <- y; W <- T <- P <- NULL; q <- c()
  for (a in 1:A) {
    w <- crossprod(E, f); w <- w / sqrt(sum(w^2))
    t <- E %*% w; p <- crossprod(E, t) / sum(t^2); qa <- sum(f * t) / sum(t^2)
    E <- E - t %*% t(p); f <- f - qa * t
    W <- cbind(W, w); T <- cbind(T, t); P <- cbind(P, p); q <- c(q, qa)
  }
  list(W = W, T = T, P = P, q = q, B = W %*% solve(t(P) %*% W) %*% q)
}
pls_fit <- function(X, y, A = 2) {
  mu <- colMeans(X); s <- apply(X, 2, sd); Z <- scale(as.matrix(X), mu, s)
  m <- pls1_nipals(Z, y - mean(y), A)
  list(m = m, mu = mu, s = s, ym = mean(y),
       predict = function(xn) sum(((as.numeric(xn) - mu) / s) * m$B) + mean(y))
}
loo_pred <- function(X, y) sapply(seq_len(nrow(X)), function(i) {
  Xi <- X[-i, , drop = FALSE]; keep <- apply(Xi, 2, sd) > 0
  pls_fit(Xi[, keep], y[-i])$predict(X[i, keep]) })
q2 <- function(y, pr) 1 - sum((y - pr)^2) / sum((y - mean(y))^2)
 
PLS_SUM <- list(); PLS_VIP <- list()
run_plsda <- function(d, vars, key, labels) {
  X <- d[, vars]; keep <- sapply(X, function(z) sd(z) > 0); excl <- vars[!keep]; X <- X[, keep]
  y <- as.numeric(d$tr == 'H/2'); n <- nrow(X)
  F  <- pls_fit(X, y)
  R2Y <- q2(y, sapply(seq_len(n), function(i) F$predict(X[i, ])))
  ssy <- colSums(F$m$T^2) * F$m$q^2
  Wn  <- sweep(F$m$W^2, 2, colSums(F$m$W^2), '/')
  vip <- setNames(sqrt(ncol(X) * (Wn %*% ssy) / sum(ssy))[, 1], colnames(X))
  pr  <- loo_pred(X, y); Q2 <- q2(y, pr); acc <- mean((pr > 0.5) == (y == 1))
  cmb <- combn(n, sum(y))                                   # 252 (5+5) or 126 (5+4)
  q2perm <- apply(cmb, 2, function(ix) { yy <- numeric(n); yy[ix] <- 1; q2(yy, loo_pred(X, yy)) })
  pperm <- mean(q2perm >= Q2 - 1e-12)
  dir <- sapply(colnames(X), function(v) ifelse(mean(X[y == 1, v]) > mean(X[y == 0, v]), 'Higher in H/2', 'Higher in H'))
  PLS_SUM[[key]] <<- data.frame(model = key, n = n, `n variables` = ncol(X), excluded = if (length(excl)) paste(excl, collapse = ', ') else NA,
    R2Y = R2Y, `Q2 (LOO)` = Q2, `LOO accuracy` = acc, `exact permutation p` = pperm, `n permutations` = ncol(cmb), check.names = FALSE)
  o <- order(-vip)
  PLS_VIP[[key]] <<- data.frame(model = key, variable = names(vip)[o], label = unname(labels[names(vip)[o]]),
                                VIP = unname(vip[o]), direction = unname(dir[names(vip)[o]]))
}
run_plsda(M[M$sp == 'S', ], names(MORPHO), 'growth_S', MORPHO_SHORT)
run_plsda(M[M$sp == 'V', ], names(MORPHO), 'growth_V', MORPHO_SHORT)
run_plsda(CH[CH$sp == 'S', ], CV_BOTH, 'chemical_S', CHEM_SHORT)   # vitamin B3 not quantifiable (23 variables)
run_plsda(CH[CH$sp == 'V', ], CHEM, 'chemical_V', CHEM_SHORT)      # vitamin B3 included (24 variables)
S5a <- do.call(rbind, PLS_SUM); rownames(S5a) <- NULL
S5b <- do.call(rbind, PLS_VIP); rownames(S5b) <- NULL
 
# ---- Figure 4 ----------------------------------------------------------------
vip_plot <- function(key, title, sp, top = 15) {
  v <- head(PLS_VIP[[key]], top); s <- PLS_SUM[[key]]
  v$label <- factor(v$label, levels = rev(v$label))
  sub <- sprintf('R\u00b2Y = %.2f, Q\u00b2 = %.2f, LOO accuracy = %.0f%%\nexact permutation p = %.3f',
                 s$R2Y, s$`Q2 (LOO)`, 100 * s$`LOO accuracy`, s$`exact permutation p`)
  ggplot(v, aes(VIP, label, fill = direction)) + geom_col(width = 0.7) +
    geom_vline(xintercept = 1, linetype = 'dashed', colour = 'grey40', linewidth = 0.3) +
    scale_fill_manual(values = c('Higher in H' = '#4d4d4d', 'Higher in H/2' = '#2b8cbe'), name = NULL, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = bquote(bold(.(title))~bolditalic(.(sp))), subtitle = sub, x = 'VIP score', y = NULL) +
    theme_classic(base_size = 9) +
    theme(plot.subtitle = element_text(size = 7, colour = 'grey30'), legend.position = 'bottom')
}
fig4 <- (vip_plot('growth_S', '(A) Growth parameters,', 'S. vulgaris') | vip_plot('growth_V', '(B) Growth parameters,', 'V. beccabunga')) /
        (vip_plot('chemical_S', '(C) Chemical parameters,', 'S. vulgaris') | vip_plot('chemical_V', '(D) Chemical parameters,', 'V. beccabunga')) +
        plot_layout(guides = 'collect', heights = c(8, 15)) & theme(legend.position = 'bottom')
ggsave(file.path(OUT, 'Figure4_PLSDA_VIP.png'), fig4, width = 180, height = 200, units = 'mm', dpi = 600)
