# =============================================================================
# 04_figures.R : Figure 1 (delta% vs -log10 Welch p, Tables 2, 3, 7 variables)
#                Optional bar charts of the key responses (former Figure 1): not in the paper,
#                the same values are in Tables 1a, 2 and 3. Set KEY_BARS <- TRUE to draw them
# =============================================================================
 
KEY_BARS <- FALSE

# ---- Key responses (former Figure 1, optional) --------------------------------
hatch <- function(xmin, xmax, ytop, slope, step) {          # 45-degree hatching clipped to a bar
  if (is.na(ytop) || ytop <= 0) return(NULL)
  x0s <- seq(xmin - ytop / slope, xmax, by = step)
  do.call(rbind, lapply(x0s, function(x0) {
    xa <- max(xmin, x0); xb <- min(xmax, x0 + ytop / slope)
    if (xb <= xa) return(NULL)
    data.frame(x = xa, y = slope * (xa - x0), xend = xb, yend = slope * (xb - x0)) }))
}
bar_panel <- function(d, v, ylab, tag, show_letters = TRUE) {
  r <- S1[S1$variable == v, ]
  s <- data.frame(grp = GR, sp = substr(GR, 1, 1), tr = sub('^. ', '', GR),
                  m = sapply(GR, function(x) r[[paste('mean', x)]]), sd = sapply(GR, function(x) r[[paste('SD', x)]]),
                  l = sapply(GR, function(x) r[[paste('CLD', x)]]))
  s$x <- c(1, 2, 3.5, 4.5); s$spn <- SPN[s$sp]
  ytop <- max(s$m + s$sd, na.rm = TRUE) * 1.15
  slope <- ytop / 4.8 * 1.6; w <- 0.47
  hl <- do.call(rbind, lapply(which(s$tr == 'H/2'), function(i) {
    h <- hatch(s$x[i] - w, s$x[i] + w, s$m[i], slope, 0.16); if (!is.null(h)) h$sp <- s$sp[i]; h }))
  g <- ggplot(s) +
    geom_rect(aes(xmin = x - w, xmax = x + w, ymin = 0, ymax = m, fill = ifelse(tr == 'H', sp, NA), colour = sp),
              linewidth = 0.5, na.rm = TRUE) +
    { if (!is.null(hl)) geom_segment(data = hl, aes(x = x, y = y, xend = xend, yend = yend, colour = sp), linewidth = 0.35) } +
    geom_errorbar(aes(x = x, ymin = m - sd, ymax = m + sd), width = 0.12, linewidth = 0.4, na.rm = TRUE) +
    scale_fill_manual(values = COL, na.value = 'white', guide = 'none') +
    scale_colour_manual(values = COL, guide = 'none') +
    scale_x_continuous(breaks = s$x, labels = s$tr, expand = expansion(add = 0.3)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(tag = tag, x = NULL, y = ylab) +
    theme_classic(base_size = 9) +
    theme(panel.grid.major.y = element_line(colour = 'grey90', linewidth = 0.3), plot.tag = element_text(face = 'bold'))
  # species names placed under the H / H/2 labels
  g <- g + annotate('text', x = c(1.5, 4), y = -ytop * 0.14, label = SPN, fontface = 'italic', size = 2.6) +
    coord_cartesian(ylim = c(0, ytop), clip = 'off') + theme(plot.margin = margin(5, 5, 18, 5))
  if (show_letters) g <- g + geom_text(aes(x = x, y = m + sd + ytop * 0.03, label = l), vjust = 0, size = 3, na.rm = TRUE)
  if (all(is.na(s$m[1:2]))) g <- g + annotate('text', x = c(1, 2), y = ytop * 0.04, label = unname(LOD[v]), colour = 'grey40', size = 2.8)
  g
}
if (KEY_BARS) {
key_bars <- (bar_panel(M,  'fresh_weight', expression('Fresh weight (g plant'^-1*')'), '(A)') |
         bar_panel(M,  'leaf_area',    expression('Leaf area (cm'^2*' plant'^-1*')'), '(B)') |
         bar_panel(CH, 'proteins',     expression('Proteins (g 100 g'^-1*' FW)'), '(C)')) /
        (bar_panel(CH, 'flav',         expression('Total flavonoids (mg QE kg'^-1*' FW)'), '(D)') |
         bar_panel(CH, 'sugars',       expression('Soluble sugars (g kg'^-1*' FW)'), '(E)') |
         bar_panel(CH, 'carotenoids',  expression('Carotenoids (mg kg'^-1*' FW)'), '(F)'))
ggsave(file.path(OUT, 'Extra_key_responses.png'), key_bars, width = 180, height = 120, units = 'mm', dpi = 600)
 
}

# ---- Figure 1 ----------------------------------------------------------------
vv <- CHEM_DEF$var[CHEM_DEF$table %in% c(2, 3, 7)]
f2 <- rbind(
  data.frame(sp = 'S. vulgaris',   var = vv, d = S1$`delta% S`[match(vv, S1$variable)], p = S1$`Welch p S`[match(vv, S1$variable)]),
  data.frame(sp = 'V. beccabunga', var = vv, d = S1$`delta% V`[match(vv, S1$variable)], p = S1$`Welch p V`[match(vv, S1$variable)]))
f2 <- f2[!is.na(f2$p), ]                                # vitamin B3 not testable in S. vulgaris
f2$sig <- f2$p < 0.05; f2$lab <- ifelse(f2$sig, CHEM_SHORT[f2$var], '')
fig1 <- ggplot(f2, aes(d, -log10(p), colour = sp, shape = interaction(sp, sig))) +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', colour = 'grey50', linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = 'grey75', linewidth = 0.4) +
  geom_point(size = 2.4, stroke = 0.8) +
  geom_text_repel(aes(label = lab), size = 3, colour = 'grey20', min.segment.length = 0.3, seed = 2, show.legend = FALSE) +
  annotate('text', x = Inf, y = -log10(0.05), label = 'p = 0.05', hjust = 1.05, vjust = 1.5, size = 2.8, colour = 'grey40') +
  scale_colour_manual(values = setNames(COL, SPN), name = NULL) +
  scale_shape_manual(values = c('S. vulgaris.TRUE' = 16, 'V. beccabunga.TRUE' = 17, 'S. vulgaris.FALSE' = 1, 'V. beccabunga.FALSE' = 2), guide = 'none') +
  guides(colour = guide_legend(override.aes = list(shape = c(16, 17)))) +
  labs(x = '\u0394% (H/2 vs H)', y = expression(-log[10]~p~"(Welch's t-test)")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.text = element_text(face = 'italic'), legend.background = element_blank())
ggsave(file.path(OUT, 'Figure1_delta_vs_p.png'), fig1, width = 170, height = 110, units = 'mm', dpi = 600)
