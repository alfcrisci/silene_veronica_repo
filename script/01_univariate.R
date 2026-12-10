# =============================================================================
# 01_univariate.R : two-way ANOVA (type II), Welch, Games-Howell CLD, assumptions,
#                   total content per plant -> Supplementary S1, S2; Tables 1a-13
# =============================================================================
 
# ---- S1: univariate statistics + assumptions ---------------------------------
S1 <- rbind(
  do.call(rbind, lapply(names(MORPHO), function(v) univariate(M, v, 'morpho'))),
  univariate(HV, 'harvest', 'harvest'),
  do.call(rbind, lapply(CHEM, function(v) univariate(CH, v, 'chem'))))
rownames(S1) <- NULL
S1$`Welch p S`[S1$variable == 'frap'] <- NA
 
ok <- !is.na(S1$`Shapiro-Wilk p (residuals)`)
cat(sprintf('Assumptions: Shapiro-Wilk p<0.05 in %d of %d variables; Brown-Forsythe p<0.05 in %d\n',
            sum(S1$`Shapiro-Wilk p (residuals)`[ok] < 0.05), sum(ok), sum(S1$`Brown-Forsythe p`[ok] < 0.05)))
 
# ---- S2: total content per plant ---------------------------------------------
S2 <- do.call(rbind, lapply(seq_len(nrow(CHEM_DEF)), function(i) per_plant(CHEM_DEF$var[i], CHEM_DEF$f[i])))
S2 <- cbind(S2[1], table = CHEM_DEF$table + 6, S2[-1]); rownames(S2) <- NULL
 
# ---- Manuscript tables --------------------------------------------------------
r1 <- function(v) S1[S1$variable == v, ]
TAB <- list()
 
# Table 1a: rows = groups, columns = traits
TAB[['T1a']] <- data.frame(Group = c('S. vulgaris H', 'S. vulgaris H/2', 'V. beccabunga H', 'V. beccabunga H/2'), check.names = FALSE)
for (v in names(MORPHO)) { r <- r1(v)
  TAB[['T1a']][[paste(MORPHO[v], MORPHO_UNIT[v])]] <- sapply(GR, function(x) msd(r[[paste('mean', x)]], r[[paste('SD', x)]], r[[paste('CLD', x)]])) }
 
# Table 1b: within-species delta and Welch, two-way ANOVA
TAB[['T1b']] <- do.call(rbind, lapply(names(MORPHO), function(v) { r <- r1(v)
  data.frame(Parameter = MORPHO[v], `DELTA% S. vulgaris` = fpct(r$`delta% S`), `p (Welch) S` = fp(r$`Welch p S`, 3),
             `DELTA% V. beccabunga` = fpct(r$`delta% V`), `p (Welch) V` = fp(r$`Welch p V`, 3),
             `ANOVA p species` = fp(r$`ANOVA p species`, 3), `ANOVA p treatment` = fp(r$`ANOVA p treatment`, 3),
             `ANOVA p interaction` = fp(r$`ANOVA p interaction`, 3), check.names = FALSE) }))
 
# Tables 1c, 2-7 (same layout)
chem_row <- function(v, label) { r <- r1(v)
  data.frame(Variable = label,
    `S H` = msd(r$`mean S H`, r$`SD S H`, r$`CLD S H`), `S H/2` = msd(r$`mean S H/2`, r$`SD S H/2`, r$`CLD S H/2`),
    `S DELTA%` = fpct(r$`delta% S`), `S p (Welch)` = fp(r$`Welch p S`),
    `V H` = msd(r$`mean V H`, r$`SD V H`, r$`CLD V H`), `V H/2` = msd(r$`mean V H/2`, r$`SD V H/2`, r$`CLD V H/2`),
    `V DELTA%` = fpct(r$`delta% V`), `V p (Welch)` = fp(r$`Welch p V`),
    Sp = fp(r$`ANOVA p species`), Tr = fp(r$`ANOVA p treatment`), `Sp TIMES Tr` = fp(r$`ANOVA p interaction`), check.names = FALSE) }
TAB[['T1c']] <- chem_row('harvest', 'Yield')
for (t in 2:7) { dd <- CHEM_DEF[CHEM_DEF$table == t, ]
  TAB[[paste0('T', t)]] <- do.call(rbind, lapply(seq_len(nrow(dd)), function(i) chem_row(dd$var[i], sprintf('%s (%s)', dd$label[i], dd$unit[i])))) }
 
# Tables 8-13: total content per plant
for (t in 8:13) { dd <- CHEM_DEF[CHEM_DEF$table == t - 6, ]
  TAB[[paste0('T', t)]] <- do.call(rbind, lapply(seq_len(nrow(dd)), function(i) { r <- S2[S2$variable == dd$var[i], ]
    data.frame(Variable = sprintf('%s (%s)', dd$label[i], dd$pp_unit[i]),
      `S H` = msd(r$`total S H`, r$`SE S H`), `S H/2` = msd(r$`total S H/2`, r$`SE S H/2`), `S DELTA%` = fpct(r$`delta% S`), `S p` = fp(r$`p S`),
      `V H` = msd(r$`total V H`, r$`SE V H`), `V H/2` = msd(r$`total V H/2`, r$`SE V H/2`), `V DELTA%` = fpct(r$`delta% V`), `V p` = fp(r$`p V`),
      check.names = FALSE) })) }
