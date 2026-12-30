# =============================================================================
# 01_univariate.R : two-way ANOVA (type II), Welch, Games-Howell CLD, assumptions -> Tables 1a-7
# =============================================================================
 
# ---- univariate statistics + assumptions ---------------------------------
S1 <- rbind(
  do.call(rbind, lapply(names(MORPHO), function(v) univariate(M, v, 'growth', desc = M_plants))),
  univariate(HV, 'harvest', 'harvest'),
  do.call(rbind, lapply(CHEM, function(v) univariate(CH, v, 'chemical'))))
rownames(S1) <- NULL
 
ok <- !is.na(S1$`Shapiro-Wilk p (residuals)`)
cat(sprintf('Assumptions: Shapiro-Wilk p<0.05 in %d of %d variables; Brown-Forsythe p<0.05 in %d\n',
            sum(S1$`Shapiro-Wilk p (residuals)`[ok] < 0.05), sum(ok), sum(S1$`Brown-Forsythe p`[ok] < 0.05)))
 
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
 
# Table 1c
chem_row <- function(v, label) { r <- r1(v)
  data.frame(Variable = label,
    `S H` = msd(r$`mean S H`, r$`SD S H`, r$`CLD S H`), `S H/2` = msd(r$`mean S H/2`, r$`SD S H/2`, r$`CLD S H/2`),
    `S DELTA%` = fpct(r$`delta% S`), `S p (Welch)` = fp(r$`Welch p S`),
    `V H` = msd(r$`mean V H`, r$`SD V H`, r$`CLD V H`), `V H/2` = msd(r$`mean V H/2`, r$`SD V H/2`, r$`CLD V H/2`),
    `V DELTA%` = fpct(r$`delta% V`), `V p (Welch)` = fp(r$`Welch p V`),
    Sp = fp(r$`ANOVA p species`), Tr = fp(r$`ANOVA p treatment`), `Sp TIMES Tr` = fp(r$`ANOVA p interaction`), check.names = FALSE) }
TAB[['T1c']] <- chem_row('harvest', 'Yield')

# Tables 2-7: rows = groups and tests, columns = parameters
chem_col <- function(v) { r <- r1(v)
  val <- sapply(GR, function(x) if (is.na(r[[paste('mean', x)]])) unname(LOD[v]) else
    msd(r[[paste('mean', x)]], r[[paste('SD', x)]], r[[paste('CLD', x)]]))
  unname(c(val, fpct(r$`delta% S`), fp(r$`Welch p S`), fpct(r$`delta% V`), fp(r$`Welch p V`),
           fp(r$`ANOVA p species`), fp(r$`ANOVA p treatment`), fp(r$`ANOVA p interaction`))) }
for (t in 2:7) { dd <- CHEM_DEF[CHEM_DEF$table == t, ]
  tb <- data.frame(Group = c('S. vulgaris H', 'S. vulgaris H/2', 'V. beccabunga H', 'V. beccabunga H/2',
                             '\u0394% S. vulgaris', 'p (Welch) S. vulgaris', '\u0394% V. beccabunga', 'p (Welch) V. beccabunga',
                             'ANOVA p species (Sp)', 'ANOVA p treatment (Tr)', 'ANOVA p interaction (Sp \u00d7 Tr)'), check.names = FALSE)
  for (i in seq_len(nrow(dd))) tb[[sprintf('%s (%s)', dd$label[i], dd$unit[i])]] <- chem_col(dd$var[i])
  TAB[[paste0('T', t)]] <- tb }
