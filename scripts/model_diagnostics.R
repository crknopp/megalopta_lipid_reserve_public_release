# =============================================================================
# model_diagnostics.R — checks of model assumptions reported in the Methods
#
#   1. Primary model, each species: quantile-quantile and residual plots
#      (saved as figures/diagnostics/residual_qq.png)
#   2. M. genalis: is residual variance similar among castes and between seasons?
#      Fligner-Killeen tests for the primary model and the caste x season interaction model
#   3. M. amoena: residuals are mildly right-skewed, so the planned contrast between social
#      nests and solitary reproductives is repeated without the two largest residuals
#   4. Brood models (Figure 6): is there remaining overdispersion? Dispersion should be
#      about 1
# =============================================================================
source("scripts/00_setup.R")
dir.create(file.path(FIGS, "diagnostics"), showWarnings = FALSE)
primary <- function(d) lmer(PRIMARY, data = d)

# ---- 1. Quantile-quantile and residual plots -----------------------------------------
png(file.path(FIGS, "diagnostics", "residual_qq.png"), width = 1800, height = 1200, res = 200)
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (spn in levels(nb$sp)) {
  m <- primary(filter(nb, sp == spn)); r <- residuals(m)
  qqnorm(r, main = spn, cex = 0.6); qqline(r)
  plot(fitted(m), r, xlab = "Fitted log lipid", ylab = "Residual", main = spn, cex = 0.6); abline(h = 0, lty = 2)
}
invisible(dev.off())

# ---- 2. M. genalis: Fligner-Killeen tests ---------------------------------------------
g <- nb %>% filter(sp == "M. genalis")
FK <- bind_rows(lapply(list(primary = primary(g),
                            `caste x season` = lmer(log_fb ~ log_itd + grp * season + (1 | nest_id), data = g)),
                       function(m) data.frame(n = nrow(g),
                                              p_by_caste  = fligner.test(residuals(m), g$grp)$p.value,
                                              p_by_season = fligner.test(residuals(m), g$season)$p.value)),
                .id = "M. genalis model")
print(FK %>% mutate(across(starts_with("p_"), ~ signif(.x, 2))), row.names = FALSE)

# ---- 3. M. amoena: social-nest contrast without the two largest residuals ------------
a  <- nb %>% filter(sp == "M. amoena")
ma <- primary(a)
top2 <- a$bee_id[order(-residuals(ma))[1:2]]
soc <- function(m) summary(contrast(emmeans(m, ~ grp), SOC), infer = TRUE)
for (x in list(list("all bees", ma), list(paste("without", paste(top2, collapse = ", ")),
                                          primary(filter(a, !bee_id %in% top2))))) {
  s <- soc(x[[2]])
  cat(sprintf("M. amoena social nests vs solitary, %s: %+.0f%% (%+.0f to %+.0f), P = %.3f\n",
              x[[1]], pct(s$estimate), pct(s$lower.CL), pct(s$upper.CL), s$p.value))
}

# ---- 4. Brood models: dispersion ------------------------------------------------------
nests <- nests_all %>% filter(species == "M. genalis", season == "Dry")
for (f in list(n_developing_brood ~ type, n_developing_brood ~ type + offset(log(n_females)))) {
  m <- MASS::glm.nb(f, data = nests)
  cat(sprintf("brood %-50s dispersion = %.2f (n = %d nests)\n", deparse(f),
              sum(residuals(m, "pearson")^2) / df.residual(m), nrow(nests)))
}
