# =============================================================================
# Figure 2 — Lipid reserves and body size
#
# Primary model, fitted separately by species:
#   log(lipid) ~ log(ITD) + caste + season + (1 | nest)
#   caste = queen, worker, or solitary reproductive; season = wet or dry;
#   (1 | nest) = nest as a random effect
#
# a     Variance in lipid explained uniquely by body size, caste, or season: the drop in
#       marginal R2 (Nakagawa and Schielzeth 2013) when that term is removed from the
#       primary model. Asterisks are from Kenward-Roger F-tests.
# b     Lipid against intertegular distance (ITD) on log-log axes; each point is one bee.
#       Solid line: the model-estimated scaling relationship, adjusted for caste and season,
#       with its 95% CI (gray band). Its slope is the scaling exponent, which is compared
#       with 3, the value expected if lipid were a constant fraction of body volume
#       (isometric scaling).
#       Dashed line: isometry (slope = 3), crossing the fitted line at mean ITD.
# =============================================================================
source("scripts/00_setup.R")

terms <- c("Body size (log ITD)" = "log_itd", "Caste" = "grp", "Season" = "season")

slope <- list(); vexp <- list(); mods <- list()
for (spn in levels(nb$sp)) {
  d <- nb %>% filter(sp == spn)
  m <- lmer(PRIMARY, data = d)
  mods[[spn]] <- m
  s <- summary(m, ddf = KR)$coefficients["log_itd", ]; df <- s[["df"]]; q <- qt(0.975, df)
  slope[[spn]] <- data.frame(species = spn, slope = s[["Estimate"]],
    lo = s[["Estimate"]] - q * s[["Std. Error"]], hi = s[["Estimate"]] + q * s[["Std. Error"]],
    p_vs_3 = 2 * pt(-abs((s[["Estimate"]] - 3) / s[["Std. Error"]]), df), n = nobs(m))
  for (k in seq_along(terms))
    vexp[[length(vexp) + 1]] <- data.frame(species = spn, term = names(terms)[k],
      r2_unique = r2_unique(m, terms[[k]]), kr_F(m, terms[[k]]))
}
SL <- bind_rows(slope); VE <- bind_rows(vexp)
print_results(bind_rows(
  res("a", VE$species, paste0(VE$term, ": variance explained uniquely"), "% of variance (marginal R2)",
      100 * VE$r2_unique, test = "Kenward-Roger F", stat = VE$F, df1 = VE$df1, df2 = VE$df2, p = VE$p,
      n = SL$n[match(VE$species, SL$species)]),
  res("b", SL$species, "Scaling exponent of lipid on ITD (line slope)", "log-log slope",
      SL$slope, SL$lo, SL$hi, n = SL$n),
  res("b", SL$species, "Scaling exponent vs 3 (proportional to body volume)", "log-log slope",
      SL$slope, test = "Kenward-Roger t, vs 3", p = SL$p_vs_3, n = SL$n)))

# ---- Panel a: variance explained uniquely by each predictor -------------------
pa_d <- VE %>% mutate(term = factor(sub(" \\(log ITD\\)", "", term), levels = rev(c("Body size", "Caste", "Season"))),
                      species = factor(species, levels = levels(nb$sp)))
dg <- position_dodge(width = 0.72)
pa <- ggplot(pa_d, aes(100 * r2_unique, term, fill = species, group = factor(species, levels = rev(levels(nb$sp))))) +
  geom_col(position = dg, width = 0.68) +
  geom_text(aes(label = stars(p)), position = dg, hjust = -0.25, vjust = 0.75, size = 8 / .pt) +
  scale_fill_manual(values = SPC) +
  scale_x_continuous(limits = c(0, 26), breaks = seq(0, 25, 5), expand = expansion(mult = c(0, 0))) +
  labs(x = "Variance explained (%)", y = NULL, title = " ") + theme_fb() +
  theme(legend.position = c(1, 0.02), legend.justification = c(1, 0),
        legend.text = element_text(face = "italic", size = 8), axis.ticks.y = element_blank())

# ---- Panel b: lipid against ITD, one plot per species --------------------------
panel_allometry <- function(spn, y_title = TRUE) {
  d <- nb %>% filter(sp == spn)
  xr <- exp(seq(min(d$log_itd), max(d$log_itd), length.out = 30))
  # Fitted line and 95% CI, averaged over castes and seasons in proportion to the number of
  # bees in each
  pred <- function(x) summary(emmeans(mods[[spn]], ~ log_itd, at = list(log_itd = x), weights = "proportional"))
  fit <- pred(log(xr)) %>%
    transmute(itd = exp(log_itd), fb = exp(emmean) * 1000, lo = exp(lower.CL) * 1000, hi = exp(upper.CL) * 1000)
  # Isometry (slope = 3), crossing the fitted line at mean ITD
  c0 <- pred(mean(d$log_itd))$emmean
  ln <- bind_rows(fit %>% transmute(itd, fb, type = "Fitted slope (95% CI)"),
                  data.frame(itd = xr, fb = exp(c0 + 3 * (log(xr) - mean(d$log_itd))) * 1000,
                             type = "Isometry (slope = 3)"))
  ggplot(d, aes(itd, fb_mg)) +
    geom_ribbon(data = fit, aes(itd, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey70", alpha = 0.35) +
    geom_point(aes(colour = grp, shape = grp), alpha = 0.85, size = 1.7, stroke = 0) +
    geom_line(data = ln, aes(itd, fb, linetype = type), colour = "black", linewidth = 0.5) +
    annotate("text", x = min(d$itd), y = max(c(d$fb_mg, ln$fb, fit$hi)) * 1.12, label = spn,
             hjust = 0, vjust = 1, fontface = "italic", size = 8 / .pt) +    # species name inside the panel
    scale_colour_manual(values = COL, labels = CASTE_LAB) +
    scale_shape_manual(values = SHP, labels = CASTE_LAB) +
    scale_linetype_manual(values = c("Fitted slope (95% CI)" = "solid", "Isometry (slope = 3)" = "22")) +
    guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1),
           linetype = guide_legend(order = 2, override.aes = list(linewidth = 0.4))) +
    scale_x_log10(breaks = if (spn == "M. genalis") c(2.4, 2.8, 3.2) else c(2, 2.2, 2.4, 2.6)) +
    scale_y_log10(breaks = c(1, 2, 5, 10), expand = expansion(mult = c(0.04, 0.04))) +
    labs(x = "Intertegular distance (mm)", y = if (y_title) "Abdominal lipid (mg)" else NULL) +
    theme_fb()
}

# The two species' plots form panel b (one letter for the pair) and share one legend above
# them: castes on the first row, line types on the second.
pb <- (panel_allometry("M. genalis") | panel_allometry("M. amoena", y_title = FALSE)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -4, 0), legend.spacing.y = unit(5, "pt"),
        legend.key.width = unit(14, "pt"), legend.key.height = unit(8, "pt"))
fig <- wrap_plots(pa, pb, widths = c(0.95, 2)) + plot_annotation(tag_levels = list(c("a", "b", "")))
save_fig(fig, "Fig2", 174, 66)
