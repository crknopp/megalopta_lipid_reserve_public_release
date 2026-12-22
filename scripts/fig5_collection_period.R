# =============================================================================
# Figure 5 — Interannual variation in lipid reserves (M. genalis only; M. amoena has too few
#            bees per collection period)
#
# Collection periods: FA24 = wet 2024, WIN25 = dry 2025, FA25 = wet 2025, WIN26 = dry 2026.
#
# a  Size-adjusted lipid by caste in each collection period: model-estimated means at mean
#    ITD with 95% CI, from the caste x collection period model,
#      log(lipid) ~ log(ITD) + caste * period + (1 | nest)
# b  The social-nest advantage in each collection period: social nests (unweighted
#    queen-worker mean) vs solitary reproductives (95% CI), from the same model.
# Text only:
#    Does the social-nest advantage differ among periods? Joint F-test, same model.
#    Does collection period explain lipid better than season? Kenward-Roger F-test comparing
#    the primary model with a model that replaces season with collection period,
#      log(lipid) ~ log(ITD) + caste + period + (1 | nest)
#    The two wet seasons compared with each other, and the two dry seasons with each other,
#    from that collection-period model.
#    Each wet season vs the two dry seasons pooled, replacing season with a three-level
#    variable (period3 = wet 2024, wet 2025, or dry):
#      all castes:  log(lipid) ~ log(ITD) + caste + period3 + (1 | nest)
#      each caste:  log(lipid) ~ log(ITD) + caste * period3 + (1 | nest)
# These were planned comparisons, so they are not adjusted.
# =============================================================================
source("scripts/00_setup.R")
PER <- c("FA24", "WIN25", "FA25", "WIN26")                 # in order of collection

g <- nb %>% filter(sp == "M. genalis") %>%
  mutate(period = factor(collection_period, levels = PER),
         period3 = factor(ifelse(season == "Dry", "Dry", collection_period), levels = c("Dry", "FA24", "FA25")))
tidy <- function(r, ...) data.frame(..., pct = pct(r$estimate), lo = pct(r$lower.CL), hi = pct(r$upper.CL), p = r$p.value)

# ---- a: lipid by caste and collection period -------------------------------------
mp <- lmer(log_fb ~ log_itd + grp * period + (1 | nest_id), data = g)
E <- as.data.frame(summary(emmeans(mp, ~ grp | period))) %>%
  transmute(caste = grp, period, mg = exp(emmean) * 1000, lo = exp(lower.CL) * 1000, hi = exp(upper.CL) * 1000) %>%
  left_join(g %>% count(caste = grp, period, name = "n"), by = c("caste", "period"))

# ---- Text only: each wet season vs the two dry seasons pooled -------------------
m3  <- lmer(log_fb ~ log_itd + grp + period3 + (1 | nest_id), data = g)
m3i <- lmer(log_fb ~ log_itd + grp * period3 + (1 | nest_id), data = g)
wp <- as.data.frame(summary(contrast(emmeans(m3, ~ period3), "trt.vs.ctrl", ref = 1, adjust = "none"), infer = TRUE))
wc <- as.data.frame(summary(contrast(emmeans(m3i, ~ period3 | grp), "trt.vs.ctrl", ref = 1, adjust = "none"), infer = TRUE))
W <- bind_rows(tidy(wp, caste = "All castes", wet = sub(" - Dry", "", wp$contrast)),
               tidy(wc, caste = as.character(wc$grp), wet = sub(" - Dry", "", wc$contrast)))

# Text only: the two wet seasons compared with each other, and the two dry seasons with
# each other, from the collection-period model. Weights are in the order of PER.
m4 <- lmer(log_fb ~ log_itd + grp + period + (1 | nest_id), data = g)
PC <- tidy(summary(contrast(emmeans(m4, ~ period), list("FA25 vs FA24" = c(-1, 0, 1, 0))), infer = TRUE))
DD <- tidy(summary(contrast(emmeans(m4, ~ period), list("WIN26 vs WIN25" = c(0, -1, 0, 1))), infer = TRUE))
# Text only: does collection period explain lipid better than season? Kenward-Roger F-test
# comparing the collection-period model with the primary model.
ms <- lmer(PRIMARY, data = g)
kr <- pbkrtest::KRmodcomp(m4, ms)$test["Ftest", ]
PS <- data.frame(F = kr$stat, df1 = kr$ndf, df2 = kr$ddf, p = kr$p.value)

# ---- b: social-nest advantage in each collection period ------------------------------
gp <- as.data.frame(summary(contrast(emmeans(mp, ~ grp | period), SOC), infer = TRUE))
G <- tidy(gp, when = as.character(gp$period))
gi <- test(contrast(emmeans(mp, ~ grp * period), interaction = list(grp = SOC, period = "pairwise")), joint = TRUE)
GI <- data.frame(F = gi$F.ratio, df1 = gi$df1, df2 = gi$df2, p = gi$p.value)

# ---- Results table ---------------------------------------------------------------
LAB <- c(FA24 = "wet 2024", WIN25 = "dry 2025", FA25 = "wet 2025", WIN26 = "dry 2026")
CASTE <- c("All castes" = "All castes", "Queen" = "Queens", "Worker" = "Workers", "Solitary repro" = "Solitary reproductives")
nc <- c("All castes" = nrow(g), table(as.character(g$grp)))
print_results(bind_rows(
  res("a", "M. genalis", paste0(CASTE[as.character(E$caste)], ", ", LAB[as.character(E$period)], " (point)"),
      "mg, model estimate at mean ITD", E$mg, E$lo, E$hi, n = E$n),
  res("text", "M. genalis", paste0(CASTE[W$caste], ": ", LAB[W$wet], " vs the two dry seasons"), "% difference",
      W$pct, W$lo, W$hi, "Kenward-Roger t, unadjusted", p = W$p, n = as.integer(nc[W$caste])),
  res("text", "M. genalis", "All castes: wet 2025 vs wet 2024", "% difference",
      PC$pct, PC$lo, PC$hi, "Kenward-Roger t, unadjusted", p = PC$p, n = nrow(g)),
  res("text", "M. genalis", "All castes: dry 2026 vs dry 2025", "% difference", DD$pct, DD$lo, DD$hi,
      "Kenward-Roger t, unadjusted", p = DD$p, n = nrow(g)),
  res("text", "M. genalis", "Collection period vs wet/dry season (does period explain lipid better?)", "F test",
      test = "Kenward-Roger F (model comparison)", stat = PS$F, df1 = PS$df1, df2 = PS$df2, p = PS$p, n = nrow(g)),
  res("b", "M. genalis", paste0("Social nests vs solitary, ", LAB[G$when]), "% difference", G$pct, G$lo, G$hi,
      "Kenward-Roger t, unadjusted", p = G$p, n = nrow(g)),
  res("text", "M. genalis", "Social-nest advantage differs among periods", "F test",
      test = "Kenward-Roger F (joint interaction contrasts)", stat = GI$F, df1 = GI$df1, df2 = GI$df2, p = GI$p,
      n = nrow(g))))

# ---- Panel a -------------------------------------------------------------------------
dg <- position_dodge(width = 0.45)
LEG <- c("Queen", "Worker", "Solitary repro.")
pa <- ggplot(E, aes(as.numeric(period), mg, colour = caste, shape = caste)) +
  geom_rect(data = data.frame(x = 1:4, s = c("Wet", "Dry", "Wet", "Dry")),         # season shading
            aes(xmin = x - 0.45, xmax = x + 0.45, ymin = -Inf, ymax = Inf, fill = s), inherit.aes = FALSE) +
  scale_fill_manual(values = SEAS_BG, guide = "none") +
  geom_line(aes(group = caste), position = dg, linewidth = 0.4, alpha = 0.7) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = dg, linewidth = 0.45) +
  geom_point(position = dg, size = 1.4) +
  scale_colour_manual(values = COL, labels = LEG) + scale_shape_manual(values = SHP, labels = LEG) +
  scale_x_continuous(breaks = 1:4, labels = c("Wet\n2024", "Dry\n2025", "Wet\n2025", "Dry\n2026"),
                     expand = expansion(add = 0.3)) +
  scale_y_continuous(labels = num, expand = expansion(mult = c(0.04, 0.04))) +
  labs(x = NULL, y = "Size-adjusted lipid (mg)") + theme_fb() +
  theme(legend.position = "top", legend.justification = c(0, 1), legend.margin = margin(0, 0, -4, 0),
        legend.key.width = unit(9, "pt"), legend.spacing.x = unit(1, "pt"), axis.text.x = element_text(lineheight = 0.9))

# ---- Panel b -------------------------------------------------------------------------
SHOW <- c(FA24 = "Wet 2024", WIN25 = "Dry 2025", FA25 = "Wet 2025", WIN26 = "Dry 2026")
pb_d <- G %>% mutate(lab = factor(SHOW[when], levels = rev(SHOW[PER])),
                     kind = ifelse(grepl("^FA", when), "Wet", "Dry"))
pb <- ggplot(pb_d, aes(pct, lab, colour = kind)) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.55) + geom_point(size = 1.4) +
  scale_x_continuous(labels = num) +
  scale_colour_manual(values = SEAS, guide = "none") +
  labs(x = "Social nest vs solitary (%)", y = NULL) + theme_fb()

fig <- (pa | pb) + plot_layout(widths = c(1.25, 0.9)) + plot_annotation(tag_levels = "a")
save_fig(fig, "Fig5", 174, 77)
