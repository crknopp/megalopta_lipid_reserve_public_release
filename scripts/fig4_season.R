# =============================================================================
# Figure 4 — Seasonal variation in lipid reserves
# M. genalis (a, b), M. amoena (c, d); all models fitted separately by species
#
# a, c  Wet-dry difference in size-adjusted lipid (%, 95% CI).
#         All castes: the primary model,
#           log(lipid) ~ log(ITD) + caste + season + (1 | nest)
#         Each caste, and social nests (unweighted queen-worker mean): the caste x season
#         interaction model,
#           log(lipid) ~ log(ITD) + caste * season + (1 | nest)
#       These were planned comparisons, so they are not adjusted. A comparison is shown only
#       if both seasons have at least five bees.
# b, d  Size-adjusted lipid by caste and season, from the interaction model. Points are
#       individual bees, each adjusted to her species' mean ITD:
#         lipid x exp(b * (mean log ITD - log ITD)), b = the model's log(ITD) coefficient
#       Bars are model-estimated means at mean ITD.
# Text only (M. genalis), from the interaction model:
#       whether castes differed in their seasonal change (F-test for the interaction);
#       the social-nest advantage over solitary reproductives in each season;
#       whether that advantage changed between seasons.
#       M. amoena has too few bees in social nests per season to test these.
# =============================================================================
source("scripts/00_setup.R")

# ---- Models --------------------------------------------------------------------
seas <- list(); adj <- list(); bars <- list()
for (spn in levels(nb$sp)) {
  d <- nb %>% filter(sp == spn)
  m <- lmer(PRIMARY, data = d)
  ep <- as.data.frame(summary(contrast(emmeans(m, ~ season), method = list("Wet vs Dry" = c(-1, 1))), infer = TRUE))
  seas[[length(seas) + 1]] <- data.frame(species = spn, caste = "All castes pooled", pct = pct(ep$estimate),
                                         lo = pct(ep$lower.CL), hi = pct(ep$upper.CL), p = ep$p.value, n = nobs(m))
  # wet-dry difference within each caste, from the caste x season interaction model
  mw <- lmer(log_fb ~ log_itd + grp * season + (1 | nest_id), data = d)
  # each bee's lipid adjusted to mean ITD, for panels b, d
  adj[[spn]] <- d %>% mutate(fb_adj = fb_mg * exp(fixef(mw)[["log_itd"]] * (mean(log_itd) - log_itd)))
  bars[[spn]] <- as.data.frame(emmeans(mw, ~ grp * season)) %>% transmute(grp, season, est = exp(emmean) * 1000)
  ew <- as.data.frame(summary(contrast(emmeans(mw, ~ season | grp), method = list("Wet vs Dry" = c(-1, 1))), infer = TRUE))
  # M. genalis only: M. amoena has fewer than five bees in most castes per season
  if (spn == "M. genalis") {
    IX <- cbind(species = spn, kr_F(mw, "grp:season"))
    ss <- as.data.frame(summary(contrast(emmeans(mw, ~ grp | season), SOC), infer = TRUE))
    si <- as.data.frame(summary(contrast(emmeans(mw, ~ grp * season),
                                         interaction = list(grp = SOC, season = list("Wet vs dry" = c(-1, 1)))), infer = TRUE))
    SO <- data.frame(species = spn, when = c(paste(ss$season, "season"), "Change, wet vs dry"),
                     pct = pct(c(ss$estimate, si$estimate)), lo = pct(c(ss$lower.CL, si$lower.CL)),
                     hi = pct(c(ss$upper.CL, si$upper.CL)), p = c(ss$p.value, si$p.value))
  }
  # wet-dry difference for social nests (unweighted queen-worker mean); weights are in the
  # order queen, worker, solitary (dry), then queen, worker, solitary (wet)
  sw <- as.data.frame(summary(contrast(emmeans(mw, ~ grp * season),
                                       list(s = c(-0.5, -0.5, 0, 0.5, 0.5, 0))), infer = TRUE))
  nsoc <- table(factor(d$season[d$grp != "Solitary repro"], levels = c("Dry", "Wet")))
  ok <- min(nsoc) >= MIN_N
  seas[[length(seas) + 1]] <- data.frame(species = spn, caste = "Social nests",
    pct = if (ok) pct(sw$estimate) else NA, lo = if (ok) pct(sw$lower.CL) else NA,
    hi = if (ok) pct(sw$upper.CL) else NA, p = if (ok) sw$p.value else NA, n = sum(nsoc))
  for (g in LV3) {
    dg <- d %>% filter(grp == g); r <- ew[ew$grp == g, ]
    ok <- min(table(factor(dg$season, levels = c("Dry", "Wet")))) >= MIN_N
    seas[[length(seas) + 1]] <- data.frame(species = spn, caste = g,
      pct = if (ok) pct(r$estimate) else NA, lo = if (ok) pct(r$lower.CL) else NA,
      hi = if (ok) pct(r$upper.CL) else NA, p = if (ok) r$p.value else NA, n = nrow(dg))
  }
}
SE <- bind_rows(seas)

# ---- Results table ---------------------------------------------------------------
PAN <- c("M. genalis" = "a", "M. amoena" = "c"); PANB <- c("M. genalis" = "b", "M. amoena" = "d")
CASTE <- c("All castes pooled" = "All castes", "Social nests" = "Social nests (queen-worker mean)",
           "Queen" = "Queens", "Worker" = "Workers", "Solitary repro" = "Solitary reproductives")
nsp <- table(nb$sp)
bar_rows <- bind_rows(lapply(levels(nb$sp), function(spn) {
  b <- bars[[spn]]; nn <- table(adj[[spn]]$grp, adj[[spn]]$season)
  b <- b[nn[cbind(as.character(b$grp), as.character(b$season))] >= MIN_N, ]   # bars only for groups of at least five bees
  res(PANB[[spn]], spn, paste0(CASTE[as.character(b$grp)], ", ", tolower(b$season), " season mean (bar)"),
      "mg, model estimate at mean ITD", b$est, n = as.integer(nn[cbind(as.character(b$grp), as.character(b$season))]))
}))
print_results(bind_rows(
  res(PAN[SE$species], SE$species, paste0(CASTE[SE$caste], ": wet vs dry season"), "% difference",
      SE$pct, SE$lo, SE$hi, ifelse(SE$caste == "All castes pooled", "Kenward-Roger t (model without caste x season)",
                                   "Kenward-Roger t (caste x season model)"), p = SE$p, n = SE$n),
  res("text", IX$species, "Caste x season interaction", "F test", test = "Kenward-Roger F",
      stat = IX$F, df1 = IX$df1, df2 = IX$df2, p = IX$p, n = as.integer(nsp[IX$species])),
  res("text", SO$species, paste0("Social nests vs solitary: ", sub("change, wet vs dry", "change in advantage, wet vs dry", tolower(SO$when))),
      "% difference", SO$pct, SO$lo, SO$hi, "Kenward-Roger t (caste x season model)", p = SO$p,
      n = as.integer(nsp[SO$species])),
  bar_rows))

# ---- Panels ------------------------------------------------------------------
# a, c: wet-dry difference (%, 95% CI)
panel_season_forest <- function(spn) {
  s <- SE %>% filter(species == spn) %>%
    mutate(caste = sub("All castes pooled", "All castes", sub("Solitary repro", "Solitary repro.", caste)),
           caste = sub("Social nests", "Social nests (Q + W)", caste),
           lab = factor(caste, levels = rev(c("All castes", "Social nests (Q + W)", "Queen", "Worker", "Solitary repro."))),
           col = case_when(caste == "All castes" ~ "black", grepl("^Social", caste) ~ "grey30",
                           TRUE ~ COL[sub("Solitary repro.", "Solitary repro", caste, fixed = TRUE)]))
  ggplot(s, aes(y = lab)) +
    geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
    geom_segment(data = filter(s, !is.na(p)), aes(x = lo, xend = hi, yend = lab, colour = col), linewidth = 0.6) +
    geom_point(data = filter(s, !is.na(p)), aes(x = pct, colour = col), size = 1.5) +
    geom_label(data = filter(s, is.na(p)), aes(x = 50, label = "insufficient n"), hjust = 0.5,
               size = 8 / .pt, colour = "grey45", fill = "white", linewidth = 0) +   # white box so the dashed line does not cross the text
    scale_colour_identity() + scale_y_discrete(limits = levels(s$lab)) + scale_x_continuous(labels = num) +
    coord_cartesian(xlim = c(-35, 135)) +
    labs(x = "Wet vs dry season (%)", y = NULL, title = " ") + theme_fb()   # blank title aligns rows with b, d
}

# b, d: size-adjusted lipid by caste and season
panel_group_season <- function(spn) {
  d <- adj[[spn]] %>% add_count(grp, season) %>% mutate(xl = paste0(season, "\n(", n, ")"))
  md <- bars[[spn]] %>% left_join(distinct(d, grp, season, xl, n), by = c("grp", "season")) %>%
    filter(n >= MIN_N)                                              # no bar for groups of fewer than five bees
  ggplot(d, aes(xl, fb_adj, colour = grp, shape = grp)) +
    geom_point(aes(alpha = season), position = position_jitter(width = 0.13, height = 0, seed = 5), size = 0.9, stroke = 0) +
    geom_errorbar(data = md, aes(y = est, ymin = est, ymax = est), colour = "black", width = 0.55, linewidth = 0.6) +
    scale_alpha_manual(values = c(Dry = 0.45, Wet = 0.85)) +
    scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
    scale_y_continuous(labels = num, expand = expansion(mult = c(0.04, 0.06))) +
    facet_grid(. ~ grp, scales = "free_x", space = "free_x",
               labeller = as_labeller(setNames(c("Queen", "Worker", "Solitary"), LV3))) +
    labs(x = NULL, y = "Size-adjusted lipid (mg)", title = " ") + theme_fb() +
    theme(panel.spacing = unit(0.3, "lines"), axis.text.x = element_text(lineheight = 0.9))
}

# One row per species, named at the far left. free() stops the caste names above b and d from
# shifting the x axes of a and c.
fig <- wrap_plots(row_label("M. genalis"), free(panel_season_forest("M. genalis")), panel_group_season("M. genalis"),
                  row_label("M. amoena"),  free(panel_season_forest("M. amoena")),  panel_group_season("M. amoena"),
                  ncol = 3, widths = c(0.06, 1, 1.5)) +
  plot_annotation(tag_levels = list(c("", "a", "b", "", "c", "d")))
save_fig(fig, "Fig4", 174, 120)
