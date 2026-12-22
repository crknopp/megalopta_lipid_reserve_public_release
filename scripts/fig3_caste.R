# =============================================================================
# Figure 3 — Lipid reserve variation by caste
# M. genalis (a-c), M. amoena (d-f)
#
# a, b, d, e use the primary model, fitted separately by species:
#   log(lipid) ~ log(ITD) + caste + season + (1 | nest)
#
# a, d  Differences in size-adjusted lipid (%). Above the line: the planned contrast between
#       social nests (unweighted mean of the queen and worker estimates) and solitary
#       reproductives (95% CI). Below the line: pairwise caste comparisons (Tukey-adjusted
#       95% CI).
# b, e  Size-adjusted lipid by caste. Points are individual bees, each adjusted to her
#       species' mean ITD:
#         lipid x exp(b * (mean log ITD - log ITD)), b = the model's log(ITD) coefficient
#       Bars are model-estimated means at mean ITD.
# c, f  Queens and the geometric mean of their own workers, for nests with a queen and at
#       least one worker. Linear model with nest as a fixed effect:
#         log(lipid) ~ log(ITD) + nest + caste (queen vs worker)
#       Queens are shown as measured; workers are scaled to their own queen's size:
#         worker lipid x (queen ITD / worker ITD)^b, b = this model's log(ITD) coefficient
#       Bars are geometric means across nests.
# =============================================================================
source("scripts/00_setup.R")

# ---- Models --------------------------------------------------------------------
paired <- list(); paired_data <- list(); paired_slope <- list(); forest <- list(); adj_grp <- list(); bar_grp <- list()
for (spn in levels(nb$sp)) {
  d  <- nb %>% filter(sp == spn)
  m3 <- lmer(PRIMARY, data = d)
  adj_grp[[spn]] <- d %>% mutate(fb_adj = fb_mg * exp(fixef(m3)[["log_itd"]] * (mean(log_itd) - log_itd)))
  bar_grp[[spn]] <- as.data.frame(emmeans(m3, ~ grp)) %>% transmute(g = as.character(grp), est = exp(emmean) * 1000)
  # Pairwise caste comparisons (Tukey-adjusted), in the order queen vs worker, queen vs
  # solitary, worker vs solitary
  pr <- summary(pairs(emmeans(m3, ~ grp), adjust = "tukey"), infer = TRUE)
  # Planned contrast: social nests vs solitary reproductives. This is a single comparison, so
  # it is not adjusted.
  so <- summary(contrast(emmeans(m3, ~ grp), SOC), infer = TRUE)
  # % differences for panels a, d (first group relative to the second), kept only when each
  # group has at least five bees
  ng <- table(d$grp)
  ok <- c(min(ng[["Queen"]] + ng[["Worker"]], ng[["Solitary repro"]]), min(ng[c("Queen", "Solitary repro")]),
          min(ng[c("Worker", "Solitary repro")]), min(ng[c("Queen", "Worker")])) >= MIN_N
  eff <- function(r, lab) data.frame(species = spn, effect = lab, pct = pct(r$estimate), lo = pct(r$lower.CL),
                                     hi = pct(r$upper.CL), p = r$p.value)
  forest[[spn]] <- bind_rows(eff(so, "Social nests vs solitary"), eff(pr[2, ], "Queen vs solitary"),
                             eff(pr[3, ], "Worker vs solitary"), eff(pr[1, ], "Queen vs worker")) %>%
    mutate(across(c(pct, lo, hi, p), ~ ifelse(ok, .x, NA)))

  qw <- d %>% filter(grp %in% c("Queen", "Worker")) %>% group_by(nest_id) %>%
    filter(n_distinct(grp) == 2) %>% ungroup() %>% mutate(grp = factor(grp, levels = c("Worker", "Queen")))
  mp <- lm(log_fb ~ log_itd + factor(nest_id) + grp, data = qw)
  k  <- n_distinct(qw$nest_id)
  tp <- term_ci(mp, "grpQueen")
  if (k < MIN_N) tp[c("pct", "lo", "hi", "p")] <- NA                # too few nests to test
  paired[[spn]] <- tp                                              # queens relative to their own workers
  # For plotting, each worker is scaled to her own queen's size: the lipid she would be
  # expected to hold if she were as large as the queen
  b_itd <- coef(mp)[["log_itd"]]
  paired_data[[spn]] <- qw %>% group_by(nest_id) %>%
    mutate(q_itd = log_itd[grp == "Queen"][1],
           fb_adj = exp(log_fb + b_itd * (q_itd - log_itd)) * 1000) %>% ungroup()
  paired_slope[[spn]] <- b_itd
}
FO <- bind_rows(forest)

# ---- Results table ---------------------------------------------------------------
gm <- function(x) exp(mean(log(x)))                              # geometric mean, because lipid is log-transformed
paired_means <- function(spn) paired_data[[spn]] %>% group_by(nest_id) %>%
  summarise(q = fb_adj[grp == "Queen"][1], w = gm(fb_adj[grp == "Worker"]), .groups = "drop")
out <- list()
for (spn in levels(nb$sp)) {
  e <- FO %>% filter(species == spn); n_bees <- nrow(adj_grp[[spn]])
  out[[length(out) + 1]] <- res(ifelse(spn == "M. genalis", "a", "d"), spn, e$effect, "% difference",
    e$pct, e$lo, e$hi, ifelse(e$effect == "Social nests vs solitary", "Kenward-Roger t (planned contrast)",
                              "Kenward-Roger t, Tukey-adjusted (CI Tukey-adjusted)"), p = e$p, n = n_bees)
  bm <- bar_grp[[spn]]; nc <- table(adj_grp[[spn]]$grp)
  bm <- bm[as.integer(nc[bm$g]) >= MIN_N, ]                       # bars only for groups of at least five bees
  out[[length(out) + 1]] <- res(ifelse(spn == "M. genalis", "b", "e"), spn,
    paste(sub("Solitary repro", "Solitary reproductive", bm$g), "mean (bar)"),
    "mg, model estimate at mean ITD", bm$est, n = as.integer(nc[bm$g]))
  tp <- paired[[spn]]; pw <- paired_means(spn); k <- nrow(pw)
  out[[length(out) + 1]] <- bind_rows(
    res(ifelse(spn == "M. genalis", "c", "f"), spn, "Queens vs own workers (paired, nest fixed)", "% difference",
        tp$pct, tp$lo, tp$hi,
        "t (linear model, nest as fixed effect)", p = tp$p, n = k),
    if (k >= MIN_N) res(ifelse(spn == "M. genalis", "c", "f"), spn, c("Queens mean (bar)", "Own workers mean, size-scaled (bar)"),
        "mg, geometric mean across nests", c(gm(pw$q), gm(pw$w)), n = k),
    res(ifelse(spn == "M. genalis", "c", "f"), spn, "Within-nest ITD slope used to scale workers",
        "log-log slope", paired_slope[[spn]], n = k))
}
print_results(bind_rows(out))

# ---- Panels a, d: differences between castes -------------------------------------
# The planned contrast is above the line; the pairwise caste comparisons are below it
XR <- range(1 + c(FO$lo, FO$hi) / 100, na.rm = TRUE)
YPOS <- c("Social nests vs solitary" = 4.2, "Queen vs solitary" = 3, "Worker vs solitary" = 2, "Queen vs worker" = 1)
panel_forest <- function(spn) {
  e <- FO %>% filter(species == spn) %>% mutate(y = YPOS[effect])
  ggplot(e, aes(1 + pct / 100, y)) +
    geom_vline(xintercept = 1, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = 3.6, linewidth = 0.3, colour = "grey80") +       # line between the two sets
    geom_linerange(data = filter(e, !is.na(p)), aes(xmin = 1 + lo / 100, xmax = 1 + hi / 100), linewidth = 0.6) +
    geom_point(data = filter(e, !is.na(p)), size = 1.5) +
    geom_label(data = filter(e, is.na(p)), aes(x = exp(mean(log(XR))), label = "insufficient n"),
               size = 8 / .pt, colour = "grey45", fill = "white", linewidth = 0) +
    scale_x_continuous(trans = "log", breaks = c(0.5, 0.75, 1, 1.5, 2.25),
                       labels = c("−50", "−25", "0", "+50", "+125")) +
    scale_y_continuous(breaks = YPOS, labels = sub("Social nests", "Social nest", names(YPOS)),
                       expand = expansion(add = c(0.4, 0.3))) +
    coord_cartesian(xlim = XR * c(0.95, 1.05)) +
    labs(x = "Size-adjusted lipid difference (%)", y = NULL, title = " ") + theme_fb()   # blank title aligns rows with b, c
}

# ---- Panels b, e: every bee by caste -------------------------------------------
xpos <- c("Queen" = 0, "Worker" = 1, "Solitary repro" = 2)
panel_groups <- function(spn) {
  d  <- adj_grp[[spn]] %>% mutate(g = as.character(grp), x = xpos[g])
  md <- d %>% count(g) %>% left_join(bar_grp[[spn]], by = "g") %>% mutate(x = xpos[g])
  mb <- md %>% filter(n >= MIN_N)                                  # no bar for groups of fewer than five bees
  xlabs <- sprintf("%s\n(%d)", c("Queen", "Worker", "Solitary"), md$n[match(names(xpos), md$g)])
  # No brackets here: the caste comparisons are shown in panels a, d
  ggplot(d, aes(x, fb_adj)) +
    geom_point(aes(colour = g, shape = g), position = position_jitter(width = 0.13, height = 0, seed = 7),
               alpha = 0.6, size = 0.9, stroke = 0) +
    geom_segment(data = mb, aes(x = x - 0.28, xend = x + 0.28, y = est, yend = est), colour = "black", linewidth = 0.6) +
    scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
    scale_x_continuous(breaks = xpos, labels = xlabs, limits = c(-0.45, 2.45)) +
    scale_y_continuous(labels = num, expand = expansion(mult = c(0.04, 0.09))) +
    labs(x = NULL, y = "Size-adjusted lipid (mg)", title = " ") + theme_fb() +
    theme(axis.text.x = element_text(lineheight = 0.9))
}

# ---- Panels c, f: queens and their own workers --------------------------------
panel_paired <- function(spn) {
  pw <- paired_means(spn)
  top <- max(c(pw$q, pw$w)); rng <- diff(range(c(pw$q, pw$w)))
  ggplot(pw) +
    geom_segment(aes(x = 0, xend = 1, y = q, yend = w), colour = "grey70", linewidth = 0.3) +
    geom_point(aes(0, q), colour = COL[["Queen"]], shape = SHP[["Queen"]], size = 1.1) +
    geom_point(aes(1, w), colour = COL[["Worker"]], shape = SHP[["Worker"]], size = 1.1) +
    {if (nrow(pw) >= MIN_N) list(                                 # no bars for fewer than five nests
      annotate("segment", x = -0.15, xend = 0.15, y = gm(pw$q), yend = gm(pw$q), linewidth = 0.6),
      annotate("segment", x = 0.85, xend = 1.15, y = gm(pw$w), yend = gm(pw$w), linewidth = 0.6))} +
    bracket(0, 1, top + 0.06 * rng, paired[[spn]]$p, 0.02 * rng) +
    scale_x_continuous(breaks = c(0, 1), labels = c("Queen", "Own workers\n(size-scaled)"), limits = c(-0.35, 1.35)) +
    scale_y_continuous(labels = num, expand = expansion(mult = c(0.04, 0.09))) +
    labs(x = NULL, y = "Abdominal lipid (mg)", title = " ") + theme_fb() +
    theme(axis.text.x = element_text(lineheight = 0.9))
}

# One row per species, named at the far left
fig <- wrap_plots(row_label("M. genalis"), panel_forest("M. genalis"), panel_groups("M. genalis"), panel_paired("M. genalis"),
                  row_label("M. amoena"),  panel_forest("M. amoena"),  panel_groups("M. amoena"),  panel_paired("M. amoena"),
                  ncol = 4, widths = c(0.06, 1, 1, 0.8)) +
  plot_annotation(tag_levels = list(c("", "a", "b", "c", "", "d", "e", "f")))
save_fig(fig, "Fig3", 174, 120)
