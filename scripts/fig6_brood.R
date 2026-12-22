# =============================================================================
# Figure 6 — Developing brood by season, and in social vs solitary nests (M. genalis)
#
# Developing brood = eggs, larvae, pupae, and callow adults still in closed cells. Closed
# cells that did not rattle when shaken were counted as containing an egg or larva.
# Social = two or more adult females; solitary = one.
#
# a  Percentage of nests with developing brood in each season (Fisher's exact test).
# b  Developing brood per nest in the dry season, social vs solitary nests.
# c  Developing brood per female in the dry season (brood / adult females in the nest).
#    b and c report the social:solitary ratio of means (95% CI) from negative binomial
#    generalized linear models, used because counts were overdispersed:
#      b: brood ~ nest type
#      c: brood ~ nest type, with log(number of females) as an offset
#    In c, a ratio of 1 means social and solitary nests have the same brood per female.
# Text only: nests with developing brood by season in M. amoena (Fisher's exact test).
#    M. amoena has too few social nests (2 per season) to compare with solitary nests.
# =============================================================================
source("scripts/00_setup.R")
TYPE_COL <- c(Social = COL[["Queen"]], Solitary = COL[["Solitary repro"]])

# ---- Nests ----------------------------------------------------------------------
nests_all <- nests_all %>%
  mutate(has_off = n_developing_brood > 0, per_f = n_developing_brood / n_females)
nests <- nests_all %>% filter(sp == "M. genalis")

# ---- a: nests with developing brood, by season ------------------------------------
RP <- nests_all %>% group_by(sp) %>% group_modify(~ data.frame(
  nests_dry = sum(.x$season == "Dry"), nests_wet = sum(.x$season == "Wet"),
  pct_dry = 100 * mean(.x$has_off[.x$season == "Dry"]), pct_wet = 100 * mean(.x$has_off[.x$season == "Wet"]),
  fisher_p = fisher.test(table(.x$season, .x$has_off))$p.value)) %>% ungroup()

# ---- b, c: brood per nest and per female, social vs solitary ---------------------
ratio <- function(f, d, what) {
  m  <- MASS::glm.nb(f, data = d)
  ci <- exp(-rev(confint.default(m)["typeSolitary", ]))            # 95% CI of the social:solitary ratio
  y  <- d[[if (what == "per nest") "n_developing_brood" else "per_f"]]
  data.frame(measure = what, social_mean = mean(y[d$type == "Social"]), solitary_mean = mean(y[d$type == "Solitary"]),
             ratio = exp(-coef(m)[["typeSolitary"]]), lo = ci[1], hi = ci[2],
             p = summary(m)$coefficients["typeSolitary", 4],
             n_social = sum(d$type == "Social"), n_solitary = sum(d$type == "Solitary"))
}
dry <- nests %>% filter(season == "Dry")
stopifnot(min(table(dry$type)) >= MIN_N)                          # at least five nests of each type
BF <- cbind(species = "M. genalis", season = "Dry", bind_rows(
  ratio(n_developing_brood ~ type, dry, "per nest"),
  ratio(n_developing_brood ~ type + offset(log(n_females)), dry, "per female")))

# ---- Results table ---------------------------------------------------------------
pan_a <- ifelse(RP$sp == "M. genalis", "a", "text")
pan_bc <- ifelse(BF$measure == "per nest", "b", "c")
unit <- c("per nest" = "brood per nest", "per female" = "brood per female")
print_results(bind_rows(
  res(pan_a, as.character(RP$sp), "Nests with developing brood, dry season (bar)", "% of nests", RP$pct_dry, n = RP$nests_dry),
  res(pan_a, as.character(RP$sp), "Nests with developing brood, wet season (bar)", "% of nests", RP$pct_wet, n = RP$nests_wet),
  res(pan_a, as.character(RP$sp), "Nests with developing brood, dry vs wet season", "test only",
      test = "Fisher's exact test", p = RP$fisher_p, n = RP$nests_dry + RP$nests_wet),
  res(pan_bc, BF$species,
      paste0("Social vs solitary nests, ", tolower(BF$season), " season: ", unit[BF$measure]), "ratio of means (social / solitary)",
      BF$ratio, BF$lo, BF$hi, "negative binomial GLM (Wald)", p = BF$p, n = BF$n_social + BF$n_solitary),
  res(pan_bc, BF$species,
      paste0("Social nests, ", tolower(BF$season), " season: mean ", unit[BF$measure], " (bar)"), "mean count",
      BF$social_mean, n = BF$n_social),
  res(pan_bc, BF$species,
      paste0("Solitary nests, ", tolower(BF$season), " season: mean ", unit[BF$measure], " (bar)"), "mean count",
      BF$solitary_mean, n = BF$n_solitary)))

# ---- Panels -------------------------------------------------------------------
# P-values for the brackets: a = Fisher's exact test; b, c = negative binomial models
p_fish <- RP$fisher_p[RP$sp == "M. genalis"]
p_nb   <- function(measure) BF$p[BF$measure == measure]

pa_d <- nests %>% group_by(season) %>% summarise(pct = 100 * mean(has_off), n = n(), .groups = "drop")
pa <- ggplot(pa_d, aes(season, pct, fill = season)) +
  geom_col(width = 0.65) +
  bracket(1, 2, 104, p_fish, 3) +
  scale_fill_manual(values = SEAS) +
  scale_x_discrete(labels = function(x) paste0(x, "\n(", pa_d$n[match(x, pa_d$season)], ")")) +   # number of nests in parentheses
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "Nests with developing brood (%)") + theme_fb()

panel_brood <- function(y, ylab, ttl, p) {
  d  <- dry %>% mutate(y = .data[[y]])
  md <- d %>% group_by(type) %>% summarise(m = mean(y), n = n(), .groups = "drop")
  top <- max(d$y); rng <- diff(range(d$y))
  ggplot(d, aes(type, y, colour = type)) +
    geom_point(position = position_jitter(width = 0.13, height = 0.06, seed = 3), alpha = 0.7, size = 0.9, stroke = 0) +
    geom_errorbar(data = md, aes(y = m, ymin = m, ymax = m), colour = "black", width = 0.5, linewidth = 0.6) +
    bracket(1, 2, top + 0.06 * rng, p, 0.02 * rng) +
    scale_colour_manual(values = TYPE_COL) +
    scale_x_discrete(labels = function(x) paste0(x, "\n(", md$n[match(x, md$type)], ")")) +
    scale_y_continuous(labels = num, expand = expansion(mult = c(0.03, 0.09))) +
    labs(x = NULL, y = ylab, title = ttl) + theme_fb() + theme(axis.text.x = element_text(lineheight = 0.9))
}
pb <- panel_brood("n_developing_brood", "Developing brood per nest", "Dry season", p_nb("per nest"))
pc <- panel_brood("per_f", "Developing brood per female", "Dry season", p_nb("per female"))

fig <- (pa | pb | pc) + plot_layout(widths = c(0.6, 1, 1)) + plot_annotation(tag_levels = "a")
save_fig(fig, "Fig6", 174, 77)
