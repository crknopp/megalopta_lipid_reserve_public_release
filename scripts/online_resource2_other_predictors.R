# =============================================================================
# Online Resource 2 — Wing wear, number of workers, and ovarian index as predictors of lipid
#
# Each predictor is added in turn to a model that already accounts for body size and season,
# fitted separately by species. Outliers are excluded.
#   Wing wear (all castes), added to the primary model:
#     log(lipid) ~ log(ITD) + caste + season + wing wear + (1 | nest)
#   Number of workers in social nests (queens only):
#     log(lipid) ~ log(ITD) + season + number of workers
#   Ovarian index = width of ovary / ITD (queens and solitary reproductives, separately):
#     log(lipid) ~ log(ITD) + season + ovarian index
# The last two are linear models without a nest random effect, because each nest contributed
# only one bee (its reproductive).
# Effects are % change in lipid (95% CI) per nick in the wings, per worker, and per 0.1 of
# ovarian index. Queen-only models are fitted for M. genalis only (M. amoena has 4 queens,
# fewer than the minimum of five).
# R prints a "singular fit" message for the M. amoena wing-wear model, because the model
# estimated no variation among nests.
# =============================================================================
source("scripts/00_setup.R")

# ---- Models --------------------------------------------------------------------
spec <- list(
  list(lab = "Wing wear", unit = "per nick", term = "wing_wear", sub = "all", scale = 1,
       f = log_fb ~ log_itd + grp + season + wing_wear + (1 | nest_id)),
  list(lab = "Workers in nest, queens", unit = "per worker", term = "workers_in_nest", sub = "queen", scale = 1,
       f = log_fb ~ log_itd + season + workers_in_nest),
  list(lab = "Ovarian index, queens", unit = "per 0.1", term = "ovarian_index", sub = "queen", scale = 0.1,
       f = log_fb ~ log_itd + season + ovarian_index),
  list(lab = "Ovarian index, solitary repro.", unit = "per 0.1", term = "ovarian_index", sub = "solitary", scale = 0.1,
       f = log_fb ~ log_itd + season + ovarian_index))
fits <- list()
for (spn in levels(nb$sp)) for (s in spec) {
  d <- nb %>% filter(sp == spn)
  d <- switch(s$sub, all = d, queen = filter(d, grp == "Queen"), solitary = filter(d, grp == "Solitary repro"))
  d <- d %>% filter(!is.na(.data[[s$term]])) %>% mutate(grp = droplevels(grp))
  if (nrow(d) < MIN_N) next
  if (s$sub != "all") stopifnot(!anyDuplicated(d$nest_id))       # one bee per nest
  m <- if (s$sub == "all") lmer(s$f, data = d) else lm(s$f, data = d)
  fits[[length(fits) + 1]] <- cbind(species = spn, term = s$lab, unit = s$unit, term_ci(m, s$term, s$scale))
}
NU <- bind_rows(fits)
print_results(res("single panel", NU$species, paste0(NU$term, " (", NU$unit, ")"), "% change in lipid", NU$pct, NU$lo, NU$hi,
                  ifelse(NU$term == "Wing wear", "Kenward-Roger t (mixed model)", "t (linear model)"),
                  p = NU$p, n = NU$n))

# M. genalis social nests, and how many were two-female nests (Discussion)
sn <- nb %>% filter(sp == "M. genalis", grp != "Solitary repro") %>% distinct(nest_id, n_females_in_nest)
message(sprintf("M. genalis social nests: %d; two females in %d of the %d with a known number", nrow(sn),
                sum(sn$n_females_in_nest == 2, na.rm = TRUE), sum(!is.na(sn$n_females_in_nest))))

# ---- Figure ---------------------------------------------------------------------------
fd <- NU %>% mutate(species = factor(species, levels = levels(nb$sp)),
                    lab = paste0(term, "\n(", unit, ")"),
                    lab = factor(lab, levels = rev(unique(lab))))
pc <- ggplot(fd, aes(y = lab, colour = species, shape = species, group = factor(species, levels = rev(levels(species))))) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = 0.55) +
  geom_point(aes(x = pct), position = position_dodge(width = 0.6), size = 1.4) +
  scale_x_continuous(labels = num) +
  scale_colour_manual(values = SPC) + scale_shape_manual(values = c("M. genalis" = 16, "M. amoena" = 17)) +
  labs(x = "Change in lipid (%)", y = NULL) + theme_fb() +
  theme(axis.text.y = element_text(lineheight = 0.9), legend.position = "top",
        legend.text = element_text(face = "italic", size = 8), legend.margin = margin(0, 0, -4, 0))

save_fig(pc, "OnlineResource2", 120, 75)
