# =============================================================================
# 00_setup.R — the bees and nests analyzed, and the functions and figure style shared by
# the other scripts. Loaded by every other script; not run on its own.
#
# Run the scripts from the main folder (the one with README.md), e.g.,
#   Rscript scripts/fig2_body_size.R
# Input:   data_tables/bees.csv and data_tables/nests.csv (see README.md)
# Outputs: figures/*.pdf and figures/*.png, tables/*.docx (overwritten on every run)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(patchwork)
  library(lme4); library(lmerTest); library(emmeans)
})
# Every linear mixed model uses Kenward-Roger degrees of freedom (d.f.), which correct both
# standard errors and d.f. for small samples, for t-tests, F-tests, contrasts, and 95% CIs.
emm_options(lmer.df = "kenward-roger")
KR <- "Kenward-Roger"
# Make sure symbols such as the minus and multiplication signs display correctly in labels
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

META <- "data_tables/bees.csv"; NESTS <- "data_tables/nests.csv"
if (!file.exists(META)) stop("Run the scripts from the main folder, the one with README.md (", META, " not found)")
FIGS <- "figures"; TABS <- "tables"
dir.create(FIGS, showWarnings = FALSE); dir.create(TABS, showWarnings = FALSE)

# ---- Analysis sample ---------------------------------------------------------
# bees.csv holds the female M. genalis and M. amoena collected from nests with a
# caste of queen, worker, or solitary reproductive. It does not include foragers, males, or
# bees whose samples were lost, compromised, or incompletely measured, or whose caste could
# not be assigned.
LV3 <- c("Queen", "Worker", "Solitary repro")

meta <- read.csv(META, stringsAsFactors = FALSE)
nb <- meta %>%
  mutate(grp = factor(sub("Solitary Reproductive", "Solitary repro", caste), levels = LV3),
         sp = factor(species, levels = c("M. genalis", "M. amoena")),
         season = factor(season, levels = c("Dry", "Wet")),
         fb_mg = lipid_g * 1000, log_fb = log(lipid_g),
         itd = itd_mm, log_itd = log(itd_mm))

# Predictors calculated from the measurements (Online Resource 2):
#  * ovarian_index = ovary width / ITD.
#  * workers_in_nest (queens only) = n_females_in_nest - 1. Blank where the number of females
#    in the nest was uncertain (CRK_FA24_14), so that queen is not in the worker-number model.
nb <- nb %>%
  mutate(ovarian_index = ovary_width_mm / itd_mm,
         workers_in_nest = ifelse(caste == "Queen", n_females_in_nest - 1, NA))

# Stop if any bee is missing lipid, ITD, caste, species, or nest, or is listed twice
stopifnot(!anyNA(nb$lipid_g), !anyNA(nb$itd),
          !anyDuplicated(nb$bee_id), !anyNA(nb$grp), !anyNA(nb$sp), !anyNA(nb$nest_id),
          all(nb$lipid_g > 0), all(nb$itd > 0))

# Statistical outliers, excluded from the main analysis: the three M. genalis bees whose
# standardized residual (residual / residual SD) exceeded +/-3 in the primary model,
#   log(lipid) ~ log(ITD) + caste + season + (1 | nest),
# fitted with all bees:
#   CRK_FA24_57   solitary reproductive, wet 2024   +3.5   unusually high lipid
#   CRK_WIN25_15  solitary reproductive, dry 2025   +3.1   unusually high lipid
#   CRK_FA25_19   worker, wet 2025                  -3.1   unusually low lipid
# nb = bees in the main analysis; nb_all = all bees, outliers included, used for Online
# Resource 1 and the brood analyses (Figure 6).
OUTLIERS <- c("CRK_FA24_57", "CRK_WIN25_15", "CRK_FA25_19")
nb_all <- nb
nb <- nb %>% filter(!bee_id %in% OUTLIERS)
message("analysis sample: ", nrow(nb), " bees, outliers excluded (",
        paste(names(table(nb$sp)), table(nb$sp), collapse = ", "), ")")

# Minimum sample size: comparisons are tested only when each group has at least five bees
# (or nests). Queens and workers count together when they are combined as social nests.
# Groups with fewer than five bees are plotted as points without a mean bar, except in
# Figure 5a, which shows the model estimate for every caste in every collection period,
# including the 4 queens of dry 2025. All bees stay in the models, so overall F-tests
# include all analyzed bees of each species. In practice, only M. amoena comparisons are
# left untested (4 queens; few workers per season).
MIN_N <- 5

# The primary model, and the planned contrast between social nests (unweighted mean of the
# queen and worker estimates) and solitary reproductives. The three weights are for queens,
# workers, and solitary reproductives, in that order.
PRIMARY <- log_fb ~ log_itd + grp + season + (1 | nest_id)
SOC <- list("Social nests vs solitary" = c(0.5, 0.5, -1))

# Check the outlier list: refit the primary model with all bees, find every bee with a
# standardized residual beyond +/-3, and stop with an error if they are not the three
# bees in OUTLIERS.
beyond3 <- unlist(lapply(split(nb_all, nb_all$sp), function(d) {
  m <- lmer(PRIMARY, data = d); d$bee_id[abs(residuals(m) / sigma(m)) > 3] }))
stopifnot(setequal(beyond3, OUTLIERS))

# ---- Nest sample (brood analyses) ----------------------------------------------
# Every nest with at least one measured bee and a brood-cell record. The outliers' nests are
# kept (nb_all), because brood counts do not involve lipid; two outliers were solitary, so
# they were the only bees in their nests.
# Social = two or more adult females; solitary = one (n_females_in_nest, bees.csv).
nests_all <- read.csv(NESTS) %>%
  inner_join(distinct(nb_all, nest_id, n_females = n_females_in_nest), by = "nest_id") %>%
  mutate(sp = factor(species, levels = levels(nb$sp)), season = factor(season, levels = c("Dry", "Wet")),
         type = factor(ifelse(n_females >= 2, "Social", "Solitary"), levels = c("Social", "Solitary")))

# ---- Shared functions --------------------------------------------------------
pct <- function(x) 100 * (exp(x) - 1)              # difference in log(lipid) -> % difference

# The effect of one predictor in a model, as % change in lipid with 95% CI (Kenward-Roger
# d.f. for mixed models). `scale` sets the unit of change (e.g., 0.1 = per 0.1 of ovarian index).
term_ci <- function(m, term, scale = 1) {
  s  <- if (inherits(m, "lmerMod")) summary(m, ddf = KR)$coefficients else summary(m)$coefficients
  df <- if ("df" %in% colnames(s)) s[term, "df"] else df.residual(m)
  q  <- qt(0.975, df); est <- s[term, "Estimate"] * scale; se <- s[term, "Std. Error"] * scale
  data.frame(pct = pct(est), lo = pct(est - q * se), hi = pct(est + q * se),
             p = s[term, ncol(s)], n = nobs(m))
}

# Marginal R2: the proportion of variance explained by the fixed effects (Nakagawa and
# Schielzeth 2013). The variance a predictor explains uniquely is the drop in marginal R2
# when that term is removed from the model.
r2m <- function(m) {
  vf <- var(as.vector(model.matrix(m) %*% fixef(m)))
  vr <- sum(as.data.frame(VarCorr(m))$vcov)        # nest + residual variance
  vf / (vf + vr)
}
r2_unique <- function(m, term) {
  reduced <- update(formula(m), paste(". ~ . -", term))
  r2m(m) - r2m(lmer(reduced, data = model.frame(m)))      # same bees as the full model
}

# Kenward-Roger F-test of whether a predictor (e.g., caste) or interaction explains lipid overall
kr_F <- function(m, term) {
  a <- anova(m, ddf = KR)
  data.frame(F = a[term, "F value"], df1 = a[term, "NumDF"], df2 = a[term, "DenDF"], p = a[term, "Pr(>F)"])
}

# ---- Results tables ------------------------------------------------------------
# Each figure script and the Online Resource 2 script print a table of results when run (it
# is not saved to a file), with one row per plotted or reported value and these columns:
#   panel     figure panel showing the value; "text" = reported in the text only
#   species, effect
#   measure   what estimate / lo / hi are (e.g., "% difference", "mg", "ratio of means")
#   estimate, lo, hi   value and 95% CI (blank if not applicable or not tested)
#   test      statistical test used; stat, df1, df2 = F and its d.f. (F-tests only)
#   p, n      P-value; sample size (bees, or nests for brood and paired results)
# Comparisons with too few bees or nests to test are listed as "not tested (sample size)".
res <- function(panel, species, effect, measure, estimate = NA, lo = NA, hi = NA,
                test = NA, stat = NA, df1 = NA, df2 = NA, p = NA, n = NA) {
  d <- data.frame(panel, species, effect, measure, estimate, lo, hi, test, stat, df1, df2, p, n)
  d$test[is.na(d$estimate) & is.na(d$p) & !is.na(d$test)] <- "not tested (sample size)"
  d
}
print_results <- function(d) {
  old <- options(width = 250); on.exit(options(old))          # print each result on one line
  print(d %>% mutate(across(c(estimate, lo, hi, stat, df2), ~ signif(.x, 4)), p = signif(p, 3)),
        row.names = FALSE, right = FALSE)
}

stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
sig <- function(p) ifelse(p < 0.05, stars(p), "n.s.")      # label shown in the figure

# Draws a bracket between two groups, labeled with asterisks or "n.s." (exact P-values are in
# the printed results)
bracket <- function(x1, x2, y, p, tip) {
  if (all(is.na(p))) return(list())                        # not tested: no bracket
  df <- data.frame(x1 = x1, x2 = x2, y = y, tip = tip, lab = sig(p))
  df$vj <- ifelse(df$lab == "n.s.", -0.5, 0.2)                 # asterisks sit lower than text
  list(geom_segment(data = df, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3),
       geom_segment(data = df, aes(x = x1, xend = x1, y = y, yend = y - tip), inherit.aes = FALSE, linewidth = 0.3),
       geom_segment(data = df, aes(x = x2, xend = x2, y = y, yend = y - tip), inherit.aes = FALSE, linewidth = 0.3),
       geom_text(data = df, aes(x = (x1 + x2) / 2, y = y, label = lab, vjust = vj), inherit.aes = FALSE,
                 size = 8 / .pt))
}

# ---- Plot styling ------------------------------------------------------------
# One color per meaning, used in every figure: castes (blue / gray / red), seasons
# (dry = gold, wet = green), species (teal / light teal). Figure 6 uses the queen and
# solitary reproductive colors for social and solitary nests.
COL  <- c("Queen" = "#2a6f97", "Worker" = "#8a8a8a", "Solitary repro" = "#c1666b")
SPC  <- c("M. genalis" = "#3a8a91", "M. amoena" = "#82b9bd")
SEAS <- c("Dry" = "#c9a227", "Wet" = "#4a7a56")
SEAS_BG <- c("Dry" = "#f7efcf", "Wet" = "#dcecdf")   # light background shading for seasons (Figure 5a)

SHP  <- c("Queen" = 16, "Worker" = 17, "Solitary repro" = 15)   # castes also differ in shape
CASTE_LAB <- c("Queen", "Worker", "Solitary reproductive")

# Figures are sized in mm at their final print size (full page width = 174 mm; Online
# Resource 2 = 120 mm), with 8 pt text and 12 pt lowercase panel letters.
# Panels show only asterisks or "n.s."; the statistics are in the text and captions.
# `size = 8 / .pt` means 8 pt text.
# Font: Arial. Where it is not installed, the system substitutes another font.
FONT <- "Arial"
update_geom_defaults("text", list(family = FONT))
update_geom_defaults("label", list(family = FONT))
theme_fb <- function() {
  theme_classic(base_size = 8, base_family = FONT) +
    theme(axis.text = element_text(colour = "black", size = 8),
          axis.title = element_text(size = 8),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          axis.ticks.length = unit(1.5, "pt"),
          strip.background = element_blank(), strip.placement = "outside",
          strip.text = element_text(size = 8),
          legend.position = "none", legend.title = element_blank(), legend.background = element_blank(),
          legend.text = element_text(size = 8), legend.key.size = unit(8, "pt"),
          plot.title = element_text(size = 8, face = "plain", margin = margin(b = 2)),
          plot.tag = element_text(face = "bold", size = 12),
          plot.margin = margin(4, 6, 2, 2))
}
# Axis labels: 5 not 5.0, and a true minus sign (−) rather than a hyphen
num <- function(x) gsub("-", "\u2212", format(x, trim = TRUE, drop0trailing = TRUE), fixed = TRUE)
# Species name written vertically at the far left of a row of panels
row_label <- function(spn) ggplot() +
  annotate("text", x = 0, y = 0, label = spn, angle = 90, fontface = "italic", size = 9 / .pt, family = FONT) +
  coord_cartesian(clip = "off") + theme_void() + theme(plot.margin = margin(0, 2, 0, 4))

# Saves a figure as a PDF and a PNG (600 dpi) at its print size
save_fig <- function(p, name, w_mm, h_mm) {
  w <- w_mm / 25.4; h <- h_mm / 25.4
  ggsave(file.path(FIGS, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIGS, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  message("wrote ", file.path(FIGS, name), ".pdf/.png")
}
