# =============================================================================
# Online Resource 1 — M. genalis results with and without the three outliers
#
# Every M. genalis lipid result in the Results is estimated twice: in the main analysis
# (outliers excluded) and with the outliers included. The outliers are the three bees whose
# standardized residual from the primary model exceeded +/-3 (see 00_setup.R).
# Not included here, because the outliers do not affect them:
#   M. amoena results and queen-only models (no outlier was an M. amoena bee or a queen);
#   brood analyses (they do not involve lipid).
#
# Saves the table as tables/OnlineResource1_outlier_sensitivity.docx and prints the same
# results when run.
#
# Results, in the order of the table (the models are described in the figure scripts):
#   Body size          scaling exponent, compared with 3 (isometric scaling); variance
#                      explained uniquely by body size, caste, and season
#   Caste              social nests vs solitary reproductives; pairwise caste comparisons;
#                      queens vs their own workers
#   Season             wet vs dry for all castes, social nests, and each caste; caste x
#                      season interaction; social-nest advantage in each season, and whether
#                      it changed between seasons
#   Collection period  collection period vs season; each wet season vs the two dry seasons;
#                      the two wet seasons, and the two dry seasons, compared with each other;
#                      social-nest advantage in each period, and whether it differs among
#                      periods
#   Other predictors   wing wear; ovarian index (solitary reproductives)
# =============================================================================
source("scripts/00_setup.R")
suppressPackageStartupMessages({ library(officer); library(flextable) })

# ---- Estimate every M. genalis lipid result for a given set of bees ----------------
WD  <- list(w = c(-1, 1))        # wet vs dry
PCT <- "% difference"

# Each of these functions makes one row of the table
est_row <- function(section, effect, est, lo, hi, p, measure = PCT)
  data.frame(section = section, effect = effect, measure = measure, estimate = est, lo = lo, hi = hi,
             stat = NA, df1 = NA, df2 = NA, p = p)
em_row <- function(section, effect, r) est_row(section, effect, pct(r$estimate), pct(r$lower.CL), pct(r$upper.CL), r$p.value)
ci_row <- function(section, effect, x, measure = PCT) est_row(section, effect, x$pct, x$lo, x$hi, x$p, measure)
F_row  <- function(section, effect, F, df1, df2, p, r2 = NA)
  data.frame(section = section, effect = effect, measure = ifelse(is.na(r2), "F test", "% of variance; F test"),
             estimate = 100 * r2, lo = NA, hi = NA, stat = F, df1 = df1, df2 = df2, p = p)

estimates <- function(g) {
  g <- g %>% filter(sp == "M. genalis") %>%
    mutate(period = factor(collection_period, levels = c("FA24", "WIN25", "FA25", "WIN26")),
           period3 = factor(ifelse(season == "Dry", "Dry", collection_period), levels = c("Dry", "FA24", "FA25")))
  m  <- lmer(PRIMARY, data = g)
  mi <- lmer(log_fb ~ log_itd + grp * season + (1 | nest_id), data = g)

  # Body size: the scaling exponent is the coefficient for log(ITD)
  s  <- summary(m, ddf = KR)$coefficients["log_itd", ]
  q  <- qt(0.975, s[["df"]]); b <- s[["Estimate"]]; se <- s[["Std. Error"]]
  F1 <- function(term, lab) { f <- kr_F(m, term); F_row("Body size", lab, f$F, f$df1, f$df2, f$p, r2_unique(m, term)) }

  # Caste
  e  <- emmeans(m, ~ grp)
  tk <- summary(pairs(e, adjust = "tukey"), infer = TRUE)      # queen vs worker, queen vs solitary, worker vs solitary
  qw <- g %>% filter(grp %in% c("Queen", "Worker")) %>% group_by(nest_id) %>% filter(n_distinct(grp) == 2) %>%
    ungroup() %>% mutate(grp = factor(grp, levels = c("Worker", "Queen")))
  pw <- term_ci(lm(log_fb ~ log_itd + factor(nest_id) + grp, data = qw), "grpQueen")

  # Season
  ew <- summary(contrast(emmeans(mi, ~ season | grp), WD), infer = TRUE)
  ss <- summary(contrast(emmeans(mi, ~ grp | season), SOC), infer = TRUE)
  si <- summary(contrast(emmeans(mi, ~ grp * season), interaction = list(grp = SOC, season = WD)), infer = TRUE)
  fi <- kr_F(mi, "grp:season")

  # Collection period
  m4 <- lmer(log_fb ~ log_itd + grp + period + (1 | nest_id), data = g)
  kr <- pbkrtest::KRmodcomp(m4, m)$test["Ftest", ]
  m3  <- lmer(log_fb ~ log_itd + grp + period3 + (1 | nest_id), data = g)
  m3i <- lmer(log_fb ~ log_itd + grp * period3 + (1 | nest_id), data = g)
  pc <- summary(contrast(emmeans(m3, ~ period3), list(a = c(-1, 0, 1), b = c(-1, 1, 0))), infer = TRUE)
  wc <- summary(contrast(emmeans(m3i, ~ period3 | grp), "trt.vs.ctrl", ref = 1, adjust = "none"), infer = TRUE)
  wc_row <- function(per, g_, lab) em_row("Collection period", lab, wc[wc$grp == g_ & grepl(per, wc$contrast), ])
  ww <- summary(contrast(emmeans(m4, ~ period), list(w = c(-1, 0, 1, 0))), infer = TRUE)   # the two wet seasons
  dd <- summary(contrast(emmeans(m4, ~ period), list(d = c(0, -1, 0, 1))), infer = TRUE)   # the two dry seasons
  mp <- lmer(log_fb ~ log_itd + grp * period + (1 | nest_id), data = g)
  gp <- summary(contrast(emmeans(mp, ~ grp | period), SOC), infer = TRUE)
  gi <- test(contrast(emmeans(mp, ~ grp * period), interaction = list(grp = SOC, period = "pairwise")), joint = TRUE)

  # Other predictors
  sol <- g %>% filter(grp == "Solitary repro", !is.na(ovarian_index))

  list(est = bind_rows(
    est_row("Body size", "Scaling exponent of lipid on ITD (test vs 3)", b, b - q * se, b + q * se, 2 * pt(-abs((b - 3) / se), s[["df"]]), "exponent"),
    F1("log_itd", "Body size: variance explained uniquely"), F1("grp", "Caste: variance explained uniquely"),
    F1("season", "Season: variance explained uniquely"),

    em_row("Caste", "Social nests vs solitary reproductives", summary(contrast(e, SOC), infer = TRUE)),
    em_row("Caste", "Queens vs solitary reproductives (Tukey adjusted)", tk[2, ]),
    em_row("Caste", "Workers vs solitary reproductives (Tukey adjusted)", tk[3, ]),
    em_row("Caste", "Queens vs workers (Tukey adjusted)", tk[1, ]),
    ci_row("Caste", "Queens vs own workers (paired, within nest)", pw),

    em_row("Season", "Wet vs dry: all castes", summary(contrast(emmeans(m, ~ season), WD), infer = TRUE)),
    em_row("Season", "Wet vs dry: social nests", summary(contrast(emmeans(mi, ~ grp * season),
                                                                  list(s = c(-0.5, -0.5, 0, 0.5, 0.5, 0))), infer = TRUE)),
    em_row("Season", "Wet vs dry: queens", ew[1, ]), em_row("Season", "Wet vs dry: workers", ew[2, ]),
    em_row("Season", "Wet vs dry: solitary reproductives", ew[3, ]),
    F_row("Season", "Caste x season (F-test)", fi$F, fi$df1, fi$df2, fi$p),
    em_row("Season", "Social-nest advantage, dry season", ss[1, ]),
    em_row("Season", "Social-nest advantage, wet season", ss[2, ]),
    em_row("Season", "Social-nest advantage, change wet vs dry", si),

    F_row("Collection period", "Period vs wet/dry season (F-test)", kr$stat, kr$ndf, kr$ddf, kr$p.value),
    em_row("Collection period", "Wet 2025 vs dry seasons: all castes", pc[1, ]),
    wc_row("FA25", "Queen", "Wet 2025 vs dry seasons: queens"),
    wc_row("FA25", "Worker", "Wet 2025 vs dry seasons: workers"),
    wc_row("FA25", "Solitary repro", "Wet 2025 vs dry seasons: solitary reproductives"),
    em_row("Collection period", "Wet 2024 vs dry seasons: all castes", pc[2, ]),
    wc_row("FA24", "Queen", "Wet 2024 vs dry seasons: queens"),
    wc_row("FA24", "Worker", "Wet 2024 vs dry seasons: workers"),
    wc_row("FA24", "Solitary repro", "Wet 2024 vs dry seasons: solitary reproductives"),
    em_row("Collection period", "Wet 2025 vs wet 2024: all castes", ww),
    em_row("Collection period", "Dry 2026 vs dry 2025: all castes", dd),
    em_row("Collection period", "Social-nest advantage, wet 2024", gp[gp$period == "FA24", ]),
    em_row("Collection period", "Social-nest advantage, dry 2025", gp[gp$period == "WIN25", ]),
    em_row("Collection period", "Social-nest advantage, wet 2025", gp[gp$period == "FA25", ]),
    em_row("Collection period", "Social-nest advantage, dry 2026", gp[gp$period == "WIN26", ]),
    F_row("Collection period", "Social-nest advantage differs among periods (F-test)", gi$F.ratio, gi$df1, gi$df2, gi$p.value),

    ci_row("Other predictors", "Wing wear (per nick)",
           term_ci(lmer(log_fb ~ log_itd + grp + season + wing_wear + (1 | nest_id), data = filter(g, !is.na(wing_wear))), "wing_wear"),
           "% change"),
    ci_row("Other predictors", "Ovarian index, solitary reproductives (per 0.1)",
           term_ci(lm(log_fb ~ log_itd + season + ovarian_index, data = sol), "ovarian_index", 0.1), "% change")),
    n = nrow(g))
}

# ---- Outliers excluded (main analysis) vs included ---------------------------------
main <- estimates(nb); incl <- estimates(nb_all)
TS <- full_join(main$est, incl$est, by = c("section", "effect", "measure"), suffix = c("_main", "_with_outliers")) %>%
  mutate(significance_changes = (p_main < 0.05) != (p_with_outliers < 0.05))
stopifnot(nrow(TS) == nrow(main$est), !anyNA(TS$p_main), !anyNA(TS$p_with_outliers))
print(TS %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)
message(sprintf("n = %d (main) vs %d (with outliers); significance changes at p < 0.05: %s", main$n, incl$n,
                paste(TS$effect[TS$significance_changes], collapse = "; ")))

# ---- Formatted table (Word) ---------------------------------------------------------
f1 <- function(x) formatC(x, format = "f", digits = 1)
fmt_est <- function(measure, est, lo, hi, stat, df1, df2) ifelse(
  measure == "% of variance; F test", sprintf("%.1f%%; F(%d, %.0f) = %.2f", est, as.integer(df1), df2, stat), ifelse(
  measure == "F test", sprintf("F(%d, %.0f) = %.2f", as.integer(df1), df2, stat), ifelse(
  measure == "exponent", sprintf("%.2f (%.2f to %.2f)", est, lo, hi),
  sprintf("%s%s (%s to %s)", ifelse(est > 0, "+", ""), f1(est), f1(lo), f1(hi)))))
fmt_pv <- function(p) ifelse(p < 0.001, "<0.001", ifelse(p < 0.1, sprintf("%.3f", p), sprintf("%.2f", p)))   # same rounding as in the Results
minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)                     # true minus sign instead of a hyphen
side <- function(s) fmt_est(TS$measure, TS[[paste0("estimate_", s)]], TS[[paste0("lo_", s)]], TS[[paste0("hi_", s)]],
                            TS[[paste0("stat_", s)]], TS[[paste0("df1_", s)]], TS[[paste0("df2_", s)]])
FT <- data.frame(section = TS$section,
                 result = paste0(TS$effect, ifelse(TS$significance_changes, " †", "")),
                 est_main = minus(side("main")), p_main = fmt_pv(TS$p_main),
                 est_incl = minus(side("with_outliers")), p_incl = fmt_pv(TS$p_with_outliers))
FT$result <- sub(" x ", " \u00d7 ", FT$result, fixed = TRUE)
FT <- bind_rows(lapply(split(FT, factor(FT$section, levels = unique(FT$section))), function(d)
  bind_rows(data.frame(section = d$section[1], result = d$section[1], est_main = "", p_main = "", est_incl = "", p_incl = ""),
            d)))
is_head <- FT$result == FT$section & FT$est_main == ""

CAPTION <- paste0(
  "Sensitivity of the M. genalis results to the three statistical outliers (standardized residuals beyond ",
  "±3). Each lipid result is reported for M. genalis from the main analysis (outliers excluded, n = ", main$n,
  ") and refitted with the outliers included (n = ", incl$n, "). The outliers were two solitary reproductives ",
  "with unusually high lipid and one worker with unusually low lipid. One of these solitary ",
  "reproductives had 15.6 mg of lipid, about four times the amount predicted for her size, caste, and ",
  "season and more than any other bee we measured, so we suspect a laboratory measurement error.")
FOOTNOTE <- paste0(
  "† Significance at P=0.05 differs between the two analyses. Brood analyses do not involve lipid and include the ",
  "outliers' nests in both versions, so they are unaffected. M. amoena results and queen-only models are unaffected because no outlier was an ",
  "M. amoena bee or a queen.")

ft <- flextable(FT[, c("result", "est_main", "p_main", "est_incl", "p_incl")]) %>%
  set_header_labels(result = "Result", est_main = "Estimate (95% CI)", p_main = "P",
                    est_incl = "Estimate (95% CI)", p_incl = "P") %>%
  add_header_row(values = c("", sprintf("Outliers excluded (n = %d)", main$n), sprintf("Outliers included (n = %d)", incl$n)),
                 colwidths = c(1, 2, 2)) %>%
  merge_h_range(i = which(is_head), j1 = 1, j2 = 5) %>%
  bold(i = which(is_head), j = 1) %>%
  padding(i = which(!is_head), j = 1, padding.left = 12) %>%
  padding(padding.top = 1.5, padding.bottom = 1.5, part = "all") %>%
  align(j = 2:5, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>% fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>% italic(i = 2, j = c(3, 5), part = "header") %>%      # italic P
  border_remove() %>%
  hline_top(border = fp_border(width = 1), part = "header") %>%
  hline(i = 1, j = 2:5, border = fp_border(width = 0.5), part = "header") %>%
  hline_bottom(border = fp_border(width = 1), part = "header") %>%
  hline_bottom(border = fp_border(width = 1), part = "body") %>%
  width(j = 1, width = 2.5) %>% width(j = c(2, 4), width = 1.45) %>% width(j = c(3, 5), width = 0.55) %>%
  set_table_properties(layout = "fixed", opts_word = list(split = FALSE))   # keep each row on one page
txt <- fp_text(font.family = "Times New Roman", font.size = 10)
# Text with species names and P in italics
italic_sp <- function(x, prop) {
  m <- gregexpr("M\\. (genalis|amoena)|\\bP(?==)", x, perl = TRUE)[[1]]
  st <- c(1, rbind(m, m + attr(m, "match.length"))); en <- c(st[-1] - 1, nchar(x))
  parts <- substring(x, st, en); parts <- parts[nchar(parts) > 0]
  lapply(parts, function(t) ftext(t, if (t %in% c("M. genalis", "M. amoena", "P")) update(prop, italic = TRUE) else prop))
}
doc <- read_docx() %>%
  body_add_fpar(do.call(fpar, c(list(ftext("Online Resource 1. ", update(txt, bold = TRUE))), italic_sp(CAPTION, txt)))) %>%
  body_add_flextable(ft) %>%
  body_add_fpar(do.call(fpar, italic_sp(FOOTNOTE, update(txt, font.size = 9))))
print(doc, target = file.path(TABS, "OnlineResource1_outlier_sensitivity.docx"))
message("wrote ", file.path(TABS, "OnlineResource1_outlier_sensitivity.docx"))
