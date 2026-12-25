# ============================================================================
# 06_supplement_tables.R
#
# Supplementary Tables S1-S6 and Figure S2 for the Evolutionary Ecology
# resubmission (December 2026), written to one Word file.
#
# Run order: source 01, 02, 03, 04_revision_analyses.R and 05_tables.R first.
# This script reads the CSVs and the figure that 04_revision_analyses.R writes to
# output/revision/, and uses its `mods` object (Table S3 footnote).
#
# Output: output/tables/supplementary_tables.docx
# ============================================================================

library(tidyverse)
library(here)
library(flextable)
library(officer)

rev_dir <- here::here("output", "revision")
read_rev <- \(f) {
  read_csv(file.path(rev_dir, f), col_types = cols(.default = col_character()))
}

set_flextable_defaults(
  font.family = "Times New Roman",
  font.size = 10,
  padding = 3
)

num <- \(x) as.numeric(x)
f2 <- \(x) sprintf("%.2f", num(x))
ci2 <- \(e, l, h) sprintf("%.2f (%.2f, %.2f)", num(e), num(l), num(h))

# Shared finishing steps: page-width table, wrapped headers, caption, notes
finish <- function(ft, caption, notes = character()) {
  for (n in notes) {
    ft <- add_footer_lines(ft, n)
  }
  ft |>
    align(part = "header", align = "center") |>
    align(j = -1, align = "center", part = "body") |>
    bold(part = "header") |>
    set_caption(caption) |>
    autofit() |>
    set_table_properties(layout = "autofit", width = 1)
}


# ----------------------------------------------------------------------------
# Table S1 — flight-mill sample accounting (Reviewer 1, comment 4)
# ----------------------------------------------------------------------------

s1_raw <- read_rev("tableS1_flight_accounting.csv")

# Only study beetles of known sex are shown. The two pilot males and the one
# unsexed beetle (ID 133) are described in a footnote instead, so that every
# row and the total refer to the 101 study beetles.
s1_num <- s1_raw |>
  filter(sex != "unknown") |>
  mutate(across(-sex, num))

s1 <- bind_rows(
  s1_num,
  s1_num |> summarise(across(-sex, sum)) |> mutate(sex = "total")
) |>
  transmute(
    Sex = dplyr::recode(sex, f = "Female", m = "Male", total = "Total"),
    Flew = flew,
    `Attached, did not rotate the mill` = `attached, no rotations recorded`,
    `Data file corrupted` = `data file corrupted, not recoverable`,
    `Total tested` = total_attached
  ) |>
  mutate(across(-Sex, \(x) as.character(as.integer(x))))

ft_s1 <- flextable(s1) |>
  bold(i = nrow(s1), part = "body") |>
  finish(
    "Table S1. Outcome for every study beetle tested on the flight mills.",
    c(
      paste0(
        "Data files for four trial nights were corrupted and could not be ",
        "recovered; these beetles are excluded from the flight analyses."
      ),
      paste0(
        "Three of the eight males that did not rotate the mill were noted ",
        "as deceased at the end of the trial. Seven of the nine females ",
        "that flew laid eggs during the trial."
      ),
      paste0(
        "Not shown: two males flown on the first night only to test the ",
        "apparatus, and one beetle (ID 133) that was not sexed; none of these is ",
        "part of the study (104 beetles were attached to the mills in total)."
      ),
      paste0(
        "Flight performance (Table 3, Tables S2–S5) is therefore ",
        "conditional on an individual having flown."
      )
    )
  )


# ----------------------------------------------------------------------------
# Table S2a — seconds removed by the 3-records-per-second filter, per individual
# ----------------------------------------------------------------------------

s2a_raw <- read_rev("tableS2a_removed_by_individual.csv") |>
  mutate(across(c(n_seconds, n_removed, prop_removed), num)) |>
  arrange(desc(n_removed))

top5_share <- sum(s2a_raw$n_removed[1:5]) / sum(s2a_raw$n_removed)

s2a <- s2a_raw |>
  transmute(
    ID = iD,
    Sex = dplyr::recode(sex, f = "F", m = "M"),
    `One-second intervals` = format(n_seconds, big.mark = ","),
    `Removed (> 3 records)` = format(n_removed, big.mark = ","),
    `Removed (%)` = sprintf("%.1f", 100 * prop_removed)
  )

ft_s2a <- flextable(s2a) |>
  finish(
    "Table S2a. One-second intervals removed by the filter (more than 3 records per second), by individual, in decreasing order of the number removed.",
    sprintf(
      paste0(
        "%.1f%% of all removed intervals came from the five individuals at the ",
        "top of the table, whose sensors were locked for most of their trial. ",
        "Totals: %s intervals, of which %s were removed (%.1f%%)."
      ),
      100 * top5_share,
      format(sum(s2a_raw$n_seconds), big.mark = ","),
      format(sum(s2a_raw$n_removed), big.mark = ","),
      100 * sum(s2a_raw$n_removed) / sum(s2a_raw$n_seconds)
    )
  )


# ----------------------------------------------------------------------------
# Table S2b — sensitivity to the threshold and the bout gap
# ----------------------------------------------------------------------------

s2b_labels <- c(
  average_distance = "Average distance per bout",
  average_duration = "Average duration per bout",
  average_mps = "Average speed per bout",
  total_distance = "Total distance",
  total_duration = "Total flight time"
)

s2b <- read_rev("tableS2b_threshold_gap_sensitivity.csv") |>
  mutate(
    cell = sprintf(
      "%s; %s",
      ci2(exp_est, exp_lo, exp_hi),
      if_else(str_starts(p, "<"), paste("P", p), paste("P =", p))
    ),
    response = unname(s2b_labels[response]),
    thr = num(thr),
    gap = num(gap)
  ) |>
  select(thr, gap, n, response, cell) |>
  pivot_wider(names_from = response, values_from = cell) |>
  arrange(thr, gap) |>
  rename(`Threshold (records s⁻¹)` = thr, `Bout gap (s)` = gap, `n (males)` = n)

ft_s2b <- flextable(s2b) |>
  fontsize(size = 8, part = "all") |>
  finish(
    "Table S2b. Effect of wing loading on male flight performance across filter thresholds and bout definitions.",
    paste0(
      "Each cell gives the exponentiated wing-loading coefficient (95% CI) ",
      "and its P-value from a Gamma GLM (log link) with pronotum width and ",
      "wing aspect ratio as covariates, as in Table 3. The threshold is the ",
      "largest number of records per second kept. A bout ends when the next ",
      "second with a revolution is more than the bout gap later (a gap of 1 s ",
      "means the seconds must be consecutive). The analysis in the main text ",
      "uses a threshold of 3 and a bout gap of 1 s. Totals are summed over all bouts of ",
      "an individual. n is 58 at a threshold of 2 because one male had no ",
      "one-second interval at or below that threshold."
    )
  )


# ----------------------------------------------------------------------------
# Table S3 — body mass and wing area as separate predictors (Reviewer 1, 5)
# ----------------------------------------------------------------------------

s3_terms <- c(
  log_mass = "log(body mass)",
  log_area = "log(wing area)",
  wing_aspect_ratio = "Wing aspect ratio"
)

s3 <- read_rev("tableS3_mass_area_models.csv") |>
  transmute(
    Response = str_to_sentence(paste("average", response, "per bout")),
    Predictor = s3_terms[term],
    `Coefficient (95% CI)` = ci2(estimate, conf.low, conf.high),
    P = p
  )

# Equal-and-opposite constraint and VIFs, from 04_revision_analyses.R's `mods`
s3_note <- if (exists("mods")) {
  lh <- map_dbl(mods, \(m) {
    car::linearHypothesis(
      m$m_sep,
      "log_mass + log_area = 0"
    )[2, "Pr(>Chisq)"]
  })
  vifs <- range(
    map(mods, \(m) car::vif(m$m_sep)[c("log_mass", "log_area")]) |>
      unlist()
  )
  sprintf(
    paste0(
      "A test that the body-mass and wing-area coefficients are equal and ",
      "opposite (the constraint implied by wing loading) was not rejected ",
      "(distance P = %.2f, duration P = %.2f, speed P = %.2f). Variance ",
      "inflation factors for log(body mass) and log(wing area): %.1f–%.1f."
    ),
    lh["distance"],
    lh["duration"],
    lh["speed"],
    vifs[1],
    vifs[2]
  )
} else {
  "Run 04_revision_analyses.R first to add the equal-and-opposite test here."
}

ft_s3 <- as_grouped_data(s3, groups = "Response") |>
  flextable() |>
  bold(j = "Response", part = "body") |>
  finish(
    "Table S3. Body mass and wing area as separate predictors of male flight performance.",
    c(
      paste0(
        "Gamma GLMs (log link) for males (n = 59). Coefficients are on ",
        "the log scale: the proportional change in the response for a ",
        "proportional change in body mass or wing area."
      ),
      s3_note
    )
  )


# ----------------------------------------------------------------------------
# Table S4 — influential observations (Reviewer 1, comment 5)
# ----------------------------------------------------------------------------

s4_mill <- read_rev("tableS4b_mill_identity.csv") |>
  select(response, mill_exp, mill_lo, mill_hi, mill_p)

s4 <- read_rev("tableS4_influence.csv") |>
  left_join(s4_mill, by = "response") |>
  transmute(
    Response = str_to_sentence(paste("average", response, "per bout")),
    `n` = n_full,
    `Influential males (ID)` = if_else(
      is.na(influential_ids) |
        influential_ids == "",
      "none",
      influential_ids
    ),
    `All males: ratio (95% CI)` = ci2(full_exp, full_lo, full_hi),
    `All males: P` = full_p,
    `Without influential: ratio (95% CI)` = if_else(
      n_influential == "0",
      "–",
      ci2(red_exp, red_lo, red_hi)
    ),
    `Without influential: P` = if_else(n_influential == "0", "–", red_p),
    `With mill identity: ratio (95% CI)` = ci2(mill_exp, mill_lo, mill_hi),
    `With mill identity: P` = mill_p
  )

ft_s4 <- flextable(s4) |>
  fontsize(size = 8, part = "all") |>
  finish(
    "Table S4. Effect of wing loading on male flight performance with and without influential observations, and with mill identity as a fixed effect.",
    paste0(
      "Ratios are the exponentiated wing-loading coefficients (per mg ",
      "mm⁻²) from the models in Table 3. Influential ",
      "observations are those with Cook's distance > 4/n. In the last ",
      "two columns, mill identity (six mills) was added as a fixed ",
      "effect to the models in Table 3, using all males."
    )
  )


# ----------------------------------------------------------------------------
# Table S5 — sex comparison of flight, exploratory (Reviewer 1, 6; Reviewer 2)
# ----------------------------------------------------------------------------

s5 <- read_rev("tableS5_sex_flight_exploratory.csv") |>
  mutate(
    # units as in the manuscript: distance mm, duration s, speed m/s
    fmt = if_else(metric == "average_distance", "%.0f", "%.2f"),
    Measure = dplyr::recode(
      metric,
      average_distance = "Average distance per bout (mm)",
      average_duration = "Average duration per bout (s)",
      average_mps = "Average speed per bout (m/s)"
    )
  ) |>
  transmute(
    Measure,
    `n (F)` = n_f,
    `n (M)` = n_m,
    `Median (F)` = sprintf(fmt, num(median_f)),
    `Median (M)` = sprintf(fmt, num(median_m)),
    `F:M ratio of geometric means (95% CI)` = ci2(
      ratio_f_to_m,
      ratio_lo,
      ratio_hi
    )
  )

ft_s5 <- flextable(s5) |>
  finish(
    "Table S5. Flight performance of females and males on the flight mill (exploratory).",
    paste0(
      "Ratios and 95% CIs are from Welch t-tests on log-transformed ",
      "values. With nine females, these estimates are imprecise and are ",
      "not evidence that the sexes fly similarly."
    )
  )


# ----------------------------------------------------------------------------
# Table S6 — antennal segments (Reviewer 2, flagellomeres)
# ----------------------------------------------------------------------------

seg_labels <- c(
  lengthScape = "Scape",
  lengthPedicel = "Pedicel",
  setNames(paste0("F", 1:9), paste0("lengthF", 1:9))
)

s6 <- read_rev("tableS6_antennal_segments.csv") |>
  transmute(
    Segment = seg_labels[segment],
    `n (F)` = n_f,
    `n (M)` = n_m,
    `Female mean (SD), mm` = sprintf("%.2f (%.2f)", num(mean_f), num(sd_f)),
    `Male mean (SD), mm` = sprintf("%.2f (%.2f)", num(mean_m), num(sd_m)),
    `M:F ratio` = f2(ratio_m_to_f),
    t = f2(t),
    `P (BH)` = p_BH
  )

ft_s6 <- flextable(s6) |>
  finish(
    "Table S6. Length of each antennal segment in females and males.",
    paste0(
      "F1–F9 = flagellomeres 1–9. Welch t-tests, with P-values ",
      "adjusted for multiple comparisons (Benjamini–Hochberg)."
    )
  )


# ----------------------------------------------------------------------------
# Write one Word file: S1-S6, then Figure S2
# ----------------------------------------------------------------------------

doc <- read_docx()
tables <- list(ft_s1, ft_s2a, ft_s2b, ft_s3, ft_s4, ft_s5, ft_s6)
for (i in seq_along(tables)) {
  doc <- body_add_flextable(doc, tables[[i]])
  doc <- body_add_break(doc)
}
doc <- doc |>
  body_add_img(
    src = file.path(rev_dir, "figS2_rps_distribution.png"),
    width = 6,
    height = 4
  ) |>
  body_add_par(paste0(
    "Figure S2. Number of records per second across all one-second ",
    "intervals recorded from sexed beetles (log scale). The dashed line marks ",
    "the filter: intervals with more than 3 records were removed. Values of ",
    "1–3 correspond to flight (maximum 1.6 revolutions per second on ",
    "video); the second mode arises when the magnet rests on the sensor."
  ))

# Delete the old file first and stop if no new one appears (see
# save_docx_fresh() in 05_tables.R).
supp_path <- here::here("output", "tables", "supplementary_tables.docx")
if (file.exists(supp_path)) stopifnot(file.remove(supp_path))
t0 <- Sys.time()
print(doc, target = supp_path)
stopifnot(file.exists(supp_path), file.mtime(supp_path) >= t0 - 1)
