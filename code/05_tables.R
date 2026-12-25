# ============================================================================
# 05_tables.R
#
#   Table 1 — morphological & behavioural sexual dimorphism
#   Table 2 — trait allometry: per-sex OLS slopes and sex contrasts
#   Table 3 — Gamma GLMs of male flight performance
#
# Run order: source 01_clean_flightmill.R, 02_allometry.R, 03_flight_models.R
# and 04_revision_analyses.R first, so that `dimorph_summary_table`,
# `dimorph_stats_table`, `model_distance`, `model_duration`, `model_speed`
# and output/revision/table2_revised.csv exist.
#
# Revised Dec 2026 for the Evolutionary Ecology resubmission: wing loading
# units and "< 0.001" in Table 1; Table 2 rebuilt with CIs and sex contrasts;
# Table 3 with t-based P-values and without AIC, AICc and BIC.
#
# Outputs:
#   - output/tables/table1_dimorphism.docx
#   - output/tables/table2_allometry.docx
#   - output/tables/table3_flight_glm.docx
# ============================================================================

# Packages --------------------------------------------------------------------

library(tidyverse)
library(here)
library(flextable)

# Make sure the output directory exists.
dir.create(
  here::here("output", "tables"),
  showWarnings = FALSE,
  recursive = TRUE
)

# Global flextable defaults — Times New Roman, 10pt
set_flextable_defaults(
  font.family = "Times New Roman",
  font.size = 10,
  padding = 3
)

# make landscape
landscape <- officer::prop_section(
  page_size = officer::page_size(orient = "landscape")
)

# P-value formatter: never print "0.000"
fmt_p <- \(p) if_else(p < 0.001, "< 0.001", sprintf("%.3f", p))

# Save a flextable to .docx, making sure the file really is replaced: the old
# file is deleted first, and the script stops if no new file appears.
# (On this machine save_as_docx() has twice left an old file in place
# without an error.)
save_docx_fresh <- function(x, path, ...) {
  if (file.exists(path)) stopifnot(file.remove(path))
  t0 <- Sys.time()
  save_as_docx(x, path = path, ...)
  stopifnot(file.exists(path), file.mtime(path) >= t0 - 1)
}


# ----------------------------------------------------------------------------
# Trait label lookup — maps internal column names to display names, units,
# and a fixed display order. Used by Tables 1 and 2.
# ----------------------------------------------------------------------------

trait_labels <- tibble::tribble(
  ~measurement          , ~label              , ~units              , ~order ,
  "lengthAntenna"       , "Antenna Length"    , "mm"                ,      1 ,
  "lengthF9"            , "Length F9"         , "mm"                ,      2 ,
  "lengthBodyTotal"     , "Body Length"       , "mm"                ,      3 ,
  "widthPronotum"       , "Pronotum Width"    , "mm"                ,      4 ,
  "lengthElytron"       , "Elytron Length"    , "mm"                ,      5 ,
  "lengthFemur"         , "Femur Length"      , "mm"                ,      6 ,
  "lengthTibia"         , "Tibia Length"      , "mm"                ,      7 ,
  "lengthWing"          , "Wing Length"       , "mm"                ,      8 ,
  "areaWing"            , "Wing Area"         , "mm\u00B2"          ,      9 ,
  "wing_aspect_ratio"   , "Wing Aspect Ratio" , "-"                 ,     10 ,
  "wing_loading_mg_mm2" , "Wing Loading"      , "mg mm\u207B\u00B2" ,     11 ,
  "weightStart_mg"      , "Body Mass"         , "mg"                ,     12
)


# ============================================================================
# TABLE 1 — Sexual dimorphism in morphological traits
# ============================================================================

# Reshape dimorph_summary_table (long: sex x measurement) to wide, sex as
# column groups.
t1_wide <- dimorph_summary_table |>
  select(measurement, sex, sample_size, mean, sd, max, min, cv) |>
  pivot_wider(
    names_from = sex,
    values_from = c(sample_size, mean, sd, max, min, cv),
    names_glue = "{sex}_{.value}"
  )

# Join the Welch t-test results (statistic + BH-adjusted p).
t1_data <- trait_labels |>
  left_join(t1_wide, by = "measurement") |>
  left_join(
    dimorph_stats_table |> select(measurement, statistic, p.adj),
    by = "measurement"
  ) |>
  arrange(order)

# Assemble in display column order.
t1_display <- t1_data |>
  transmute(
    label,
    units,
    m_n = m_sample_size,
    m_mean,
    m_sd,
    m_max,
    m_min,
    m_cv,
    f_n = f_sample_size,
    f_mean,
    f_sd,
    f_max,
    f_min,
    f_cv,
    t = statistic,
    p = fmt_p(p.adj)
  )

# Which row is the female antenna sample (for the damaged-antennae footnote).
antenna_row <- which(t1_display$label == "Antenna Length")
f9_row <- which(grepl("F9", t1_display$label))
wl_row <- which(t1_display$label == "Wing Loading")
bm_row <- which(t1_display$label == "Body Mass")

table1 <- t1_display |>
  flextable() |>
  set_header_labels(
    label = "",
    units = "Units",
    m_n = "n",
    m_mean = "Mean",
    m_sd = "SD",
    m_max = "Max",
    m_min = "Min",
    m_cv = "CV (%)",
    f_n = "n",
    f_mean = "Mean",
    f_sd = "SD",
    f_max = "Max",
    f_min = "Min",
    f_cv = "CV (%)",
    t = "t",
    p = "p"
  ) |>
  add_header_row(
    values = c("", "", "Males", "Females", "t-test"),
    colwidths = c(1, 1, 6, 6, 2)
  ) |>
  colformat_double(
    j = c(
      "m_mean",
      "m_sd",
      "m_max",
      "m_min",
      "m_cv",
      "f_mean",
      "f_sd",
      "f_max",
      "f_min",
      "f_cv",
      "t"
    ),
    digits = 2,
    big.mark = ""
  ) |>
  align(i = 1, part = "header", align = "center") |>
  align(
    j = c(
      "units",
      "m_n",
      "m_mean",
      "m_sd",
      "m_max",
      "m_min",
      "m_cv",
      "f_n",
      "f_mean",
      "f_sd",
      "f_max",
      "f_min",
      "f_cv",
      "t",
      "p"
    ),
    align = "center",
    part = "body"
  ) |>
  bold(part = "header", i = 1) |>
  footnote(
    i = c(antenna_row, antenna_row, f9_row, f9_row),
    j = c("m_n", "f_n", "m_n", "f_n"),
    value = as_paragraph(
      "Both antennae were damaged in some individuals so these were ",
      "excluded from analysis."
    ),
    ref_symbols = "*",
    part = "body"
  ) |>
  footnote(
    i = c(wl_row, bm_row),
    j = c("f_n", "f_n"),
    value = as_paragraph(
      "Body mass and wing loading were recorded only for the subset of females ",
      "allocated to the flight-mill experiment (n = 13); all other female traits ",
      "were measured on the full sample (n = 24)."
    ),
    ref_symbols = "\u2020",
    part = "body"
  ) |>
  add_footer_lines(
    as_paragraph(
      "CV = coefficient of variation. Differences in mean trait sizes ",
      "between sexes were assessed using Welch's t-tests. P-values were ",
      "corrected for multiple comparisons using the Benjamini-Hochberg method."
    )
  ) |>
  set_caption(
    "Table 1. Sexual dimorphism in morphological traits of Prionoplus reticularis."
  ) |>
  autofit() |>
  # fill the page width and let Word wrap long cells, so no columns run off
  # the page (fit_to_width() fails here: it would need a font size below 0)
  set_table_properties(layout = "autofit", width = 1)

save_docx_fresh(
  table1,
  path = here::here("output", "tables", "table1_dimorphism.docx"),
  pr_section = landscape
)


# ============================================================================
# TABLE 2 — Trait allometry: per-sex slopes and direct sex contrasts
# (revised Dec 2026 for Reviewer 1, comments 2 and 3)
# ============================================================================

# Built from output/revision/table2_revised.csv, written by
# code/04_revision_analyses.R. Read every column as text so formatted values
# such as "< 0.001" and "0.060" keep their form.
t2_raw <- read_csv(
  here::here("output", "revision", "table2_revised.csv"),
  col_types = cols(.default = col_character())
)

t2_labels <- c(
  "Antenna length" = "Antenna length",
  "F9 length" = "F9 length",
  "Femur length" = "Femur length",
  "Tibia length" = "Tibia length",
  "Wing length" = "Wing length",
  "sqrt(Wing area)" = "\u221A(Wing area)",
  "Wing aspect ratio" = "Wing aspect ratio",
  "Wing loading" = "Wing loading"
)

t2_display <- t2_raw |>
  mutate(
    trait = dplyr::recode(trait, !!!t2_labels),
    across(c(m_r2, f_r2), \(x) sprintf("%.2f", as.numeric(x)))
  ) |>
  transmute(
    trait,
    m_n,
    m_slope_ci,
    m_r2,
    m_p_iso,
    f_n,
    f_slope_ci,
    f_r2,
    f_p_iso,
    slope_diff_ci,
    p_interaction,
    elev_ci,
    p_elevation
  )

table2 <- t2_display |>
  flextable() |>
  set_header_labels(
    trait = "",
    m_n = "n",
    m_slope_ci = "Slope (95% CI)",
    m_r2 = "r\u00B2",
    m_p_iso = "P (isometry)",
    f_n = "n",
    f_slope_ci = "Slope (95% CI)",
    f_r2 = "r\u00B2",
    f_p_iso = "P (isometry)",
    slope_diff_ci = "Slope difference, M \u2212 F (95% CI)",
    p_interaction = "P",
    elev_ci = "Elevation ratio, M:F (95% CI)",
    p_elevation = "P"
  ) |>
  add_header_row(
    values = c("", "Males", "Females", "Sex contrast"),
    colwidths = c(1, 4, 4, 4)
  ) |>
  align(part = "header", align = "center") |>
  align(j = -1, align = "center", part = "body") |>
  bold(part = "header", i = 1) |>
  add_footer_lines(
    as_paragraph(
      "F9 = ninth flagellomere. Slopes are ordinary least squares estimates ",
      "from log10(trait) regressed on log10(pronotum width), fitted separately ",
      "for each sex; P (isometry) tests the slope against its isometric value ",
      "(1, or 0 for wing aspect ratio). Wing area was square-root transformed ",
      "so that its isometric slope is 1. The slope difference is the sex \u00D7 ",
      "body size interaction from a model with centred log10(pronotum width); ",
      "the elevation ratio is the male:female ratio at the mean body size from ",
      "the common-slope model, and is interpretable only where the slopes do ",
      "not differ. Female wing loading is based on the 13 flight-mill females; ",
      "its slope is too imprecise for the slope difference to be interpreted."
    )
  ) |>
  set_caption(
    "Table 2. Allometric scaling of traits against pronotum width in Prionoplus reticularis, with sex contrasts in slope and elevation."
  ) |>
  autofit() |>
  # fill the page width and let Word wrap long cells, so no columns run off
  # the page (fit_to_width() fails here: it would need a font size below 0)
  set_table_properties(layout = "autofit", width = 1)

save_docx_fresh(
  table2,
  path = here::here("output", "tables", "table2_allometry.docx"),
  pr_section = landscape
)


# ============================================================================
# TABLE 3 — Gamma GLMs of male flight performance
# (revised Dec 2026 for Reviewer 2: t-based P-values from summary(), AIC, AICc
#  and BIC removed, Nagelkerke pseudo-R2 reported in the group headings)
# ============================================================================

# Coefficients, Wald-t 95% CIs and t-based P-values, matching summary(glm).
# report::report_table() gives normal-approximation P-values labelled as t,
# so it is no longer used here.
glm_table_one <- function(model, response_label) {
  q <- qt(0.975, df.residual(model))
  r2 <- as.numeric(performance::r2_nagelkerke(model))
  broom::tidy(model) |>
    transmute(
      response = sprintf(
        "%s (n = %d; Nagelkerke pseudo-R\u00B2 = %.2f)",
        response_label,
        nobs(model),
        r2
      ),
      term,
      exp_coef = exp(estimate),
      exp_ci_low = exp(estimate - q * std.error),
      exp_ci_hi = exp(estimate + q * std.error),
      t = statistic,
      p = fmt_p(p.value)
    )
}

term_labels <- c(
  "(Intercept)" = "Intercept",
  "widthPronotum" = "Pronotum width (mm)",
  "wing_aspect_ratio" = "Wing aspect ratio",
  "wing_loading_mg_mm2" = "Wing loading (mg mm\u207B\u00B2)"
)

t3_display <- bind_rows(
  glm_table_one(model_distance, "Average flight distance per bout"),
  glm_table_one(model_duration, "Average flight duration per bout"),
  glm_table_one(model_speed, "Average flight speed per bout")
) |>
  mutate(term = dplyr::recode(term, !!!term_labels))

table3 <- t3_display |>
  as_grouped_data(groups = "response") |>
  flextable() |>
  set_header_labels(
    response = "",
    term = "Predictor",
    exp_coef = "Exp. coefficient",
    exp_ci_low = "95% CI low",
    exp_ci_hi = "95% CI high",
    t = "t",
    p = "P"
  ) |>
  colformat_double(
    j = c("exp_coef", "exp_ci_low", "exp_ci_hi", "t"),
    digits = 2,
    big.mark = ""
  ) |>
  align(
    j = c("exp_coef", "exp_ci_low", "exp_ci_hi", "t", "p"),
    align = "center",
    part = "body"
  ) |>
  align(part = "header", align = "center") |>
  bold(part = "header") |>
  bold(j = "response", part = "body") |>
  add_footer_lines(
    as_paragraph(
      "All models are generalised linear models with a Gamma family and log ",
      "link, fitted to males with complete morphological data. Coefficients ",
      "and Wald-t 95% confidence intervals are exponentiated to the response ",
      "scale; P-values are from t-tests with the dispersion estimated. ",
      "Distance, duration and speed are related and are not independent tests."
    )
  ) |>
  set_caption(
    "Table 3. Effects of body size and wing traits on male flight performance on a flight mill in Prionoplus reticularis."
  ) |>
  autofit()

save_docx_fresh(
  table3,
  path = here::here("output", "tables", "table3_flight_glm.docx"),
  pr_section = landscape
)
