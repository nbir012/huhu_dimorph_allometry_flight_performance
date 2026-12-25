# ============================================================================
# 02_allometry.R
#
# Sexual dimorphism (Table 1) and trait allometry (Figure 3) for
# Prionoplus reticularis. Table 2 is fitted in 04_revision_analyses.R.
#
# Reads:
#   - data/df_flightmill_output.RDS (from 01_clean_flightmill.R)
#   - data/raw/huhuFlightMillMetaData.csv
#   - data/allometry/wing_dimensions.csv
#   - data/allometry/measurements.csv
#
# Outputs:
#   - output/plot_dimorph.png           (Figure 3)
#   - `dimorph_summary_table` and `dimorph_stats_table` (kept in memory;
#     05_tables.R builds Table 1 from them)
# ============================================================================

# Packages --------------------------------------------------------------------

library(here)
library(tidyverse)
library(patchwork)


# Load and join ---------------------------------------------------------------

df_flightmill <- read_rds(here::here("data", "df_flightmill_output.RDS")) |>
  rename(id = iD) |>
  # Drop `sex` here — it's already present in measurements.csv. Keeping
  # both would create sex.x / sex.y after the join.
  select(-sex)

df_flightmill_meta <- read.csv(
  here::here("data", "raw", "huhuFlightMillMetaData.csv")
) |>
  select(iD, weightStart, weightFinish) |>
  rename(id = iD)

df_wing_length <- read_csv(
  here::here("data", "allometry", "wing_dimensions.csv"),
  col_names = TRUE,
  col_select = c(-file)
)

# Trait measurements (wide format), with units converted to mm / mg and
# derived wing metrics added.
allometrySlopeWide <- read_csv(
  here::here("data", "allometry", "measurements.csv"),
  col_names = TRUE,
  col_select = c(-file, -notes)
) |>
  # measurements.csv stores lengths/widths in cm; convert to mm BEFORE
  # joining wing_dimensions.csv, which is already in mm.
  mutate(across(starts_with("length"), ~ . * 10)) |>
  mutate(across(starts_with("width"), ~ . * 10)) |>
  left_join(df_wing_length, by = join_by(id)) |>
  # Two wing-length columns post-join; keep the humeral-plate-to-RA4 one.
  select(-lengthWing.x) |>
  rename(lengthWing = lengthWing.y) |>
  left_join(df_flightmill, by = join_by(id)) |>
  left_join(df_flightmill_meta, by = join_by(id)) |>
  # Convert g to mg.
  mutate(
    weightStart_mg = weightStart * 1000,
    weightFinish_mg = weightFinish * 1000
  ) |>
  # Derived wing metrics. Wing loading uses total wing area (both wings);
  # aspect ratio uses single-wing length and area — matches manuscript
  # Table 1 (AR ~ 3.18 for males).
  mutate(
    wing_aspect_ratio = lengthWing^2 / areaWing,
    wing_loading_mg_mm2 = weightStart_mg / (2 * areaWing),
    sqrt_wing_area = sqrt(areaWing)
  )


# Long-format helper tables --------------------------------------------------

# For dimorphism summary stats: every numeric trait in one column.
df_allometry_long <- allometrySlopeWide |>
  select(-starts_with(c("mill", "sd", "max", "min")), -any_of("countSensf9")) |>
  pivot_longer(
    names_to = "measurement",
    cols = c(
      starts_with("width"),
      starts_with("length"),
      starts_with("area"),
      starts_with("wing"),
      starts_with("weight"),
      starts_with("average"),
      starts_with("sqrt")
    ),
    values_to = "mm"
  )

# For per-trait allometry plots against pronotum width.
df_allometry_long_PW <- allometrySlopeWide |>
  select(-starts_with(c("sd", "max", "min", "mill")), -any_of("countSensf9")) |>
  pivot_longer(
    cols = c(
      starts_with("length"),
      starts_with("area"),
      starts_with("wing"),
      starts_with("weight"),
      starts_with("average"),
      starts_with("sqrt")
    ),
    names_to = "measurement",
    values_to = "mm"
  )


# ----------------------------------------------------------------------------
# Table 1: descriptive stats and Welch t-tests with BH-adjusted p-values
# ----------------------------------------------------------------------------

dimorph_summary_table <- df_allometry_long |>
  filter(!grepl("^(lengthF[1-8]|lengthPedicel|lengthScape)$", measurement)) |>
  group_by(sex, measurement) |>
  drop_na(mm) |>
  summarise(
    sample_size = n(),
    mean = mean(mm),
    sd = sd(mm),
    max = max(mm),
    min = min(mm),
    cv = sd(mm) / mean(mm) * 100,
    .groups = "drop"
  )

dimorph_stats_table <- df_allometry_long |>
  filter(!grepl("^(lengthF[1-8]|lengthPedicel|lengthScape)$", measurement)) |>
  group_by(measurement) |>
  rstatix::t_test(mm ~ sex) |>
  rstatix::adjust_pvalue(method = "BH") |>
  rstatix::add_significance()


# ----------------------------------------------------------------------------
# Figure 3: log-log allometric scatterplots, both sexes
#
# For each trait, fit a pooled OLS regression of log10(trait) on
# log10(pronotum width). Draw this pooled fit as a dashed line, then
# overlay sex-specific points and per-sex regression lines.
# ----------------------------------------------------------------------------

make_panel <- function(meas, ylab_str, iso_slope = NULL) {
  d <- df_allometry_long_PW |>
    filter(measurement == meas) |>
    drop_na(mm, widthPronotum, sex)

  # Reference dashed line: pooled OLS fit by default; if iso_slope is
  # supplied, an isometry line of that slope passing through the data
  # centroid instead (slope = 1 for linear traits, 0 for
  # dimensionless ratios).
  if (is.null(iso_slope)) {
    fit <- lm(log10(mm) ~ log10(widthPronotum), data = d)
    ref_int <- coef(fit)[1]
    ref_slope <- coef(fit)[2]
  } else {
    ref_slope <- iso_slope
    ref_int <- mean(log10(d$mm)) - ref_slope * mean(log10(d$widthPronotum))
  }

  d |>
    mutate(mm = log10(mm), widthPronotum = log10(widthPronotum)) |>
    ggplot(aes(x = widthPronotum, y = mm, color = sex, shape = sex)) +
    geom_smooth(method = "lm") +
    geom_point() +
    geom_abline(intercept = ref_int, slope = ref_slope, lty = 2) +
    ylab(ylab_str) +
    xlab("Pronotum width (log10(mm))") +
    theme_classic()
}

p_tibia <- make_panel("lengthTibia", "Tibia Length (log10(mm))", iso_slope = 1)
p_antenna <- make_panel(
  "lengthAntenna",
  "Antenna Length (log10(mm))",
  iso_slope = 1
)
p_aspect <- make_panel(
  "wing_aspect_ratio",
  "Wing Aspect Ratio (log10)",
  iso_slope = 0
)
p_f9 <- make_panel("lengthF9", "F9 Length (log10(mm))", iso_slope = 1)
p_area <- make_panel(
  "sqrt_wing_area",
  "\u221A Wing Area (log10(mm))",
  iso_slope = 1
)
p_wlength <- make_panel("lengthWing", "Wing Length (log10(mm))", iso_slope = 1)

plot_dimorph <- (p_tibia + p_antenna + p_aspect) /
  (p_f9 + p_area + p_wlength) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(
  filename = "plot_dimorph.png",
  plot = plot_dimorph,
  device = "png",
  path = here::here("output"),
  width = 10,
  height = 6.5,
  dpi = "retina"
)
