# ============================================================================
# 03_flight_models.R
#
# Influence of wing traits on male flight performance (Table 3, Figure 4).
# The sex comparison of flight metrics is in 04_revision_analyses.R
# (Table S5).
#
# Reads:
#   - The `allometrySlopeWide` data frame and its `df_allometry_long` and
#     long-format derivatives, as built in 02_allometry.R. Source that
#     script first.
#
# Outputs:
#   - output/plot_model_flight_perf.png  (Figure 4)
#   - `model_distance`, `model_duration`, `model_speed` (kept in memory;
#     05_tables.R builds Table 3 from them)
# ============================================================================

# Packages --------------------------------------------------------------------

library(tidyverse)
library(here)
library(patchwork)
library(performance)
loadNamespace("see")  # needed by check_model(); named here so renv records it


# ----------------------------------------------------------------------------
# Male-only data for the GLMs
# ----------------------------------------------------------------------------

df <- allometrySlopeWide |>
  select(
    id,
    sex,
    weightStart_mg,
    wing_aspect_ratio,
    wing_loading_mg_mm2,
    widthPronotum,
    average_distance,
    average_mps,
    average_duration,
    lengthWing,
    areaWing
  ) |>
  filter(sex == "m") |>
  drop_na()


# ----------------------------------------------------------------------------
# Table 3: Gamma GLMs with log link
#
# Three additive models predicting flight performance from body size
# (pronotum width), wing aspect ratio, and wing loading. Gamma family chosen
# because the response is continuous, positive, and right-skewed.
# ----------------------------------------------------------------------------

model_distance <- glm(
  average_distance ~ widthPronotum + wing_aspect_ratio + wing_loading_mg_mm2,
  data = df,
  family = Gamma(link = "log")
)

model_duration <- glm(
  average_duration ~ widthPronotum + wing_aspect_ratio + wing_loading_mg_mm2,
  data = df,
  family = Gamma(link = "log")
)

model_speed <- glm(
  average_mps ~ widthPronotum + wing_aspect_ratio + wing_loading_mg_mm2,
  data = df,
  family = Gamma(link = "log")
)

summary(model_distance)
summary(model_duration)
summary(model_speed)

report::report(model_distance)
report::report(model_duration)
report::report(model_speed)

# Diagnostic plots: linearity, residual normality, homoscedasticity,
# multicollinearity.
check_model(model_distance)
check_model(model_duration)
check_model(model_speed)


# ----------------------------------------------------------------------------
# Table 3 export: exponentiated coefficients and 95% CIs
# ----------------------------------------------------------------------------

exp_table <- function(model) {
  report::report_table(model) |>
    mutate(
      exp_coeff = exp(Coefficient),
      exp_CI_low = exp(CI_low),
      exp_CI_high = exp(CI_high)
    ) |>
    relocate(starts_with("exp_"), .after = "CI_high") |>
    select(Parameter, exp_coeff, exp_CI_low, exp_CI_high, t, p, Fit)
}

table_model_distance <- exp_table(model_distance)
table_model_duration <- exp_table(model_duration)
table_model_speed <- exp_table(model_speed)

# ----------------------------------------------------------------------------
# Figure 4: marginal effect of wing loading on each flight metric
# Pronotum width and aspect ratio are held at their reference values.
# ----------------------------------------------------------------------------

plot_model_distance <- ggeffects::ggpredict(
  model_distance,
  terms = "wing_loading_mg_mm2"
) |>
  plot(show_data = TRUE) +
  labs(y = "Average Distance (mm)", x = "Wing loading (mg mm\u207B\u00B2)", title = "") +
  theme_classic()

plot_model_duration <- ggeffects::ggpredict(
  model_duration,
  terms = "wing_loading_mg_mm2"
) |>
  plot(show_data = TRUE) +
  labs(y = "Average Duration (sec)", x = "Wing loading (mg mm\u207B\u00B2)", title = "") +
  theme_classic()

plot_model_speed <- ggeffects::ggpredict(
  model_speed,
  terms = "wing_loading_mg_mm2"
) |>
  plot(show_data = TRUE) +
  labs(y = "Average Speed (m/s)", x = "Wing loading (mg mm\u207B\u00B2)", title = "") +
  theme_classic()

plot_model_flight_perf <- plot_model_distance +
  plot_model_duration +
  plot_model_speed +
  plot_annotation(tag_levels = "A")

ggsave(
  filename = "plot_model_flight_perf.png",
  plot = plot_model_flight_perf,
  device = "png",
  path = here::here("output"),
  width = 10,
  height = 5,
  dpi = "retina"
)
