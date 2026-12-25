# ============================================================================
# 04_revision_analyses.R
# Reanalyses for the Evolutionary Ecology major revision (huhu flight/allometry)
#
# RUN ORDER (same R session, from the project root):
#   source("code/01_clean_flightmill.R")
#   source("code/02_allometry.R")
#   source("code/03_flight_models.R")
#   source("code/04_revision_analyses.R")   # this script
#   source("code/05_tables.R")
#   source("code/06_supplement_tables.R")
#
# Objects used from the archived scripts:
#   all_data_df, mill_dimensions, df_flightmill_output   (01)
#   allometrySlopeWide                                     (02)
#
# STATUS: scripts 01-06 executed end-to-end on 25 Dec 2026 with R 4.6.2 and the
# renv.lock package versions. Outputs: output/revision/.
# 10 Dec 2026: the 31 Jan 2022 data file was renamed 20220201.csv ->
# 20220131.csv so it matches the metadata (original kept as
# data/raw/superseded/20220201_v1.csv, not in the GitHub repository). The only change
# to the metadata sheet is the corrected start times for 2 and 3 Feb 2022 (see
# data/raw/README.txt), which no script uses.
#
# here::here() fixes its root when 'here' is first loaded. If you load 'here'
# before setwd() into the project, add here::i_am("code/01_clean_flightmill.R").
# ============================================================================

library(tidyverse)
library(here)
library(broom)
library(car)        # vif(), Anova(..., white.adjust = "hc3")
library(patchwork)

dir.create(here("output", "revision"), showWarnings = FALSE, recursive = TRUE)
out <- \(f) here("output", "revision", f)

# p-value formatter for tables: never "0.000"
fmt_p <- \(p) if_else(p < 0.001, "< 0.001", sprintf("%.3f", p))

# Wald-t confidence intervals for GLMs (matches report::report_table in Table 3)
tidy_wald <- function(m, level = 0.95) {
  q <- qt(1 - (1 - level) / 2, df.residual(m))
  tidy(m) |> mutate(conf.low = estimate - q * std.error,
                    conf.high = estimate + q * std.error)
}


# ----------------------------------------------------------------------------
# 0. DATA INTEGRITY: metadata fileName vs raw CSVs  (R1-4, Editor: accuracy)
# ----------------------------------------------------------------------------
# After the 31 Jan rename, the only metadata nights without a raw file should
# be the three whose data files are corrupted and unrecoverable: 20211125,
# 20211201 (holds two trial nights, 1 and 2 Dec) and 20220122 (22 beetles in
# total). No raw file should lack a metadata night. raw_files is reused in
# Section 1.

meta_raw  <- read_csv(here("data", "raw", "huhuFlightMillMetaData.csv"),
                      show_col_types = FALSE)
raw_files <- list.files(here("data", "raw", "csvFiles"), pattern = "\\.csv$")

file_check <- tibble(fileName = union(unique(meta_raw$fileName), raw_files)) |>
  mutate(in_metadata = fileName %in% meta_raw$fileName,
         in_raw      = fileName %in% raw_files,
         n_beetles   = map_int(fileName, \(f) sum(meta_raw$fileName == f))) |>
  filter(!(in_metadata & in_raw))
print(file_check)

# First timestamp in each raw file (to confirm which trial it belongs to)
first_stamp <- map_chr(raw_files, \(f) {
  l <- readLines(here("data", "raw", "csvFiles", f), n = 1)
  if (length(l)) str_trim(str_split_1(l, ",")[3]) else NA_character_
})
print(tibble(raw_file = raw_files, first_timestamp = first_stamp))

# The 31 Jan file-name mismatch was fixed by renaming the data file, so no
# metadata change is needed here.


# ----------------------------------------------------------------------------
# 1. FLIGHT SAMPLE ACCOUNTING  (R1-4: what happened to the non-flyers?)
#    -> Supplementary Table S1
# ----------------------------------------------------------------------------

meta <- read_csv(here("data", "raw", "huhuFlightMillMetaData.csv"),
                 show_col_types = FALSE)

lost_label <- "data file corrupted, not recoverable"

# Beetles 1 and 2 were pilot beetles flown only to test the apparatus
# (first night, 21 Nov 2021); they are not part of the study sample.
pilot_ids <- c(1, 2)
meta <- meta |> filter(!iD %in% pilot_ids)

ids_any_record <- unique(all_data_df$iD)           # any sensor trigger
ids_flew       <- unique(df_flightmill_output$iD)  # >= 1 valid revolution

flight_accounting <- meta |>
  mutate(
    sex = replace_na(sex, "unknown"),
    outcome = case_when(
      !fileName %in% raw_files ~ lost_label,
      iD %in% ids_flew         ~ "flew",
      iD %in% ids_any_record   ~ "records, but all removed by filter",
      TRUE                     ~ "attached, no rotations recorded"
    ),
    note = na_if(status, "")
  )

table_s1 <- flight_accounting |>
  count(sex, outcome) |>
  pivot_wider(names_from = outcome, values_from = n, values_fill = 0) |>
  mutate(total_attached = rowSums(across(where(is.numeric))))
print(table_s1)
write_csv(table_s1, out("tableS1_flight_accounting.csv"))

# Status notes (deceased, dry, laid eggs) by outcome, for the Methods text
flight_accounting |> count(sex, outcome, note) |> print(n = Inf)

# Flight initiation among beetles whose night has a data file (males only;
# females are too few). Tests whether non-flyers differed in mass or size,
# i.e. whether conditioning on flight could bias the GLMs.
init_m <- flight_accounting |>
  filter(sex == "m", outcome != lost_label) |>
  transmute(id = iD, flew = outcome == "flew", mass_mg = weightStart * 1000) |>
  left_join(allometrySlopeWide |> select(id, widthPronotum, wing_loading_mg_mm2),
            by = "id")
init_m |> count(flew) |> print()
m_init <- glm(flew ~ scale(log(mass_mg)), family = binomial, data = init_m)
tidy(m_init, conf.int = TRUE, exponentiate = TRUE) |> print()


# ----------------------------------------------------------------------------
# 2. FILTERING DIAGNOSTICS AND SENSITIVITY  (R1-4: 86% removed; 3 vs 3.2 rps)
#    -> Supplementary Figure S2, Supplementary Table S2
# ----------------------------------------------------------------------------

# Per-second counts BEFORE the rps filter (same window as script 01)
persec <- all_data_df |>
  filter(dateTime <= as.POSIXct("2022-02-06 22:14:17"),
         dateTime >= as.POSIXct("2021-11-22 14:43:35")) |>
  count(millID, iD, sex, dateTime, name = "revolutions")

cat("Raw records joined to sexed beetles:", nrow(all_data_df), "\n")
cat("Records outside window:",
    nrow(all_data_df) - sum(persec$revolutions), "\n")
cat("Per-second rows:", nrow(persec),
    " | kept (<= 3 rps):", sum(persec$revolutions <= 3),
    " | individuals kept:", n_distinct(persec$iD[persec$revolutions <= 3]), "\n")

# Counts per second are integers, so thresholds of 3.0 and 3.2 rps retain
# exactly the same records. Show the bimodal distribution.
fig_s2 <- persec |>
  ggplot(aes(revolutions)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = "grey40") +
  geom_vline(xintercept = 3.5, linetype = 2) +
  scale_y_log10() +
  labs(x = "Records per second",
       y = "Number of one-second intervals (log scale)") +
  theme_classic()
ggsave(out("figS2_rps_distribution.png"), fig_s2, width = 6, height = 4, dpi = 300)

# Removed seconds per individual (are removals concentrated in a few beetles?)
removal_by_ind <- persec |>
  group_by(iD, sex) |>
  summarise(n_seconds = n(),
            n_removed = sum(revolutions > 3),
            prop_removed = n_removed / n_seconds, .groups = "drop") |>
  arrange(desc(n_removed))
print(summary(removal_by_ind$prop_removed))
write_csv(removal_by_ind, out("tableS2a_removed_by_individual.csv"))

# Re-implementation of the archived bout logic with a tunable rps threshold
# and gap rule. gap = 1 reproduces script 01 (a bout ends when one second has
# no revolution). as.numeric() avoids difftime auto-unit changes.
summarise_flight <- function(persec, thr = 3, gap = 1) {
  persec |>
    filter(revolutions <= thr) |>
    arrange(millID, iD, sex, dateTime) |>
    group_by(millID, iD, sex) |>
    mutate(td   = c(0, diff(as.numeric(dateTime))),
           bout = cumsum(td > gap)) |>
    group_by(millID, iD, sex, bout) |>
    summarise(duration = as.numeric(last(dateTime)) - as.numeric(first(dateTime)) + 1,
              revolutions = sum(revolutions), .groups = "drop") |>
    left_join(mill_dimensions, by = "millID") |>
    mutate(distance = revolutions * 2 * pi * radii,       # mm
           mps      = (distance / 1000) / duration) |>
    group_by(millID, iD, sex) |>
    summarise(n_bouts          = n(),
              average_distance = mean(distance),
              average_duration = mean(duration),
              average_mps      = mean(mps),
              total_distance   = sum(distance),
              total_duration   = sum(duration),
              .groups = "drop")
}

# Check the re-implementation reproduces script 01 (should be ~0)
chk <- summarise_flight(persec, 3, 1) |>
  inner_join(df_flightmill_output, by = c("millID", "iD", "sex"),
             suffix = c("_new", "_old"))
cat("Max abs diff, average_distance:",
    max(abs(chk$average_distance_new - chk$average_distance_old)), "\n")

# Bout structure: how fragmented is flight under the 1-s gap rule?
bouts_1s <- summarise_flight(persec, 3, 1)
print(summary(bouts_1s$n_bouts))

# Male morphology for the GLMs
morph_m <- allometrySlopeWide |>
  filter(sex == "m") |>
  select(id, widthPronotum, wing_aspect_ratio, wing_loading_mg_mm2,
         weightStart_mg, areaWing)

fit_wl <- function(fl, response) {
  d <- fl |> filter(sex == "m") |> rename(id = iD) |>
    inner_join(morph_m, by = "id") |> drop_na()
  m <- glm(reformulate(c("widthPronotum", "wing_aspect_ratio",
                         "wing_loading_mg_mm2"), response),
           family = Gamma(link = "log"), data = d)
  tidy_wald(m) |>
    filter(term == "wing_loading_mg_mm2") |>
    mutate(n = nobs(m))
}

sens_grid <- expand_grid(thr = c(2, 3, 5, 10, 20), gap = c(1, 2, 5, 10)) |>
  mutate(fl = map2(thr, gap, \(t, g) summarise_flight(persec, t, g)))

table_s2 <- sens_grid |>
  crossing(response = c("average_distance", "average_duration", "average_mps",
                        "total_distance", "total_duration")) |>
  mutate(res = map2(fl, response, fit_wl)) |>
  select(-fl) |>
  unnest(res) |>
  transmute(thr, gap, response, n,
            exp_est = exp(estimate), exp_lo = exp(conf.low), exp_hi = exp(conf.high),
            p = fmt_p(p.value))
print(table_s2, n = Inf)
write_csv(table_s2, out("tableS2b_threshold_gap_sensitivity.csv"))


# ----------------------------------------------------------------------------
# 3. ALLOMETRY: sex x size interaction, common-slope elevation, CIs
#    (R1-2, R1-3; replaces smatr output in Table 2)
# ----------------------------------------------------------------------------
# Per-sex OLS slopes from lm() are identical to smatr::sma(method = "OLS").
# Slope-vs-isometry test: t = (b - b0) / SE(b), df = n - 2.

traits <- tribble(
  ~trait,               ~column,               ~iso,
  "Antenna length",     "lengthAntenna",       1,
  "F9 length",          "lengthF9",            1,
  "Femur length",       "lengthFemur",         1,
  "Tibia length",       "lengthTibia",         1,
  "Wing length",        "lengthWing",          1,
  "sqrt(Wing area)",    "sqrt_wing_area",      1,
  "Wing aspect ratio",  "wing_aspect_ratio",   0,
  "Wing loading",       "wing_loading_mg_mm2", 1
)

allo_dat <- function(column) {
  allometrySlopeWide |>
    transmute(id, sex = factor(sex, levels = c("f", "m")),
              y = log10(.data[[column]]), x = log10(widthPronotum)) |>
    filter(is.finite(y), is.finite(x), !is.na(sex)) |>
    mutate(x_c = x - mean(x))   # centred on pooled mean log10 pronotum width
}

per_sex_slopes <- function(d, iso) {
  d |>
    group_by(sex) |>
    group_modify(\(g, k) {
      m  <- lm(y ~ x_c, data = g)
      tb <- tidy(m, conf.int = TRUE) |> filter(term == "x_c")
      tibble(n = nobs(m), slope = tb$estimate, lo = tb$conf.low, hi = tb$conf.high,
             r2 = glance(m)$r.squared,
             t_iso = (tb$estimate - iso) / tb$std.error,
             p_iso = 2 * pt(-abs(t_iso), df = df.residual(m)))
    }) |>
    ungroup()
}

ancova_one <- function(column, iso) {
  d <- allo_dat(column)
  m_int <- lm(y ~ x_c * sex, data = d)   # slopes differ?
  m_com <- lm(y ~ x_c + sex, data = d)   # common slope, elevation shift
  int <- tidy(m_int, conf.int = TRUE) |> filter(term == "x_c:sexm")
  elv <- tidy(m_com, conf.int = TRUE) |> filter(term == "sexm")
  # Heteroscedasticity-robust check of the interaction (unequal n and variance)
  p_int_hc3 <- Anova(m_int, type = 3, white.adjust = "hc3")["x_c:sex", "Pr(>F)"]
  tibble(
    slope_diff = int$estimate, slope_diff_lo = int$conf.low,
    slope_diff_hi = int$conf.high, p_interaction = int$p.value,
    p_interaction_hc3 = p_int_hc3,
    # elevation difference (log10 units) at the pooled mean body size,
    # back-transformed to a male:female ratio
    elev_ratio = 10^elv$estimate, elev_lo = 10^elv$conf.low,
    elev_hi = 10^elv$conf.high, p_elevation = elv$p.value
  )
}

table2_new <- traits |>
  mutate(
    slopes = map2(column, iso, \(c, i) per_sex_slopes(allo_dat(c), i)),
    contrast = map2(column, iso, ancova_one)
  )

table2_slopes <- table2_new |>
  select(trait, iso, slopes) |>
  unnest(slopes) |>
  mutate(slope_ci = sprintf("%.2f (%.2f, %.2f)", slope, lo, hi),
         p_iso = fmt_p(p_iso)) |>
  select(trait, iso, sex, n, slope_ci, r2, p_iso) |>
  pivot_wider(names_from = sex, values_from = c(n, slope_ci, r2, p_iso),
              names_glue = "{sex}_{.value}")

table2_contrasts <- table2_new |>
  select(trait, contrast) |>
  unnest(contrast) |>
  mutate(
    p_interaction_BH = p.adjust(p_interaction, "BH"),
    slope_diff_ci = sprintf("%.2f (%.2f, %.2f)", slope_diff, slope_diff_lo, slope_diff_hi),
    elev_ci = sprintf("%.2f (%.2f, %.2f)", elev_ratio, elev_lo, elev_hi),
    across(starts_with("p_"), fmt_p)
  ) |>
  select(trait, slope_diff_ci, p_interaction, p_interaction_hc3,
         p_interaction_BH, elev_ci, p_elevation)

table2_out <- left_join(table2_slopes, table2_contrasts, by = "trait")
print(table2_out, width = Inf)
write_csv(table2_out, out("table2_revised.csv"))
# Note: the elevation ratio is only interpretable as "same slope, shifted
# line" where the interaction is weak. Report it for every trait but
# interpret it only for those.


# ----------------------------------------------------------------------------
# 4. FLIGHT GLMs: mass and wing area separately; influence diagnostics
#    (R1-5, R1-6, R1-4 df question)
# ----------------------------------------------------------------------------

fl <- df_flightmill_output |> rename(id = iD)

df_m <- allometrySlopeWide |>
  filter(sex == "m") |>
  select(id, average_distance, average_duration, average_mps,
         widthPronotum, wing_aspect_ratio, wing_loading_mg_mm2,
         weightStart_mg, areaWing) |>
  drop_na() |>
  mutate(log_mass = log(weightStart_mg), log_area = log(areaWing))

# Answer to "why do the df imply fewer than 61 males?"
cat("Males in GLMs:", nrow(df_m), " (residual df = n - 4)\n")
fl |> filter(sex == "m", !id %in% df_m$id) |>
  left_join(allometrySlopeWide |> select(id, widthPronotum, areaWing, weightStart_mg),
            by = "id") |>
  select(id, widthPronotum, areaWing, weightStart_mg) |> print()

responses <- c(distance = "average_distance",
               duration = "average_duration",
               speed    = "average_mps")

# (a) original model, (b) log mass + log wing area (+ aspect ratio).
# On the log scale, log(WL) = log(mass) - log(2 * area), so model (b) nests
# the wing-loading model: WL is adequate if the two coefficients are equal
# and opposite. Pronotum width is dropped from (b) because it is collinear
# with both; check vif().
fit_models <- function(resp, data) {
  m_wl  <- glm(reformulate(c("widthPronotum", "wing_aspect_ratio",
                             "wing_loading_mg_mm2"), resp),
               family = Gamma(link = "log"), data = data)
  m_sep <- glm(reformulate(c("log_mass", "log_area", "wing_aspect_ratio"), resp),
               family = Gamma(link = "log"), data = data)
  list(m_wl = m_wl, m_sep = m_sep)
}

mods <- map(responses, fit_models, data = df_m)

sep_table <- imap_dfr(mods, \(m, nm) {
  tidy_wald(m$m_sep) |>
    filter(term != "(Intercept)") |>
    mutate(response = nm, .before = 1)
}) |>
  mutate(p = fmt_p(p.value)) |>
  select(response, term, estimate, conf.low, conf.high, p)
print(sep_table, n = Inf)
write_csv(sep_table, out("tableS3_mass_area_models.csv"))

# Equal-and-opposite constraint (is wing loading a sufficient summary?)
walk2(mods, names(mods), \(m, nm) {
  cat("\n", nm, ": H0 b_log_mass + b_log_area = 0\n")
  print(linearHypothesis(m$m_sep, "log_mass + log_area = 0"))
  print(round(vif(m$m_sep), 2))
})

# Influence diagnostics on the original (wing-loading) models
influence_check <- imap_dfr(mods, \(m, nm) {
  mm  <- m$m_wl
  cd  <- cooks.distance(mm)
  cut <- 4 / nobs(mm)
  keep <- cd <= cut
  m_red <- glm(formula(mm), family = Gamma(link = "log"), data = model.frame(mm)[keep, ])
  full <- tidy_wald(mm) |> filter(term == "wing_loading_mg_mm2")
  red  <- tidy_wald(m_red) |> filter(term == "wing_loading_mg_mm2")
  tibble(response = nm, n_full = nobs(mm), n_influential = sum(!keep),
         influential_ids = paste(df_m$id[!keep], collapse = ", "),
         full_exp = exp(full$estimate), full_lo = exp(full$conf.low), full_hi = exp(full$conf.high),
         full_p = fmt_p(full$p.value),
         red_exp = exp(red$estimate), red_lo = exp(red$conf.low), red_hi = exp(red$conf.high),
         red_p = fmt_p(red$p.value),
         dispersion = summary(mm)$dispersion)
})
print(influence_check, width = Inf)
write_csv(influence_check, out("tableS4_influence.csv"))

# Gamma suitability: residual and posterior-predictive checks (replace the
# "normality of residuals" wording in Methods)
walk(mods, \(m) print(performance::check_model(
  m$m_wl, check = c("pp_check", "linearity", "homogeneity", "outliers", "vif"))))

# Optional sensitivity: mill identity as a fixed effect (R1-4)
mill_sens <- imap_dfr(responses, \(resp, nm) {
  d <- df_m |> left_join(fl |> select(id, millID), by = "id") |>
    mutate(millID = factor(millID))
  m <- glm(reformulate(c("widthPronotum", "wing_aspect_ratio",
                         "wing_loading_mg_mm2", "millID"), resp),
           family = Gamma(link = "log"), data = d)
  tidy_wald(m) |>
    filter(term == "wing_loading_mg_mm2") |>
    transmute(response = nm, n_mill = nobs(m),
              mill_exp = exp(estimate), mill_lo = exp(conf.low),
              mill_hi = exp(conf.high), mill_p = fmt_p(p.value))
})
print(mill_sens)
write_csv(mill_sens, out("tableS4b_mill_identity.csv"))   # joined into Table S4


# ----------------------------------------------------------------------------
# 5. SEX DIFFERENCE IN FLIGHT: exploratory estimation, not a test
#    (R1-6, R2 major 2). Replaces Levene + Kruskal-Wallis.
# ----------------------------------------------------------------------------
# Ratio of geometric means (female / male) with Welch 95% CI on the log
# scale. Report alongside n; do not interpret as evidence of similarity.

sex_flight <- fl |>
  pivot_longer(c(average_distance, average_duration, average_mps),
               names_to = "metric", values_to = "value") |>
  group_by(metric) |>
  group_modify(\(d, k) {
    tt <- t.test(log(value) ~ factor(sex, levels = c("f", "m")), data = d,
                 var.equal = FALSE)
    tibble(n_f = sum(d$sex == "f"), n_m = sum(d$sex == "m"),
           median_f = median(d$value[d$sex == "f"]),
           median_m = median(d$value[d$sex == "m"]),
           ratio_f_to_m = exp(diff(rev(tt$estimate))),
           ratio_lo = exp(tt$conf.int[1]), ratio_hi = exp(tt$conf.int[2]))
  }) |>
  ungroup()
print(sex_flight, width = Inf)
write_csv(sex_flight, out("tableS5_sex_flight_exploratory.csv"))


# ----------------------------------------------------------------------------
# 6. ANTENNAL SEGMENTS (R2 minor: why only F9?)  -> Supplementary Table S6
# ----------------------------------------------------------------------------

seg_cols <- c("lengthScape", "lengthPedicel", paste0("lengthF", 1:9))

table_s6 <- allometrySlopeWide |>
  select(id, sex, all_of(seg_cols)) |>
  pivot_longer(all_of(seg_cols), names_to = "segment", values_to = "mm") |>
  drop_na(mm) |>
  group_by(segment) |>
  group_modify(\(d, k) {
    tt <- t.test(mm ~ factor(sex, levels = c("m", "f")), data = d)
    d |> group_by(sex) |>
      summarise(n = n(), mean = mean(mm), sd = sd(mm), .groups = "drop") |>
      pivot_wider(names_from = sex, values_from = c(n, mean, sd)) |>
      mutate(ratio_m_to_f = mean_m / mean_f, t = unname(tt$statistic),
             p = tt$p.value)
  }) |>
  ungroup() |>
  mutate(p_BH = fmt_p(p.adjust(p, "BH")),
         segment = factor(segment, levels = seg_cols)) |>
  arrange(segment) |>
  select(-p)
print(table_s6, width = Inf)
write_csv(table_s6, out("tableS6_antennal_segments.csv"))


# ----------------------------------------------------------------------------
# 7. BODY-SIZE PROXY (R2 minor: why pronotum width?)
# ----------------------------------------------------------------------------
# Correlations of pronotum width with body length and elytron length by sex,
# plus how much body length varies independently of pronotum width.

allometrySlopeWide |>
  group_by(sex) |>
  summarise(
    n = sum(!is.na(widthPronotum) & !is.na(lengthBodyTotal)),
    r_PW_bodylength = cor(log(widthPronotum), log(lengthBodyTotal), use = "complete.obs"),
    r_PW_elytron    = cor(log(widthPronotum), log(lengthElytron),   use = "complete.obs"),
    cv_bodylength   = sd(lengthBodyTotal, na.rm = TRUE) / mean(lengthBodyTotal, na.rm = TRUE),
    cv_pronotum     = sd(widthPronotum,   na.rm = TRUE) / mean(widthPronotum,   na.rm = TRUE)
  ) |>
  print()

# Optional: slope interaction results with elytron length as the size proxy
# (swap widthPronotum for lengthElytron inside allo_dat()) if you want a
# one-line robustness statement.

sessionInfo()
