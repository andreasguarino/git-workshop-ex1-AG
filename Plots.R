#####################################################
#                                                   #
#                Meta-Analysis (lnRR)               #                
#                  NOVEMBER 2026                    #
#                  Combined Plots                   #
#                  Andrea Guarino                   #
#                                                   #
#####################################################

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)

base_dir <- "C:/Users/andre/Documents/UofA MSc/CHAPTER 1/lnRR Analysis/Complete datasets"

files <- c(
  Growth      = file.path(base_dir, "meta_growth_complete.csv"),
  Mortality   = file.path(base_dir, "meta_mort_complete.csv"),
  Recruitment = file.path(base_dir, "meta_recruit_complete.csv")
)


#### PLOT # of NAs ####

cov_vars <- c(
  "Management", "LandUse", "Fragmentation", "LoggingIntensity",
  "ThinningType", "Nitrogen_add", "Phosphorous_add", "Temp_manip",
  "Delta_temp", "Drought", "Fire", "CO2", "Ozone", "Elevation",
  "MATchel", "Temp_Seasonality", "MAPchel", "Precip_Seasonality",
  "N_dep_kg_ha_yr", "elevation_m", "olsen_p_mg_kg", "atm_p_dep_kg_ha_yr"
)

summarize_nas <- function(path, rate_label) {
  df <- read_csv(path, show_col_types = FALSE)
  present_vars <- intersect(cov_vars, names(df))
  
  df %>%
    summarise(across(all_of(present_vars), ~ sum(is.na(.)))) %>%
    pivot_longer(
      cols = everything(),
      names_to = "Variable",
      values_to = "n_missing"
    ) %>%
    mutate(
      Demographic_Rate = rate_label,
      n_total = nrow(df),
      n_present = n_total - n_missing,
      pct_missing = (n_missing / n_total) * 100
    )
}

na_all <- bind_rows(
  summarize_nas(files[["Growth"]], "Growth"),
  summarize_nas(files[["Mortality"]], "Mortality"),
  summarize_nas(files[["Recruitment"]], "Recruitment")
) %>%
  mutate(
    Demographic_Rate = factor(
      Demographic_Rate,
      levels = c("Growth", "Mortality", "Recruitment")
    )
  )

var_order <- na_all %>%
  group_by(Variable) %>%
  summarise(total_na = sum(n_missing), .groups = "drop") %>%
  arrange(total_na) %>%
  pull(Variable)

na_all <- na_all %>%
  mutate(Variable = factor(Variable, levels = var_order))

na_nonzero <- na_all %>%
  group_by(Variable) %>%
  filter(max(n_missing) > 0) %>%
  ungroup()

var_order_nonzero <- na_nonzero %>%
  group_by(Variable) %>%
  summarise(total_na = sum(n_missing), .groups = "drop") %>%
  arrange(total_na) %>%
  pull(Variable)

na_nonzero <- na_nonzero %>%
  mutate(Variable = factor(Variable, levels = var_order_nonzero))

zero_na_vars <- na_all %>%
  group_by(Variable) %>%
  summarise(total_na = sum(n_missing), .groups = "drop") %>%
  filter(total_na == 0) %>%
  pull(Variable)

subtitle_text <- str_wrap(
  paste0(
    "Excludes ", length(zero_na_vars),
    " covariates with 0 NAs across all rates: ",
    paste(zero_na_vars, collapse = ", ")
  ),
  width = 80
)

ggplot(na_nonzero, aes(x = Variable, y = n_missing, fill = Demographic_Rate)) +
  geom_col(
    position = position_dodge2(width = 0.82, preserve = "single"),
    color = "black",
    linewidth = 0.35,
    width = 0.75
  ) +
  geom_text(
    data = ~ filter(.x, n_missing > 0),
    aes(label = n_missing),
    position = position_dodge2(width = 0.82, preserve = "single"),
    hjust = -0.18,
    size = 3.5
  ) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  scale_fill_manual(
    values = c(
      "Growth"      = "forestgreen",
      "Mortality"   = "steelblue",
      "Recruitment" = "orange"
    )
  ) +
  labs(
    x = "Variable / Covariate Name",
    y = "Number of Missing Values (NAs)",
    fill = "Demographic Rate",
    title = "Missing Values Across Incomplete Covariates by Demographic Rate",
    subtitle = subtitle_text
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey30", lineheight = 1.15),
    plot.margin = margin(t = 12, r = 16, b = 10, l = 12),
    axis.title.y = element_text(size = 11, margin = margin(r = 10)),
    axis.text.y = element_text(size = 10.5, color = "black", margin = margin(r = 8)),
    axis.ticks.length = grid::unit(4, "pt"),
    legend.position = "top"
  )



#### PLOT STUDY DISTRIBUTION ####

count_obs_per_study <- function(path, rate_label) {
  read_csv(path, show_col_types = FALSE) %>%
    count(StudyID, name = "n_obs") %>%
    mutate(Demographic_Rate = rate_label)
}

study_counts <- bind_rows(
  count_obs_per_study(files[["Growth"]], "Growth"),
  count_obs_per_study(files[["Mortality"]], "Mortality"),
  count_obs_per_study(files[["Recruitment"]], "Recruitment")
) %>%
  mutate(
    Demographic_Rate = factor(
      Demographic_Rate,
      levels = c("Growth", "Mortality", "Recruitment")
    ),
    Study_facet = reorder(paste(Demographic_Rate, StudyID, sep = "___"), -n_obs)
  )

rate_summary <- study_counts %>%
  group_by(Demographic_Rate) %>%
  summarise(
    n_studies = n(),
    total_obs = sum(n_obs),
    median_obs = median(n_obs),
    mean_obs = mean(n_obs),
    .groups = "drop"
  )

ggplot(study_counts, aes(x = n_obs, fill = Demographic_Rate)) +
  geom_bar(color = "black", linewidth = 0.25, width = 0.8) +
  facet_wrap(~ Demographic_Rate, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 10)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(
    values = c("Growth" = "forestgreen", "Mortality" = "steelblue", "Recruitment" = "orange")
  ) +
  labs(
    x = "Observations per Study (k)",
    y = "Number of Studies",
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey94", color = "black"),
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

#### PLOT COUNTRY DISTRIBUTION ####

country_col <- "Country"

count_studies_by_country <- function(path, rate_label, col_name) {
  read_csv(path, show_col_types = FALSE) %>%
    filter(!is.na(.data[[col_name]]), str_trim(.data[[col_name]]) != "") %>%
    mutate(Country_clean = str_trim(.data[[col_name]])) %>%
    separate_rows(Country_clean, sep = "\\s*[;|]\\s*") %>%
    mutate(
      Country_clean = str_squish(Country_clean),
      Country_clean = str_remove(Country_clean, "\\s*\\([^)]*\\)\\s*$")
    ) %>%
    filter(Country_clean != "") %>%
    distinct(StudyID, Country_clean) %>%
    count(Country_clean, name = "n_studies") %>%
    mutate(Demographic_Rate = rate_label)
}

country_counts <- bind_rows(
  count_studies_by_country(files[["Growth"]], "Growth", country_col),
  count_studies_by_country(files[["Mortality"]], "Mortality", country_col),
  count_studies_by_country(files[["Recruitment"]], "Recruitment", country_col)
) %>%
  mutate(
    Demographic_Rate = factor(
      Demographic_Rate,
      levels = c("Growth", "Mortality", "Recruitment")
    )
  )

country_order <- country_counts %>%
  group_by(Country_clean) %>%
  summarise(total_studies = sum(n_studies), .groups = "drop") %>%
  arrange(total_studies, desc(Country_clean)) %>%
  pull(Country_clean)

country_plot_df <- country_counts %>%
  complete(
    Country_clean = country_order,
    Demographic_Rate = factor(
      c("Growth", "Mortality", "Recruitment"),
      levels = c("Growth", "Mortality", "Recruitment")
    ),
    fill = list(n_studies = 0)
  ) %>%
  mutate(Country_clean = factor(Country_clean, levels = country_order))

dodge_pos <- position_dodge(width = 0.82)

p_country <- ggplot(country_plot_df, aes(x = Country_clean, y = n_studies, fill = Demographic_Rate)) +
  geom_col(
    data = ~ filter(.x, n_studies > 0),
    position = dodge_pos,
    color = "black",
    linewidth = 0.25,
    width = 0.75
  ) +
  geom_text(
    data = ~ filter(.x, n_studies > 0),
    aes(label = n_studies),
    position = dodge_pos,
    hjust = -0.25,
    size = 3.2,
    fontface = "bold",
    color = "black"
  ) +
  coord_flip(clip = "off") +
  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 6),
    expand = expansion(mult = c(0, 0.10))
  ) +
  scale_fill_manual(
    values = c(
      "Growth"      = "forestgreen",
      "Mortality"   = "steelblue",
      "Recruitment" = "orange"
    )
  ) +
  labs(
    x = "Country",
    y = "Number of Studies",
    fill = "Demographic Rate",
    title = "Number of Studies per Country by Demographic Rate"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.margin = margin(t = 12, r = 24, b = 12, l = 12),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text.y = element_text(size = 9.5, color = "black", margin = margin(r = 4)),
    legend.position = "top"
  )

print(p_country)

out_path <- file.path(base_dir, "Studies_per_country_by_demographic_rate.png")
ggsave(
  filename = out_path,
  plot = p_country,
  width = 10,
  height = max(12, length(country_order) * 0.28),
  dpi = 300
)