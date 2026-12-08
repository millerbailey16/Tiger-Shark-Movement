# =============================================================================
# Are tiger sharks creatures of habit?
# Residency of tiger sharks (Galeocerdo cuvier) on Queensland receivers, 2020-2025
#
# Author: Bailey Miller (James Cook University, MB5370)
#
# Data: IMOS Animal Tracking Database (https://animaltracking.aodn.org.au)
#   - IMOS_detections.csv
#   - IMOS_animal_measurements.csv
# The raw data are not included in this repository (file size and IMOS data
# policy). Download them from the IMOS portal and put them in the project folder.
#
# Outputs: figures/ (heat map, scatterplot, table, map, sex boxplot)
# =============================================================================

# 1. Setup
# install.packages(c("tidyverse", "sf", "rnaturalearth", "rnaturalearthdata"))
library(tidyverse)
library(lubridate)
library(sf)
library(rnaturalearth)

dir.create("figures", showWarnings = FALSE)

# 2. Load data 
detections   <- read_csv("IMOS_detections.csv", na = c("", "NA", "n/a"))
measurements <- read_csv("IMOS_animal_measurements.csv")

# 3. Wrangle
# Keep Queensland receivers only (north of 28.2 S, east of 138 E)
qld <- detections |>
  filter(receiver_deployment_latitude > -28.2,
         receiver_deployment_longitude > 138)

# Drop empty columns and convert UTC times to Queensland time
qld <- qld |>
  select(where(~ !all(is.na(.x)))) |>
  mutate(
    detection_local = with_tz(detection_datetime, "Australia/Brisbane"),
    date = as_date(detection_local),
    year = year(detection_local)
  )

# Add each shark's total length (second file, matched on tag ID)
lengths <- measurements |>
  filter(measurement_type == "TOTAL LENGTH") |>
  group_by(transmitter_id) |>
  summarise(total_length_cm = first(measurement_value))

qld <- qld |>
  left_join(lengths, by = "transmitter_id")

# 4. Residency index (one row per shark per year) 
# Residency index = days detected / days monitored
# Monitoring starts at tagging (or 1 Jan) and ends 31 Dec (or the last data day)
data_end <- as_date("2025-12-30")   # last day of the data download

shark_year <- qld |>
  mutate(deploy_date = as_date(transmitter_deployment_datetime)) |>
  group_by(transmitter_id, year) |>
  summarise(
    animal_sex = first(animal_sex),
    total_length_cm = first(total_length_cm),
    n_detections = n(),
    days_detected = n_distinct(date),
    stations = n_distinct(station_name),
    deploy_date = first(deploy_date),
    .groups = "drop"
  ) |>
  mutate(
    start = pmax(deploy_date, as_date(paste0(year, "-01-01")), na.rm = TRUE),
    end = pmin(as_date(paste0(year, "-12-31")), data_end),
    days_monitored = as.numeric(end - start) + 1,
    residency_index = days_detected / days_monitored
  )

# Sharks detected in 3 or more years (used for the heat map)
multi <- shark_year |>
  group_by(transmitter_id) |>
  filter(n() >= 3) |>
  ungroup()

# 5. Statistics
# Year-to-year consistency: Spearman correlation for each pair of consecutive years
year_pairs <- map_dfr(2020:2024, function(y) {
  d <- shark_year |>
    filter(year %in% c(y, y + 1)) |>
    select(transmitter_id, year, residency_index) |>
    pivot_wider(names_from = year, values_from = residency_index) |>
    drop_na()
  test <- cor.test(d[[as.character(y)]], d[[as.character(y + 1)]],
                   method = "spearman", exact = FALSE)
  tibble(years = paste(y, y + 1, sep = " vs "),
         n = nrow(d), rho = unname(test$estimate), p = test$p.value)
})

# 2024 vs 2025 (shown in the scatterplot)
both <- shark_year |>
  filter(year %in% c(2024, 2025)) |>
  select(transmitter_id, year, residency_index) |>
  pivot_wider(names_from = year, values_from = residency_index,
              names_prefix = "y") |>
  drop_na()

test_2425 <- cor.test(both$y2024, both$y2025, method = "spearman", exact = FALSE)

# Residency by sex: one value per shark (mean across the years it was detected)
shark_sex <- shark_year |>
  mutate(sex = str_to_title(animal_sex)) |>
  filter(sex %in% c("Female", "Male")) |>
  group_by(transmitter_id, sex) |>
  summarise(mean_residency = mean(residency_index), .groups = "drop")

sex_test <- wilcox.test(mean_residency ~ sex, data = shark_sex)

# 6. Key numbers reported in the presentation 
tibble(raw_detections = nrow(detections),
       raw_sharks     = n_distinct(detections$transmitter_id),
       qld_detections = nrow(qld),
       qld_sharks     = n_distinct(qld$transmitter_id))

shark_year |> group_by(year) |> summarise(sharks = n())            # sharks per year
shark_year |> count(transmitter_id, name = "years_detected") |>
  count(years_detected, name = "sharks")                          # years per shark
summary(shark_year$residency_index)                               # residency summary

year_pairs                                                        # rho and n per year pair
test_2425                                                         # 2024 vs 2025
count(shark_sex, sex)                                             # sharks per sex
sex_test                                                          # Wilcoxon test
shark_sex |> group_by(sex) |> summarise(median_residency = median(mean_residency))

# 7. Figures 
# Run an object name (e.g. p_heatmap) to view it in the Plots tab.

## 7a. Heat map: residency of each shark detected in 3+ years
order_ids <- multi |>
  group_by(transmitter_id) |>
  summarise(m = mean(residency_index)) |>
  arrange(m) |>
  pull(transmitter_id)

multi_plot <- multi |>
  mutate(transmitter_id = factor(transmitter_id, levels = order_ids),
         year = factor(year, levels = 2020:2025))

# Shark-years with no detections are drawn grey ("Not detected")
missing <- expand_grid(transmitter_id = order_ids, year = 2020:2025) |>
  anti_join(multi, by = c("transmitter_id", "year")) |>
  mutate(transmitter_id = factor(transmitter_id, levels = order_ids),
         year = factor(year, levels = 2020:2025))

p_heatmap <- ggplot() +
  geom_tile(data = missing,
            aes(x = year, y = transmitter_id, colour = "Not detected"),
            fill = "grey85") +
  geom_tile(data = multi_plot,
            aes(x = year, y = transmitter_id, fill = residency_index)) +
  scale_fill_viridis_c(name = "Residency") +
  scale_colour_manual(name = NULL, values = c("Not detected" = "grey85")) +
  scale_y_discrete(limits = order_ids) +
  guides(colour = guide_legend(override.aes = list(fill = "grey85"))) +
  labs(title = "Residency index of tiger sharks detected 2020 to 2025",
       x = "Year", y = "Sharks") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank())

ggsave("figures/heatmap_residency.png", p_heatmap,
       width = 7, height = 6, dpi = 300, bg = "white")

## 7b. Scatterplot: residency in 2024 vs 2025
rho_label <- sprintf("rho = %.2f, n = %d sharks",
                     unname(test_2425$estimate), nrow(both))

p_scatter <- ggplot(both, aes(x = y2024, y = y2025)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.5, alpha = 0.6, colour = "steelblue") +
  annotate("text", x = 0.02, y = 0.85, hjust = 0, label = rho_label) +
  coord_equal(xlim = c(0, 0.9), ylim = c(0, 0.9)) +
  labs(title = "Residency of the same sharks in 2024 and 2025",
       x = "Residency index 2024", y = "Residency index 2025") +
  theme_minimal()

ggsave("figures/scatter_2024_2025.png", p_scatter,
       width = 6, height = 6, dpi = 300, bg = "white")

## 7c. Table of Spearman results for each year pair (2024 vs 2025 highlighted)
tbl <- year_pairs |>
  transmute(years,
            n = as.character(n),
            rho = sprintf("%.2f", rho)) |>
  mutate(row = rev(row_number()))

hl <- tbl$row[tbl$years == "2024 vs 2025"]

head_df <- tibble(x = 1:3, y = 6,
                  label = c("Years compared", "Sharks (n)", "Spearman rho"))

body_df <- tbl |>
  pivot_longer(c(years, n, rho)) |>
  mutate(x = match(name, c("years", "n", "rho")))

p_table <- ggplot() +
  annotate("rect", xmin = 0.5, xmax = 3.5,
           ymin = hl - 0.5, ymax = hl + 0.5, fill = "#CFE8F7") +
  geom_text(data = head_df, aes(x, y, label = label),
            fontface = "bold", size = 6) +
  geom_text(data = body_df, aes(x, row, label = value), size = 6) +
  geom_hline(yintercept = 5.5) +
  xlim(0.5, 3.5) + ylim(0.5, 6.5) +
  labs(caption = "All p < 0.001") +
  theme_void(base_size = 14)

ggsave("figures/year_pairs_table.png", p_table,
       width = 6, height = 3.5, dpi = 300, bg = "white")

## 7d. Map: number of sharks detected at each receiver
australia <- ne_countries(scale = "medium", country = "Australia",
                          returnclass = "sf")

stations <- qld |>
  group_by(station_name, receiver_deployment_longitude,
           receiver_deployment_latitude) |>
  summarise(sharks = n_distinct(transmitter_id), .groups = "drop")

p_map <- ggplot() +
  geom_sf(data = australia, fill = "grey90", colour = "grey60") +
  geom_point(data = stations,
             aes(x = receiver_deployment_longitude,
                 y = receiver_deployment_latitude,
                 size = sharks),
             colour = "deepskyblue3", alpha = 0.6) +
  coord_sf(xlim = c(142, 155), ylim = c(-28.5, -10)) +
  labs(title = "Sharks detected per receiver",
       x = "Longitude", y = "Latitude",
       size = "Sharks detected") +
  theme_minimal()

ggsave("figures/map_receivers.png", p_map,
       width = 6, height = 8, dpi = 300, bg = "white")

## 7e. Boxplot: residency by sex
p_sex <- ggplot(shark_sex, aes(x = sex, y = mean_residency, fill = sex)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.6) +
  scale_fill_manual(values = c("Female" = "#F06292", "Male" = "#4A90D9")) +
  labs(title = "Residency by sex",
       x = NULL, y = "Mean residency index") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "none")

ggsave("figures/residency_by_sex.png", p_sex,
       width = 6, height = 5, dpi = 300, bg = "white")

