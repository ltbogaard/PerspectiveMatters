## Comparing seabird counts from drone and boat imagery
## Laura Bogaard August 2025


# Load packages
library(sf)
library(stringr)
library(dplyr)
library(tidyverse)
library(glmmTMB)
library(ggplot2)
library(ggrepel)
library(ggspatial)
library(rnaturalearth)
library(rnaturalearthdata)
library(cowplot)
library(DHARMa)
library(emmeans)

######################################################## Build map of study area

# Download UK coastline
uk <- ne_countries(scale = "large", country = "United Kingdom", returnclass = "sf")

# Define all locations
locations <- data.frame(
  name = c("Badbea Cliffs", "John o' Groats", "Thurso", "Wick"),
  lon = c(-3.48, -3.07, -3.52, -3.09),
  lat = c(58.19, 58.64, 58.59, 58.44),
  type = c("Site", "Town", "Town", "Town"),
  nudge_x = c(0.05, 0, 0, 0.05),   # move Badbea & Wick right
  nudge_y = c(0, 0.05, 0.05, 0)    # slight vertical tweaks 
)

locations_sf <- st_as_sf(locations, coords = c("lon", "lat"), crs = 4326)

# main map
main_map <- ggplot() +
  geom_sf(data = uk, fill = "grey90", color = "black") +
  
  # Plot sites (bigger)
  geom_sf(
    data = subset(locations_sf, type == "Site"),
    aes(color = type),
    size = 3, fill = "black"
  ) +
  
  # Plot towns (smaller)
  geom_sf(
    data = subset(locations_sf, type == "Town"),
    aes(color = type),
    size = 2,
    shape = 21, fill = "white"
  ) +
  
  # Labels for all
  geom_text_repel(
    data = locations,
    aes(x = lon, y = lat, label = name, fontface = ifelse(name == "Badbea Cliffs", "bold", "plain")),
    nudge_x = locations$nudge_x,
    nudge_y = locations$nudge_y,
    size = 3,
    segment.color = NA 
  ) +
  
  coord_sf(
    xlim = c(-4.4, -2.3),     # updated longitude range
    ylim = c(57.515, 58.865), # ~150 km N-S
    expand = FALSE
  ) +
  
  # Scale bar
  annotation_scale(location = "bl", width_hint = 0.3) +
  
  # North arrow in exact top-left corner with your offset
  annotation_north_arrow(
    location = "tl",
    which_north = "true",
    pad_x = unit(0.2, "in"),
    pad_y = unit(0.3, "in"),
    style = north_arrow_fancy_orienteering
  ) +
  
  labs(x = "Longitude", y = "Latitude") +
  
  scale_color_manual(
    values = c("Site" = "red", "Town" = "black")
  ) +
  
  theme_minimal(base_size = 10) +
  theme(legend.position = "none")

# inset map for NE UK
inset_map <- ggplot() +
  geom_sf(data = uk, fill = "grey90", color = "black") +
  geom_sf(data = subset(locations_sf, type == "Site"), color = "red", size = 2) +
  coord_sf(xlim = c(-8, 2), ylim = c(50, 61)) +
  theme_void() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 0.8)
  )

# Combine
final_plot <- ggdraw() +
  draw_plot(main_map) +
  draw_plot(inset_map, x = 0.68, y = 0.68, width = 0.28, height = 0.28)

final_plot

ggsave("study_area_map.png", plot = final_plot, width = 8, height = 6, dpi = 300)
ggsave("study_area_map.pdf", plot = final_plot, width = 8, height = 6)

###################################################################### Modelling

# read in data
data <- read.csv("count_data_final.csv") 

# round mean counts to whole numbers
data$mean_boat <- round(data$mean_boat)
data$mean_drone <- round(data$mean_drone)


# filter data for each species
gu_data <- data %>%  filter(species == "gu") %>% select(box, species, mean_boat, mean_drone, perc_dif_drone_boat, box_area_pixels_drone)
rz_data <- data %>%  filter(species == "rz") %>% select(box, species, mean_boat, mean_drone, perc_dif_drone_boat, box_area_pixels_drone)
kw_data <- data %>%  filter(species == "kw") %>% select(box, species, mean_boat, mean_drone, perc_dif_drone_boat, box_area_pixels_drone)

# calculate average percent difference from raw data
mean(gu_data$perc_dif_drone_boat)
mean(rz_data$perc_dif_drone_boat)
mean(kw_data$perc_dif_drone_boat)

## histogram of counts
hist(gu_data$mean_drone)
hist(rz_data$mean_drone)
hist(kw_data$mean_drone)

### on average, the drone counted 32% more guillemot, 8% fewer rz, and 0.7% more 
### kittiwake. 

# pivot df longer so I can add a factor variable "quantile" as a proxy for 
# box size to be used in model

df_long <- data %>% select(box, species, mean_boat, mean_drone, perc_dif_drone_boat, box_area_pixels_drone) %>%
  pivot_longer(
    cols = c(mean_boat, mean_drone),   # the columns you want to melt
    names_to = "platform",               # new column for source
    names_pattern = "mean_(.*)",        # strip "_count" off the names
    values_to = "count"                  # the counts go here
  )

# add quantiles determined by average count per box (mean(drone+boat))

# total per box + platform
totals <- df_long %>%
  group_by(box, platform) %>%
  summarise(total_birds = sum(count, na.rm = TRUE), .groups = "drop")

# average drone/boat total per box
avg_totals <- totals %>%
  group_by(box) %>%
  summarise(avg_total = mean(total_birds, na.rm = TRUE), .groups = "drop")

# assign quantiles across all boxes
avg_totals <- avg_totals %>%
  mutate(size_quantile = as.factor(ntile(avg_total, 4)))

# join back to long df
df_long_with_quantile <- df_long %>%
  left_join(avg_totals, by = "box")

model_dat <- df_long_with_quantile

model_dat$platform <- factor(model_dat$platform, levels = c("drone", "boat"))

# group by species
gu_counts <- model_dat%>% filter(species == "gu")
rz_counts <- model_dat%>% filter(species == "rz")
kw_counts <- model_dat%>% filter(species == "kw")

#total birds
sum(gu_counts$count) #6323

gu_total_byplatform <- gu_counts %>%
  group_by(species, platform) %>%
  summarise(total_birds = sum(count, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(species, platform)

sum(rz_counts$count) #270
rz_total_byplatform <- rz_counts %>%
  group_by(species, platform) %>%
  summarise(total_birds = sum(count, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(species, platform)

sum(kw_counts$count) #417
kw_total_byplatform <-kw_counts %>%
  group_by(species, platform) %>%
  summarise(total_birds = sum(count, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(species, platform)

# GUILLEMOT MODEL
# Poisson
g1 <- glmmTMB(count ~ platform + (1|box), 
              family = poisson, 
              data = gu_counts)
g2 <- glmmTMB(count ~ platform,
              family = poisson, 
              data = gu_counts)

# Negative binomial1
g3 <- glmmTMB(count ~ platform + (1|box),
              family = nbinom1, 
              data = gu_counts)
g4 <- glmmTMB(count ~ platform,
              family = nbinom1, 
              data = gu_counts)


# Negative binomial2
g5 <- glmmTMB(count ~ platform + (1|box),
              family = nbinom2, 
              data = gu_counts)
g6 <- glmmTMB(count ~ platform,
              family = nbinom2, 
              data = gu_counts)


AIC(g1, g2, g3, g4, g5, g6)

# Simulate residuals using dharma for g3
sim <- simulateResiduals(g3, n = 2000, refit = FALSE)  # n can be larger for stability 
plot(sim)                                              # QQ (uniformity), residual vs. predicted, etc.

# Uniformity (global)
testUniformity(sim)

# Over/under-dispersion
testDispersion(sim)

# Zero-inflation (even with NB)
testZeroInflation(sim)

# Outliers / extreme values
testOutliers(sim)

## M3 was chosen as best fitting model, lowest AIC, and best fit for over dispersion. 
GU_MOD <- g3
summary(g3)
exp(-0.3087) # boat counts are 73% of drone

###### RAZORBILL MODEL

# Poisson
r1 <- glmmTMB(count ~ platform + (1|box),
              family = poisson, 
              data = rz_counts)
r2 <- glmmTMB(count ~ platform,
              family = poisson, 
              data = rz_counts)

# Negative binomial1
r3 <- glmmTMB(count ~ platform + (1|box),
              family = nbinom1, 
              data = rz_counts)
r4 <- glmmTMB(count ~ platform,
              family = nbinom1, 
              data = rz_counts)

# Negative binomial2
r5 <- glmmTMB(count ~ platform + (1|box),
              family = nbinom2, 
              data = rz_counts)
r6 <- glmmTMB(count ~ platform,
              family = nbinom2, 
              data = rz_counts)

AIC(r1, r2, r3, r4, r5, r6)

# Simulate residuals using dharma for r1
sim <- simulateResiduals(r1, n = 2000, refit = FALSE)  # n can be larger for stability 
plot(sim)                                              # QQ (uniformity), residual vs. predicted, etc.

# Uniformity (global)
testUniformity(sim)

# Over/under-dispersion
testDispersion(sim)

# Zero-inflation (even with NB)
testZeroInflation(sim)

# Outliers / extreme values
testOutliers(sim)

## M1 is best model for RZ
RZ_MOD <- r1
summary(r1)
exp( 0.1187 ) #boat counts are 113% of drone (p = 0.33, not significant)


####### KITTIWAKE MODEL

# Poisson
k1 <- glmmTMB(count ~ platform + (1|box),
              family = poisson, 
              data = kw_counts)
k2 <- glmmTMB(count ~ platform,
              family = poisson, 
              data = kw_counts)

# Negative binomial1
k3 <- glmmTMB(count ~ platform + (1|box),
              family = nbinom1, 
              data = kw_counts)
k4 <- glmmTMB(count ~ platform,
              family = nbinom1, 
              data = kw_counts)

# Negative binomial2
k5 <- glmmTMB(count ~ platform + (1|box),
              family = nbinom2, 
              data = kw_counts)
k6 <- glmmTMB(count ~ platform,
              family = nbinom2, 
              data = kw_counts)

AIC(k1, k2, k3, k4, k5, k6)

# Simulate residuals using dharma for k1
sim <- simulateResiduals(k1, n = 2000, refit = FALSE)  # n can be larger for stability 
plot(sim)                                              # QQ (uniformity), residual vs. predicted, etc.

# Uniformity (global)
testUniformity(sim)

# Over/under-dispersion
testDispersion(sim)

# Zero-inflation (even with NB)
testZeroInflation(sim)

# Outliers / extreme values
testOutliers(sim)

KW_MOD <- k1
summary(k1)
exp(0.07197) ## 107% p = 0.463

## Now make pretty table with emmeans

# function that extracts effect sizes, pvals and CIs with emmeans for each model
get_effect <- function(model, sp) {
  emm <- emmeans(model, ~ platform, type = "response")
  comp <- pairs(emm, type = "response") %>% summary(infer = TRUE)
  as.data.frame(comp) %>%
    transmute(
      species = sp,
      ratio      = ratio,                        # Drone/Boat
      pct_change = (ratio - 1) * 100,
      lower      = (asymp.LCL - 1) * 100,
      upper      = (asymp.UCL - 1) * 100,
      p_value    = p.value
    )
}

effects_list <- list(
  get_effect(GU_MOD, "gu"),
  get_effect(KW_MOD, "kw"),
  get_effect(RZ_MOD, "rz")
)

species_effects <- bind_rows(effects_list) %>%
  mutate(species = recode(species,
                          gu = "Guillemot",
                          rz = "Razorbill",
                          kw = "Kittiwake"))
species_effects

# Predicted effect sizes box plot. 

p <- ggplot(species_effects, aes(x = reorder(species, pct_change), y = pct_change)) +
  geom_point(size = 3) +   # increase point size a little for clarity
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  geom_hline(yintercept = 0, linetype = 2) +
  coord_flip() +
  labs(
    x = "Species",
    y = "Drone vs Boat: % change (95% CI)",
    title = "Species-specific effect of platform on counts"
  ) +
  theme_minimal(base_size = 10) +  # base font size = 10 pt
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),  # center + bold title
    axis.title = element_text(size = 10),
    axis.text  = element_text(size = 10)
  )

# Save at 300 dpi, suitable for journals
ggsave("species_effects_plot.png", plot = p,
       width = 6, height = 4, units = "in", dpi = 300)

# Or PDF (vector, best for journals)
ggsave("species_effects_plot.pdf", plot = p,
       width = 6, height = 4, units = "in")




####################

library(glmmTMB)
library(dplyr)
library(purrr)

species_list <- list(
  gu = gu_counts,
  rz = rz_counts,
  kw = kw_counts
)

compare_models <- function(dat, fam = poisson) {
  
  # with quantile
  m_with <- glmmTMB(count ~ platform + size_quantile + (1|box),
                    family = fam, data = dat)
  
  # without quantile
  m_without <- glmmTMB(count ~ platform + (1|box),
                       family = fam, data = dat)
  
  # AIC comparison
  aic_tab <- AIC(m_with, m_without)
  
  # Likelihood ratio test
  lrt <- anova(m_without, m_with)
  
  # return summary
  tibble(
    model = list(m_with, m_without),
    species = unique(dat$species),
    AIC_with = aic_tab$AIC[1],
    AIC_without = aic_tab$AIC[2],
    delta_AIC = aic_tab$AIC[2] - aic_tab$AIC[1], # + means with-quantile better
    LRT_chisq = lrt$Chisq[2],
    LRT_p = lrt$`Pr(>Chisq)`[2]
  )
}

results <- map_df(species_list, ~ compare_models(.x, fam = poisson))
results
