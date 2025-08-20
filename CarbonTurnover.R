# Rename data frames
Bacteria <- Bacteria_Abundance_Sheet1_
Carbon <- CarbonData_Sheet1_

# Optionally remove the old objects to clean up your workspace
rm(Bacteria_Abundance_Sheet1_, CarbonData_Sheet1_)

library(dplyr)

BacteriaCount <- BacteriaCount %>% 
  left_join(Bacteria_Abundance2 %>% 
              group_by(Sample) %>%
              slice(1) %>%
              ungroup() %>%
              select(Sample, `Carbon (ug)`), 
            by = "Sample")

Bacteria_Abundance2 <- Bacteria_Abundance2 %>% 
  left_join(BacteriaCount %>% select(Sample, BacteriaL), 
            by = "Sample")

Bacteria_Abundance2 <- Bacteria_Abundance2 %>%
  left_join(BacteriaCount %>% select(Sample, BacteriaL)
          by = "Sample")

BacteriaCount <- BacteriaCount[!duplicated(BacteriaCount), ]

library(dplyr)

BacteriaCount <- BacteriaCount %>%
  select(-`Carbon (ug).x`)

library(dplyr)

BacteriaCount <- BacteriaCount %>%
  filter(!is.na(Turnover))

  
library(dplyr)

BacteriaCount <- BacteriaCount %>%
  mutate(Species = case_when(
    grepl("sk|k", Sample, ignore.case = TRUE) ~ "S. costatum",
    grepl("gh|g h|G\\.hux", Sample, ignore.case = TRUE) ~ "G. huxleyi",
    TRUE ~ NA_character_
  ))

library(dplyr)
Carbon <- Carbon %>%
  rename(
    Carbon.mg = totl.filter..mg.,
    Nitrogen.mg = X,
    Carbon.ug = total.filter..ug.,
    Nitrogen.ug = X.1
  )

colnames(Bacteria)[3] <- "Bacteria.Count"
colnames(Carbon)[4] <- "Nitrogen (mg)"
colnames(Carbon)[5] <- "Carbon (ug)"
colnames(Carbon)[6] <- "Nitrogen (ug)"

library(dplyr)


Carbon_clean <- Carbon %>%
  filter(!grepl("culture|cult|AR", Sample, ignore.case = TRUE))

library(dplyr)
Carbon_clean <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  mutate(
    mean_carbon = mean(`Carbon (ug)`[ `Carbon (ug)` != 0 ], na.rm = TRUE),
    `Carbon (ug)` = ifelse(`Carbon (ug)` == 0, mean_carbon, `Carbon (ug)`)
  ) %>%
  ungroup() %>%
  select(-mean_carbon)  # remove helper column


str(Carbon_clean$`Carbon (ug)`)
Carbon_clean <- Carbon_clean %>%
  mutate(`Carbon (ug)` = as.numeric(gsub("[^0-9\\.]", "", `Carbon (ug)`)))

Carbon_clean <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  mutate(
    mean_carbon = mean(`Carbon (ug)`[ `Carbon (ug)` != 0 ], na.rm = TRUE),
    `Carbon (ug)` = ifelse(`Carbon (ug)` == 0, mean_carbon, `Carbon (ug)`)
  ) %>%
  ungroup() %>%
  select(-mean_carbon)


unique(Carbon_clean$`Carbon (ug)`)
Carbon_clean <- Carbon_clean %>%
  mutate(`Carbon (ug)` = as.numeric(gsub("[^0-9\\.]", "", `Carbon (ug)`)))

summary(Carbon_clean$`Carbon (ug)`)

Carbon_clean <- Carbon_clean %>%
  mutate(
    Clean_Carbon = gsub("[^0-9\\.]", "", `Carbon (ug)`),
    `Carbon (ug)` = as.numeric(ifelse(Clean_Carbon == "", NA, Clean_Carbon))
  ) %>%
  select(-Clean_Carbon)
Carbon_clean <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  mutate(
    mean_carbon = mean(`Carbon (ug)`[ `Carbon (ug)` != 0 & !is.na(`Carbon (ug)`) ], na.rm = TRUE),
    `Carbon (ug)` = ifelse(`Carbon (ug)` == 0 | is.na(`Carbon (ug)`), mean_carbon, `Carbon (ug)`)
  ) %>%
  ungroup() %>%
  select(-mean_carbon)

Carbon_clean <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  mutate(
    mean_carbon = mean(`Carbon (ug)`[ `Carbon (ug)` != 0 & !is.na(`Carbon (ug)`) ], na.rm = TRUE),
    `Carbon (ug)` = ifelse(`Carbon (ug)` == 0 & !is.na(mean_carbon), mean_carbon, `Carbon (ug)`)
  ) %>%
  ungroup() %>%
  select(-mean_carbon)

Carbon_clean <- Carbon_clean %>%
  filter(!is.na(Slope))



NewCarbon <- Carbon %>%
  filter(`Carbon (mg)` != 0 & !is.na(Slope))

Carbon_clean <- Carbon_clean %>%
  mutate(Temperature = as.numeric(gsub("\\*", "", Temperature)))

Carbon_clean$Slopex0.02L <- as.numeric(Carbon_clean$Slope) * 0.02
Carbon_clean <- Carbon_clean %>%
  mutate(
    Slope_positive = as.numeric(Slope) * -1,
    Turnover = (Slope_positive / `Carbon (ug)`) * 24
  )

unique(NewCarbon$`Carbon (ug)`)
BacteriaCount <- BacteriaCount %>%
  mutate(Temperature = as.numeric(`Temperature`))
NewCarbon <- NewCarbon %>%
  mutate(
    Slope_positive = as.numeric(Slope) * -1,
    Turnover = (Slope_positive / `Carbon (ug)`) * 24
  )



library(lme4)
library(lmerTest)  # For p-values

library(ggplot2)

ggplot(Carbon_clean, aes(x = Temperature, y = `Carbon (ug)`, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +  # Line of best fit with confidence interval
  labs(title = "",
       subtitle = "",
       x = "Temperature (°C)",
       y = "Carbon (ug)") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +  # No confidence bands
  labs(title = "",
       x = "Temperature (°C)",
       y = "Turnover") +
  theme_minimal()

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species, shape = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Turnover vs Temperature by Species",
       x = "Temperature (°C)",
       y = "Turnover") +
  theme_minimal()

# Remove any value above a certain threshold (adjust as needed)
Carbon_clean <- Carbon_clean %>%
  filter(`Carbon (ug)` < 400)  # or whatever threshold makes sense

# First create sample counts for each temperature
sample_counts <- Carbon_clean %>%
  group_by(Temperature) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7, stroke = 1, shape = 21, aes(fill = Species), color = "black") +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species)) +
  geom_text(data = sample_counts, aes(x = Temperature, y = -0.2, label = label), 
            inherit.aes = FALSE, size = 3, color = "black") +
  labs(title = "",
       subtitle = "",
       x = "Temperature (°C)",
       y = "Microbial POC Turnover (d^-1)") +
  theme_minimal() +
  theme(legend.position = "bottom") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))  # Add bottom margin for n= labels

# First create sample counts for each temperature
sample_counts <- Carbon_clean %>%
  filter(!is.na(Turnover)) %>%
  group_by(Temperature, Species) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7, stroke = 1, shape = 21, 
             aes(fill = Species), color = "black", 
             position = position_dodge(width = 0.6)) +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species)) +
  geom_text(data = sample_counts, 
            aes(x = Temperature, y = -0.2, label = label, color = Species), 
            position = position_dodge(width = 0.6),
            size = 3, show.legend = FALSE) +
  labs(title = "",
       subtitle = "",
       x = "Temperature (°C)",
       y = expression("Microbial POC Turnover (d"^-1*")")) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))

#CHECK FOR REPLICATES 
Carbon_clean %>%
  group_by(Temperature, Species) %>%
  summarise(n = n(), .groups = "drop")

Carbon_clean %>%
  group_by(Temperature, Species, Turnover) %>%
  filter(n() > 1)

Carbon_clean <- Carbon_clean %>%
  distinct()

Carbon_clean %>%
  group_by(Temperature, Species) %>%
  summarise(n = n(), .groups = "drop")

NewCarbon <- NewCarbon %>%
  slice(-c(48, 64, 83))


# Normalize each species to show relative changes
CleanCarbon_normalized <- Carbon_clean %>%
  group_by(Species) %>%
  mutate(
    baseline = mean(Turnover[Temperature == min(Temperature)], na.rm = TRUE),
    Turnover_normalized = Turnover / baseline,
    Turnover_change = Turnover - baseline
  ) %>%
  ungroup()

# Plot normalized data (fold-change from baseline)
ggplot(CleanCarbon_normalized, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7, stroke = 1, shape = 21, aes(fill = Species), color = "black") +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Temperature Response (Fold Change from Baseline)",
       x = "Temperature (°C)",
       y = "Turnover (Fold Change)") +
  geom_hline(yintercept = 1, linetype = "dashed", alpha = 0.5) +
  theme_minimal()


ggplot(CleanCarbon_normalized, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7, stroke = 1, shape = 21, aes(fill = Species), color = "black") +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Temperature Response (Change from Baseline)",
       x = "Temperature (°C)",
       y = expression("Change in Turnover (d"^-1*")")) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
  theme_minimal()


ggplot(CleanCarbon_normalized, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7, stroke = 1, shape = 21, aes(fill = Species), color = "black") +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species)) +
  geom_text(data = sample_counts, aes(x = Temperature, y = -0.2, label = label), 
            inherit.aes = FALSE, size = 3, color = "black") +
  facet_wrap(~Species, ncol = 1) +  # Stack vertically
  labs(title = "",
       subtitle = "",
       x = "Temperature (°C)",
       y = expression("Microbial POC Turnover (d"^-1*")")) +
  theme_minimal() +
  theme(legend.position = "none") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))



# First create sample counts for each temperature AND species
sample_counts <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7, stroke = 1, shape = 21, aes(fill = Species), color = "black") +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species)) +
  geom_text(data = sample_counts, aes(x = Temperature, y = -0.2, label = label), 
            inherit.aes = FALSE, size = 3, color = "black") +
  facet_wrap(~Species) +
  labs(title = "",
       subtitle = "",
       x = "Temperature (°C)",
       y = expression("Microbial POC Turnover (d"^-1*")")) +
  theme_minimal() +
  theme(legend.position = "none") +  # Remove legend since facets show species
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))


library(lme4)
library(lmerTest)

# Run the LMM with interaction
lmmcarb <- lmer(Carbon (ug) ~ Species * Temperature + (1|Sample), 
                         data = Carbon_clean)

# Get the results
summary(lmm_species_temp)
anova(lmm_species_temp)

# Get the ANOVA table for F-tests
anova(lmm_species_temp)

# If you want Type II tests (often better for unbalanced data)
library(car)
Anova(lmm_species_temp, type = "II")
library(emmeans)

# If interaction is significant, examine it:
emmeans(lmm_species_temp, pairwise ~ Temperature | Species)

# Or examine slopes for each species
emtrends(lmm_species_temp, pairwise ~ Species, var = "Temperature_numeric")

anova(lmm_species_temp)


Carbon_clean$Temperature <- as.factor(Carbon_clean$Temperature)
lmm_species_temp <- lm(Turnover ~ Species * Temperature, data = Carbon_clean)
emmeans(lmm_species_temp, pairwise ~ Temperature | Species)

#NO REFERENCE SPECIES, COMPARE DIRECTLY 
Carbon_clean$Species <- factor(Carbon_clean$Species)  # make sure it's a factor
contrasts(Carbon_clean$Species) <- contr.sum
lmm_species_temp <- lmer(Turnover ~ Species * Temperature + (1 | Sample), data = Carbon_clean)
library(emmeans)

emmeans(lmm_species_temp, pairwise ~ Species)


#VIOLIN 
library(ggplot2)

ggplot(BacteriaCount, aes(x = factor(Temperature), y = BacteriaL, fill = Species)) +
  geom_violin(trim = FALSE, alpha = 0.6, position = position_dodge(width = 0.8)) +   # violin
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 1.8, alpha = 0.8, aes(color = Species)) +                       # points
  labs(
    title = "Turnover by Temperature and Species",
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")


ggplot(BacteriaCount, aes(x = factor(Temperature), y = BacteriaL, fill = Species)) +
  geom_violin(trim = FALSE, alpha = 0.6, position = position_dodge(width = 0.8)) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
    size = 1.8, alpha = 0.9,
    aes(color = Species)  # add darker color mapping
  ) +
  scale_color_manual(values = c("G. huxleyi" = "#762a83", "S. costatum" = "#5aae61")) +  # dark points
  labs(
    title = "T",
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")


ggplot(Carbon_clean, aes(x = as.factor(Temperature), y = Turnover, fill = Species)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_point(aes(color = Species), position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2), 
             size = 2, alpha = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC turnover (d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(values = c("#2166ac", "#762a83", "#5aae61")) +
  scale_color_manual(values = c("#2166ac", "#762a83", "#5aae61"))

ggplot(Carbon_clean, aes(
  x = as.factor(Temperature), 
  y = Turnover, 
  shape = Species,     # Shape by species
  color = Species,     # Outline color by species
  fill = Species       # Fill color by species
)) +
  geom_violin(alpha = 0.7, trim = FALSE, color = NA) +  # Remove outline on violin
  geom_point(
    position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2), 
    size = 2, alpha = 0.8, stroke = 1
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC turnover (d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(values = c("#762a83", "#5aae61", "#762a83")) +   # Violin fill
  scale_color_manual(values = c("#762a83", "#5aae61", "#762a83")) + # Point/outline color
  scale_shape_manual(values = c(16, 17, 16))                        # Circle/triangle



p3<- ggplot(Carbon_clean, aes(
  x = as.factor(Temperature), 
  y = Turnover, 
  shape = Species,     
  color = Species,     
  fill = Species       
)) +
  geom_violin(alpha = 0.7, trim = FALSE, color = "black") +  # Black outline for violin
  geom_point(
    position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2), 
    size = 2, alpha = 0.8, stroke = 1
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC turnover (d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(values = c("#762a83", "#5aae61", "#762a83")) +   
  scale_color_manual(values = c("#762a83", "#5aae61", "#762a83")) + 
  scale_shape_manual(values = c(16, 17, 16)) +  # Circle, triangle, circle
  ylim(0, NA)  # Cut y-axis at 0



 ggplot(Carbon_clean, aes(
  x = as.factor(Temperature), 
  y = Turnover, 
  fill = Species,
  shape = Species   # Add shape mapping
)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_point(
    aes(fill = Species, shape = Species),   # Include shape mapping here too
    position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2), 
    size = 2, alpha = 0.8, stroke = 1, color = "black"
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC turnover (d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(values = c("#762a83", "#5aae61", "#762a83")) +  # Fill colors
  scale_shape_manual(values = c(16, 17, 16))                         # Shape settings


#SCATTER WITH TRAJECTORY LINE
ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Slope_positive, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (ugL"^-1"d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))

ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Slope_positive, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μgL"^-1*"d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))

library(ggplot2)

# Example: sample_counts dataframe should have Temperature and label columns
# sample_counts <- data.frame(
#   Temperature = c(10, 15, 20, 25, 30),
#   label = c("n=12", "n=12", "n=12", "n=12", "n=6")
# )

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species), size = 1) +   # trajectory line
  geom_text(data = sample_counts, aes(x = Temperature, y = -0.2, label = label),
            inherit.aes = FALSE, size = 3, color = "black") +               # sample counts below
  labs(
    title = "",
    subtitle = "",
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))

str(Carbon_clean$Temperature)
Carbon_clean$Temperature <- as.numeric(as.character(Carbon_clean$Temperature))

geom_smooth(method = "loess", se = TRUE, aes(color = Species), size = 1)

ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species), size = 1) + 
  geom_text(data = sample_counts, aes(x = as.numeric(Temperature), y = -0.2, label = label),
            inherit.aes = FALSE, size = 3, color = "black") +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))

ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, aes(color = Species), size = 1) + 
  geom_text(data = sample_counts, aes(x = as.numeric(Temperature), y = min(NewCarbon$Turnover, na.rm = TRUE) - 0.1, label = paste0("n=", n)),
            inherit.aes = FALSE, size = 3, color = "black") +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5.5, 5.5, 25, 5.5, "pt"))



#BACTERIA
# Normalize turnover by bacterial count
BacteriaCount$BacteriaL <- BacteriaCount$Bacteria.Count * 100000
ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, 
                          color = Temperature, shape = Species)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, 
              aes(group = Species, linetype = Species)) +
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("Microbial POC Turnover (d"^-1*")"),
    title = "",
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 13, color = "black")
  ) +
  scale_color_gradient2(low = "blue", mid = "grey", high = "red", 
                        midpoint = mean(BacteriaCount$Temperature, na.rm = TRUE)) +
  scale_shape_manual(
    values = c(16, 17),  # circles & triangles
    labels = c(
      expression(italic("G. huxleyi")),     
      expression(italic("S. costatum"))    
    )
  ) +
  scale_linetype_manual(
    values = c("solid", "dashed"),  # first species solid, second dashed
    labels = c(
      expression(italic("G. huxleyi")),     
      expression(italic("S. costatum"))    
    )
  )

ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "Bacteria Count (per L)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    title = "Turnover Rate vs Bacteria Count by Species"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")


ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  facet_wrap(~Temperature, labeller = label_both) +
  labs(
    x = "Bacteria Count (per L)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    title = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")


ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, color = Species, size = as.numeric(Temperature))) +
  geom_point(alpha = 0.7) +
  labs(
    x = "Bacteria Count (per L)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    size = "Temperature (°C)",
    title = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
# Remove any non-numeric characters from Temperature
BacteriaCount$Temperature_clean <- as.numeric(gsub("[^0-9.]", "", BacteriaCount$Temperature))

ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, color = Species, size = Temperature_clean)) +
  geom_point(alpha = 0.7) +
  labs(
    x = "Bacteria Count (per L)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    size = "Temperature (°C)",
    title = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Remove the "C" from each temperature value
BacteriaCount$Temperature <- as.numeric(gsub("C", "", BacteriaCount$Temperature))
ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, color = Species, size = Temperature)) +
  geom_point(alpha = 0.7) +
  labs(
    x = "Bacteria Count (per L)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    size = "Temperature (°C)",
    title = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

install.packages("patchwork")

library(patchwork)

library(gridExtra)

# Top plot: Temperature vs Turnover
 ggplot(BacteriaCount, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "",  # Remove x-axis label from top plot
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_minimal() +
  theme(legend.position = "none")  # Remove legend from top plot

# Bottom plot: Temperature vs Bacteria
 ggplot(BacteriaCount, aes(x = Temperature, y = BacteriaL, color = Species)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "Temperature (°C)",
    y = "Bacteria Count (per L)"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# Stack the plots
grid.arrange(p1, p2, nrow = 2)

library(gridExtra)

# Top plot: Temperature vs Turnover
 ggplot(BacteriaCount, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  labs(
    x = "",
    y = expression("Microbial POC turnover (d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))  # Professional colors

# Bottom plot: Temperature vs Bacteria
  ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))

  ggplot(BacteriaCount, aes(x = Temperature, y = Carbon (ug).y, color = Species, shape = Species)) +
    geom_point(size = 2, alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
    labs(
      x = "Temperature (°C)",
      y = expression("POC Concentration (μg)"
    ) +
    theme_classic() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 10, color = "black"),
      legend.text = element_text(size = 9, color = "black"),
      axis.text = element_text(size = 10, color = "black"),
      axis.title = element_text(size = 11, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      panel.grid = element_blank()
    ) +
    scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61")) +
    scale_shape_manual(values = c(16, 17, 16))  # circle, triangle, circle
  
  
    
#POC X BACTERIA X TEMP 

    

ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, color = Temperature, shape = Species)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, aes(group = Species)) +
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("POC Concentration (μg)"),
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 13, color = "black")
  ) +
  scale_color_gradient2(low = "blue", mid = "white", high = "red", 
                        midpoint = mean(BacteriaCount$Temperature, na.rm = TRUE)) +
  scale_shape_manual(values = c(16, 17))


ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, color = Temperature, shape = Species)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, aes(group = Species)) +
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("POC Concentration (μg)"),
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 14, color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 14, color = "black")
  ) +
  scale_color_gradient2(low = "blue", mid = "white", high = "red", 
                        midpoint = mean(BacteriaCount$Temperature, na.rm = TRUE)) +
  scale_shape_manual(
    values = c(16, 17),
    labels = c(
      expression(italic("G. huxleyi")),      # Replace with your actual species names
      expression(italic("S. costatum"))     # Replace with your actual species names
    )
  )


ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, color = Temperature, shape = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, aes(group = Species)) +
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("POC Concentration (μg)"),
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black")
  ) +
  scale_color_gradient(low = "blue", high = "red") +
  scale_shape_manual(values = c(16, 17))


ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, color = Temperature, shape = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, aes(group = Species)) +
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("POC Concentration (μg)"),
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black")
  ) +
  scale_color_gradient2(low = "blue", mid = "gray70", high = "red", 
                        midpoint = mean(BacteriaCount$Temperature, na.rm = TRUE)) +
  scale_shape_manual(values = c(16, 17))


ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, color = Temperature, shape = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, 
              aes(group = Species, linetype = Species)) +
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("POC Concentration (μg)"),
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black")
  ) +
  scale_color_gradient2(low = "blue", mid = "gray70", high = "red", 
                        midpoint = mean(BacteriaCount$Temperature, na.rm = TRUE)) +
  scale_shape_manual(values = c(16, 17)) +
  scale_linetype_manual(values = c("solid", "dashed"))

#Final plot
ggplot(BacteriaCount, aes(x = BacteriaL, y = `Carbon (ug).y`, 
                          color = Temperature, shape = Species)) + 
  geom_point(size = 4, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, 
              aes(group = Species, linetype = Species)) +   # add linetype
  labs(
    x = expression("Bacterial Count (cells L"^-1*")"),
    y = expression("POC Concentration (μg)"),
    color = "Temperature (°C)"
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 13, color = "black")
  ) +
  scale_color_gradient2(low = "blue", mid = "grey", high = "red", 
                        midpoint = mean(BacteriaCount$Temperature, na.rm = TRUE)) +
  scale_shape_manual(
    values = c(16, 17),  # circles & triangles
    labels = c(
      expression(italic("G. huxleyi")),     
      expression(italic("S. costatum"))    
    )
  ) +
  scale_linetype_manual(
    values = c("solid", "dashed"),  # first species solid, second dashed
    labels = c(
      expression(italic("G. huxleyi")),     
      expression(italic("S. costatum"))    
    )
  )


# Stack the plots
grid.arrange(p3, p4, nrow = 2)

#SCATTER
# Scatter plot: Temperature vs Bacteria (no line)
ggplot(Carbon_clean, aes(x = Temperature, y = Carbon_ug, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (ug)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))



library(lme4)
library(car)  # for Anova() function

library(lme4)
library(car)

options(contrasts = c("contr.sum", "contr.poly"))

model1 <- lm(BacteriaL ~ Species + Temperature, data = BacteriaCount)
model2 <- lm(BacteriaL ~ Species * Temperature, data = BacteriaCount)

library(car)
Anova(model1, type = "III")
summary(model1)

library(lme4)
library(car)

# Set sum-to-zero contrasts
options(contrasts = c("contr.sum", "contr.poly"))
# Create JarID from existing columns
BacteriaCount$JarID <- paste(BacteriaCount$Species, BacteriaCount$Temperature, sep = "_")

# Now run the mixed model
library(lme4)
library(car)

options(contrasts = c("contr.sum", "contr.poly"))

model1 <- lmer(BacteriaL ~ Species + Temperature + (1|JarID), 
               data = BacteriaCount)

model2 <- lmer(BacteriaL ~ Species * Temperature + (1|JarID), 
               data = BacteriaCount)

Anova(model1, type = "III")
Anova(model2, type = "III")

# Check how many unique JarIDs you have
length(unique(BacteriaCount$JarID))

# Check how many species-temperature combinations you have
length(unique(paste(BacteriaCount$Species, BacteriaCount$Temperature)))

# See the structure
table(BacteriaCount$Species, BacteriaCount$Temperature)

# Convert Temperature to numeric (remove the "C")
BacteriaCount$Temperature_numeric <- as.numeric(gsub("C", "", BacteriaCount$Temperature))

# Set sum-to-zero contrasts
options(contrasts = c("contr.sum", "contr.poly"))

# Regular linear models
model1 <- lm(BacteriaL ~ Species + Temperature, data = BacteriaCount)
model2 <- lm(BacteriaL ~ Species * Temperature, data = BacteriaCount)

# Type III ANOVA
library(car)
Anova(model1, type = "III")
Anova(model2, type = "III")

# Model summaries
summary(model1)
summary(model2)



#CARBON AND TEMPERATURE
lmmcarb <- lmer(`Carbon (ug)` ~ Temperature + (1 | Species), data = Carbon_clean)
summary(lmmcarb)
lmmcarb_rs <- lmer(`Carbon (ug)` ~ Temperature + (Temperature | Species), data = Carbon_clean)
summary(lmmcarb_rs)


lmm_interact_simple <- lm(`Carbon (ug)` ~ Temperature * Species, data = Carbon_clean)
library(ggplot2)
ggplot(Carbon_clean, aes(x = Temperature, y = `Carbon (ug)`, color = Species)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE)

lm_interact <- lm(`Carbon (ug)` ~ Temperature * Species, data = Carbon_clean)
summary(lm_interact)

hist(Carbon_clean$`Carbon (ug)`, main = "Histogram of Carbon (ug)", xlab = "Carbon (ug)")
qqnorm(Carbon_clean$`Carbon (ug)`); qqline(Carbon_clean$`Carbon (ug)`)

lm_interact <- lm(`Carbon (ug)` ~ Temperature * Species, data = Carbon_clean)
plot(lm_interact)
return
shapiro.test(Carbon_clean$Turnover)

glm_gamma <- glm(`Carbon (ug)` ~ Temperature * Species, data = Carbon_clean, family = Gamma(link = "log"))
summary(glm_gamma)
library(ggplot2)
ggplot(Carbon_clean, aes(x = Temperature, y = `Carbon (ug)`, color = Species)) +
  geom_point() +
  stat_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), se = FALSE)

plot(glm_gamma)
install.packages("DHARMa")
library(DHARMa)
simulationOutput <- simulateResiduals(fittedModel = glm_gamma)
plot(simulationOutput)

library(mgcv)
Carbon_clean$Carbon_ug <- Carbon_clean$`Carbon (ug)`
gam_model <- gam(Carbon_ug ~ s(Temperature) + Species, data = Carbon_clean, family = Gamma(link = "log"))



library(ggplot2)

ggplot(Carbon_clean, aes(x = Temperature, y = Turnover, color = Species)) +
  geom_point() +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), se = FALSE)

glm_turnover <- glm(Turnover ~ Temperature * Species, data = Carbon_clean, family = Gamma(link = "log"))
summary(glm_turnover)

BacteriaCount$log_BacteriaL <- log(BacteriaCount$BacteriaL + 1)
shapiro.test(BacteriaCount$BacteriaL)
modelbact <- lm(log_BacteriaL ~ Temperature * Species, data = BacteriaCount)
summary(modelbact)
library(ggplot2)

ggplot(BacteriaCount, aes(x = Temperature, y = log_BacteriaL, color = Species)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  theme_minimal()

glm_model <- glm(log_BacteriaL ~ Temperature * Species, data = BacteriaCount, family = gaussian(link = "identity"))
summary(glm_model)
library(ggplot2)

ggplot(BacteriaCount, aes(x = Temperature, y = BacteriaL, color = Species)) +
  geom_point() +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), se = FALSE) +
  theme_minimal()

glm_bacteria <- glm(BacteriaL ~ Temperature * Species, data = BacteriaCount, family = Gamma(link = "log"))
summary(glm_bacteria)
glm_turnover <- glm(Turnover ~ Temperature * Species, data = Carbon_clean, family = Gamma(link = "log"))
summary(glm_turnover)




# Or if your column is named differently:
CleanCarbon$Turnover_per_bacteria <- CleanCarbon$Turnover / CleanCarbon$Free_living_bacteria

# Two-way ANOVA with interaction
anova_model <- aov(Bacteria.Count ~ Species * Temperature, data = Bacteria)

# Show ANOVA table
summary(anova_model)

# Install if needed
# install.packages("emmeans")

library(emmeans)

# Pairwise comparisons by temperature within species
emmeans(anova_model, pairwise ~ Species | Temperature)

# Or pairwise by species within each temperature
emmeans(anova_model, pairwise ~ Temperature | Species)

# Boxplot of Bacteria.Count by Species and Temperature
boxplot(BacteriaL ~ Species * Temperature, data = BacteriaCount,
        las=2, col=c("#762a83","#5aae61"),
        main="Bacteria Count by Species and Temperature",
        ylab="Bacteria Count")

with(Bacteria, interaction.plot(
  x.factor = Temperature,      # x-axis: Temperature
  trace.factor = Species,      # lines / traces: Species
  response = Bacteria.Count,   # y-axis: Bacteria count
  fun = mean,                  # plot mean bacteria count
  type = "b",                  # points connected by lines
  col = c("blue", "red"),      # colors for the species
  pch = c(16, 17),             # point symbols
  lty = 1,                     # line type
  ylab = "Mean Bacteria Count",
  xlab = "Temperature",
  main = "Interaction Plot: Bacteria Count by Species and Temperature"
))

# install.packages("ggplot2")  # if not yet installed
library(ggplot2)

ggplot(BacteriaCount, aes(x = Temperature, y = BacteriaL, color = Species, group = Species)) +
  stat_summary(fun = mean, geom = "line", size = 1) +    # mean lines
  stat_summary(fun = mean, geom = "point", size = 2) +   # mean points
  labs(title = "Interaction Plot: Bacteria Count by Species and Temperature",
       x = "Temperature",
       y = "Mean Bacteria Count") +
  theme_minimal()


library(dplyr)

# Summarize mean and SE
summary_df <- Bacteria %>%
  group_by(Species, Temperature) %>%
  summarise(
    mean_count = mean(Bacteria.Count, na.rm=TRUE),
    se = sd(Bacteria.Count, na.rm=TRUE)/sqrt(n())
  )









#CALCULATING CARBON TURNOVER 
#convert micrograms to micromols 
# Define molar mass of Carbon (g/mol)
molarmass <- 12.01  

# Convert milligrrams to micromoles (µmol)
Carbdf2$Carbon_ug <- Carbdf2$Carbon_mg * 1000  # Convert mg to µg
Carbdf2$Carbon_umol <- Carbdf2$Carbon_ug / (molarmass * 1000)  # Convert µg to µmol

#Multiply all slopes by 0.02L 

# Convert to matrix so we can manipulate rows
slopeT1 <- as.data.frame(t(slopeT1))  # Transpose to get Species and Slope as row names

# Add new row where Slope is multiplied by 0.02
NewCarbon["Slopex0.02L", ] <- as.numeric(NewCarbon["Slope", ]) * 0.02  # Multiply Slope row by 0.02

# Print result
print(slopeT1)

colnames(Carbdf2)[colnames(Carbdf2) == "SampleName"] <- "Species"

#MERGE SLOPE AND CARBON DATA 
slopeT1 <- as.data.frame(slopeT1)
SpeciesDataT1 <- merge(Carbdf2, slopeT1, by = "Species", all = TRUE)

colnames(Carbdf2)
colnames(slopeT1)
# Load the tibble package
library(tibble)

# Convert row names to a column named "Species"
slopeT1 <- rownames_to_column(as.data.frame(slopeT1), var = "Species")

# Transpose the data and convert back to a data frame
slopeT1 <- as.data.frame(t(slopeT1))

# Print to check the structure
print(slopeT1)
# Rename columns if needed
colnames(slopeT1) <- c("Species", "Slope", "Slopex0.02L", "SlopeAdjust")  # Adjust based on your data


library(dplyr)

slopeT1 <- slopeT1 %>%
  filter(rownames(slopeT1) != "Species")
rownames(slopeT1) <- NULL

#Chnaging Species names to match 
species_lookup <- data.frame(
  OldName = c("sp1", "Sp1", "Species_1", "sp2", "Sp2", "Species_2"),
  NewName = c("Species1", "Species1", "Species1", "Species2", "Species2", "Species2")
)

library(dplyr)

SpeciesDataT1 <- SpeciesDataT1 %>%
  mutate(Species = case_when(
    Species %in% c("G. hux 2") ~ "G.hux2",
    Species %in% c("TW. 2") ~ "TW.2",
    Species %in% c("G. hux1") ~ "G.hux1",
    TRUE ~ Species  # Keep other names unchanged
  ))

SpeciesDataT1 <- SpeciesDataT1 %>%
  mutate(Species = case_when(
    Species %in% c("Skel. 4") ~ "SK.4",
    Species %in% c("Skel. 5") ~ "SK.5",
    TRUE ~ Species  # Keep other names unchanged
  ))

SpeciesDataT1 <- SpeciesDataT1 %>%
  mutate(Species = case_when(
    Species %in% c("Skel. 1") ~ "SK.1",
    Species %in% c("Skel. 2") ~ "SK.2",
    Species %in% c("Skel. 3") ~ "SK.3",
    TRUE ~ Species  # Keep other names unchanged
  ))

SpeciesDataT1 <- SpeciesDataT1 %>%
  mutate(Species = case_when(
    Species %in% c("TW. 2") ~ "TW.2",
    Species %in% c("G. hux 2") ~ "G.hux2",
    TRUE ~ Species  # Keep other names unchanged
  ))

#COMBINE ROWS WITH SAME NAME 
SpeciesDataT1 <- SpeciesDataT1 %>%
  mutate(Slope = as.numeric(Slope)) %>%  # Convert Slope to numeric
  group_by(Species) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

SpeciesDataT1$SlopeAdjust <- as.numeric(SpeciesDataT1$SlopeAdjust)
SpeciesDataT1$Slopex0.02L <- as.numeric(SpeciesDataT1$Slopex0.02L)
SpeciesDataT1$Slope <- as.numeric(SpeciesDataT1$Slope)

library(dplyr)

SpeciesDataT1 <- SpeciesDataT1 %>%
  group_by(Species) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE))  # Use mean, sum, etc.

#calculating turnover
# Create a new column with the desired calculation
SpeciesDataT1$Turnover <- (SpeciesDataT1$Slopex0.02L / SpeciesDataT1$Carbon_umol) * 24

str(BacteriaCount$Bacteria.Count)


#BIG OLE TABLE 
# Load necessary libraries
library(dplyr)
library(tidyr)
library(dplyr)
library(tidyr)
library(flextable)

# Step 1: Reshape your formatted table into long format
long_table <- formatted_table %>%
  pivot_longer(
    cols = c(Bacteria, Turnover, Carbon, Slope),
    names_to = "Variable",
    values_to = "Mean_SD"
  )

# Step 2: Relabel the variables with proper units
long_table <- long_table %>%
  mutate(
    Variable = recode(Variable,
                      "Bacteria" = "Bacterial Count (mean ± SD)",
                      "Turnover" = "POC Turnover (d⁻¹) (mean ± SD)",
                      "Carbon" = "Carbon (µg) (mean ± SD)",
                      "Slope" = "Oxygen Consumption (µg L⁻¹ d⁻¹) (mean ± SD)"
    )
  )

long_table <- long_table %>%
  mutate(
    Variable = as.character(Variable),
    Variable = dplyr::recode(Variable,
                             "Bacteria" = "Bacterial Count (mean ± SD)",
                             "Turnover" = "POC Turnover (d⁻¹) (mean ± SD)",
                             "Carbon" = "Carbon (µg) (mean ± SD)",
                             "Slope" = "Oxygen Consumption (µg L⁻¹ d⁻¹) (mean ± SD)"
    )
  )




# Step 3: Reorder into your target layout
nice_table <- long_table %>%
  pivot_wider(
    names_from = Temperature,
    values_from = Mean_SD
  ) %>%
  arrange(match(Variable, c(
    "Bacterial Count (mean ± SD)",
    "POC Turnover (d⁻¹) (mean ± SD)",
    "Carbon (µg) (mean ± SD)",
    "Oxygen Consumption (µg L⁻¹ d⁻¹) (mean ± SD)"
  )))

# Step 4: Make a flextable like your screenshot
ft <- flextable(nice_table) %>%
  merge_v(j = "Variable") %>%  # merge variable rows
  theme_vanilla() %>%
  autofit()

# Save to Word
doc <- read_docx() %>%
  body_add_flextable(ft)

print(doc, target = "Rearranged_Table.docx")

colnames(long_table)

library(dplyr)
library(tidyr)
library(kableExtra)

# Recode Variable names to include units
long_table <- long_table %>%
  mutate(
    Variable = as.character(Variable),
    Variable = dplyr::recode(
      Variable,
      "Bacteria" = "Bacterial Count (mean ± SD)",
      "Turnover" = "POC Turnover (d⁻¹) (mean ± SD)",
      "Carbon"   = "Carbon (µg) (mean ± SD)",
      "Slope"    = "Oxygen Consumption (µg L⁻¹ d⁻¹) (mean ± SD)"
    )
  )


# Rearrange to wide format so temperatures are columns
pretty_table <- long_table %>%
  dplyr::select(Variable, Species, Temperature, Mean_SD) %>%
  tidyr::pivot_wider(
    names_from = Temperature,
    values_from = Mean_SD
  ) %>%
  dplyr::arrange(Variable, Species)


# Print nicely with merged cells in Variable column
pretty_table %>%
  kable("html", escape = FALSE,
        col.names = c("Variable", "Particle Type", "10°C", "15°C", "20°C", "25°C", "30°C")) %>%
  kable_styling(full_width = FALSE,
                bootstrap_options = c("striped", "hover", "condensed")) %>%
  collapse_rows(columns = 1, valign = "middle")   # merge Variable column


doc1 <- read_docx() %>%
  body_add_flextable(pretty_table)

print(doc, target = "Rearranged_Table.docx")


library(flextable)
library(officer)

# Convert your data to a flextable
word_table <- pretty_table %>%
  flextable() %>%
  set_header_labels(
    Variable = "Variable",
    `Particle Type` = "Particle Type", 
    `10°C` = "10°C",
    `15°C` = "15°C", 
    `20°C` = "20°C",
    `25°C` = "25°C",
    `30°C` = "30°C"
  ) %>%
  merge_v(j = 1) %>%  # merge Variable column vertically
  valign(valign = "center", part = "all") %>%
  theme_zebra() %>%
  autofit()

# Add to Word document
doc1 <- read_docx() %>%
  body_add_flextable(word_table)

# Save the document
print(doc1, target = "your_table.docx")



library(flextable)
library(officer)
library(flextable)
library(officer)

# Create a clean, publication-ready table
word_table <- pretty_table %>%
  flextable() %>%
  set_header_labels(
    Variable = "Variable",
    `Particle Type` = "Particle Type", 
    `10°C` = "10°C",
    `15°C` = "15°C", 
    `20°C` = "20°C",
    `25°C` = "25°C",
    `30°C` = "30°C"
  ) %>%
  merge_v(j = 1) %>%  # merge Variable column vertically
  valign(valign = "center", part = "all") %>%
  align(align = "center", part = "header") %>%
  align(align = "left", j = 1:2, part = "body") %>%  # left-align text columns
  align(align = "center", j = 3:7, part = "body") %>%  # center-align data columns
  border_remove() %>%  # remove all borders first
  hline_top(border = fp_border(color = "black", width = 2), part = "header") %>%  # top border
  hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%  # header bottom
  hline_bottom(border = fp_border(color = "black", width = 2), part = "body") %>%  # bottom border
  font(fontname = "Times New Roman", part = "all") %>%  # professional font
  fontsize(size = 11, part = "all") %>%
  bold(part = "header") %>%
  autofit()

# Add to Word document
doc1 <- read_docx() %>%
  body_add_flextable(word_table)

# Save the document
print(doc1, target = "publication_table.docx")
# Create a clean, publication-ready table

# Add to Word document
doc1 <- read_docx() %>%
  body_add_flextable(word_table)

# Save th

# Step 1: Summarize BacteriaCount data
bacteria_summary <- BacteriaCount %>%
  group_by(Temperature, Species) %>%
  summarise(
    Bacteria_mean = mean(Bacteria.Count, na.rm = TRUE),
    Bacteria_sd = sd(Bacteria.Count, na.rm = TRUE),
    Turnover_mean = mean(Turnover, na.rm = TRUE),
    Turnover_sd = sd(Turnover, na.rm = TRUE),
    .groups = "drop"
  )

# Step 2: Summarize Carbon_clean data
carbon_summary <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  summarise(
    Carbon_mean = mean(Carbon_ug, na.rm = TRUE),
    Carbon_sd = sd(Carbon_ug, na.rm = TRUE),
    .groups = "drop"
  )

# Step 3: Merge the two summaries
combined_summary <- bacteria_summary %>%
  left_join(carbon_summary, by = c("Temperature", "Species"))

# Step 4: Format the table with mean ± SD
formatted_table <- combined_summary %>%
  mutate(
    Bacteria = sprintf("%.2f ± %.2f", Bacteria_mean, Bacteria_sd),
    Turnover = sprintf("%.2f ± %.2f", Turnover_mean, Turnover_sd),
    Carbon = sprintf("%.2f ± %.2f", Carbon_mean, Carbon_sd)
  ) %>%
  select(Temperature, Species, Bacteria, Turnover, Carbon)


# Step 1: Summarize BacteriaCount data
bacteria_summary <- BacteriaCount %>%
  group_by(Temperature, Species) %>%
  summarise(
    Bacteria_mean = mean(Bacteria.Count, na.rm = TRUE),
    Bacteria_sd = sd(Bacteria.Count, na.rm = TRUE),
    Turnover_mean = mean(Turnover, na.rm = TRUE),
    Turnover_sd = sd(Turnover, na.rm = TRUE),
    .groups = "drop"
  )

# Step 2: Summarize Carbon_clean data (including slopes)
carbon_summary <- Carbon_clean %>%
  group_by(Temperature, Species) %>%
  summarise(
    Carbon_mean = mean(Carbon_ug, na.rm = TRUE),
    Carbon_sd = sd(Carbon_ug, na.rm = TRUE),
    Slope_mean = mean(Slope_positive, na.rm = TRUE),
    Slope_sd = sd(Slope_positive, na.rm = TRUE),
    .groups = "drop"
  )

# Step 3: Merge the two summaries
combined_summary <- bacteria_summary %>%
  left_join(carbon_summary, by = c("Temperature", "Species"))

formatted_table <- combined_summary %>%
  mutate(
    Bacteria = sprintf("%.2f ± %.2f", Bacteria_mean, Bacteria_sd),
    Turnover = sprintf("%.2f ± %.2f", Turnover_mean, Turnover_sd),
    Carbon = sprintf("%.2f ± %.2f", Carbon_mean, Carbon_sd),
    Slope = sprintf("%.2f ± %.2f", Slope_mean, Slope_sd)
  ) %>%
  dplyr::select(Temperature, Species, Bacteria, Turnover, Carbon, Slope)


# Step 5: Print the formatted table
print(formatted_table)

library(knitr)
library(kableExtra)
install.packages("kableExtra")
formatted_table %>%
  kable(
    format = "html",  # use "latex" if knitting to PDF
    caption = "Summary of bacterial count, carbon turnover, and carbon concentration across temperature treatments.",
    col.names = c("Temperature (°C)", "Species", "Bacterial Count (mean ± SD)", "POC Turnover (d"^-1*") (mean ± SD)", "Carbon (µg) (mean ± SD)")
  ) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"), full_width = FALSE, position = "center") %>%
  row_spec(0, bold = TRUE)




formatted_table %>%
  kable(
    format = "html",
    escape = FALSE,  # allow HTML tags
    caption = "Summary table with slope included.",
    col.names = c(
      "Temperature (°C)",
      "Species",
      "Bacterial Count (mean ± SD)",
      "POC Turnover (d<sup>-1</sup>) (mean ± SD)",
      "Carbon (µg) (mean ± SD)",
      "Oxygen Consumption (µg L<sup>-1</sup> d<sup>-1</sup>) (mean ± SD)"
    )
  ) %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width = FALSE,
    position = "center"
  ) %>%
  row_spec(0, bold = TRUE)

install.packages("flextable")
install.packages("officer")


library(flextable)
library(officer)

# Convert your kable-style table into a flextable
ft <- flextable(formatted_table)
ft <- autofit(ft)  # makes it fit nicely
ft <- set_caption(ft, "Summary table with slope included.")

# Save to Word
doc <- read_docx()
doc <- body_add_flextable(doc, ft)
print(doc, target = "table_output.docx")




library(flextable)
library(officer)

# Superscript characters
sup_minus1 <- "\u207B\u00B9"

# Create flextable
ft <- flextable(formatted_table)
ft <- set_header_labels(
  ft,
  Temperature = "Temperature (°C)",
  Species = "Species",
  Bacteria = "Bacterial Count (mean ± SD)",
  Turnover = paste0("POC Turnover (d", sup_minus1, ") (mean ± SD)"),
  Carbon = "Carbon (µg) (mean ± SD)",
  Slope = paste0("Oxygen Consumption (µg L", sup_minus1, " d", sup_minus1, ") (mean ± SD)")
)

# Styling
ft <- theme_booktabs(ft)
ft <- autofit(ft)

# Save to Word
read_docx() %>%
  body_add_flextable(ft) %>%
  print(target = "Summary_Table.docx")




ft <- flextable(formatted_table)
ft <- set_header_labels(
  ft,
  Temperature = "Temperature (°C)",
  Species = "Species",
  Bacteria = "Bacterial Count (mean ± SD)",
  Turnover = paste0("POC Turnover (d", sup_minus1, ") (mean ± SD)"),
  Carbon = "Carbon (µg) (mean ± SD)",
  Slope = paste0("Oxygen Consumption (µg L", sup_minus1, " d", sup_minus1, ") (mean ± SD)")
)
ft <- autofit(ft)  # adjust column widths
ft <- width(ft, j = 1:ncol(formatted_table), width = 1.2) # set uniform width for all columns

library(flextable)
library(officer)

# Assume ft is your flextable object after autofit and width adjustments
doc <- read_docx() %>% 
  body_add_flextable(ft)

# Save the Word document
print(doc, target = "Summary_Table_Adjusted.docx")


model3 <- glm(Turnover ~ Species + as.numeric(Temperature), 
              family = Gamma(link = "log"), data = Carbon_clean)

model4 <- glm(Slope_positive ~ Species * as.numeric(Temperature), 
              family = Gamma(link = "log"), data = Carbon_clean)

# Check model
summary(model4)
plot(model4)  # Diagnostic plots
model4 <- glm(Turnover ~ Species * as.numeric(Temperature), 
              family = Gamma(link = "log"), data = Carbon_clean)

levels(Carbon_clean$Species)


# Compare models
AIC(model3, model4)
anova(model3, model4, test = "F")

# Type III tests
library(car)
Anova(model3, type = "III")
Anova(model4, type = "III")
ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Carbon_ug, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), 
              se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (ug)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))


# Check data characteristics first
hist(Carbon_clean$Slope_positive)
summary(Carbon_clean$Slope_positive)

# GLM with Gamma distribution (assuming all positive values)
model1_O2 <- glm(Slope_positive ~ Species + as.numeric(Temperature), 
                 family = Gamma(link = "log"), data = Carbon_clean)

model2_O2 <- glm(Slope_positive ~ Species * as.numeric(Temperature), 
                 family = Gamma(link = "log"), data = Carbon_clean)

# Check results
summary(model1_O2)

library(car)
Anova(model1_O2, type = "III")
Anova(model2_O2, type = "III")

# Model diagnostics
plot(model1_O2)

ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Slope_positive, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), 
              se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μgL"^-1*"d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))

# Summary statistics by species and temperature
library(dplyr)
Carbon_clean %>%
  group_by(Species, Temperature) %>%
  summarise(
    Turnover_mean = mean(Turnover, na.rm = TRUE),
    Turnover_sd = sd(Turnover, na.rm = TRUE),
    Turnover_cv = sd(Turnover, na.rm = TRUE) / mean(Turnover, na.rm = TRUE),
    O2_mean = mean(Slope_positive, na.rm = TRUE),
    O2_sd = sd(Slope_positive, na.rm = TRUE),
    O2_cv = sd(Slope_positive, na.rm = TRUE) / mean(Slope_positive, na.rm = TRUE),
    n = n()
  )


# Check data characteristics
hist(Carbon_clean$Carbon_ug)
summary(Carbon_clean$Carbon_ug)

# GLM with Gamma distribution (assuming all positive values)
model1_C <- glm(Carbon_ug ~ Species + as.numeric(Temperature), 
                family = Gamma(link = "log"), data = Carbon_clean)

model2_C <- glm(Carbon_ug ~ Species * as.numeric(Temperature), 
                family = Gamma(link = "log"), data = Carbon_clean)

# Check results
summary(model1_C)
summary(model2_C)
library(car)
Anova(model1_C, type = "III")
Anova(model2_C, type = "III")
# Get species-specific slopes
library(emmeans)
emtrends(model2_C, ~ Species, var = "as.numeric(Temperature)")

# Or look at the full model summary
summary(model2_C)
library(emmeans)
# Get species-specific slopes
emtrends(model2_C, ~ Species, var = "as.numeric(Temperature)")

# Get predicted means at different temperatures
emmeans(model2_C, ~ Species | as.numeric(Temperature), 
        at = list("as.numeric(Temperature)" = c(10, 15, 20)))


# Check data characteristics
hist(BacteriaCount$BacteriaL)
summary(BacteriaCount$BacteriaL)

# GLM with Gamma distribution (assuming all positive values)
model1_Bact <- glm(BacteriaL ~ Species + Temperature, 
                   family = Gamma(link = "log"), data = BacteriaCount)

model2_Bact <- glm(BacteriaL ~ Species * Temperature, 
                   family = Gamma(link = "log"), data = BacteriaCount)

# Check results
summary(model1_Bact)
library(car)
Anova(model1_Bact, type = "III")
Anova(model2_Bact, type = "III")


ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover)) +
  geom_point(aes(color = as.numeric(Temperature)), size = 2) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~Species) +
  scale_color_gradient(name = "Temperature (°C)", low = "blue", high = "red") +
  labs(x = "Bacteria Count (per L)", y = "Turnover Rate")

# Test if bacteria count predicts turnover
model_turnover_bact <- glm(Turnover ~ BacteriaL + Species + Temperature, 
                           family = Gamma(link = "log"), data = BacteriaCount)

# Test if the bacteria-turnover relationship changes with temperature
model_turnover_interaction <- glm(Turnover ~ BacteriaL * Temperature + Species, 
                                  family = Gamma(link = "log"), data = BacteriaCount)

library(car)
Anova(model_turnover_bact, type = "III")
Anova(model_turnover_interaction, type = "III")
# Scatter plot: bacteria vs turnover, colored by temperature
ggplot(BacteriaCount, aes(x = BacteriaL, y = Turnover, color = Temperature)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~Species) +
  scale_color_gradient(name = "Temperature (°C)", low = "blue", high = "red") +
  labs(
    x = "Bacteria Count (per L)",
    y = expression("Turnover (d"^-1*")")
  ) +
  theme_classic()
# Calculate correlations at each temperature
library(dplyr)
BacteriaCount %>%
  group_by(Temperature, Species) %>%
  summarise(
    correlation = cor(BacteriaL, Turnover, use = "complete.obs"),
    n = n()
  )

# Per-capita turnover rates
BacteriaCount$Turnover_per_bacteria <- BacteriaCount$Turnover / BacteriaCount$BacteriaL

model_efficiency <- glm(Turnover_per_bacteria ~ Species + Temperature
                      , 
                        family = Gamma(link = "log"), data = BacteriaCount)

Anova(model_efficiency, type = "III")
summary(model_efficiency)

ggplot(BacteriaCount, aes(x = Temperature, y = Turnover_per_bacteria, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), se = FALSE) +
  labs(y = "Per-capita Turnover Rate", x = "Temperature (°C)")




#COMBINING PLOTS FOR FORMATTING 
library(ggplot2)
library(patchwork)

# Plot 1
p1 <- ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = Slope_positive, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), 
              se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μgL"^-1*"d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))



#WITH DIFFERENT SHAPES 
p1 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Slope_positive, 
  color = Species,
  shape = Species   # Add shape mapping
)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 0.8
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μgL"^-1*"d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61")) +  # Keep same colors
  scale_shape_manual(values = c(16, 17, 16))                         # Set shapes for each species


#BIIG TEXT 
p1 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Slope_positive, 
  color = Species,
  shape = Species
)) +
  geom_point(size = 4, alpha = 0.9) +   # bigger points
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 1.2                     # thicker regression line
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μg L"^-1*" d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61")) +
  scale_shape_manual(values = c(16, 17, 16))


# Plot 2
 p<- ggplot(Carbon_clean, aes(x = as.numeric(Temperature), y = `Carbon (ug)`, color = Species)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(method = "glm", method.args = list(family = Gamma(link = "log")), 
              se = FALSE, linewidth = 0.8) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61"))

 p2 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = `Carbon (ug)`, 
  color = Species,
  shape = Species   # Shape mapping
)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 0.8
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61")) +  # Keep same colors
  scale_shape_manual(values = c(16, 17, 16))                         # Set shapes for species

#BIIG TEXT AND POINTS 
p2 <- ggplot(Carbon_clean, aes(
x = as.numeric(Temperature), 
y = Carbon_ug,   # fixed column name (remove backticks)
color = Species,
shape = Species
    )) +
  geom_point(size = 4, alpha = 0.9) +  # bigger points
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 1.2                     # thicker regression line
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61")) +
  scale_shape_manual(values = c(16, 17, 16))


# Plot 3
p3 <- ggplot(Carbon_clean, aes(x = as.factor(Temperature), y = Carbon(ug), fill = Species)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_point(aes(fill = Species), position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2), 
             size = 2, alpha = 0.8, stroke = 1, shape = 21, color = "black") +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(values = c("#762a83", "#5aae61", "#762a83"))

#BIIG TXT AND POINTS
 ggplot(Carbon_clean, aes(x = as.factor(Temperature), y = Turnover, fill = Species)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_point(
    aes(fill = Species),
    position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2),
    size = 4,           # bigger points
    alpha = 0.9,
    stroke = 1.2,       # thicker point borders
    shape = 21,
    color = "black"
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*") ")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, color = "black"),  # bigger legend title
    legend.text = element_text(size = 12, color = "black"),   # bigger legend labels
    axis.text = element_text(size = 14, color = "black"),     # bigger tick labels
    axis.title = element_text(size = 16, color = "black"),    # bigger axis titles
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(values = c("#762a83", "#5aae61", "#762a83"))

#TURNOVER PLOT
ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Turnover, 
  color = Species, 
  shape = Species  # Add shape mapping
)) +
  geom_point(size = 3.5, alpha = 0.8) +
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 0.8
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(
    values = c("#762a83", "#5aae61"),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  ) +
  scale_shape_manual(
    values = c(16, 17),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  )


install.packages("gridExtra")
library(gridExtra)
grid.arrange(
  arrangeGrob(p3, p4, ncol = 2)eight ratio if needed

grid.arrange(p1, p2, ncol = 2)
p1 <- p1 + ggtitle("(a)")
p2 <- p2 + ggtitle("(b)")
p3 <- p3 + ggtitle("(c)")

library(gridExtra)


p1 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Slope_positive, 
  color = Species,
  shape = Species
)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 1
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μg L"^-1*" d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 10, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    panel.grid = element_blank()
  ) +
  scale_color_manual(
    values = c("#762a83", "#5aae61"),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  ) +
  scale_shape_manual(
    values = c(16, 17),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  )



  ggplot(Carbon_clean, aes(
  x = as.factor(Temperature), 
  y = `Carbon (ug)`,     
  fill = Species
)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_point(
    aes(fill = Species),
    position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.2), 
    size = 4, alpha = 0.9, stroke = 0.8, shape = 21, color = "black"
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 10, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 13, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    panel.grid = element_blank()
  ) +
  scale_fill_manual(
    values = c("#762a83", "#5aae61"),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  )



p1 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Slope_positive, 
  color = Species,
  shape = Species
)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 1
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μg L"^-1*" d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 10, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 12, color = "black"),
    axis.title.y = element_text(size = 11, color = "black"),  
    plot.margin = margin(5, 5, 5, 15, "mm"),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    panel.grid = element_blank()
  ) +
  scale_color_manual(
    values = c("#762a83", "#5aae61"),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  ) +
  scale_shape_manual(
    values = c(16, 17),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  )

p2 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Carbon_ug,   
  color = Species,
  shape = Species
)) +
  geom_point(size = 4, alpha = 0.9) +  # bigger points
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 1.2
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("POC Concentration (μg)")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 13, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    panel.grid = element_blank()
  ) +
  scale_color_manual(
    values = c("#762a83", "#5aae61"),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  ) +
  scale_shape_manual(
    values = c(16, 17),
    labels = c(
      expression(italic("G. huxleyi")),
      expression(italic("S. costatum"))
    )
  )



p1 <- p1 + theme(plot.margin = margin(t = 15, r = 10, b = 10, l = 10))
p2 <- p2 + theme(plot.margin = margin(t = 15, r = 10, b = 10, l = 10))
p3 <- p3 + theme(plot.margin = margin(t = 15, r = 10, b = 10, l = 10))

g <- grid.arrange(
  arrangeGrob(p1, p2, ncol = 2),
  p3,
  nrow = 2
)

ggsave("combined_plot.png", g, width = 10, height = 8, dpi = 300)
ggsave("combined_plot.pdf", g, width = 10, height = 8)

library(patchwork)
install.packages("patchwork")   # only once
library(patchwork)

library(patchwork)  # or library(cowplot) if you prefer

library(cowplot)

library(gridExtra)

# First, recreate p1 with the smaller y-axis title
p1 <- ggplot(Carbon_clean, aes(
  x = as.numeric(Temperature), 
  y = Slope_positive, 
  color = Species,
  shape = Species
)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_smooth(
    method = "glm", 
    method.args = list(family = Gamma(link = "log")), 
    se = FALSE, 
    linewidth = 1
  ) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial Oxygen Consumption (μg L"^-1*" d"^-1*")")
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, color = "black"),
    legend.text = element_text(size = 10, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 14, color = "black"),
    axis.title.y = element_text(size = 9, color = "black"),  # smaller y-axis title
    plot.margin = margin(5, 5, 5, 15, "mm"),  # more left margin
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61", "#5aae61")) +
  scale_shape_manual(values = c(16, 17, 16))

# Create p3 with margins to center it
p3_centered <- p3 + theme(
  plot.margin = margin(5, 80, 5, 80, "mm")  # add side margins to center it
)

# Now arrange the plots
combined_figure <- grid.arrange(
  arrangeGrob(p1, p2, ncol = 2),
  p3_centered,
  nrow = 2
)

print(combined_figure)
ggsave("combined_figure.png", combined_figure, 
       width = 12, height = 10, dpi = 300)


# List files in current directory to see if PNG is there
list.files(pattern = "*.png")

# Step 1: Check if p1 updated
print(p1)  # This should show the plot with smaller y-axis title

# Step 2: If not, clear your environment and recreate everything
rm(p1, p2, p3)  # Remove old plots

# Step 3: Recreate all plots with the new settings
# [paste your p1, p2, p3 code here with the modifications]

# Step 4: Arrange them
combined_figure <- grid.arrange(
  arrangeGrob(p1, p2, ncol = 2),
  p3_centered,
  nrow = 2
)
# If you want to save it
ggsave("combined_figure.png", combined_figure, 
       width = 12, height = 10, dpi = 300)

# Save with adjusted dimensions
ggsave("combined_figure.png", combined_figure, 
       width = 12, height = 10, dpi = 300, units = "in")
# Top row: p1 and p2 side by side
# Bottom row: p3 full width
grid.arrange(
  arrangeGrob(p1, p2, ncol = 2),
  p3,
  nrow = 2
)

# PDF (better for Docs)


#BACTERIA X POC MODEL
# Test if bacterial effect differs by species
model_species_effect <- lm(`Carbon (ug).y` ~ BacteriaL * Species + Temperature, data = BacteriaCount)

# Test if temperature modifies the bacteria-carbon relationship
model_temp_effect <- lm(`Carbon (ug).y` ~ BacteriaL * Temperature + Species, data = BacteriaCount)

summary(model_species_effect)
summary(model_temp_effect)

# Simple additive model
simple_model <- lm(`Carbon (ug).y` ~ BacteriaL + Species + Temperature, data = BacteriaCount)
summary(simple_model)

# Compare models
AIC(model_species_effect, model_temp_effect, simple_model)


#Q10 ANALYSIS
# Calculate Q10 for microbial turnover rates by species
q10_turnover <- Carbon_clean %>%
  group_by(Species, Temperature) %>%
  summarise(mean_Turnover = mean(Turnover, na.rm = TRUE)) %>%
  arrange(Species, Temperature)

# Calculate Q10 for each species between temperature intervals
# Q10 = (Rate at T+10) / (Rate at T)

# For G. huxleyi
Q10_ghux_10_20 <- mean_Turnover[Species == "G. huxleyi" & Temperature == 20] / 
  mean_Turnover[Species == "G. huxleyi" & Temperature == 10]

# For S. costatum  
Q10_scost_10_20 <- Turnover[Species == "S. costatum" & Temperature == 20] / 
  Turnover[Species == "S. costatum" & Temperature == 10]


# Calculate mean turnover rates by species and temperature
mean_turnover_data <- BacteriaCount %>%
  group_by(Species, Temperature) %>%
  summarise(mean_turnover = mean(Turnover, na.rm = TRUE), .groups = 'drop')

# View the data
print(mean_turnover_data)

# Method 1: Using filter to get specific values
ghux_10 <- mean_turnover_data %>% filter(Species == "G. huxleyi", Temperature == 10) %>% pull(mean_turnover)
ghux_20 <- mean_turnover_data %>% filter(Species == "G. huxleyi", Temperature == 20) %>% pull(mean_turnover)
ghux_30 <- mean_turnover_data %>% filter(Species == "G. huxleyi", Temperature == 30) %>% pull(mean_turnover)

scost_10 <- mean_turnover_data %>% filter(Species == "S. costatum", Temperature == 10) %>% pull(mean_turnover)
scost_20 <- mean_turnover_data %>% filter(Species == "S. costatum", Temperature == 20) %>% pull(mean_turnover)
scost_30 <- mean_turnover_data %>% filter(Species == "S. costatum", Temperature == 30) %>% pull(mean_turnover)

# Calculate Q10 values
Q10_ghux_10_20 <- ghux_20 / ghux_10
Q10_ghux_20_30 <- ghux_30 / ghux_20

Q10_scost_10_20 <- scost_20 / scost_10
Q10_scost_20_30 <- scost_30 / scost_20

# Print results
cat("G. huxleyi Q10 (10-20°C):", Q10_ghux_10_20, "\n")
cat("G. huxleyi Q10 (20-30°C):", Q10_ghux_20_30, "\n")
cat("S. costatum Q10 (10-20°C):", Q10_scost_10_20, "\n")
cat("S. costatum Q10 (20-30°C):", Q10_scost_20_30, "\n")



# Get mean values for 15°C and 25°C
ghux_15 <- mean_turnover_data %>% filter(Species == "G. huxleyi", Temperature == 15) %>% pull(mean_turnover)
ghux_25 <- mean_turnover_data %>% filter(Species == "G. huxleyi", Temperature == 25) %>% pull(mean_turnover)

scost_15 <- mean_turnover_data %>% filter(Species == "S. costatum", Temperature == 15) %>% pull(mean_turnover)
scost_25 <- mean_turnover_data %>% filter(Species == "S. costatum", Temperature == 25) %>% pull(mean_turnover)

# Calculate additional Q10s (for 10°C intervals)
Q10_ghux_15_25 <- ghux_25 / ghux_15
Q10_scost_15_25 <- scost_25 / scost_15

# And 5°C intervals if you want finer resolution
Q10_ghux_10_15 <- ghux_15 / ghux_10  # Adjusted to 5°C: (ghux_15/ghux_10)^2
Q10_ghux_15_20 <- ghux_20 / ghux_15
# etc.

print(paste("G. huxleyi Q10 (15-25°C):", Q10_ghux_15_25))
print(paste("S. costatum Q10 (15-25°C):", Q10_scost_15_25))


# Check your mean turnover data
print(mean_turnover_data)

# Look at raw turnover values by temperature
BacteriaCount %>% 
  group_by(Species, Temperature) %>%
  summarise(
    mean_turnover = mean(Turnover, na.rm = TRUE),
    median_turnover = median(Turnover, na.rm = TRUE),
    n = n(),
    .groups = 'drop'
  )


# Create the thermal response plot
ggplot(mean_turnover_data, aes(x = Temperature, y = mean_turnover, 
                               color = Species, shape = Species)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_line(linewidth = 1.2) +
  labs(
    x = "Temperature (°C)",
    y = "Microbial POC Turnover  (d"^-1*")",  # Add your units here
    title = ""
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = c(10, 15, 20, 25, 30))

# Test if temperature effects differ between species using raw data
temp_model <- lm(log(Turnover) ~ Temperature * Species, data = BacteriaCount)
summary(temp_model)

# The interaction term tests if temperature responses differ
 

#PLOTTING Q10
# Load required libraries
library(ggplot2)
library(dplyr)
library(viridis)
library(tidyr)

## Load required libraries
library(ggplot2)
library(dplyr)
library(viridis)
library(tidyr)

# ============================================================================
# PLOT 1: Q10 vs Temperature Range Plot
# ============================================================================

# Option A: If you have Q10 values already calculated in mean_turnover_data
# Assuming your data has columns like: species, temp_range, Q10, Q10_se, temp_midpoint

plot1_from_means <- ggplot(mean_turnover_data, aes(x = temp_midpoint, y = Q10, color = species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_line(aes(group = species), linewidth = 1, alpha = 0.7) +
  geom_errorbar(aes(ymin = Q10 - Q10_se, ymax = Q10 + Q10_se), 
                width = 0.5, alpha = 0.7) +
  scale_color_viridis_d(name = "Species") +
  labs(title = "Q10 Temperature Sensitivity Across Temperature Ranges",
       subtitle = "POC Turnover Response to Temperature",
       x = "Temperature Range Midpoint (°C)",
       y = "Q10 Value",
       caption = "Error bars show ± standard error") +
  theme_minimal() +
  theme(panel.grid.minor = 0,
        legend.position = "bottom",
        plot.title = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 12)) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 4)))

# Option B: Calculate Q10 from raw data across sliding temperature windows
# This assumes Carbon_clean has columns: species, temperature, turnover_rate

calculate_sliding_Q10 <- function(df, temp_window = 10) {
  species_list <- unique(df$Species)
  temp_range <- range(df$Temperature, na.rm = TRUE)
  temp_starts <- seq(temp_range[1], temp_range[2] - temp_window, by = 2)
  
  results <- data.frame()
  
  for(sp in species_list) {
    sp_data <- df[df$Species == sp, ]
    
    for(temp_start in temp_starts) {
      temp_end <- temp_start + temp_window
      temp_subset <- sp_data[sp_data$Temperature >= temp_start & 
                               sp_data$Temperature <= temp_end, ]
      
      if(nrow(temp_subset) >= 3) { # Need minimum points for calculation
        # Fit exponential model: rate = a * exp(b * temp)
        model <- try(lm(log(Turnover) ~ Temperature, data = temp_subset), silent = TRUE)
        
        if(!inherits(model, "try-error") && !is.na(coef(model)[2])) {
          # Calculate Q10 = exp(10 * slope)
          Q10 <- exp(10 * coef(model)[2])
          temp_mid <- (temp_start + temp_end) / 2
          
          results <- rbind(results, data.frame(
            Species = sp,
            temp_start = temp_start,
            temp_end = temp_end,
            temp_midpoint = temp_mid,
            Q10 = Q10,
            temp_range = paste0(temp_start, "-", temp_end, "°C")
          ))
        }
      }
    }
  }
  return(results)
}

# Calculate Q10 values (adjust temp_window as needed)
Q10_data <- calculate_sliding_Q10(Carbon_clean, temp_window = 10)

plot1_from_raw <- ggplot(Q10_data, aes(x = temp_midpoint, y = Q10, color = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_line(aes(group = Species), linewidth = 1, alpha = 0.7) +
  scale_color_viridis_d(name = "Species") +
  labs(title = "Q10 Temperature Sensitivity Across Temperature Ranges",
       subtitle = "POC Turnover Response to Temperature",
       x = "Temperature Range Midpoint (°C)",
       y = "Q10 Value") +
  theme_minimal() +
  theme(panel.grid.minor = 0,
        legend.position = "bottom",
        plot.title = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 12)) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 4)))


plot1_from_raw <- ggplot(Q10_data, aes(x = temp_midpoint, y = Q10, color = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_line(aes(group = Species), linewidth = 1, alpha = 0.7) +
  scale_color_viridis_d(name = "Species") +
  labs(title = "Q10 Temperature Sensitivity Across Temperature Ranges",
       subtitle = "POC Turnover Response to Temperature",
       x = "Temperature Range Midpoint (°C)",
       y = "Q10 Value") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 12)) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 4)))

# ============================================================================
# PLOT 2: Heatmap/Matrix Plot
# ============================================================================

# Option A: Using calculated Q10 data

heatmap_data <- Q10_data %>%
  dplyr::select(Species, temp_range, Q10) %>%
  tidyr::pivot_wider(names_from = temp_range, values_from = Q10) %>%
  tidyr::pivot_longer(-Species, names_to = "temp_range", values_to = "Q10") %>%
  dplyr::filter(!is.na(Q10))

plot2_heatmap <- ggplot(heatmap_data, aes(x = temp_range, y = Species, fill = Q10)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_viridis_c(name = "Q10\nValue", 
                       option = "plasma",
                       trans = "sqrt",  # sqrt transform can help with skewed Q10 data
                       breaks = c(1, 1.5, 2, 3, 4, 6)) +
  labs(title = "Q10 Temperature Sensitivity Heatmap",
       subtitle = "POC Turnover Across Species and Temperature Ranges",
       x = "Temperature Range",
       y = "Species") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        plot.title = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 12),
        legend.position = "right") +
  geom_text(aes(label = round(Q10, 2)), color = "white", size = 3, fontface = "bold")

# Alternative heatmap without text labels (cleaner look)
plot2_heatmap_clean <- ggplot(heatmap_data, aes(x = temp_range, y = Species, fill = Q10)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_viridis_c(name = "Q10\nValue", 
                       option = "plasma",
                       breaks = c(1, 1.5, 2, 3, 4, 6)) +
  labs(title = "Q10 Temperature Sensitivity Heatmap",
       subtitle = "POC Turnover Across Species and Temperature Ranges",
       x = "Temperature Range",
       y = "Species") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        plot.title = element_text(size = 14, face = "bold"),
        axis.title = element_text(size = 12),
        legend.position = "right")

# ============================================================================
# Display plots
# ============================================================================

# Show Plot 1 (choose one option)
print(plot1_from_means)
# OR print(plot1_from_raw)
print(plot1_from_raw)
print(plot1_from_raw)
# Show Plot 2 
print(plot2_heatmap_clean)

# Optional: Save plots
# ggsave("Q10_temperature_response.png", plot1_from_raw, width = 10, height = 6, dpi = 300)
# ggsave("Q10_heatmap.png", plot2_heatmap_clean, width = 10, height = 6, dpi = 300)
# Show Plot 2 
print(plot2_heatmap_clean)

# Optional: Save plots
# ggsave("Q10_temperature_response.png", plot1_from_raw, width = 10, height = 6, dpi = 300)
# ggsave("Q10_heatmap.png", plot2_heatmap_clean, width = 10, height = 6, dpi = 300)

#ACTIVATION ENERGY 
# Load necessary library
library(dplyr)

# Convert temperature to Kelvin
Carbon_clean <- Carbon_clean %>%
  mutate(Temperature_K = Temperature + 273.15,
         inverse_T = 1 / Temperature_K,
         ln_Turnover = log(Turnover))

# Fit linear model: ln(Turnover) ~ inverse_T
model <- lm(ln_Turnover ~ inverse_T, data = Carbon_clean)

# Extract slope
slope <- coef(model)[2]

# Gas constant R in J/mol·K
R <- 8.314

# Calculate activation energy
Ea <- -slope * R

# Output
cat("Activation Energy (Ea):", round(Ea, 2), "J/mol\n")
summary(model)


library(dplyr)

Carbon_clean <- Carbon_clean %>%
  mutate(Temperature_K = Temperature + 273.15,
         inverse_T = 1 / Temperature_K,
         ln_Turnover = log(Turnover))

# Calculate Ea for each species
Carbon_clean %>%
  group_by(Species) %>%
  summarise(
    slope = coef(lm(ln_Turnover ~ inverse_T))[2],
    Ea = -slope * 8.314
  )

#PLOTY EA
library(ggplot2)
library(dplyr)

# Prepare data
Carbon_clean <- Carbon_clean %>%
  mutate(Temperature_K = Temperature + 273.15,
         inverse_T = 1 / Temperature_K,
         ln_Turnover = log(Turnover))

# Plot using ggplot2
ggplot(Carbon_clean, aes(x = inverse_T, y = ln_Turnover, color = Species)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed") +
  labs(
    title = "Arrhenius Plot by Species",
    x = "1 / Temperature (1/K)",
    y = "ln(Turnover)"
  ) +
  theme_minimal() +
  theme(legend.title = element_blank())

#APPENDIX
ggplot(Carbon_clean, aes(x = inverse_T, y = ln_Turnover, color = Species, shape = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", linewidth = 0.8) +
  labs(
    title = "Arrhenius Plot by Species",
    x = "1 / Temperature (1/K)",
    y = "ln(Turnover)"
  ) +
  theme_classic() +  # Matches your other plots
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61")) +  # Your purple/green colors
  scale_shape_manual(values = c(16, 17))  # Circle for G. huxleyi, triangle for S. costatum


# Test if slopes are significantly different
# Method 1: Interaction term approach
arrhenius_model <- lm(ln_Turnover ~ inverse_T * Species, data = Carbon_clean)
summary(arrhenius_model)

# The interaction term (inverse_T:Species) tests if slopes differ
# If significant, then activation energies are significantly different

# Check the species coding in your data
levels(as.factor(Carbon_clean$Species))

# Or see the first few rows

head(Carbon_clean$Species)

# Or check which species R is using as reference
contrasts(as.factor(Carbon_clean$Species))


#NINLINEAR Q10
library(segmented)  # for segmented regression (optional)
install.packages("segmented")
library(segmented)

# First, subset your data for each species and temperature range
ghux_10_20 <- subset(Carbon_clean, Species == "G. huxleyi" & Temperature >= 10 & Temperature <= 20)
ghux_20_30 <- subset(Carbon_clean, Species == "G. huxleyi" & Temperature > 20 & Temperature <= 30)

# Fit linear models on log turnover (log link corresponds to log transformation)
lm_ghux_10_20 <- lm(log(Turnover) ~ Temperature, data = ghux_10_20)
lm_ghux_20_30 <- lm(log(Turnover) ~ Temperature, data = ghux_20_30)

# Slopes:
slope_10_20 <- coef(lm_ghux_10_20)[2]
slope_20_30 <- coef(lm_ghux_20_30)[2]

# Calculate Q10 for each range:
Q10_ghux_10_20 <- exp(slope_10_20 * 10)
Q10_ghux_20_30 <- exp(slope_20_30 * 10)

cat("G. huxleyi Q10 (10-20°C):", Q10_ghux_10_20, "\n")
cat("G. huxleyi Q10 (20-30°C):", Q10_ghux_20_30, "\n")


library(minpack.lm)  # for nonlinear least squares
install.packages("minpack.lm")
# Sharpe-Schoolfield model function (simplified):
sharpe_schoolfield <- function(T, B0, E, Eh, Th) {
  k <- 8.62e-5  # Boltzmann constant (eV/K)
  Tk <- T + 273.15
  ThK <- Th + 273.15
  B0 * exp(-E/(k*Tk)) / (1 + exp(Eh/k * (1/ThK - 1/Tk)))
}

# Fit for G. huxleyi
ghux <- subset(Carbon_clean, Species == "G. huxleyi")

start_params <- list(B0 = 1, E = 0.6, Eh = 1, Th = 310)  # starting guesses

fit_ghux <- nlsLM(Turnover ~ sharpe_schoolfield(Temperature, B0, E, Eh, Th), data = ghux,
                  start = start_params, control = nls.lm.control(maxiter=500))

summary(fit_ghux)
temps <- seq(10, 30, by=1)
predicted <- predict(fit_ghux, newdata = data.frame(Temperature = temps))

Q10_vals <- predicted[-1] / predicted[-length(predicted)]  # approximate local Q10 between consecutive temps

plot(temps[-length(temps)], Q10_vals, type='b', xlab="Temperature (°C)", ylab="Local Q10")



library(mgcv)

# Your data in a dataframe (mean turnover)
df <- data.frame(
  Species = rep(c("G. huxleyi", "S. costatum"), each = 5),
  Temperature = rep(c(10, 15, 20, 25, 30), 2),
  Turnover = c(0.419, 0.120, 0.695, 1.82, 1.60,
               0.236, 0.644, 0.323, 0.531, 1.85)
)

# Fit GAM for each species
gam_ghux <- gam(log(Turnover) ~ s(Temperature, k=4), data = df, subset = Species == "G. huxleyi")
gam_scost <- gam(log(Turnover) ~ s(Temperature, k=4), data = df, subset = Species == "S. costatum")

# Predict over fine temperature sequence
temps <- seq(10, 30, by=0.5)

pred_ghux <- exp(predict(gam_ghux, newdata = data.frame(Temperature = temps)))
pred_scost <- exp(predict(gam_scost, newdata = data.frame(Temperature = temps)))

# Calculate local Q10 values: Q10 at T = R(T+10)/R(T)
Q10_ghux <- pred_ghux[which(temps == 20)] / pred_ghux[which(temps == 10)]
Q10_scost <- pred_scost[which(temps == 20)] / pred_scost[which(temps == 10)]

cat("G. huxleyi Q10 (10-20°C):", Q10_ghux, "\n")
cat("S. costatum Q10 (10-20°C):", Q10_scost, "\n")

# You can also calculate local Q10 values at multiple intervals by sliding the window

# Plot GAM fits and points
plot(df$Temperature[df$Species == "G. huxleyi"], df$Turnover[df$Species == "G. huxleyi"], col="blue", pch=16, ylim=c(0, 2))
lines(temps, pred_ghux, col="blue", lwd=2)
points(df$Temperature[df$Species == "S. costatum"], df$Turnover[df$Species == "S. costatum"], col="red", pch=16)
lines(temps, pred_scost, col="red", lwd=2)
legend("topright", legend = c("G. huxleyi", "S. costatum"), col=c("blue", "red"), lwd=2)


library(ggplot2)

ggplot(mean_turnover_data, aes(x = Temperature, y = mean_turnover, 
                               color = Species, shape = Species)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_line(linewidth = 1.2) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, linetype = "dashed", linewidth = 1) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    title = ""
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = c(10, 15, 20, 25, 30))



# First, calculate means AND standard deviations
mean_turnover_data <- BacteriaCount %>%
  group_by(Species, Temperature) %>%
  summarise(
    mean_turnover = mean(Turnover, na.rm = TRUE),
    sd_turnover = sd(Turnover, na.rm = TRUE),
    n = n(),
    .groups = 'drop'
  )

# Modified plot code
ggplot(mean_turnover_data, aes(x = Temperature, y = mean_turnover, 
                               color = Species, shape = Species)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_line(linewidth = 1.2) +  # Solid line connecting points
  geom_errorbar(aes(ymin = mean_turnover - sd_turnover, 
                    ymax = mean_turnover + sd_turnover), 
                width = 0.5, linewidth = 0.8) +  # Error bars
  labs(
    x = "Temperature (°C)",
    y = expression("Mean Microbial POC Turnover (d"^-1*")"),
    title = ""
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = c(10, 15, 20, 25, 30))
library(ggplot2)
library(dplyr)

# Your mean data
mean_turnover_data <- data.frame(
  Species = rep(c("G. huxleyi", "S. costatum"), each = 5),
  Temperature = rep(c(10, 15, 20, 25, 30), 2),
  mean_turnover = c(0.419, 0.120, 0.695, 1.82, 1.60,
                    0.236, 0.644, 0.323, 0.531, 1.85)
)

# Your Q10 values (calculated before)
q10_data <- data.frame(
  Species = rep(c("G. huxleyi", "S. costatum"), each = 2),
  Temp_start = rep(c(10, 20), 2),
  Temp_end   = rep(c(20, 30), 2),
  Q10        = c(1.66, 2.30, 1.37, 5.72)
)

# Merge to get turnover values at start/end points
q10_data <- q10_data %>%
  left_join(mean_turnover_data, by = c("Species", "Temp_start" = "Temperature")) %>%
  rename(turnover_start = mean_turnover) %>%
  left_join(mean_turnover_data, by = c("Species", "Temp_end" = "Temperature")) %>%
  rename(turnover_end = mean_turnover)

# Base plot with your style
p <- ggplot(mean_turnover_data, aes(x = Temperature, y = mean_turnover, 
                                    color = Species, shape = Species)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_line(linewidth = 1.2) +
  geom_smooth(method = "loess", se = FALSE, span = 0.8, linetype = "dashed", linewidth = 1) +
  # Add arrows showing Q10 intervals
  geom_segment(data = q10_data,
               aes(x = Temp_start, xend = Temp_end,
                   y = turnover_start, yend = turnover_end,
                   color = Species),
               arrow = arrow(length = unit(0.15, "inches")),
               linetype = "solid", linewidth = 0.8) +
  # Add Q10 labels
  geom_text(data = q10_data,
            aes(x = (Temp_start + Temp_end)/2,
                y = (turnover_start + turnover_end)/2,
                label = paste0("Q10=", round(Q10, 2)),
                color = Species),
            vjust = -1, fontface = "bold", size = 3.5) +
  labs(
    x = "Temperature (°C)",
    y = expression("Microbial POC Turnover (d"^-1*")"),
    title = ""
  ) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  ) +
  scale_color_manual(values = c("#762a83", "#5aae61")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = c(10, 15, 20, 25, 30)

print(p)


q10_calc <- function(r1, r2, t1, t2) {
  (r2 / r1)^(10 / (t2 - t1))
}

Q10_ghux_10_20 <- q10_calc(ghux_10, ghux_20, 10, 20)
Q10_ghux_20_30 <- q10_calc(ghux_20, ghux_30, 20, 30)
Q10_ghux_15_25 <- q10_calc(ghux_15, ghux_25, 15, 25)

Q10_scost_10_20 <- q10_calc(scost_10, scost_20, 10, 20)
Q10_scost_20_30 <- q10_calc(scost_20, scost_30, 20, 30)
Q10_scost_15_25 <- q10_calc(scost_15, scost_25, 15, 25)
print(Q10_ghux_10_20)
print(Q10_ghux_20_30)
print(Q10_ghux_15_25)
print(Q10_scost_10_20)
print(Q10_scost_20_30)
print(Q10_scost_15_25)


# Q10 calculation function
q10_calc <- function(r1, r2, t1, t2) {
  (r2 / r1)^(10 / (t2 - t1))
}

# Calculate Q10 for each temperature range
Q10_ghux_10_20 <- q10_calc(ghux_10, ghux_20, 10, 20)
Q10_ghux_20_30 <- q10_calc(ghux_20, ghux_30, 20, 30)
Q10_ghux_15_25 <- q10_calc(ghux_15, ghux_25, 15, 25)

Q10_scost_10_20 <- q10_calc(scost_10, scost_20, 10, 20)
Q10_scost_20_30 <- q10_calc(scost_20, scost_30, 20, 30)
Q10_scost_15_25 <- q10_calc(scost_15, scost_25, 15, 25)

# Print results
print(Q10_ghux_10_20)
print(Q10_ghux_20_30)
print(Q10_ghux_15_25)
print(Q10_scost_10_20)
print(Q10_scost_20_30)
print(Q10_scost_15_25)


library(ggplot2)
ggplot(Carbon_clean, aes(x=Temperature, y=Turnover, color=Species)) +
  geom_jitter(width=0.8, height=0, alpha=0.6) +
  stat_summary(fun=mean, geom="point", size=3, shape=21, fill="white") +
  facet_wrap(~Species)


library(mgcv); library(dplyr); library(ggplot2)

temps <- seq(10,30,by=0.5)
fits <- Carbon_clean %>% group_by(Species) %>%
  do(g = gam(log(Turnover) ~ s(Temperature, k=4), data = .))

pred_df <- do.call(rbind, lapply(1:nrow(fits), function(i){
  sp <- fits$Species[i]; g <- fits$g[[i]]
  R <- exp(predict(g, newdata = data.frame(Temperature = temps)))
  data.frame(Species = sp, Temperature = temps, R = R)
}))

# compute Q10(T) = R(T+10)/R(T)
q10_df <- pred_df %>% group_by(Species) %>% 
  arrange(Temperature) %>%
  mutate(R_T10 = lead(R, n = 20), Q10 = R_T10 / R) %>% 
  filter(!is.na(Q10))

# plot
ggplot() +
  geom_line(data = pred_df, aes(Temperature, R, color=Species), lwd=1.2) +
  geom_point(data = mean_turnover_data, aes(Temperature, mean_turnover, color=Species), size=3) +
  geom_line(data = q10_df, aes(Temperature, Q10, color=Species), linetype="dashed") +
  scale_y_continuous(
    name = "Turnover", 
    sec.axis = sec_axis(~., name = "Local Q10 (dashed)")) +
  theme_classic()


library(dplyr)

# Starting point: mean_turnover_data
# Species | Temperature | mean_turnover

# Function to calculate Q10 for any two points
calc_Q10 <- function(R1, R2, T1, T2) {
  (R2 / R1)^(10 / (T2 - T1))
}

# Calculate Q10 for each species and desired intervals
q10_results <- mean_turnover_data %>%
  group_by(Species) %>%
  summarise(
    Q10_10_20 = calc_Q10(mean_turnover[Temperature == 10],
                         mean_turnover[Temperature == 20], 10, 20),
    Q10_20_30 = calc_Q10(mean_turnover[Temperature == 20],
                         mean_turnover[Temperature == 30], 20, 30),
    Q10_15_25 = calc_Q10(mean_turnover[Temperature == 15],
                         mean_turnover[Temperature == 25], 15, 25),
    .groups = "drop"
  )

# Print results
print(q10_results)


# In RStudio: Session > Restart R
# Or use:
.rs.restartR()
# Check if environment is clear
ls()  # Should show character(0) or be empty

# Check if packages are unloaded
search()  # Should show basic R packages only
# Simple test plot
plot(1:10, 1:10)

#PLOTTING Q10 
library(tidyverse)

q10_long <- q10_results %>%
  pivot_longer(cols = starts_with("Q10_"),
               names_to = "Temperature_Range",
               values_to = "Q10_Value") %>%
  mutate(Temperature_Range = str_replace(Temperature_Range, "Q10_", ""))

q10_summary <- q10_long %>%
  group_by(Species, Temperature_Range) %>%
  summarise(mean_q10 = mean(Q10_Value, na.rm = TRUE),
            sd_q10 = sd(Q10_Value, na.rm = TRUE),
            .groups = 'drop')

# Load necessary libraries
library(tidyverse)

# Reshape the data from wide to long format
q10_long <- q10_results %>%
  pivot_longer(cols = starts_with("Q10_"),
               names_to = "Temperature_Range",
               values_to = "Q10_Value") %>%
  mutate(Temperature_Range = str_replace(Temperature_Range, "Q10_", ""))

# Plot
ggplot(q10_long, aes(x = Temperature_Range, y = Q10_Value, fill = Species)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +
  labs(title = "Q₁₀ Values Across Temperature Ranges by Species",
       x = "Temperature Range (°C)",
       y = "Q₁₀ Value",
       fill = "Species") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

library(tidyverse)

# Ensure species names are italicized in the legend
q10_summary <- q10_summary %>%
  mutate(Species = factor(Species, labels = c("italic(G.~huxleyi)", "italic(Chaetoceros~sp.)", "italic(Thalassiosira~sp.)")))

# Plot with custom colors and italicized legend

ggplot(q10_summary, aes(x = Temperature_Range, y = mean_q10, fill = Species, group = Species)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +
  geom_errorbar(aes(ymin = mean_q10 - sd_q10, ymax = mean_q10 + sd_q10),
                position = position_dodge(width = 0.8), width = 0.2) +
  scale_fill_manual(values = c("#762a83", "#5aae61")) +  # one color per species
  labs(title = "",
       x = "Temperature Range (°C)",
       y = expression("Q"[10]*" Values"),
       fill = "Species") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.text = element_text(face = "italic")
  ) +
  guides(fill = guide_legend(label.theme = element_text(face = "italic"))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_x_discrete(labels = ~ gsub("_", "-", .x))



library(tidyr)

q10_data <- Carbon_clean %>%
  filter(Temperature %in% c(10, 20)) %>%
  pivot_wider(names_from = Temperature, values_from = Turnover,
              names_prefix = "T") %>%
  mutate(Q10_10_20 = (T20 / T10)^(10 / (20 - 10)))

t.test(Q10_10_20 ~ Species, data = q10_data)


q10_long %>%
  pivot_wider(names_from = Species, values_from = Q10_Value) %>%
  summarise(p_value = t.test(`G. huxleyi`, `S. costatum`, paired = TRUE)$p.value)

t.test(Q10_Value ~ Species, data = q10_long)
wilcox.test(Q10_Value ~ Species, data = q10_long)


g_huxleyi <- c(1.659324, 2.300913, 15.2569716)
s_costatum <- c(1.372262, 5.718734, 0.8249305)

t.test(g_huxleyi, s_costatum, paired = TRUE)

#CELL CONCENTRATION 
cellconcentration <- cellconcentration[, -c(1:4)]
unique_temps <- unique(cellconcentration$Temperature)

unique_temps <- unique(cellconcentration$Temperature)

for (temp in unique_temps) {
  subset_data <- subset(cellconcentration, Temperature == temp)
  
  species_counts <- table(subset_data$Species)
  
  if (all(species_counts >= 2)) {
    test_result <- t.test(`cells/mL` ~ Species, data = subset_data)
    cat("\nTemperature:", temp, "\n")
    print(test_result)
  } else {
    cat("\nTemperature:", temp, " — Not enough data to run t-test\n")
  }
}

library(dplyr)

cellconcentration %>%
  group_by(Temperature) %>%
  summarise(
    Species1 = `cells/mL`[Species == unique(Species)[1]],
    Species2 = `cells/mL`[Species == unique(Species)[2]],
    FoldChange = Species2 / Species1,
    PercentDifference = 100 * (Species2 - Species1) / Species1
  )
