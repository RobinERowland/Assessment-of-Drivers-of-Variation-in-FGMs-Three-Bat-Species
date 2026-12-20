# ALL ASSAYS - TABLE 3 AND FIGURE S2: which assay best detected the response to capture?
#
# uses the 12 bats tested with all five assays (2 males and 2 females per species)
#
# there is one model for each group of bats, with time in hours since the first sample:
#   anova()    asks: did fgm differ between hours?  (gives the F-value and df in the table)
#   contrast() asks: which hours were different from the first sample?  (dunnett's test)
#
# (1 | BatID) tells the model that samples from the same bat belong together.
# a "boundary (singular) fit" message means the bats in that group had very similar
# average fgm. it is not an error.

source("00 Load data.R")

library(lme4)        # lmer(), the mixed model
library(lmerTest)    # adds F-values and p-values to lmer()
library(emmeans)     # dunnett's test


# ---- 1. number of bats and samples (methods 2.1.1) ------------------------------
cat("\n\n##### 1. number of bats and samples (methods 2.1.1) #####\n")

# every sample was run on the aa-cortisol assay, so count those.
# all bats that were sampled (29 bats, including bat 817)
validation %>%
  filter(Assay == "AA-Cortisol") %>%
  group_by(Species, Sex) %>%
  summarise(bats = n_distinct(BatID), samples = n(), .groups = "drop") %>%
  as.data.frame() %>%
  print()


# ---- 2. table 3: fold change for each assay (12 bats) -----------------------------
cat("\n\n##### 2. table 3: fold change for each assay (12 bats) #####\n")

fold %>%
  filter(BatID %in% twelve_bats) %>%
  group_by(Species, Sex, Assay) %>%
  summarise(mean_fold_change = round(mean(fold_change), 2), .groups = "drop") %>%
  as.data.frame() %>%
  print()


# ---- 3. table 3: models for each assay (12 bats) -------------------------------------
cat("\n\n##### 3. table 3: models for each assay (12 bats) #####\n")

# there are 30 groups (3 species x 2 sexes x 5 assays), so this uses a loop.
# the loop runs the code between { and } once for each group:
#   sp = the species, sx = the sex, a = the assay

# this table starts empty. the loop adds each group's dunnett's test to the bottom,
# so the results can be used for the asterisks in figure s2
all_tests <- data.frame()

for (sp in c("Myotis macropus", "Scotorepens orion", "Scotorepens sp.")) {
  for (sx in c("Female", "Male")) {
    for (a in c("CJM006", "AA-Cortisol", "AA-Corticosterone", "UVM-50c", "UVM-69a")) {

      # print the name of this group
      cat("\n=====", sp, sx, a, "=====\n")

      # keep only the samples from this group
      group_data <- fgm %>%
        filter(Species == sp, Sex == sx, Assay == a, BatID %in% twelve_bats)

      # did fgm differ between hours?
      hour_model <- lmer(log_FGM ~ hour_group + (1 | BatID), data = group_data)
      print(anova(hour_model))

      # dunnett's test: compare every hour with hour 0 (the first sample)
      hour_means <- emmeans(hour_model, ~ hour_group)
      dunnett    <- contrast(hour_means, method = "trt.vs.ctrl")
      print(dunnett)

      # keep the dunnett's results for figure s2
      test      <- as.data.frame(dunnett) %>% mutate(Species = sp, Sex = sx, Assay = a)
      all_tests <- bind_rows(all_tests, test)
    }
  }
}


# ---- 4. figure s2: average fgm over time for each assay (12 bats) --------------------------

# a) average fgm at each hour. first, one value per bat for each hour
bat_hours <- fgm %>%
  filter(BatID %in% twelve_bats) %>%
  group_by(Species, Sex, Assay, BatID, hour) %>%
  summarise(bat_mean = log(mean(FGM)), .groups = "drop")

# then the mean and standard error of the bats
averages <- bat_hours %>%
  group_by(Species, Sex, Assay, hour) %>%
  summarise(mean           = mean(bat_mean),
            standard_error = sd(bat_mean) / sqrt(n()), .groups = "drop")

# hours with only one bat have no standard error, so use 0 (no error bar)
averages <- averages %>% mutate(standard_error = replace_na(standard_error, 0))


# b) asterisks: hours when fgm was significantly higher than in the first sample.
# the contrast column looks like "hour_group3 - hour_group0". the first number is the hour
all_tests <- all_tests %>% mutate(hour = parse_number(as.character(contrast)))

# keep the significant increases, and give each one an asterisk
significant <- all_tests %>%
  filter(p.value < 0.05, estimate > 0) %>%
  mutate(asterisk = "*") %>%
  select(Species, Sex, Assay, hour, asterisk)

# table 3: the first hour when fgm was significantly higher than in the first sample.
# groups that are not in this list had no significant hours
cat("\n\n##### table 3: first significant hour #####\n")

significant %>%
  group_by(Species, Sex, Assay) %>%
  summarise(first_significant_hour = min(hour), .groups = "drop") %>%
  as.data.frame() %>%
  print()

# add the asterisks to the averages. hours that were not significant stay blank
averages <- averages %>%
  left_join(significant, by = c("Species", "Sex", "Assay", "hour")) %>%
  mutate(asterisk = replace_na(asterisk, ""))

# put the assays in the same order as table 3
averages <- averages %>% mutate(Assay = factor(Assay, levels = levels(fgm$Assay)))

# c) plot
# position_dodge(0.3) moves females and males slightly apart so they do not overlap
figureS2 <- ggplot(averages, aes(x = hour, y = mean, colour = Sex, group = Sex)) +
  geom_errorbar(aes(ymin = mean - standard_error, ymax = mean + standard_error),
                width = 0.25, position = position_dodge(0.3)) +
  geom_line(linewidth = line_width, position = position_dodge(0.3)) +
  geom_point(size = point_size, position = position_dodge(0.3)) +
  geom_text(aes(y = mean + standard_error + 0.2, label = asterisk),
            size = 7, position = position_dodge(0.3), show.legend = FALSE) +
  facet_grid(Species ~ Assay) +
  scale_colour_manual(values = sex_cols) +
  scale_x_continuous(breaks = 0:5) +
  labs(x = "Time (hours)",
       y = "Log FGM concentration (mean ± SE, ng/g)") +
  theme_classic(base_size = 11) +
  text_sizes +
  theme(legend.position = "bottom",
        strip.text.y = element_text(face = "italic"),
        panel.border = element_rect(colour = "black", fill = NA))

print(figureS2)
# ggsave("Figure S2.png", figureS2, width = 10, height = 8, dpi = 300)
