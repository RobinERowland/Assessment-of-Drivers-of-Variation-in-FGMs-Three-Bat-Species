# ALL ASSAYS - TABLE 3 AND FIGURE S2: which assay best detected the response to capture?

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

# ---- 4. fold change for each species (results 3.1) ------------------------------------

fold_4h %>%
  group_by(Species) %>%
  summarise(bats      = n(),
            mean_fold = round(mean(fold_change), 2),
            minimum   = round(min(fold_change), 2),
            maximum   = round(max(fold_change), 2),
            strongest_vs_weakest = round(max(fold_change) / min(fold_change), 1)) %>%
  as.data.frame() %>%
  print()

# ---- 5. TABLE 4 fold change models ------------------------------------
  source("00 Load data.R")

# BCI = body condition index of each bat (weight / forearm)
bat_info <- read_csv("data/Validation bat body condition.csv", show_col_types = FALSE)
bats     <- fold_4h %>% left_join(bat_info, by = "BatID")

# myotis macropus
myotis_model <- lm(fold_change ~ Sex + BCI, data = filter(bats, Species == "Myotis macropus"))
print(drop1(myotis_model, test = "F"))
print(df.residual(myotis_model))

# scotorepens orion
orion_model <- lm(fold_change ~ Sex + BCI, data = filter(bats, Species == "Scotorepens orion"))
print(drop1(orion_model, test = "F"))
print(df.residual(orion_model))

# scotorepens sp.
scsp_model <- lm(fold_change ~ Sex + BCI, data = filter(bats, Species == "Scotorepens sp."))
print(drop1(scsp_model, test = "F"))
print(df.residual(scsp_model))