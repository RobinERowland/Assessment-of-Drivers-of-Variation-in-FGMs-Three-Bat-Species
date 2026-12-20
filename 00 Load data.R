# LOAD THE DATA
# every other script runs this one first. it makes four tables:
#   fgm        = validation trial: one row per sample for each assay
#   fold       = validation trial: fold change of each bat, whole trial
#   fold_4h    = validation trial: fold change of each bat, first four hours
#   fulltrial  = field samples: one row per bat

library(tidyverse)


# ---- 1. validation trial samples ------------------------------------------------

# every sample that was collected, for each assay
validation <- read_csv("data/Validation FGM data.csv", show_col_types = FALSE)

# leave out outlier bat 817 (scotorepens sp. male). its first sample was already nearly 50 times
# higher than the next highest scotorepens sp.
fgm <- validation %>% filter(BatID != "817")

# calculate fgm (ng/g) = concentration x dilution x solvent / sample weight
fgm <- fgm %>%
  mutate(FGM     = Concentration * Dilution * Solvent_mL / Weight_g,
         log_FGM = log(FGM),
         Assay   = factor(Assay, levels = c("CJM006", "AA-Cortisol", "AA-Corticosterone",
                                            "UVM-50c", "UVM-69a")))

# hour = hours since the bat's first sample, rounded to the nearest hour.
# the first sample is hour 0 (the baseline).
fgm <- fgm %>%
  group_by(Assay, BatID) %>%
  mutate(mins_since_first = Sample_age_min - min(Sample_age_min)) %>%
  ungroup() %>%
  mutate(hour = round(mins_since_first / 60),
         hour = if_else(hour == 0 & mins_since_first > 0, 1, hour),
         hour_group = factor(hour)) %>%          # hour as a category, for dunnett's test
  arrange(Sample_age_min)                        # put the samples in time order


# ---- 2. fold change of each validation bat ------------------------------------------

# fold change = highest later sample / first sample

# whole trial (table 3)
fold <- fgm %>%
  group_by(Species, Sex, Assay, BatID) %>%
  summarise(baseline    = first(FGM),               # first sample
            peak        = max(FGM[-1]),             # highest sample, leaving out the first
            fold_change = peak / baseline,
            .groups = "drop")

# first four hours, aa-cortisol only (table 4)
fold_4h <- fgm %>%
  filter(Assay == "AA-Cortisol", hour <= 4) %>%
  group_by(Species, Sex, BatID) %>%
  summarise(baseline    = first(FGM),
            peak        = max(FGM[-1]),
            fold_change = peak / baseline,
            .groups = "drop")

# the 12 bats that were tested with all five assays
twelve_bats <- c("M1", "M6", "M7", "M8",              # Myotis macropus
                 "926", "930", "931", "933",          # Scotorepens orion
                 "822", "824", "825", "826")          # Scotorepens sp.


# ---- 3. field samples ------------------------------------------------------------------

fulltrial <- read_csv("data/Field FGM data.csv", show_col_types = FALSE)

# excludes samples collected after 90 minutes of capture 
fulltrial <- fulltrial %>% filter(Sample_age_min <= 90)

# reproductively active = pregnant, lactating or testes enlarged
fulltrial <- fulltrial %>%
  mutate(FGM          = FGM_ng_per_g,
         log_FGM      = log(FGM),
         Repro_active = if_else(Reproductive_state %in% c("Pregnant", "Lactating", "Testes enlarged"),
                                "Active", "Inactive"),
         Repro_active = factor(Repro_active, levels = c("Inactive", "Active")))

# ---- 4. colours used in the figures --------------------------------------------------------

species_cols <- c("Myotis macropus"   = "#2E9E7E",
                  "Scotorepens orion" = "#E5B23C",
                  "Scotorepens sp."   = "#AD5F21")

sex_cols <- c("Female" = "#C26C52", "Male" = "#2D989C")

# ---- 5. text size used in the figures ------------------------------------------------------

# every figure uses these sizes, so change them here to change all of the figures
text_sizes <- theme(axis.title   = element_text(size = 13),     # x and y axis titles
                    axis.text    = element_text(size = 13),     # x and y axis numbers
                    legend.title = element_text(size = 13),
                    legend.text  = element_text(size = 13),
                    strip.text   = element_text(size = 13))     # panel headings

# ---- 6. line and point sizes used in the figures -------------------------------------------

line_width <- 0.9      # thickness of the main lines (figures 1 and S1-S6)
point_size <- 3        # points joined by lines (figures 1 and S1-S5)
