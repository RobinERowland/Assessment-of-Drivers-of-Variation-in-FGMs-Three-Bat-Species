# TABLE S3 AND FIGURE 3: is fgm different on emergence and on return to the roost?
#
#   emergence = field samples, collected as bats left the roost
#   return    = first sample of each validation bat, caught coming back to the roost

source("00 Load data.R")

library(ggtext)     # lets part of a legend label be in italics


# ---- 1. get the two groups of bats --------------------------------------------------

# emergence: leave out pregnant and lactating females
emergence <- fulltrial %>% filter(!Reproductive_state %in% c("Pregnant", "Lactating"))

# myotis return samples all came from Roost 03, so only use myotis from that roost
emergence_myotis      <- emergence %>% filter(Species == "Myotis macropus", Roost == "Roost 03")
emergence_scotorepens <- emergence %>% filter(Species != "Myotis macropus")

emergence <- bind_rows(emergence_myotis, emergence_scotorepens) %>%
  mutate(Time = "Emergence") %>%
  select(Species, Time, log_FGM)

# return: the first sample (baseline) of each validation bat
return_bats <- fold %>%
  filter(Assay == "AA-Cortisol") %>%
  mutate(Time = "Return", log_FGM = log(baseline)) %>%
  select(Species, Time, log_FGM)

# put both groups in one table
both <- bind_rows(emergence, return_bats) %>%
  mutate(Species = factor(Species, levels = c("Myotis macropus", "Scotorepens sp.", "Scotorepens orion")))


# ---- 2. table s3: number of bats, mean and standard error --------------------------------
cat("\n\n##### 2. table s3: number of bats, mean and standard error #####\n")

both %>%
  group_by(Species, Time) %>%
  summarise(bats           = n(),
            mean           = round(mean(log_FGM), 2),
            standard_error = round(sd(log_FGM) / sqrt(n()), 2), .groups = "drop") %>%
  as.data.frame() %>%
  print()


# ---- 3. table s3: mann-whitney u tests (W in the output is the U value) ----------------------
cat("\n\n##### 3. table s3: mann-whitney u tests (W in the output is the U value) #####\n")

myotis <- both %>% filter(Species == "Myotis macropus")
print(wilcox.test(log_FGM ~ Time, data = myotis, exact = TRUE))

orion <- both %>% filter(Species == "Scotorepens orion")
print(wilcox.test(log_FGM ~ Time, data = orion, exact = TRUE))

scsp <- both %>% filter(Species == "Scotorepens sp.")
print(wilcox.test(log_FGM ~ Time, data = scsp, exact = TRUE))


# ---- 4. figure 3 ---------------------------------------------------------------------------------

# all three tests were significant, so each return box gets an asterisk just above its highest bat
asterisks <- both %>%
  filter(Time == "Return") %>%
  group_by(Species, Time) %>%
  summarise(log_FGM = max(log_FGM) + 0.2, .groups = "drop")

# words between *stars* are in italics, so "sp." stays upright
species_labels <- c("*Myotis macropus*", "*Scotorepens* sp.", "*Scotorepens orion*")

figure3 <- ggplot(both, aes(x = Time, y = log_FGM, colour = Species, fill = Species)) +
  geom_boxplot(alpha = 0.35, outlier.shape = NA, width = 0.65, position = position_dodge(0.8)) +
  geom_point(alpha = 0.75, position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8)) +
  geom_text(data = asterisks, label = "*", size = 11, position = position_dodge(0.8), show.legend = FALSE) +
  scale_colour_manual(values = species_cols, labels = species_labels) +
  scale_fill_manual(values = species_cols, labels = species_labels) +
  labs(x = NULL, y = "Log FGM concentration (ng/g)", colour = NULL, fill = NULL) +
  theme_bw(base_size = 12) +
  text_sizes +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        legend.text = element_markdown(size = 14))

print(figure3)
# ggsave("Figure 3.png", figure3, width = 10, height = 9, dpi = 300)
