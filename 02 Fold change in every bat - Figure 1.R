# FOLD CHANGE AND FIGURE 1: how strongly did every bat respond to capture?
#
# 28 bats, aa-cortisol only, first four hours after each bat's first sample

source("00 Load data.R")


# ---- 1. fold change for each species (results 3.1) ------------------------------------

fold_4h %>%
  group_by(Species) %>%
  summarise(bats      = n(),
            mean_fold = round(mean(fold_change), 2),
            minimum   = round(min(fold_change), 2),
            maximum   = round(max(fold_change), 2),
            strongest_vs_weakest = round(max(fold_change) / min(fold_change), 1)) %>%
  as.data.frame() %>%
  print()


# ---- 2. figure 1 ------------------------------------------------------------------------
# faint line = one bat, thick line and points = average of the bats

# if a bat gave more than one sample in an hour, use the average
hourly <- fgm %>%
  filter(Assay == "AA-Cortisol", hour <= 4) %>%
  group_by(Species, Sex, BatID, hour) %>%
  summarise(FGM = mean(FGM), .groups = "drop")

figure1 <- ggplot(hourly, aes(x = hour, y = FGM, colour = Sex)) +
  geom_line(aes(group = BatID), alpha = 0.25, linewidth = line_width) +     # one faint line per bat
  stat_summary(fun = mean, geom = "line", linewidth = line_width) +          # average line
  stat_summary(fun = mean, geom = "point", size = point_size) +                # average points
  facet_grid(Species ~ Sex, scales = "free_y") +
  scale_colour_manual(values = sex_cols) +
  scale_y_log10() +                                                   # log scale on the y axis
  labs(x = "Time (hours)", y = "Log FGM concentration (ng/g)") +
  theme_classic(base_size = 12) +
  text_sizes +
  theme(legend.position = "none",
        strip.text.y = element_text(face = "italic"),
        panel.border = element_rect(colour = "black", fill = NA))

print(figure1)
# ggsave("Figure 1.png", figure1, width = 10, height = 9, dpi = 300)
