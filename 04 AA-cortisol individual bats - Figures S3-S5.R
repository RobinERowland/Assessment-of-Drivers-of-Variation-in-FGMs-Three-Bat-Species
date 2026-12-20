# FIGURES OF INDIVIDUAL BATS
#
# one figure per species, one panel per bat: aa-cortisol over time after the first sample (time 0)

source("00 Load data.R")

# if a sample was run more than once, use its average
cortisol <- fgm %>%
  filter(Assay == "AA-Cortisol") %>%
  group_by(Species, Sex, BatID, SampleID) %>%
  summarise(FGM = mean(FGM), hours = mean(mins_since_first) / 60, .groups = "drop")


# ---- 1. myotis macropus ------------------------------------------------------------

myotis <- cortisol %>% filter(Species == "Myotis macropus")

myotis_plot <- ggplot(myotis, aes(x = hours, y = FGM, colour = Sex)) +
  geom_line(linewidth = line_width) +
  geom_point(size = point_size) +
  facet_wrap(~ BatID, scales = "free_y", ncol = 4) +       # one panel per bat, 4 columns
  scale_colour_manual(values = sex_cols) +
  scale_x_continuous(limits = c(0, 5.2), breaks = 0:5) +
  labs(x = "Time (hours)", y = "FGM concentration (ng/g)") +
  theme_classic(base_size = 12) +
  text_sizes +
  theme(legend.position = "bottom",
        panel.border = element_rect(colour = "black", fill = NA))

print(myotis_plot)
# ggsave("Individual bats - Myotis.png", myotis_plot, width = 10, height = 8, dpi = 300)


# ---- 2. scotorepens orion -------------------------------------------------------------

orion <- cortisol %>% filter(Species == "Scotorepens orion")

orion_plot <- ggplot(orion, aes(x = hours, y = FGM, colour = Sex)) +
  geom_line(linewidth = line_width) +
  geom_point(size = point_size) +
  facet_wrap(~ BatID, scales = "free_y", ncol = 4) +       # 4 columns
  scale_colour_manual(values = sex_cols) +
  scale_x_continuous(limits = c(0, 5.2), breaks = 0:5) +
  labs(x = "Time (hours)", y = "FGM concentration (ng/g)") +
  theme_classic(base_size = 12) +
  text_sizes +
  theme(legend.position = "bottom",
        panel.border = element_rect(colour = "black", fill = NA))

print(orion_plot)
# ggsave("Individual bats - S. orion.png", orion_plot, width = 10, height = 8, dpi = 300)


# ---- 3. scotorepens sp. ------------------------------------------------------------------

scsp <- cortisol %>% filter(Species == "Scotorepens sp.")

scsp_plot <- ggplot(scsp, aes(x = hours, y = FGM, colour = Sex)) +
  geom_line(linewidth = line_width) +
  geom_point(size = point_size) +
  facet_wrap(~ BatID, scales = "free_y", ncol = 3) +       # 3 columns
  scale_colour_manual(values = sex_cols) +
  scale_x_continuous(limits = c(0, 5.2), breaks = 0:5) +
  labs(x = "Time (hours)", y = "FGM concentration (ng/g)") +
  theme_classic(base_size = 12) +
  text_sizes +
  theme(legend.position = "bottom",
        panel.border = element_rect(colour = "black", fill = NA))

print(scsp_plot)
# ggsave("Individual bats - Scotorepens sp.png", scsp_plot, width = 10, height = 8, dpi = 300)
