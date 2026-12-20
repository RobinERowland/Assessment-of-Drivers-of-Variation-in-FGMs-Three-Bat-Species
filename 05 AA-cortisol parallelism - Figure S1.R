# FIGURE S1: parallelism of the aa-cortisol assay
#
# pooled samples (one pool for each species and sex) were diluted again and again.
# if their lines run parallel to the standards, the assay is measuring the same hormone

source("00 Load data.R")

# relative concentration = compared with the strongest dilution or standard, logged
curves <- read_csv("data/Parallelism data.csv", show_col_types = FALSE) %>%
  mutate(concentration = log10(Relative_concentration),
         binding       = Binding_percent)

# one label for each dilution, placed above its highest point
dilution_labels <- curves %>%
  filter(Species != "Standards") %>%
  group_by(Dilution, concentration) %>%
  summarise(binding = max(binding), .groups = "drop") %>%
  mutate(label = paste0("1:", Dilution))

figureS1 <- ggplot(curves, aes(x = concentration, y = binding, colour = Species, linetype = Sex)) +
  geom_line(linewidth = line_width) +
  geom_point(size = point_size) +
  geom_text(data = dilution_labels, aes(x = concentration, y = binding, label = label),
            inherit.aes = FALSE, vjust = -1) +
  scale_colour_manual(values = c(species_cols, "Standards" = "black")) +
  scale_linetype_manual(values = c("Female" = "solid", "Male" = "dashed", "Standards" = "solid"),
                        breaks = c("Female", "Male")) +
  scale_y_continuous(limits = c(0, 105)) +
  labs(x = "Relative cortisol concentration (log scale)", y = "Binding (%)",
       colour = NULL, linetype = NULL) +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2)) +   # species first, then sex
  theme_classic(base_size = 14) +
  text_sizes

print(figureS1)
# ggsave("Figure S1.png", figureS1, width = 10, height = 7, dpi = 300)
