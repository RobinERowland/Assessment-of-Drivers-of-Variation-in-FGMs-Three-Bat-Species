# FGM IN THE ROOST SAMPLES: BODY CONDITION, SEX, AGE AND REPRODUCTIVE STATE
#
#   part 1 to 4: table s2 and figure 2. is fgm related to body condition or sex?
#   part 5:      do subadults and adults differ?
#   part 6 to 9: tables s4 to s6 and figure 4. does fgm differ between reproductive states?
#
#   summary() gives the estimates and standard errors. SexMale = males compared with females.
#             for reproductive state, each state is compared with the first state (the intercept)
#   drop1()   gives the F-value and p-value for body condition and for sex
#   anova()   gives the overall F-value and p-value
#   emmeans() gives the mean log fgm of each reproductive state

source("00 Load data.R")

library(marginaleffects)    # plot_predictions(), gets the fitted line from a model
library(emmeans)            # emmeans(), the mean of each reproductive state
library(ggh4x)              # facet_grid2(), lets every panel have its own x axis

# leave out pregnant and lactating females, because they weigh more
not_breeding <- fulltrial %>% filter(!Reproductive_state %in% c("Pregnant", "Lactating"))


# ---- 1. myotis macropus ------------------------------------------------------------
cat("\n\n##### 1. myotis macropus #####\n")

myotis       <- not_breeding %>% filter(Species == "Myotis macropus")
myotis_model <- lm(log_FGM ~ BCI + Sex, data = myotis)

print(summary(myotis_model))
print(drop1(myotis_model, test = "F"))


# ---- 2. scotorepens orion -------------------------------------------------------------
cat("\n\n##### 2. scotorepens orion #####\n")

orion       <- not_breeding %>% filter(Species == "Scotorepens orion")
orion_model <- lm(log_FGM ~ BCI + Sex, data = orion)

print(summary(orion_model))
print(drop1(orion_model, test = "F"))


# ---- 3. scotorepens sp. ------------------------------------------------------------------
cat("\n\n##### 3. scotorepens sp. #####\n")

scsp       <- not_breeding %>% filter(Species == "Scotorepens sp.")
scsp_model <- lm(log_FGM ~ BCI + Sex, data = scsp)

print(summary(scsp_model))
print(drop1(scsp_model, test = "F"))


# ---- 4. figure 2 ------------------------------------------------------------------------------

# get the fitted line and 95% confidence interval from each model
myotis_line <- plot_predictions(myotis_model, condition = "BCI", draw = FALSE) %>%
  mutate(Species = "Myotis macropus")
orion_line  <- plot_predictions(orion_model,  condition = "BCI", draw = FALSE) %>%
  mutate(Species = "Scotorepens orion")
scsp_line   <- plot_predictions(scsp_model,   condition = "BCI", draw = FALSE) %>%
  mutate(Species = "Scotorepens sp.")

# put the three lines in one table
all_lines <- bind_rows(myotis_line, orion_line, scsp_line)

figure2 <- ggplot(not_breeding, aes(x = BCI, y = log_FGM, colour = Species, fill = Species)) +
  geom_point(alpha = 0.3, size = 1.8) +
  geom_ribbon(data = all_lines, aes(y = estimate, ymin = conf.low, ymax = conf.high),
              alpha = 0.3, colour = NA) +
  geom_line(data = all_lines, aes(y = estimate), linewidth = 1) +
  scale_colour_manual(values = species_cols) +
  scale_fill_manual(values = species_cols) +
  labs(x = "Body condition index", y = "Log FGM concentration (ng/g)") +
  theme_bw(base_size = 14) +
  text_sizes +
  theme(panel.grid = element_blank(), legend.text = element_text(face = "italic"))

print(figure2)
# ggsave("Figure 2.png", figure2, width = 10, height = 6, dpi = 300)


# ---- 5. subadults compared with non-reproductive adults -------------------------------------------
cat("\n\n##### 5. subadults compared with non-reproductive adults #####\n")
# scotorepens orion is left out because it has too few subadults

myotis_age <- fulltrial %>% filter(Species == "Myotis macropus", Repro_active == "Inactive")
print(anova(lm(log_FGM ~ Age, data = myotis_age)))

scsp_age <- fulltrial %>% filter(Species == "Scotorepens sp.", Repro_active == "Inactive")
print(anova(lm(log_FGM ~ Age, data = scsp_age)))



# ---- 6. table s4: scotorepens sp. females -------------------------------------------
cat("\n\n##### 6. table s4: scotorepens sp. females #####\n")

scsp_female <- fulltrial %>%
  filter(Species == "Scotorepens sp.", Sex == "Female") %>%
  mutate(Reproductive_state = factor(Reproductive_state,
                                     levels = c("Pregnant", "Lactating", "Post-lactating",
                                                "Teats regressed", "Teats undeveloped")))

scsp_female_model <- lm(log_FGM ~ Reproductive_state, data = scsp_female)
print(summary(scsp_female_model))
print(anova(scsp_female_model))
print(emmeans(scsp_female_model, ~ Reproductive_state))


# ---- 7. table s5: myotis macropus females ------------------------------------------------
cat("\n\n##### 7. table s5: myotis macropus females #####\n")

# no pregnant myotis were sampled, so lactating is the first state
myotis_female <- fulltrial %>%
  filter(Species == "Myotis macropus", Sex == "Female") %>%
  mutate(Reproductive_state = factor(Reproductive_state,
                                     levels = c("Lactating", "Post-lactating",
                                                "Teats regressed", "Teats undeveloped")))

myotis_female_model <- lm(log_FGM ~ Reproductive_state, data = myotis_female)
print(summary(myotis_female_model))
print(anova(myotis_female_model))
print(emmeans(myotis_female_model, ~ Reproductive_state))


# ---- 8. table s6: myotis macropus males ------------------------------------------------------
cat("\n\n##### 8. table s6: myotis macropus males #####\n")

myotis_male <- fulltrial %>%
  filter(Species == "Myotis macropus", Sex == "Male") %>%
  mutate(Reproductive_state = factor(Reproductive_state,
                                     levels = c("Testes not enlarged", "Testes enlarged", "Testes regressed")))

myotis_male_model <- lm(log_FGM ~ Reproductive_state, data = myotis_male)
print(summary(myotis_male_model))
print(anova(myotis_male_model))
print(emmeans(myotis_male_model, ~ Reproductive_state))


# ---- 9. figure 4 -----------------------------------------------------------------------------------

# scotorepens orion is left out. the levels set the order of the panels and boxes
repro_plot <- fulltrial %>%
  filter(Species != "Scotorepens orion") %>%
  mutate(Species_State = paste(Species, Reproductive_state),       # used for the colours
         Species = factor(Species, levels = c("Scotorepens sp.", "Myotis macropus")),
         Sex     = factor(Sex, levels = c("Male", "Female")),
         Reproductive_state = factor(Reproductive_state,
                                     levels = c("Testes not enlarged", "Testes enlarged", "Testes regressed",
                                                "Teats undeveloped", "Pregnant", "Lactating",
                                                "Post-lactating", "Teats regressed")))

# one colour for each box: oranges for scotorepens sp., greens for myotis
state_cols <- c("Scotorepens sp. Testes not enlarged" = "#EDA35E",
                "Scotorepens sp. Testes regressed"    = "#B35F17",
                "Scotorepens sp. Teats undeveloped"   = "#F2A65A",
                "Scotorepens sp. Pregnant"            = "#E08A33",
                "Scotorepens sp. Lactating"           = "#C46A1A",
                "Scotorepens sp. Post-lactating"      = "#8F4A0E",
                "Scotorepens sp. Teats regressed"     = "#5E3309",
                "Myotis macropus Testes not enlarged" = "#7CC2AB",
                "Myotis macropus Testes enlarged"     = "#5FBF9C",
                "Myotis macropus Testes regressed"    = "#1E6E56",
                "Myotis macropus Teats undeveloped"   = "#8ED1B8",
                "Myotis macropus Lactating"           = "#3FAE88",
                "Myotis macropus Post-lactating"      = "#25856A",
                "Myotis macropus Teats regressed"     = "#0E4A39")

figure4 <- ggplot(repro_plot, aes(x = Reproductive_state, y = log_FGM,
                                  colour = Species_State, fill = Species_State)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.7) +
  facet_grid2(Species ~ Sex, scales = "free_x", independent = "x") +
  scale_colour_manual(values = state_cols) +
  scale_fill_manual(values = state_cols) +
  scale_x_discrete(labels = c("Teats undeveloped"    = "Teats\nundeveloped",      # \n starts a new line
                              "Post-lactating"       = "Post-\nlactating",
                              "Teats regressed"      = "Teats\nregressed",
                              "Testes not enlarged"  = "Testes not\nenlarged",
                              "Testes enlarged"      = "Testes\nenlarged",
                              "Testes regressed"     = "Testes\nregressed")) +
  labs(x = "Reproductive state", y = "Log FGM concentration (ng/g)") +
  theme_bw(base_size = 13) +
  text_sizes +
  theme(legend.position = "none",
        panel.grid   = element_blank(),
        strip.text.x = element_text(face = "bold"),
        strip.text.y = element_text(face = "bold.italic"))

print(figure4)
# ggsave("Figure 4.png", figure4, width = 10, height = 10, dpi = 300)
