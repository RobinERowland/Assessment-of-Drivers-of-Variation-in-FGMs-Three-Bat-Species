# TABLES S7 AND S8, FIGURE S6: what explains fgm in each species? (mixed models)
#
#   part A: scotorepens sp. (table s7)
#   part B: myotis macropus (table s8 and figure s6)
#
# how it works:
#   1. start with a model that has every variable
#   2. try removing each variable, one at a time, and compare the AICc values
#   3. remove the one that gives the lowest AICc (lower = better model)
#   4. repeat until removing anything makes the AICc higher. that is the final model
#
# update(scsp_full, . ~ . - Sex) means "the same model, but without Sex"
# a main effect cannot be tried while it is still part of an interaction

source("00 Load data.R")

library(lme4)              # lmer(), the mixed model
library(lmerTest)          # adds F-values and p-values to lmer()
library(MuMIn)             # AICc()
library(performance)       # r2()
library(DHARMa)            # residual checks
library(marginaleffects)   # plot_predictions(), gets the fitted lines from a model
library(patchwork)         # joins the four plots into one figure


# =====================================================================================
# PART A: SCOTOREPENS SP. (TABLE S7)
# =====================================================================================

# ---- A1. prepare the data ----------------------------------------------------------

scsp <- fulltrial %>% filter(Species == "Scotorepens sp.")

# log the counts and minutes (+ 1 because the log of 0 does not exist)
scsp <- scsp %>%
  mutate(log_flies = log(Bat_flies + 1),
         log_mites = log(Bat_mites + 1),
         log_age   = log(Sample_age_min + 1))

# scale the variables (mean = 0, sd = 1) so their estimates can be compared
scsp <- scsp %>%
  mutate(BodyCondition = as.numeric(scale(BCI)),
         Flies         = as.numeric(scale(log_flies)),
         Mites         = as.numeric(scale(log_mites)),
         SampleAge     = as.numeric(scale(log_age)))


# ---- A2. full model --------------------------------------------------------------------

# Repro_active:BodyCondition lets body condition have a different effect in active and
# inactive bats. there is no Repro_active:Mites because no active bats had mites.
# (1 | Roost) tells the model that bats from the same roost belong together.
# REML = FALSE is needed when comparing AICc
scsp_full <- lmer(log_FGM ~ Sex + Repro_active + BodyCondition + Flies + Mites + SampleAge +
                     Repro_active:BodyCondition + Repro_active:Flies + (1 | Roost),
                   data = scsp, REML = FALSE)


# ---- A3. remove one variable at a time -----------------------------------------------------

# step 1. lowest AICc: without SampleAge
cat("\nscotorepens sp. step 1 \n")
print(AICc(scsp_full,
           update(scsp_full, . ~ . - Sex),
           update(scsp_full, . ~ . - Mites),
           update(scsp_full, . ~ . - SampleAge),
           update(scsp_full, . ~ . - Repro_active:BodyCondition),
           update(scsp_full, . ~ . - Repro_active:Flies)))
scsp_model2 <- update(scsp_full, . ~ . - SampleAge)

# step 2. lowest AICc: without Repro_active:Flies
cat("\nscotorepens sp. step 2 \n")
print(AICc(scsp_model2,
           update(scsp_model2, . ~ . - Sex),
           update(scsp_model2, . ~ . - Mites),
           update(scsp_model2, . ~ . - Repro_active:BodyCondition),
           update(scsp_model2, . ~ . - Repro_active:Flies)))
scsp_model3 <- update(scsp_model2, . ~ . - Repro_active:Flies)

# step 3. lowest AICc: without Flies
cat("\nscotorepens sp. step 3 \n")
print(AICc(scsp_model3,
           update(scsp_model3, . ~ . - Sex),
           update(scsp_model3, . ~ . - Flies),
           update(scsp_model3, . ~ . - Mites),
           update(scsp_model3, . ~ . - Repro_active:BodyCondition)))
scsp_model4 <- update(scsp_model3, . ~ . - Flies)

# step 4. lowest AICc: without Mites
cat("\nscotorepens sp. step 4 \n")
print(AICc(scsp_model4,
           update(scsp_model4, . ~ . - Sex),
           update(scsp_model4, . ~ . - Mites),
           update(scsp_model4, . ~ . - Repro_active:BodyCondition)))
scsp_model5 <- update(scsp_model4, . ~ . - Mites)

# step 5. lowest AICc: without Sex
cat("\nscotorepens sp. step 5 \n")
print(AICc(scsp_model5,
           update(scsp_model5, . ~ . - Sex),
           update(scsp_model5, . ~ . - Repro_active:BodyCondition)))
scsp_model6 <- update(scsp_model5, . ~ . - Sex)

# step 6. lowest AICc: without Repro_active:BodyCondition
cat("\nscotorepens sp. step 6 \n")
print(AICc(scsp_model6,
           update(scsp_model6, . ~ . - Repro_active:BodyCondition)))
scsp_model7 <- update(scsp_model6, . ~ . - Repro_active:BodyCondition)

# step 7. lowest AICc: without BodyCondition
cat("\nscotorepens sp. step 7 \n")
print(AICc(scsp_model7,
           update(scsp_model7, . ~ . - Repro_active),
           update(scsp_model7, . ~ . - BodyCondition)))
scsp_model8 <- update(scsp_model7, . ~ . - BodyCondition)

# step 8. removing Repro_active makes the AICc higher, so stop. scsp_model8 is the final model
cat("\nscotorepens sp. step 8 \n")
print(AICc(scsp_model8,
           update(scsp_model8, . ~ . - Repro_active)))


# ---- A4. results for table s7 ----------------------------------------------------------------
cat("\n\n##### A4. results for table s7 #####\n")

# the AICc values above use REML = FALSE. the estimates use REML = TRUE

# initial model
scsp_full_results <- update(scsp_full, REML = TRUE)
print(summary(scsp_full_results))

# final model
scsp_final <- lmer(log_FGM ~ Repro_active + (1 | Roost), data = scsp, REML = TRUE)
print(summary(scsp_final))     # estimates, standard errors, roost variance
print(anova(scsp_final))       # F-value and p-value
print(r2(scsp_final))          # R2 (marginal = fixed effects only, conditional = with roost)


# ---- A5. check the residuals --------------------------------------------------------------------
cat("\n\n##### A5. check the residuals (see the Plots pane) #####\n")

# points should follow the line (left) and show no pattern (right)
plot(simulateResiduals(scsp_final, n = 1000, seed = 1))


# =====================================================================================
# PART B: MYOTIS MACROPUS (TABLE S8 AND FIGURE S6)
# =====================================================================================

# ---- B1. prepare the data ----------------------------------------------------------

myotis <- fulltrial %>% filter(Species == "Myotis macropus")

# log the counts and minutes (+ 1 because the log of 0 does not exist)
myotis <- myotis %>%
  mutate(log_flies = log(Bat_flies + 1),
         log_mites = log(Bat_mites + 1),
         log_age   = log(Sample_age_min + 1))

# scale the variables (mean = 0, sd = 1) so their estimates can be compared
myotis <- myotis %>%
  mutate(BodyCondition = as.numeric(scale(BCI)),
         Flies         = as.numeric(scale(log_flies)),
         Mites         = as.numeric(scale(log_mites)),
         SampleAge     = as.numeric(scale(log_age)))


# ---- B2. full model --------------------------------------------------------------------

# Repro_active:BodyCondition lets body condition have a different effect in active and
# inactive bats (the same for flies and mites).
# (1 | Roost) tells the model that bats from the same roost belong together.
# REML = FALSE is needed when comparing AICc
myotis_full <- lmer(log_FGM ~ Sex + Repro_active + BodyCondition + Flies + Mites + SampleAge +
                     Repro_active:BodyCondition + Repro_active:Flies + Repro_active:Mites +
                     (1 | Roost),
                   data = myotis, REML = FALSE)


# ---- B3. remove one variable at a time -----------------------------------------------------

# step 1. lowest AICc: without Repro_active:Flies
cat("\nmyotis step 1 \n")
print(AICc(myotis_full,
           update(myotis_full, . ~ . - Sex),
           update(myotis_full, . ~ . - SampleAge),
           update(myotis_full, . ~ . - Repro_active:BodyCondition),
           update(myotis_full, . ~ . - Repro_active:Flies),
           update(myotis_full, . ~ . - Repro_active:Mites)))
myotis_model2 <- update(myotis_full, . ~ . - Repro_active:Flies)

# step 2. lowest AICc: without Sex
cat("\nmyotis step 2 \n")
print(AICc(myotis_model2,
           update(myotis_model2, . ~ . - Sex),
           update(myotis_model2, . ~ . - Flies),
           update(myotis_model2, . ~ . - SampleAge),
           update(myotis_model2, . ~ . - Repro_active:BodyCondition),
           update(myotis_model2, . ~ . - Repro_active:Mites)))
myotis_model3 <- update(myotis_model2, . ~ . - Sex)

# step 3. removing anything else makes the AICc higher, so stop. myotis_model3 is the final model
cat("\nmyotis step 3 \n")
print(AICc(myotis_model3,
           update(myotis_model3, . ~ . - Flies),
           update(myotis_model3, . ~ . - SampleAge),
           update(myotis_model3, . ~ . - Repro_active:BodyCondition),
           update(myotis_model3, . ~ . - Repro_active:Mites)))


# ---- B4. results for table s8 ----------------------------------------------------------------
cat("\n\n##### B4. results for table s8 #####\n")

# the AICc values above use REML = FALSE. the estimates use REML = TRUE

# initial model
myotis_full_results <- update(myotis_full, REML = TRUE)
print(summary(myotis_full_results))

# final model
myotis_final <- lmer(log_FGM ~ Repro_active + BodyCondition + Flies + Mites + SampleAge +
                      Repro_active:BodyCondition + Repro_active:Mites + (1 | Roost),
                    data = myotis, REML = TRUE)
print(summary(myotis_final))     # estimates, standard errors, roost variance
print(anova(myotis_final))       # F-values and p-values
print(r2(myotis_final))          # R2 (marginal = fixed effects only, conditional = with roost)


# ---- B5. check the residuals --------------------------------------------------------------------
cat("\n\n##### B5. check the residuals (see the Plots pane) #####\n")

# points should follow the line (left) and show no pattern (right)
plot(simulateResiduals(myotis_final, n = 1000, seed = 1))


# ---- B6. figure s6: effects ---------------------------------------------------------------------------

# the figure has four plots, each made in two parts:
#   first:  get the model's fitted line for active and inactive bats. re.form = NA means
#           an average roost. the line is on the scaled variable, so it is changed back to
#           the original units: x sd, + mean, and then undo the log with exp() - 1
#   second: plot the bats as points, with the fitted lines on top

status_cols <- c("Inactive" = "grey55", "Active" = "#2E9E7E")


# a) body condition (this one was not logged, so there is no exp)
line_a <- plot_predictions(myotis_final, condition = c("BodyCondition", "Repro_active"),
                           re.form = NA, draw = FALSE)
line_a$BCI <- line_a$BodyCondition * sd(myotis$BCI) + mean(myotis$BCI)

plot_a <- ggplot(myotis, aes(x = BCI, y = log_FGM, colour = Repro_active, fill = Repro_active)) +
  geom_point(alpha = 0.4, size = 2) +
  geom_ribbon(data = line_a, aes(y = estimate, ymin = conf.low, ymax = conf.high), alpha = 0.2, colour = NA) +
  geom_line(data = line_a, aes(y = estimate), linewidth = line_width) +
  labs(x = "Body condition index (weight / forearm)")


# b) mites
line_b <- plot_predictions(myotis_final, condition = c("Mites", "Repro_active"),
                           re.form = NA, draw = FALSE)
line_b$Bat_mites <- exp(line_b$Mites * sd(myotis$log_mites) + mean(myotis$log_mites)) - 1

plot_b <- ggplot(myotis, aes(x = Bat_mites, y = log_FGM, colour = Repro_active, fill = Repro_active)) +
  geom_point(alpha = 0.4, size = 2) +
  geom_ribbon(data = line_b, aes(y = estimate, ymin = conf.low, ymax = conf.high), alpha = 0.2, colour = NA) +
  geom_line(data = line_b, aes(y = estimate), linewidth = line_width) +
  labs(x = "Number of mites")


# c) bat flies
line_c <- plot_predictions(myotis_final, condition = c("Flies", "Repro_active"),
                           re.form = NA, draw = FALSE)
line_c$Bat_flies <- exp(line_c$Flies * sd(myotis$log_flies) + mean(myotis$log_flies)) - 1

plot_c <- ggplot(myotis, aes(x = Bat_flies, y = log_FGM, colour = Repro_active, fill = Repro_active)) +
  geom_point(alpha = 0.4, size = 2) +
  geom_ribbon(data = line_c, aes(y = estimate, ymin = conf.low, ymax = conf.high), alpha = 0.2, colour = NA) +
  geom_line(data = line_c, aes(y = estimate), linewidth = line_width) +
  labs(x = "Number of bat flies")


# d) sample age
line_d <- plot_predictions(myotis_final, condition = c("SampleAge", "Repro_active"),
                           re.form = NA, draw = FALSE)
line_d$Sample_age_min <- exp(line_d$SampleAge * sd(myotis$log_age) + mean(myotis$log_age)) - 1

plot_d <- ggplot(myotis, aes(x = Sample_age_min, y = log_FGM, colour = Repro_active, fill = Repro_active)) +
  geom_point(alpha = 0.4, size = 2) +
  geom_ribbon(data = line_d, aes(y = estimate, ymin = conf.low, ymax = conf.high), alpha = 0.2, colour = NA) +
  geom_line(data = line_d, aes(y = estimate), linewidth = line_width) +
  labs(x = "Sample age (minutes)")


# join the four plots. the & applies the same style to all of them
effects_figure <- plot_a + plot_b + plot_c + plot_d +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  scale_colour_manual(values = status_cols) &
  scale_fill_manual(values = status_cols) &
  labs(y = "Log FGM concentration (ng/g)", colour = "Reproductive status", fill = "Reproductive status") &
  theme_bw(base_size = 12) &
  text_sizes &
  theme(panel.grid = element_blank(), legend.position = "bottom")

print(effects_figure)
# ggsave("Figure S6.png", effects_figure, width = 10, height = 8, dpi = 300)
