# DO THE RESULTS HOLD WITHOUT THE VERY SMALL FAECAL SAMPLES?
#
# removes scotorepens sp. samples below 0.00425 g and myotis samples below 0.00625 g,
# then reruns the models from tables s4 to s8

source("00 Load data.R")

library(lme4)        # lmer(), the mixed model
library(lmerTest)    # adds F-values and p-values to lmer()


# ---- 1. scotorepens sp. -------------------------------------------------------------
cat("\n\n##### 1. scotorepens sp. #####\n")

scsp <- fulltrial %>%
  filter(Species == "Scotorepens sp.") %>%
  filter(Sample_weight_g >= 0.00425)

# female reproductive state (table s4)
scsp_female <- scsp %>% filter(Sex == "Female")
print(anova(lm(log_FGM ~ Reproductive_state, data = scsp_female)))

# final mixed model (table s7)
print(anova(lmer(log_FGM ~ Repro_active + (1 | Roost), data = scsp)))


# ---- 2. myotis macropus -----------------------------------------------------------------
cat("\n\n##### 2. myotis macropus #####\n")

# log and scale the variables the same way as in script 11, then remove the small samples
myotis <- fulltrial %>%
  filter(Species == "Myotis macropus") %>%
  mutate(BodyCondition = as.numeric(scale(BCI)),
         Flies         = as.numeric(scale(log(Bat_flies + 1))),
         Mites         = as.numeric(scale(log(Bat_mites + 1))),
         SampleAge     = as.numeric(scale(log(Sample_age_min + 1)))) %>%
  filter(Sample_weight_g >= 0.00625)

# female reproductive state (table s5)
myotis_female <- myotis %>% filter(Sex == "Female")
print(anova(lm(log_FGM ~ Reproductive_state, data = myotis_female)))

# male reproductive state (table s6)
myotis_male <- myotis %>% filter(Sex == "Male")
print(anova(lm(log_FGM ~ Reproductive_state, data = myotis_male)))

# final mixed model (table s8)
myotis_model <- lmer(log_FGM ~ Repro_active + BodyCondition + Flies + Mites + SampleAge +
                       Repro_active:BodyCondition + Repro_active:Mites + (1 | Roost),
                     data = myotis)
print(anova(myotis_model))

# number of samples left
cat("scotorepens sp.:", nrow(scsp), "  myotis macropus:", nrow(myotis), "\n")
