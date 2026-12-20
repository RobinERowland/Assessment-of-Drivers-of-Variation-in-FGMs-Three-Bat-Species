# TABLE 2 (sample sizes) AND TABLE S1 (mean fgm) FOR THE FIELD SAMPLES
library(marginaleffects)   
library(emmeans)            
library(ggh4x)         
library(ggtext)     
library(lme4)              
library(lmerTest)          
library(MuMIn)            
library(performance)       
library(DHARMa)           
library(patchwork)        

source("00 Load data.R")

# total number of bats of each species
fulltrial %>% count(Species) %>% print()

# subadults are one group, whatever their reproductive state.
# every other group is adults only
fulltrial <- fulltrial %>%
  mutate(Group = if_else(Age == "Subadult", "Subadult", Reproductive_state))

# number of bats (table 2), then mean and standard error of fgm in ng/g (table s1).
# NA = only one bat, so there is no standard error
tables <- fulltrial %>%
  group_by(Species, Sex, Group) %>%
  summarise(bats           = n(),
            mean_fgm       = round(mean(FGM), 2),
            standard_error = round(sd(FGM) / sqrt(n()), 2), .groups = "drop")

print(as.data.frame(tables))

#for BCI analyses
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

#emergence vs return analyses

# ---- 9. get the two groups of bats --------------------------------------------------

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


# ---- 10. table s3: number of bats, mean and standard error --------------------------------
cat("\n\n##### 2. table s3: number of bats, mean and standard error #####\n")

both %>%
  group_by(Species, Time) %>%
  summarise(bats           = n(),
            mean           = round(mean(log_FGM), 2),
            standard_error = round(sd(log_FGM) / sqrt(n()), 2), .groups = "drop") %>%
  as.data.frame() %>%
  print()


# ---- 11. table s3: mann-whitney u tests (W in the output is the U value) ----------------------
cat("\n\n##### 3. table s3: mann-whitney u tests (W in the output is the U value) #####\n")

myotis <- both %>% filter(Species == "Myotis macropus")
print(wilcox.test(log_FGM ~ Time, data = myotis, exact = TRUE))

orion <- both %>% filter(Species == "Scotorepens orion")
print(wilcox.test(log_FGM ~ Time, data = orion, exact = TRUE))

scsp <- both %>% filter(Species == "Scotorepens sp.")
print(wilcox.test(log_FGM ~ Time, data = scsp, exact = TRUE))

#mixed models 
# TABLES S7 AND S8: what explains fgm in each species? (mixed models)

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

#sample weight checks
# removes scotorepens sp. samples below 0.00425 g and myotis samples below 0.00625 g,
# then reruns the models from tables s4 to s8
# ---- 12. scotorepens sp. -------------------------------------------------------------
cat("\n\n##### 1. scotorepens sp. #####\n")

scsp <- fulltrial %>%
  filter(Species == "Scotorepens sp.") %>%
  filter(Sample_weight_g >= 0.00425)

# female reproductive state (table s4)
scsp_female <- scsp %>% filter(Sex == "Female")
print(anova(lm(log_FGM ~ Reproductive_state, data = scsp_female)))

# final mixed model (table s7)
print(anova(lmer(log_FGM ~ Repro_active + (1 | Roost), data = scsp)))


# ---- 13. myotis macropus -----------------------------------------------------------------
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
