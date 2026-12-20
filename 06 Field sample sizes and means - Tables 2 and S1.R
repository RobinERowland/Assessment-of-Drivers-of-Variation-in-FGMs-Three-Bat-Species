# TABLE 2 (sample sizes) AND TABLE S1 (mean fgm) FOR THE FIELD SAMPLES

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
