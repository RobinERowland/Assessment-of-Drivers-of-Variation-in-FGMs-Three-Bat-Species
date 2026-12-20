# TABLE 4: does fold change depend on sex or body condition?
#
#   drop1() gives the F-value and p-value for sex and for body condition.
#   the first df in the table is 1, and the second is the residual df

source("00 Load data.R")

# BCI = body condition index of each bat (weight / forearm)
bat_info <- read_csv("data/Validation bat body condition.csv", show_col_types = FALSE)
bats     <- fold_4h %>% left_join(bat_info, by = "BatID")


# myotis macropus
myotis_model <- lm(fold_change ~ Sex + BCI, data = filter(bats, Species == "Myotis macropus"))
print(drop1(myotis_model, test = "F"))
print(df.residual(myotis_model))

# scotorepens orion
orion_model <- lm(fold_change ~ Sex + BCI, data = filter(bats, Species == "Scotorepens orion"))
print(drop1(orion_model, test = "F"))
print(df.residual(orion_model))

# scotorepens sp.
scsp_model <- lm(fold_change ~ Sex + BCI, data = filter(bats, Species == "Scotorepens sp."))
print(drop1(scsp_model, test = "F"))
print(df.residual(scsp_model))
