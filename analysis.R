# Load packages
library(tidyverse)
library(ggplot2)
library(psych)
library(dplyr)
library(sjPlot)
library(corrplot)
library(ggpubr)
library(rstatix)
library(sjtable2df)
library(effectsize)
library(codaredistlm)
library(compositions)
library(fmsb)
library(readxl)
options("scipen"=999)

# Give me the index of the values that is significant 
data <- read_excel('data.xlsx')

# Create the correlation of the whole sample
tab_corr(data, p.numeric = TRUE, triangle = "lower", na.deletion = c("pairwise"))

## Analysis using ILRS 
colnames(data)[18] <- "CES_D"

# Refine dataset to only include required variables
cols_covar <- c("Participant_Number", "Age")
cols_outcome <- c("Cortisol_carlog")
cols_pred <- c("PSQI_4_Sleep_Duration_mins",
               "Average_Sedentary_Per_Day",
               "Average_Light_PA_Per_Day",
               "Average_MVPA_per_day")

cols_want <- c(cols_covar, cols_outcome, cols_pred)

cols_want[!(cols_want %in% colnames(data))]
actdata <- data[,cols_want]
as_tibble(actdata)

sbp4 = matrix(c( 1, -1, -1,-1, 
                 0, 1, -1, -1,
                 0, 0, 1, -1),
              ncol=4, byrow=TRUE)

psi4 = gsi.buildilrBase(t(sbp4)) 

# create the ilrs
ilrs = ilr(acomp(actdata[, (cols_pred)]), V=psi4)

colnames(ilrs) <- paste0("ilr", 1:3)

# Create new dataframe ilr_dat to use in analyses
ilr_dat <- cbind(actdata[, c(cols_outcome, cols_covar)], ilrs)

# Simplify presentation of polynomial time-use composition
# c_ <- with(ilr_dat, cbind(ilr1, ilr2, ilr3))

fit <- lm(Cortisol_carlog ~ Age + cbind(ilr1, ilr2, ilr3), dat = ilr_dat)

# car::Anova(model)
summary(fit)

# CODA analysis
df <- subset(data, data$Average_MVPA_per_day != 0 &
               data$Average_Light_PA_Per_Day != 0 &
               data$Average_Sedentary_Per_Day != 0 &
               data$PSQI_4_Sleep_Duration_mins != 0)

dfs <- df[c(3, 5, 8, 10, 14, 18:19)]
colnames(dfs)[6] <- "CES_D"

pred_df <- 
  predict_delta_comps(
    dataf = dfs,
    y = "FatMass",
    comps = c("PSQI_4_Sleep_Duration_mins",
              "Average_Sedentary_Per_Day",
              "Average_Light_PA_Per_Day",
              "Average_MVPA_per_day"), # x variables
    deltas = seq(-25, 25, by = 5) / (24 * 60),
    #comparisons = "one-v-one",
    comparisons = "prop-realloc", # one for remaining reallocation
    alpha = 0.05
  )

# Plot the pred_df
plot_delta_comp(
  pred_df, # provide the returned object from predict_delta_comps()
  # x-axis can be converted from proportion of composition to meaningful units
  comp_total = 24 * 60, # minutes available in the composition
  units_lab = "min" # just a label for plotting
)

# Create the line graphs 
ggplot(pred_df) +
  geom_vline(xintercept = 0, col = "grey60") +
  geom_hline(yintercept = 0, col = "grey60") +
  geom_line(aes(x = delta*24*60, y = delta_pred, col = `comp+`)) +
  geom_point(aes(x = delta*24*60, y = delta_pred, col = `comp+`), size = 1) +
  geom_ribbon(aes(x = delta*24*60, ymin = ci_lo, ymax = ci_up, fill = `comp+`), alpha = 0.1)+
  theme_classic()

# ---------------------- Beta estimates ---------------------------
colnames(dfs)[1:4] <- c("sedentary", "LPA", "MVPA", "sleep")
# Isometric log ratio set up
sbp4 = matrix(c( 1, -1, -1,-1, 
                 0, 1, -1, -1,
                 0, 0, 1, -1),
              ncol=4, byrow=TRUE)

colnames(sbp4)  <- c("sedentary", "LPA", "MVPA", "sleep")
rownames(sbp4) <- c("ilr1", "ilr2", "ilr3")
psi4  <-  gsi.buildilrBase(t(sbp4))

#make 5 lots of compositions, each time having a different component in first place… then 
#using the SBP from above, so that each component is considered relative to the 
#remaining components in the first ilr coordinate.
act.SB <- acomp(cbind(dfs$sedentary, dfs$LPA, dfs$MVPA, dfs$sleep))
ilr.SB <- ilr(act.SB, V=psi4)
act.LPA <- acomp(cbind(dfs$LPA, dfs$MVPA, dfs$sleep, dfs$sedentary))
ilr.LPA <- ilr(act.LPA, V=psi4)
act.MVPA <- acomp(cbind(dfs$MVPA, dfs$sleep, dfs$sedentary, dfs$LPA))
ilr.MVPA <- ilr(act.MVPA, V=psi4)
act.sleep <- acomp(cbind(dfs$sleep, dfs$sedentary, dfs$LPA, dfs$MVPA))
ilr.sleep <- ilr(act.sleep, V=psi4)

#What components might be driving the significance of the composition in the relationship with outcome? 
#Check out the second rows which is XX:remaining
#SB model
mod.SB=lm(FatMass~ilr.SB, data=dfs)  
summary(mod.SB) 
confint(mod.SB)

#LPA model
mod.LPA=lm(FatMass~ilr.LPA, data=dfs)
summary(mod.LPA)
confint(mod.LPA)

# MVPA model
mod.MVPA=lm(FatMass~ilr.MVPA, data=dfs)
summary(mod.MVPA)
confint(mod.MVPA)

# Sleep model
mod.sleep=lm(FatMass~ilr.sleep, data=dfs)
summary(mod.sleep)
confint(mod.sleep)
