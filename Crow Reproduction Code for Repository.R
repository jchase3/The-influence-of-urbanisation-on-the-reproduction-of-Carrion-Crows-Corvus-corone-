#load libraries
library(tidyverse) #for dplyr, tidyr, lubridate
library(lme4) #for (G)LM(M)s
library(ggplot2) #for plots
library(MASS) #for BoxCox transformations
library(performance) #for model goodness of fit tests
library(see) #dependency of "performance" (to visualize plots)
library(DHARMa) #for GLMM simulated residuals
library(car) #for Anovas
library(broom.mixed) #to export lme4 summary results
library(broom) #same as above, and to inspect outliers
library(lubridate) #to converts chr to dates and back
library(patchwork) #to combine plots into one big figure


#load dataframe - v5, updated 9/5/26, sorted by year and then nest low to high, deleted loc and central columns
repro_data <- read.csv("_____/Summary Reproduction Data.csv", 
                       fileEncoding="UTF-8-BOM", header = T, stringsAsFactors = F)


#function to add summary results to dataframe for export (incl bootstrap 95% CI)
tidy_coef <- function(model, model_name) {
  #calculate bootstrap CI
  boot_ci <- confint(model,
                     method = "boot",
                     boot.type = "basic",
                     seed = 123,
                     nsim = 5000,
                     .progress = "txt") %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>% #rename 1st column "term"
    rename(conf.low = `2.5 %`,
           conf.high = `97.5 %`)
  #add summary results & bootstrap CI to dataframe
  tidy(model) %>%
    left_join(boot_ci, by = "term") %>% #match terms
    mutate(model = model_name) %>%
    relocate(model)
}

#function to add Anova results to dataframe for export
tidy_anova <- function(model, model_name) {
  tidy(car::Anova(model, type = 2)) %>%
    mutate(model = model_name) %>%
    relocate(model)
}
#-------------------------------------------------------------------------------
#---------------------------------DATA FRAMES-----------------------------------
#-------------------------------------------------------------------------------
#modify data frames to fit analysis
str(repro_data) #check dataframe structure

#change date columns from strings to dates to Julian dates
#currently written as dd/mm/yyyy string, change to yyyy-mm-dd date, then to Julian date
repro_data <- repro_data %>%
  mutate(Nest.Completion = lubridate::dmy(Nest.Completion)) %>%
  mutate(Nest.Completion = yday(Nest.Completion)) %>%
  mutate(Lay.Date = lubridate::dmy(Lay.Date)) %>%
  mutate(Lay.Date = yday(Lay.Date)) %>%
  mutate(Fledge.Date = lubridate::dmy(Fledge.Date)) %>%
  mutate(Fledge.Date = yday(Fledge.Date))

#change 7-day survival from string to number
repro_data <- repro_data %>%
  mutate(X7.day.survival = as.numeric(X7.day.survival))

#change fledge success to binary (0=N, 1=Y)
repro_data <- repro_data %>%
  mutate(Fledge.Success = case_when(
    Fledge.Success == "Y" ~ "1",
    Fledge.Success == "N" ~ "0" )) %>%
  mutate(Fledge.Success = as.numeric(Fledge.Success))

#make another dataframe excluding 2nd nesting attempts
#EXCEPT 2026 T9, keep 2nd instead of 1st b/c never laid eggs in 1st nest
repro_data_1st_attempt <- repro_data %>%
  filter(!row_number() %in% c(17, 27, 33, 37, 46, 53, 61))

#-------------------------------------------------------------------------------
#------------------------------------MODELS-------------------------------------
#-------------------------------------------------------------------------------
#General format/method:
#1. Fit (G)LMM (Reproductive variable ~ urbanization variables + (1|Year) + (1|Nest))
#2. Check model fit, adjust as needed
#     -"performance" tests for goodness of fit
#         -check_singularity
#             -->if detected, VarCorr()
#                --> remove term with near-zero variance
#         -check_normality (LMMs only)
#             --> if detected, visualize with plot(), keep if within confidence band
#                   or, if possible, try log transformation 
#         -check_heteroscedasticity (LMMs only)
#             --> if detected, try sqrt transformation 
#         -check_collinearity
#         -check_outliers, method = "mahalanobis"
#             --> locate outlier (e.g. row in model_1 with outlier case 2)
#                         model_data <- model.frame(model_1)
#                         model_data[2, ]
#             --> separate out if Mahalanobis distance greater than 20.515,
#         -check_overdispersion (GLMMs only)
#         -check_residuals (GLMMs only)
#     -"DHARMa" simulate residuals (GLMMs only)
#         --> if problem with quantiles, testQuantiles() 
#                                        (combined adjusted quantile test)
#3. Get summary of (G)LMM results
#4. Anova to test for significance
#5. Calculate bootstrap 95% confidence intervals


#END: Add summary and 95% CI to Summary_Results dataframe
#       & Anova results to Anova_Results dataframe


#check Pearson's correlation of urbanization variables
cor(repro_data[3:5], use = "pairwise.complete.obs")
#possibly moderate correlation between greenspace & HT (-0.484)
cor.test(repro_data$X50m.Human.Traffic, repro_data$X50m.Greenspace, method = "pearson")
# t = -4.2143, df = 58, p-value = 8.868e-05, cor=-0.4841772
#BUT all models tested individually with check_collinearity

#-------------------------------------------------------------------------------
###############Lay date model###############

#1. Model (50m)
lay_date_50m <- lmer(Lay.Date ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                     + (1|Year) + (1|Nest), data = repro_data_1st_attempt)

#2. Check fit
check_singularity(lay_date_50m) #good
check_normality(lay_date_50m) #good
check_heteroscedasticity(lay_date_50m) #heteroscedastic (p<0.001) -> sqrt transformation

lay_50m_sq <- lmer(sqrt(Lay.Date+1) ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                   + (1|Year) + (1|Nest), data = repro_data_1st_attempt)

#recheck fit
check_singularity(lay_50m_sq) #good
check_normality(lay_50m_sq) #good
check_heteroscedasticity(lay_50m_sq) #good
check_collinearity(lay_50m_sq) #good
check_outliers(lay_50m_sq, method = "mahalanobis") #good

#3. Summary
summary(lay_50m_sq) #46 obs, 23 nests, 3 year

#4. Anova
Anova(lay_50m_sq) #not sig
#(p=0.6647 for NDSI, 0.2053 for H Traffic, 0.5357 for Greenspace)

#5. CI
confint(lay_50m_sq, method = "boot", boot.type = "basic", 
        seed = 123, nsim = 5000, .progress = "txt")
#-------------------------------------------------------------------------------
###############Fledge date model###############

#1. Model (50m)
fledge_date_50m <- lmer(Fledge.Date ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                        + (1|Year) + (1|Nest), data = repro_data_1st_attempt)

#2. Check fit
check_singularity(fledge_date_50m) #singular
VarCorr(fledge_date_50m) #Year near-zero variance -> remove

fledge_date_50m <- lmer(Fledge.Date ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace 
                         + (1|Nest), data = repro_data_1st_attempt)

#recheck fit
check_singularity(fledge_date_50m) #good
check_normality(fledge_date_50m) #good
check_heteroscedasticity(fledge_date_50m) #good
check_collinearity(fledge_date_50m) #good
check_outliers(fledge_date_50m, method = "mahalanobis") #good

#3. Summary
summary(fledge_date_50m) #34 obs, 21 nests, (3 years)

#4. Anova
Anova(fledge_date_50m) #Human Traffic very significant
#(p=0.6339 for NDSI, 8.63e-05*** for H traffic, 0.7410 for greenspace)

#5. CI
confint(fledge_date_50m, method = "boot", boot.type = "basic", 
        seed = 123, nsim = 5000, .progress = "txt")

#-------------------------------------------------------------------------------
#moving from lmer to glmer - use DHARMA to plot simulated residuals
#-------------------------------------------------------------------------------
###############Number fledged model###############

#1. Model (50m)
num_fledged_50m <- glmer(Num.Fledged ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                         + (1|Year) + (1|Nest), data = repro_data, family="poisson")

#2. Check fit
check_singularity(num_fledged_50m) #singular
VarCorr(num_fledged_50m) #Year near zero variance -> remove

num_fledged_50m <- glmer(Num.Fledged ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                         + (1|Nest), data = repro_data, family="poisson")

#recheck fit
check_singularity(num_fledged_50m) #good
check_overdispersion(num_fledged_50m) #good
check_residuals(num_fledged_50m) #good
check_collinearity(num_fledged_50m) #good
check_outliers(num_fledged_50m, method = "mahalanobis") #good
#DHARMa goodness of fit
simulationOutput <- simulateResiduals(fittedModel = num_fledged_50m, plot = F)
plot(simulationOutput) #good

#3. Summary
summary(num_fledged_50m) #60 obs, 30 nests

#4. Anova
Anova(num_fledged_50m) #not significant
#(p=0.5282 for NDSI, 0.1730 for H traffic, 0.1394 for Greenspace)

#5. CI
confint(num_fledged_50m, method = "boot", boot.type = "basic", 
        seed = 123, nsim = 5000, .progress = "txt")
#-------------------------------------------------------------------------------
###############Lay-to-fledge days model###############

#1. Model (50m)
lay_to_fledge_50m <- glmer(Lay.to.Fledge.Days ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                           + (1|Year) + (1|Nest), data = repro_data, family="poisson")
#2. Check fit
check_singularity(lay_to_fledge_50m) #singular
VarCorr(lay_to_fledge_50m) #Nest near zero variance -> remove

lay_to_fledge_50m <- glmer(Lay.to.Fledge.Days ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                           + (1|Year), data = repro_data, family="poisson")

#recheck fit
check_singularity(lay_to_fledge_50m) #good
check_overdispersion(lay_to_fledge_50m) #good
check_residuals(lay_to_fledge_50m) #good
check_collinearity(lay_to_fledge_50m) #good
check_outliers(lay_to_fledge_50m, method = "mahalanobis") #good
#DHARMa goodness of fit
simulationOutput <- simulateResiduals(fittedModel = lay_to_fledge_50m, plot = F)
plot(simulationOutput) #good

#3. Summary
summary(lay_to_fledge_50m) #29 obs, 3 years

#4. Anova
Anova(lay_to_fledge_50m) #not significant
#(p=0.8856 for NDSI, 0.3770 for H traffic, 0.6253 for Greenspace)

#5. CI
confint(lay_to_fledge_50m, method = "boot", boot.type = "basic", 
        seed = 123, nsim = 5000, .progress = "txt")
#-------------------------------------------------------------------------------
###############30-day survival model###############
#only 2025 and 2026
#binary, on chick level (control for nest, year)

#make new dataframe with just 50m urb, num fledged, 30-day survival, 
#& fledge date (will need later)
thirty_day_chick_level_data <- repro_data %>%
  dplyr::select(Year, Nest, X50m.NDSI, X50m.Human.Traffic, 
                X50m.Greenspace, Num.Fledged, X30.day.survival, 
                Fledge.Date) %>%
  filter(!is.na(X30.day.survival))

#separate out to chick level binary survival
thirty_day_chick_level_data <- thirty_day_chick_level_data %>%
  rowwise() %>%
  mutate(
    Chick_survived = list(c(
      rep(1, X30.day.survival),
      rep(0, Num.Fledged - X30.day.survival)
    ))
  ) %>%
  unnest(Chick_survived) %>%
  ungroup() %>%
  dplyr::select(-Num.Fledged, -X30.day.survival) #remove unneeded columns

#1. Model
thirty_day_50m_chick <- glmer(Chick_survived ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                              + (1|Year) + (1|Nest), data = thirty_day_chick_level_data, family="binomial")

#model failed to converge -> scale predictors
thirty_day_50m_chick <- glmer(Chick_survived ~ scale(X50m.Human.Traffic) + scale(X50m.NDSI) + scale(X50m.Greenspace) 
                              + (1|Year) + (1|Nest), data = thirty_day_chick_level_data, family="binomial")

#2. Check fit
check_singularity(thirty_day_50m_chick) #singular
VarCorr(thirty_day_50m_chick) #Year near-zero variance -> remove

thirty_day_50m_chick <- glmer(Chick_survived ~ X50m.Human.Traffic + X50m.NDSI + X50m.Greenspace
                               + (1|Nest), data = thirty_day_chick_level_data, family="binomial")
#converged without scaling

#recheck fit
check_singularity(thirty_day_50m_chick) #good
check_overdispersion(thirty_day_50m_chick) #good
check_residuals(thirty_day_50m_chick) #good
check_collinearity(thirty_day_50m_chick) #good
check_outliers(thirty_day_50m_chick, method = "mahalanobis") #good
#DHARMa goodness of fit
simulationOutput <- simulateResiduals(fittedModel = thirty_day_50m_chick, plot = F)
plot(simulationOutput) #good

#3. Summary
summary(thirty_day_50m_chick) #36 obs, 18 nests (2 years)

#4. Anova
Anova(thirty_day_50m_chick) #not significant 
#(p=0.9600 for NDSI, 0.2885 for H traffic, 0.6173 for Greenspace)

#5. CI
confint(thirty_day_50m_chick, method = "boot", boot.type = "basic", 
        seed = 123, nsim = 5000, .progress = "txt")

#-------------------------------------------------------------------------------
#effect of fledge date on survival (for SI, not main model)

#1. Model
fledge_date_survival <- glmer(Chick_survived ~ Fledge.Date
                              + (1|Year) + (1|Nest), data = thirty_day_chick_level_data, family="binomial")

#2. Check fit
check_singularity(fledge_date_survival) #singular
VarCorr(fledge_date_survival) #Year near-zero variance -> remove

fledge_date_survival <- glmer(Chick_survived ~ Fledge.Date 
                              + (1|Nest), data = thirty_day_chick_level_data, family="binomial")


#large eigenvalue ratio -> scale
fledge_date_survival <- glmer(Chick_survived ~ scale(Fledge.Date)
                              + (1|Nest), data = thirty_day_chick_level_data, family="binomial")

#recheck fit
check_singularity(fledge_date_survival) #good
check_overdispersion(fledge_date_survival) #good
check_residuals(fledge_date_survival) #good
check_collinearity #n/a because only one fixed variable
check_outliers(fledge_date_survival, method = "mahalanobis") #good
#DHARMa goodness of fit
simulationOutput <- simulateResiduals(fittedModel = fledge_date_survival, plot = F)
plot(simulationOutput) #good

#3. Summary
summary(fledge_date_survival) #36 obs, 18 nests (2 years)

#4. Anova
Anova(fledge_date_survival) #not significant (p=0.164)

#5. CI
confint(fledge_date_survival, method = "boot", boot.type = "basic", 
        seed = 123, nsim = 5000, .progress = "txt")

#-------------------------------------------------------------------------------
#Results dataframes
#list of desired models
models <- list(
  lay_50m_sq = lay_50m_sq,
  fledge_date_50m = fledge_date_50m,
  num_fledged_50m = num_fledged_50m,
  lay_to_fledge_50m = lay_to_fledge_50m,
  thirty_day_50m_chick = thirty_day_50m_chick,
  fledge_date_survival = fledge_date_survival
)

#make dataframes
Summary_Results <- bind_rows(Map(tidy_coef, models, names(models)))
Anova_Results <- bind_rows(Map(tidy_anova, models, names(models)))

#export to csv
write.csv(Summary_Results,
          "____/Summary Results.csv", 
          row.names = FALSE)
write.csv(Anova_Results,
          "____/Anova Results.csv", 
          row.names = FALSE)
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
#-------------------------------------PLOTS-------------------------------------
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
#make individual plots
#------------------
#lay date
#------------------

lay_date_NDSI_plot <- ggplot(data=subset(repro_data_1st_attempt, !is.na(Lay.Date)), 
                             aes(x=X50m.NDSI, y=Lay.Date))+
  geom_point(size=0.8, alpha=0.5, color="#F87669")+
  theme(legend.position = "none")+
  labs(x="Proportion Biotic Noise\n(NDSI)",y="Lay Date")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=lm, se=TRUE, size=0.8, colour="#F87669", fill="#F87669", alpha=0.2,
              fullrange=TRUE)+ #extend lm to xlim
  #truncate axes so all NDSI plots match 
  xlim(min(repro_data$X50m.NDSI, na.rm=TRUE)-0.01, 
       max(repro_data$X50m.NDSI, na.rm=TRUE)+0.01) +
  scale_y_continuous(labels = function(d) format(as.Date(d, origin = "2000-12-31"), "%m-%d")) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


lay_date_HTraffic_plot <- 
  ggplot(data=subset(repro_data_1st_attempt, !is.na(Lay.Date)), 
         aes(x=X50m.Human.Traffic, y=Lay.Date))+
  geom_point(size=0.8, alpha=0.5, color="#00B8E7")+
  theme(legend.position = "none")+
  labs(x=expression("Humans per 10,000 m"*phantom()^{2}),y="Lay Date")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=lm, se=TRUE, 
              size=0.8, colour="#00B8E7", fill="#00B8E7", alpha=0.2)+
  coord_cartesian(ylim = c(min(repro_data_1st_attempt$Lay.Date, na.rm=TRUE), 
                           max(repro_data_1st_attempt$Lay.Date, na.rm=TRUE))) +
  scale_y_continuous(labels = function(d) format(as.Date(d, origin = "2000-12-31"), "%m-%d")) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


lay_date_greenspace_plot <- ggplot(data=subset(repro_data_1st_attempt, !is.na(Lay.Date)), 
                                   aes(x=X50m.Greenspace, y=Lay.Date))+
  geom_point(size=0.8, alpha=0.5, color="#00BE67")+
  theme(legend.position = "none")+
  labs(x="Proportion Greenspace",y="Lay Date")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=lm, se=TRUE, size=0.8, colour="#00BE67", fill="#00BE67", alpha=0.2)+
  coord_cartesian(xlim=c(min(repro_data$X50m.Greenspace, na.rm=TRUE)-0.01, 
                         max(repro_data$X50m.Greenspace, na.rm=TRUE)+0.01)) +
  scale_y_continuous(labels = function(d) format(as.Date(d, origin = "2000-12-31"), "%m-%d")) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


#------------------
#fledge date
#------------------

fledge_date_NDSI_plot <- ggplot(data=subset(repro_data_1st_attempt, !is.na(Fledge.Date)), 
                                aes(x=X50m.NDSI, y=Fledge.Date))+
  geom_point(size=0.8, alpha=0.5, color="#F87669")+
  theme(legend.position = "none")+
  labs(x="Proportion Biotic Noise\n(NDSI)",y="Fledge Date")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=lm, se=TRUE, size=0.8, colour="#F87669", fill="#F87669", alpha=0.2,
              fullrange=TRUE)+ #extend lm to xlim
  #truncate axes so all NDSI plots match 
  xlim(min(repro_data$X50m.NDSI, na.rm=TRUE)-0.01, 
       max(repro_data$X50m.NDSI, na.rm=TRUE)+0.01) +
  scale_y_continuous(labels = function(d) format(as.Date(d, origin = "2000-12-31"), "%m-%d")) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


fledge_date_HTraffic_plot <- ggplot(data=subset(repro_data_1st_attempt, !is.na(Fledge.Date)), 
                                    aes(x=X50m.Human.Traffic, y=Fledge.Date))+
  geom_point(size=0.8, alpha=0.5, color="#00B8E7")+
  theme(legend.position = "none")+
  labs(x=expression("Humans per 10,000 m"*phantom()^{2}), y="Fledge Date")+
  
  #add p-value label
  geom_label(aes(x = 5, y = 140,
                 label = "p < 0.001***"), #w/ outlier
             size = 3, color = "#00B8E7") +

  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=lm, se=TRUE, size=0.8, colour="#00B8E7", fill="#00B8E7", alpha=0.2)+
  coord_cartesian(ylim = c(min(repro_data_1st_attempt$Fledge.Date, na.rm=TRUE), 
                           max(repro_data_1st_attempt$Fledge.Date, na.rm=TRUE))) +
  scale_y_continuous(labels = function(d) format(as.Date(d, origin = "2000-12-31"), "%m-%d")) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


fledge_date_greenspace_plot <- ggplot(data=subset(repro_data_1st_attempt, !is.na(Fledge.Date)), 
                                      aes(x=X50m.Greenspace, y=Fledge.Date))+
  geom_point(size=0.8, alpha=0.5, color="#00BE67")+
  theme(legend.position = "none")+
  labs(x="Proportion Greenspace",y="Fledge Date")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=lm, se=TRUE, size=0.8, colour="#00BE67", fill="#00BE67", alpha=0.2)+
  coord_cartesian(xlim=c(min(repro_data$X50m.Greenspace, na.rm=TRUE)-0.01, 
                         max(repro_data$X50m.Greenspace, na.rm=TRUE)+0.01)) +
  scale_y_continuous(labels = function(d) format(as.Date(d, origin = "2000-12-31"), "%m-%d")) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))

#------------------
#lay-to-fledge
#------------------
LtoF_NDSI_plot <- ggplot(data=subset(repro_data, !is.na(Lay.to.Fledge.Days)), 
                         aes(x=X50m.NDSI, y=Lay.to.Fledge.Days))+
  geom_point(size=0.8, alpha=0.5, color="#F87669")+
  theme(legend.position = "none")+
  labs(x="Proportion Biotic Noise\n(NDSI)",y="Days from\nLay to Fledge")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#F87669", fill="#F87669", alpha=0.2,
              fullrange=TRUE)+ #extend lm to xlim
  #truncate axes so all NDSI plots match 
  xlim(min(repro_data$X50m.NDSI, na.rm=TRUE)-0.01, 
       max(repro_data$X50m.NDSI, na.rm=TRUE)+0.01) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


LtoF_HTraffic_plot <- ggplot(data=subset(repro_data, !is.na(Lay.to.Fledge.Days)), 
                             aes(x=X50m.Human.Traffic, y=Lay.to.Fledge.Days))+
  geom_point(size=0.8, alpha=0.5, color="#00B8E7")+
  theme(legend.position = "none")+
  labs(x=expression("Humans per 10,000 m"*phantom()^{2}),y="Days from\nLay to Fledge")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  #with outlier
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#00B8E7", fill="#00B8E7", alpha=0.2)+
  coord_cartesian(ylim = c(min(repro_data$Lay.to.Fledge.Days, na.rm=TRUE), 
                           max(repro_data$Lay.to.Fledge.Days, na.rm=TRUE))) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


LtoF_greenspace_plot <- ggplot(data=subset(repro_data, !is.na(Lay.to.Fledge.Days)), 
                               aes(x=X50m.Greenspace, y=Lay.to.Fledge.Days))+
  geom_point(size=0.8, alpha=0.5, color="#00BE67")+
  theme(legend.position = "none")+
  labs(x="Proportion Greenspace",y="Days from\nLay to Fledge")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#00BE67", fill="#00BE67", alpha=0.2)+
  coord_cartesian(xlim=c(min(repro_data$X50m.Greenspace, na.rm=TRUE)-0.01, 
                         max(repro_data$X50m.Greenspace, na.rm=TRUE)+0.01)) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


#------------------------
#number of chicks fledged
#------------------------

num_fledged_NDSI_plot <- ggplot(data=subset(repro_data, !is.na(Num.Fledged)), 
                                aes(x=X50m.NDSI, y=Num.Fledged))+
  geom_point(size=0.8, alpha=0.5, color="#F87669")+
  theme(legend.position = "none")+
  labs(x="Proportion Biotic Noise\n(NDSI)",y="Number of\nChicks Fledged")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#F87669", fill="#F87669", alpha=0.2)+
  #truncate plot without changing data
  coord_cartesian(xlim=c(min(repro_data$X50m.NDSI, na.rm=TRUE)-0.01,
                         max(repro_data$X50m.NDSI, na.rm=TRUE)+0.01),
                  expand = TRUE) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))

num_fledged_HTraffic_plot <- ggplot(data=subset(repro_data, !is.na(Num.Fledged)), 
                                    aes(x=X50m.Human.Traffic, y=Num.Fledged))+
  geom_point(size=0.8, alpha=0.5, color="#00B8E7")+
  theme(legend.position = "none")+
  labs(x=expression("Humans per 10,000 m"*phantom()^{2}),y="Number of\nChicks Fledged")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#00B8E7", fill="#00B8E7", alpha=0.2)+
  coord_cartesian(ylim = c(min(repro_data$Num.Fledged, na.rm=TRUE), 
                           max(repro_data$Num.Fledged, na.rm=TRUE))) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


num_fledged_greenspace_plot <- ggplot(data=subset(repro_data, !is.na(Num.Fledged)), 
                                      aes(x=X50m.Greenspace, y=Num.Fledged))+
  geom_point(size=0.8, alpha=0.5, color="#00BE67")+
  theme(legend.position = "none")+
  labs(x="Proportion Greenspace",y="Number of\nChicks Fledged")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#00BE67", fill="#00BE67", alpha=0.2)+
  coord_cartesian(xlim=c(min(repro_data$X50m.Greenspace, na.rm=TRUE)-0.01, 
                         max(repro_data$X50m.Greenspace, na.rm=TRUE)+0.01)) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


#------------------
#30-day survival
#------------------
thirty_day_survival_NDSI_plot <- ggplot(data=subset(thirty_day_chick_level_data, 
                                                    !is.na(Chick_survived)), 
                                        aes(x=X50m.NDSI, y=Chick_survived))+
  geom_point(size=0.8, alpha=0.5, color="#F87669")+
  theme(legend.position = "none")+
  labs(x="Proportion Biotic Noise\n(NDSI)",y="Chick Survived\n30 Days")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#F87669", fill="#F87669", alpha=0.2  ,
              fullrange=TRUE)+ #extend lm to xlim
  scale_y_continuous(
    breaks = c(0, 1),
    labels = c("1" = "Yes", "0" = "No")) +
  #truncate x-axis so all NDSI plots match 
  xlim(min(repro_data$X50m.NDSI, na.rm=TRUE)-0.01, 
       max(repro_data$X50m.NDSI, na.rm=TRUE)+0.01) +
  #truncate y-axis without changing data/model
  coord_cartesian(ylim = c(-0.01, 1.01)) + 
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


thirty_day_survival_HTraffic_plot <- ggplot(data=subset(thirty_day_chick_level_data, 
                                                        !is.na(Chick_survived)), 
                                            aes(x=X50m.Human.Traffic, y=Chick_survived))+
  geom_point(size=0.8, alpha=0.5, color="#00B8E7")+
  theme(legend.position = "none")+
  labs(x=expression("Humans per 10,000 m"*phantom()^{2}),y="Chick Survived\n30 Days")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#00B8E7", fill="#00B8E7", alpha=0.2)+
  scale_y_continuous(
    breaks = c(0, 1),
    labels = c("1" = "Yes", "0" = "No")) +  
  coord_cartesian(ylim = c(-0.01, 1.01)) + #truncate visual of y-axis without changing data/model
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))

thirty_day_survival_greenspace_plot <- ggplot(data=subset(thirty_day_chick_level_data, 
                                                          !is.na(Chick_survived)), 
                                              aes(x=X50m.Greenspace, y=Chick_survived))+
  geom_point(size=0.8, alpha=0.5, color="#00BE67")+
  theme(legend.position = "none")+
  labs(x="Proportion Greenspace",y="Chick Survived\n30 Days")+
  theme(plot.title = element_text(hjust = 0.5))+
  theme(legend.position="right")+
  scale_colour_discrete("Year")+
  geom_smooth(method=glm, se=TRUE, size=0.8, colour="#00BE67", fill="#00BE67", alpha=0.2)+
  scale_y_continuous(
    breaks = c(0, 1),
    labels = c("1" = "Yes", "0" = "No")) +
  #truncate visual axes without changing data/models
  coord_cartesian(ylim = c(-0.01, 1.01), 
                  xlim=c(min(repro_data$X50m.Greenspace, na.rm=TRUE)-0.01, 
                         max(repro_data$X50m.Greenspace, na.rm=TRUE)+0.01)) +
  theme(panel.background = element_rect(fill='white'), axis.line = element_line(colour="black"))+
  theme(text = element_text(size=12,colour="black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour="black"))+
  theme(axis.text=element_text(size=10,colour="black"))


#-----------------------------------
#combined figure
#-----------------------------------

#add labels to plots, rename for combination into big figure
pA1 <- lay_date_HTraffic_plot + labs(tag = "A.1")
pA2 <- lay_date_NDSI_plot + labs(tag = "A.2")
pA3 <- lay_date_greenspace_plot + labs(tag = "A.3")
pB1 <- fledge_date_HTraffic_plot + labs(tag = "B.1")
pB2 <- fledge_date_NDSI_plot + labs(tag = "B.2")
pB3 <- fledge_date_greenspace_plot + labs(tag = "B.3")
pC1 <- LtoF_HTraffic_plot + labs(tag = "C.1")
pC2 <- LtoF_NDSI_plot + labs(tag = "C.2")
pC3 <- LtoF_greenspace_plot + labs(tag = "C.3")
pD1 <- num_fledged_HTraffic_plot + labs(tag = "D.1")
pD2 <- num_fledged_NDSI_plot + labs(tag = "D.2")
pD3 <- num_fledged_greenspace_plot + labs(tag = "D.3")
pE1 <- thirty_day_survival_HTraffic_plot + labs(tag = "E.1")
pE2 <- thirty_day_survival_NDSI_plot + labs(tag = "E.2")
pE3 <- thirty_day_survival_greenspace_plot + labs(tag = "E.3")

#combine
allplots <- 
  pA1 + pA2 + pA3 + #row 1: lay date 
  pB1 + pB2 + pB3 + #row 2: fledge date
  pC1 + pC2 + pC3 + #row 3: lay-to-fledge
  pD1 + pD2 + pD3 + #row 4: number fledged
  pE1 + pE2 + pE3 + #row 5: 30-day survival
  plot_layout(ncol = 3) + #col 1: human traffic, col 2: NDSI, col 3: greenspace
  plot_layout(axis_titles = "collect")


#save as png
ggsave(file.path("_____/Combined Plots.png"), 
       plot = allplots, width = 20, height = 22, units = "cm")


#-------------------------------------------------------------------------------
#summary statistics for each variable
summary(repro_data_noT19$X50m.Human.Traffic, na.rm=TRUE)
sd(repro_data_noT19$X50m.Human.Traffic, na.rm=TRUE)
summary(repro_data_noT19$X50m.NDSI, na.rm=TRUE)
sd(repro_data_noT19$X50m.NDSI, na.rm=TRUE)
summary(repro_data_noT19$X50m.Greenspace, na.rm=TRUE)
sd(repro_data_noT19$X50m.Greenspace, na.rm=TRUE)

summary(repro_data_noT19$Lay.Date, na.rm=TRUE)
sd(repro_data_noT19$Lay.Date, na.rm=TRUE)
summary(repro_data_noT19$Fledge.Date, na.rm=TRUE)
sd(repro_data_noT19$Fledge.Date, na.rm=TRUE)
summary(repro_data_noT19$Lay.to.Fledge.Days, na.rm=TRUE)
sd(repro_data_noT19$Lay.to.Fledge.Days, na.rm=TRUE)
summary(repro_data_noT19$Num.Fledged, na.rm=TRUE)
sd(repro_data_noT19$Num.Fledged, na.rm=TRUE)
summary(thirty_day_chick_level_data_noT19$Chick_survived, na.rm=TRUE)
sd(thirty_day_chick_level_data_noT19$Chick_survived, na.rm=TRUE)

summary(repro_data$X50m.Human.Traffic, na.rm=TRUE)
sd(repro_data$X50m.Human.Traffic, na.rm=TRUE)
summary(repro_data$X50m.NDSI, na.rm=TRUE)
sd(repro_data$X50m.NDSI, na.rm=TRUE)
summary(repro_data$X50m.Greenspace, na.rm=TRUE)
sd(repro_data$X50m.Greenspace, na.rm=TRUE)

summary(repro_data$Lay.Date, na.rm=TRUE)
sd(repro_data$Lay.Date, na.rm=TRUE)
summary(repro_data$Fledge.Date, na.rm=TRUE)
sd(repro_data$Fledge.Date, na.rm=TRUE)
summary(repro_data$Lay.to.Fledge.Days, na.rm=TRUE)
sd(repro_data$Lay.to.Fledge.Days, na.rm=TRUE)
summary(repro_data$Num.Fledged, na.rm=TRUE)
sd(repro_data$Num.Fledged, na.rm=TRUE)
summary(thirty_day_chick_level_data$Chick_survived, na.rm=TRUE)
sd(thirty_day_chick_level_data$Chick_survived, na.rm=TRUE)

#-------------------------------------------------------------------------------
#success of 15-minute obs window

obs_dates <- read.csv("____/Observation Dates.csv", fileEncoding="UTF-8-BOM", header = T, stringsAsFactors = F)

#convert dates from chr to date object
#currently written as dd/mm/yyyy string, change to yyyy-mm-dd date
obs_dates <- obs_dates %>%
  mutate(Date = dmy(Date))

#remove duplicate rows (e.g. if have multiple adult behaviors in one day)
obs_dates <- obs_dates %>% distinct()

#try without nest-building phase and 2024 (didn't observe every day)
obs_dates <- obs_dates %>% 
  filter(Type!="Nest") %>%
  filter(Year != 2024)

#within year, percent of time where a nest has an obs 2 days in a row
consecutive_obs <- obs_dates %>%
  distinct(Year, Nest, Date) %>%
  group_by(Year, Nest) %>%
  arrange(Date) %>%
  mutate(
    next_day = lead(Date) == Date + 1
  ) %>%
  summarise(
    n_dates = n(),
    n_consecutive = sum(next_day, na.rm = TRUE),
    percent_consecutive = n_consecutive / (n_dates - 1) * 100,
    .groups = "drop"
  )

#remove if nest not used in repro_data analysis, does not have a fledge date
consecutive_obs_filtered <- consecutive_obs %>%
  semi_join(repro_data %>%
              filter(!is.na(Fledge.Date)),
            by = c("Year", "Nest"))

mean(consecutive_obs_filtered$percent_consecutive)
sd(consecutive_obs_filtered$percent_consecutive)
