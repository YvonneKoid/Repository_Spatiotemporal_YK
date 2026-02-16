# SURVIVAL ANALYSIS WITH INTERVAL CENSORED DATA
# time-to-disappearance as the event 

# PACKAGES ----------------------------------------------------------------

library(survival) # survival analysis
library(survminer) # survival analysis
library(flexsurv) # for plotting extrapolated survival curves
library(MuMIn) # model selection
library(dplyr)
library(tidyverse)
library(colorspace)
library(ggplot2)
library(ggpubr)


# GET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# IMPORT DATA: "Monitorall.csv" -------------------------------------------
monitor.raw <- read.csv(file.path(proj.path, "monitor_survival.csv"), header = TRUE, as.is = FALSE)

summary(monitor.raw)

# Select variables of interest and clean the data (remove cells with "not epf" and "unknown")
# E_disappear = earliest possible time the cadaver disappear
# L_disappear = latest possible time the cadavers disappear
dis.clean <- monitor.raw %>% 
  filter(Host != "not epf", Host != "unknown") %>% 
  select(Quadrat, E_disappear, L_disappear, Host, Height.cm)

str(dis.clean) # check data type

# Covert data type
dis.clean$E_disappear <- as.numeric(as.character(dis.clean$E_disappear)) # convert to numeric 
dis.clean$L_disappear <- as.numeric(as.character(dis.clean$L_disappear)) # convert to numeric

# Change the cells in the column Host.order: not ants to "Non-Hymenoptera
# Create a new column named Host.order
dis.compare <- dis.clean %>% 
  mutate(Host.order = ifelse(
    Host == "ant", "Hymenoptera", "Non-Hymenoptera"))

print(dis.compare)


# CREATE A SURVIVAL OBJECT --------------------------------------------------

# Use surv function to create survival object
# This surv object will be used as RESPONSE VARIABLE in a model formula
surv.obj <- Surv(time = dis.compare$E_disappear, 
                 time2 = dis.compare$L_disappear, 
                 type = "interval2") # indicate interval-censored data; use Turnbull estimator

print(surv.obj) # a list (matrix) of survival range


# KAPLAN-MEIER-LIKE SURVIVAL CURVE : OBSERVED DATA ------------------------

# survfit function: fits and compute the survival estimates using Turnbull estimator (non-parametric)
# Host.group =  categorical predictor variable, height.cm  = continuous predictor variable 
# surv.obj = survival object as response

fit.a <- survfit(surv.obj ~ Host.order, data = dis.compare)

# OPTIONAL
# FOUND IN SUPPLEMENTRY: TABLE S2
# compute average survival time up to 298 day (time limit)
print(fit.a, print.rmean = TRUE, rmean = 298) # the last survey time point is day 298

# FOUND IN SUPPLEMENTARY: TABLE S1
# extract data summary used for plotting the KM-like survival curve
df.fitkm <- surv_summary(fit.a, data = dis.compare) # provide nice summary table (class = data frame)

print(df.fitkm)


# FITTING WEIBULL AFT MODEL: HOST GROUP AS PREDICTOR: -------------------------------------------------------------
# only use for plotting
# using flexsurv package
# flexsurvreg function account the interval censored
smooth.fit <- flexsurvreg(surv.obj ~ Host.order, data = dis.compare, dist = "weibull")

# EXTRAPOLATION: EXTRACT MEDIAN SURVIVAL TIME FROM THE MODEL -----------------------------

# median survival Hymenoptera (based on extrapolated curve)
summary(
  smooth.fit,
  newdata = data.frame(Host.order = "Hymenoptera"),
  type = "quantile",
  quantiles = 0.5)


# median survival for non-Hymenoptera (based on extrapolated curve)
summary(
  smooth.fit,
  newdata = data.frame(Host.order = "Non-Hymenoptera"),
  type = "quantile",
  quantiles = 0.5)

# this is important for plotting the smooth extrapolation curves
# EXTRACT SURVIVAL ESTIMATES FOR NON-HYMENOPTERA (700 days) ---------------
smooth.ant <-  summary(smooth.fit, 
                       newdata = data.frame(Host.order = "Hymenoptera"),
                       type = "survival",
                       t =seq(1,700, by =1)) # extract survival estimates up to 700 days

# covert the output to data frame
df.smooth.ant <- as.data.frame(smooth.ant[[1]])

# add a new column with data "Hymenoptera"
df.smooth.ant$Host.order <- "Hymenoptera"
print(df.smooth.ant)

# EXTRACT SURVIVAL ESTIMATES FOR NON-HYMENOPTERA (700 days) ---------------

smooth.nonant <- summary(smooth.fit, newdata = data.frame(Host.order = "Non-Hymenoptera"), 
                         type = "survival",
                         t = seq(1, 700, by = 1)) # extract survival estimates up to 700 days

# convert estimated data to data frame
df.smooth.nonant <- as.data.frame(smooth.nonant[[1]]) # subset from the list

# add new column with data "non-hymenoptera
df.smooth.nonant$Host.order <- "Non-Hymenoptera"
print(df.smooth.nonant)


# binding two data frame and this will be used for plotting
smooth.bind <- rbind(df.smooth.ant, df.smooth.nonant)

# this data will be ised for plotting 
print(smooth.bind) # combined both ant and non-ants


# PLOTTING SURVIVAL CURVES (KM + ESTIMATED WEIBULL) -----------------------

surv.plot.bind <- ggplot() +
  # KM-liked curve
  geom_step(data = df.fitkm, # FROM KP-M LIKE CURVES
            aes(x = time, y = surv, color = Host.order), 
            linewidth = 1.5, 
            direction = "hv") +
  # Weibull predicted curves
  geom_line(data = smooth.bind, # EXTRAPOLATED SMOOTH CURVES
            aes(x = time, y = est, color = Host.order), 
            linetype = "dotted",
            linewidth = 0.8) +
  geom_ribbon(data = smooth.bind, 
              aes(x = time, 
                  ymin = lcl, 
                  ymax = ucl, 
                  fill = Host.order), 
              alpha = 0.3) +
  labs(x = "Time (day)", y = "Survival probability", fill = "Host", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()



km.smooth.plot <- surv.plot.bind + theme(legend.position = c(0.85, 0.92),
                                         axis.title = element_text(size = 24),
                                         axis.text = element_text(size = 22),
                                         legend.text = element_text(size = 22),
                                         legend.title = element_text(size = 24),
                                         axis.title.x = element_text(margin = margin(t = 8)), # add space below the x-axis title
                                         axis.title.y = element_text(margin = margin(r = 8))) + # add space to the left of the y-axis title
  scale_y_continuous(limits = c(0, 1.0),
                     breaks = seq(0, 1.0, by = 0.2)) +
  scale_x_continuous(limits = c(0, 700), 
                     breaks = seq(0, 700, by = 100))

print(km.smooth.plot)



# PPT- save as single plot: SAME AS THE ABOVE GRPAH -----------------------
km.smooth.plot.PPT <- surv.plot.bind + theme(legend.position = c(0.85, 0.92),
                                             axis.title = element_text(size = 28),
                                             axis.text = element_text(size = 22),
                                             legend.text = element_text(size = 26),
                                             legend.title = element_text(size = 28),
                                             axis.title.x = element_text(margin = margin(t = 10)), # add space below the x-axis title
                                             axis.title.y = element_text(margin = margin(r = 10))) + # add space to the left of the y-axis title
  scale_y_continuous(limits = c(0, 1.0),
                     breaks = seq(0, 1.0, by = 0.2)) +
  scale_x_continuous(limits = c(0, 700), 
                     breaks = seq(0, 700, by = 100))

print(km.smooth.plot.PPT)


# OPTIONAL: SAVE AS SINGLE PLOT
ggsave("PPT_km.smooth.plot.png", km.smooth.plot.PPT,
       width = 30, 
       height = 20, 
       units = "cm", 
       dpi = 300)


# MODEL SELECTION ---------------------------------------------------------
# Fitting Weibull AFT

# Host.group =  categorical predictor variable, height.cm  = continuous predictor variable 
# surv.obj = survival object as response

options(na.action = na.fail)

# use function flexsurvreg
# fit full model with interaction term
inter1 <- flexsurvreg(surv.obj ~ Host.order*Height.cm, 
                      dist = "weibull", 
                      data = dis.compare)

# use dredge function check for best fitted model
dredge_full <- dredge(inter1)

# IMPORTANT
# the output is not very clear and therefore I extract each summary model

# it seems like model 4 and model 8 are equally important 
# extract model summary for each fitted model
# subset indicate the best model ranked bt AICc
model4<- get.models(dredge_full, subset = 1)[[1]]
flexsurv::tidy(model4)

model4$res # scale and shape parameters on natural scale
model4$res.t # scale and shape parameters transformed to log-scale

# survival time of non-Hymenoptera is 42.2% reduced compared to Hymenoptera
(1-exp(-0.548))*100

# hazard ratio of non-hymenoptera
# -(coefficient * shape parameter
exp(-(-0.548)*0.331)

# second best fitted model
model8 <- get.models(dredge_full, subset = 2)[[1]]
flexsurv::tidy(model8)


# for simplicity and interpretability
# model 4(without an interaction term) was choosen for plotting
# rewrite the formula
without_inter1 <- flexsurvreg(surv.obj ~ Host.order + Height.cm, 
                      dist = "weibull", 
                      data = dis.compare)



# PREDICT THE SURVIVAL TIME AT HEIGHT 50CM AND 100CM ----------------------

# create data frame, specify height at 50cm and 100cm
new_data_hymenoptera <- data.frame(Host.order = "Hymenoptera", 
                                   Height.cm = c(50,100, 150))

new_data_non_hymenoptera <- data.frame(Host.order = "Non-Hymenoptera", 
                                       Height.cm = c(50,100, 150))

# predict the survival time (day)
# type = response means get the survival time directly from covariates

# predict for Hymenoptera
predict_hymenoptera <- predict(without_inter1, 
                               newdata = new_data_hymenoptera, 
                               type = "response", 
                               se.fit = TRUE)
predict_hymenoptera

# predict for non-Hymenoptera
predict_non_hymenoptera <- predict(without_inter1, 
                                   newdata = new_data_non_hymenoptera, 
                                   type = "response",
                                   se.fit = TRUE)
predict_non_hymenoptera


# PREDICTION OF SURVIVAL TIME ACROSS HEIGHT -------------------------------

# NOTES: need to be aware that the predicted combination may include heights that NEVER OCCURRED in one host's groups actual data range
# may create unreliable/misleading results
# create a new data frame, with a sequence of height values within each host order

# prediction of the survival time at 50cm and 100cm height can also be done here

newdat2 <- dis.compare %>%
  group_by(Host.order) %>% 
  # get the min and max height for each host.order 
  summarise(minH = min(Height.cm), maxH = max(Height.cm)) %>% 
  rowwise() %>% # group the input by rows
  do(data.frame(
    Host.order = .$Host.order,
    Height.cm = seq(.$minH, .$maxH, length.out = 100) # each host group has 100 predicted height based on their observed height range
  )) %>%
  ungroup()

print(newdat2, n = 200)

# convert to data frame
as.data.frame(newdat2)

# predict the survival time and convert to data frame
pred_time <- predict(without_inter1, newdata = newdat2, type = "response", se.fit = TRUE)

as.data.frame(pred_time)

# rename the column name to pred_median
pred_time1 <- pred_time %>% 
  rename(pred_median_time = .pred_time, se = .std_error)


# -----CALCULATE FOR UPPER AND LOWER LIMIT -------------------------------------

alpha <- 0.05 # 95% confidence interval
z_value <- qnorm(1 - alpha / 2)  # Z value for 95% CI

# Calculate the upper and lower confidence intervals
lower_ci <- pred_time1$pred_median_time - z_value * pred_time1$se
upper_ci <- pred_time1$pred_median_time + z_value * pred_time1$se

# assign the ci to the data frame pred_time1
pred_time1$lower_ci <- lower_ci
pred_time1$upper_ci <- upper_ci

print(pred_time1)

# combine two data frame
pred_survival_df <- cbind(newdat2, pred_time1)

# final data frame with predicted survival time, height above ground for two host group
pred_survival_df


# -----PLOTTING PREDICTED SURVIVAL TIME AGAINST HEIGHT -------------------------

medianSurv_ci <- ggplot(
  data = pred_survival_df, # final data frame
  aes(x = Height.cm, 
      y = pred_median_time, 
      color = Host.order,
      fill = Host.order)) + # fill is needed for the ribbons (upper and lower limit)
  geom_ribbon(aes(ymin = lower_ci,
                  ymax = upper_ci),
              alpha = 0.3,
              linewidth = 0, 
              color = NA) +
  geom_line(linewidth = 1.5) + 
  labs(x = "Height above ground (cm)", y = "Predicted median survival time (day)", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()


medianSurv_ci2 <- medianSurv_ci + guides(fill = "none") + # remove ribbon legend
  theme(
    legend.position = c(0.85, 0.92),
    legend.text = element_text(size = 22),
    legend.title = element_text(size = 24),
    axis.title = element_text(size = 24),
    axis.text = element_text(size = 22),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10))) +
  scale_y_continuous(
    limits = c(0, 1000),
    breaks = seq(0, 1000, by = 100),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(
    limits = c(0, 250), 
    breaks = seq(0, 250, by = 50))


print(medianSurv_ci2)


# binding the graph with previous survival plot
bind.surv.plot_ci <- ggarrange(km.smooth.plot, medianSurv_ci2, 
                               nrow = 1, ncol = 2, 
                               labels = "AUTO", 
                               font.label = list(size = 24, face = "bold"))

ggsave("bind.surv.plot_ci.png", width = 60, height = 30, units = "cm", dpi = 300)

#------------------------------------------------------------------------------------------------------------------------------
# for PPT - SAVE SINGLE GRAPH - MEDIAN SURV TIME
ggsave("medianSurv_ci2_PPT.png",
       medianSurv_ci2,
       width = 30,
       height = 20,
       unit = "cm",
       dpi = 300)


# END HERE ----------------------------------------------------------------



#==============FOR SUPPLIMENTARY================================================
# -----SURVIVAL CURVE WITH INTERACTION TERM ------------------------------------

pred_inter_time <- predict(inter1, newdata = newdat2, type = "response")

as.data.frame(pred_inter_time)

newdat2

newdat3 <- as.data.frame(newdat2)

interaction_df <- cbind(newdat3, pred_inter_time)


# plot graph with interaction term
interSurv_plot <- ggplot(interaction_df, 
                  aes(x = Height.cm, 
                      y = .pred_time, 
                      color = Host.order)) +
  geom_line(linewidth = 1.5) +
  labs(x = "Height above ground (cm)", y = "Predicted median survival time (day)", color = "Host") +
  scale_color_manual(values = c("black", "#48aaad")) +
  theme_pubr()

interSurv_plot1 <- interSurv_plot + theme(
  legend.position = c(0.85, 0.92),
  legend.text = element_text(size = 22),
  legend.title = element_text(size = 24),
  axis.text = element_text(size = 22),
  axis.title = element_text(size = 24)) +
  scale_y_continuous(
    limits = c(0, 1300),
    breaks = seq(0, 1300, by = 100),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(
    limits = c(0, 250), 
    breaks = seq(0, 250, by = 50))

print(interSurv_plot1)

ggsave("interSurv_plot1.png", interSurv_plot1, width = 30, height = 20, unit = "cm", dpi = 300)

#===== CODE END HERE =======================================================================================





