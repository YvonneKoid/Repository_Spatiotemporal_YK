# FIRGURE 4A & FIRGURE 4B ; 
# TABLE S4 - S7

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
library(styler) # for code formatting (for readability)


# GET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# IMPORT DATA -----------------------------------------------------------------
monitor.raw <- read.csv(file.path(proj.path, "monitor_data.csv"), header = TRUE, as.is = FALSE)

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


# KAPLAN-MEIER-LIKE SURVIVAL CURVE : OBSERVED DATA -----------------------------------------

# This step allows us to see the survival curves from raw/observed data
# Non-parametric with no assumption of distribution
# Host.group =  categorical predictor variable
# surv.obj = survival object as response

# Fit and compute the survival estimates using Turnbull's estimator
fit.a <- survfit(surv.obj ~ Host.order, data = dis.compare)

# --- OPTIONAL:FOUND IN SUPPLEMENTRY: TABLE S4 --------------------------------------------

# compute average survival time up to 298 day (time limit)
print(fit.a, print.rmean = TRUE, rmean = 298) # the last survey time point is day 298

# FOUND IN SUPPLEMENTARY: TABLE S1
# extract data summary used for plotting the KM-like survival curve
df.fitkm <- surv_summary(fit.a, data = dis.compare) # provide nice summary table (class = data frame)

print(df.fitkm)

# ============ DIAGNOSTIC FOR KM-CURVES ==========================================================================

# FITTING WEIBULL AFT MODEL: HOST GROUP AS PREDICTOR: -------------------------------------------------------------
# result only use for plotting and dianostic

# flexsurvreg function accounted the interval censored

smooth.fit <- flexsurvreg(surv.obj ~ Host.order, 
                          data = dis.compare, 
                          dist = "weibull") # Weilbull distribution

# EXTRAPOLATION: EXTRACT MEDIAN SURVIVAL TIME FROM THE MODEL -----------------------------

# this is important for plotting the smooth extrapolation curves
# EXTRACT SURVIVAL ESTIMATES FOR NON-HYMENOPTERA (700 days) ------------------------------
smooth.ant <-  summary(smooth.fit, 
                       newdata = data.frame(Host.order = "Hymenoptera"),
                       type = "survival",
                       t =seq(1,700, by =1)) # extract survival estimates up to 700 days

# covert the output to data frame
df.smooth.ant <- as.data.frame(smooth.ant[[1]])

# add a new column with data "Hymenoptera"
df.smooth.ant$Host.order <- "Hymenoptera"
print(df.smooth.ant)


# EXTRACT SURVIVAL ESTIMATES FOR NON-HYMENOPTERA (700 days) ------------------------------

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

#=====================================================================================================

# ---------------------------FIGURE 4A HERE-------------------------------------------------------------------

# PLOTTING SURVIVAL CURVES (KM + ESTIMATED WEIBULL) ---------------------------------------------------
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
  labs(x = "Time (day)", y = "Persistence probability", fill = "Host", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()



km.smooth.plot <- surv.plot.bind + theme(legend.position = c(0.80, 0.92),
                                         axis.title = element_text(size = 20),
                                         axis.text = element_text(size = 18),
                                         legend.text = element_text(size = 18),
                                         legend.title = element_text(size = 20),
                                         axis.title.x = element_text(margin = margin(t = 8)), # add space below the x-axis title
                                         axis.title.y = element_text(margin = margin(r = 8))) + # add space to the left of the y-axis title
  scale_y_continuous(limits = c(0, 1.0),
                     breaks = seq(0, 1.0, by = 0.2)) +
  scale_x_continuous(limits = c(0, 700), 
                     breaks = seq(0, 700, by = 100))

print(km.smooth.plot)

# ploting of KM + ESTIMATED WEIBULL ended here


# ============= MODEL SELECTION ========================================================================================================
# Fitting Weibull AFT: Host order*Height.cm

# Weibull model assumes linear relationship between 
# log(survival time) and covariates (or predictors)
# Height above ground (cm) does not show linear relationship

# solution: log-transformed the height

# Check which models fit better

# original height 
fit_inter_ori <- flexsurvreg(surv.obj ~ Host.order*Height.cm, 
                             dist = "weibull", 
                             data = dis.compare)
# spline with log(height)
library(splines)

fit_spline_log <- flexsurvreg(surv.obj ~ Host.order*ns(log(Height.cm), df = 3),
                              dist = "weibull", data = dis.compare)

# only log(height)
fit_inter_log <- flexsurvreg(surv.obj ~ Host.order*log(Height.cm), 
                             dist = "weibull", 
                             data = dis.compare)

AIC(fit_inter_ori, fit_spline_log, fit_inter_log)


# Host.group =  categorical predictor variable, 
# Height.cm  = continuous predictor variable 
# surv.obj = survival object as response

options(na.action = na.fail) # for dredge function

# use function flexsurvreg
# fit full model with interaction term
# log-transformed the height data
inter1 <- flexsurvreg(surv.obj ~ Host.order*log(Height.cm), 
                      dist = "weibull", 
                      data = dis.compare)

# use dredge function check for best fitted model
dredge_full <- dredge(inter1)


# ---- SUPPLEMENT TABLE S5: Model selection table ranked by AIC -----------------------
# Weibull AFT

print(dredge_full)

# IMPORTANT NOTE: the output is not very clear 
# SOLUTION: NEED TO EXTRACT THE RESULT FOR EACH FITTED MODEL (FROM DREDGE)

#----------------------------------------------------------------------------------------

# it seems like model 4 and model 8 are equally important 
# extract model summary for each fitted model
# subset indicate the best model ranked bt AICc

# model with an interaction term
model8 <- get.models(dredge_full, subset = 1)[[1]]
print(model8) # summary output
flexsurv::tidy(model8) # tidy result table with p-value

# second best fitted model; model without an interaction term
model4 <- get.models(dredge_full, subset = 2)[[1]]
print(model4)
flexsurv::tidy(model4) # tidy result table with p-value


# OTHER MODELS FROM DREDGE ------------------------------------------------

# third best fitted model; 
model2 <- get.models(dredge_full, subset = 3)[[1]]
print(model2)

# fourth best fitted model; 
model1 <- get.models(dredge_full, subset = 4)[[1]]
print(model1)

# fourth best fitted model; 
model3 <- get.models(dredge_full, subset = 5)[[1]]
print(model3)


# based on parsimonious rule
# model 4(without an interaction term) was chosen as the best fitting model


#==================== FITTING THE BEST FITTING MODEL =========================================
# re-fitted the model without an interaction term
without_inter1 <- flexsurvreg(surv.obj ~ Host.order + log(Height.cm), 
                      dist = "weibull", 
                      data = dis.compare)
print(without_inter1)

# ----SUPPLEMENT: TABLE S6 ---------------------------------------------------------------------
flexsurv::tidy(without_inter1) # this will be used to plot Figure 4B


# =================== CHECKING THE HAZARD ========================================================
# SUPPLEMENTARY FIGURE: FIG. S6

# Create a sequence of evenly spaced time points
t_seq <- seq(from = 1, to = 298, length.out = 100)

# Compute hazard 
# Hazard for specific covariates

haz_data_hyme <- summary(without_inter1, type = "hazard",
                         newdata = data.frame(
                           Host.order = "Hymenoptera",
                           Height.cm = mean(dis.compare$Height.cm)),
                         t = t_seq)


# convert to dataframe
haz_df_hyme <- as.data.frame(haz_data_hyme[[1]])  # [[1]] extracts the first (only) newdata row
head(haz_df_hyme)  # check column names first

haz_df_hyme$host <- rep("Hymenoptera", 100)


# non-hymenopteran

haz_data_nonhyme <- summary(without_inter1, type = "hazard",
                            newdata = data.frame(
                              Host.order = "Non-Hymenoptera",
                              Height.cm = mean(dis.compare$Height.cm)),
                            t = t_seq)

# convert to dataframe
haz_df_nonhyme <- as.data.frame(haz_data_nonhyme[[1]])  # [[1]] extracts the first (only) newdata row
head(haz_df_nonhyme)  # check column names first

haz_df_nonhyme$host <- rep("Non-Hymenoptera", 100)

haz_bind <- rbind(haz_df_hyme, haz_df_nonhyme)


# plot hazard curve
haz_p1 <- ggplot() +
  geom_line(data = haz_bind, aes(x = time, 
                y = est, 
                colour = host),
            linewidth = 1.2) +
  geom_ribbon(data = haz_bind, 
              aes(x = time, 
                  ymin = lcl, 
                  ymax = ucl, 
                  fill = host),
              alpha = 0.2) +
  labs(x = "Time points (days)",
       y = "Hazard of diappearance",
       fill = "Host", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()


haz_p2 <- haz_p1 + theme(legend.position = "top",
               axis.title = element_text(size = 22),
               axis.text = element_text(size = 18),
               legend.text = element_text(size = 18),
               legend.title = element_text(size = 22),
               axis.title.x = element_text(margin = margin(t = 8)), # add space below the x-axis title
               axis.title.y = element_text(margin = margin(r = 8))) + # add space to the left of the y-axis title
  scale_y_continuous(limits = c(0.000, 0.006),
                     breaks = seq(0.000, 0.006, by = 0.002)) +
  scale_x_continuous(limits = c(0, 300), 
                     breaks = seq(0, 300, by = 50)) +
  annotate("text", x = 200, 
           y = 0.0003, 
           label = "Mean height above ground = 40 cm",
           size = 6,
           color = "grey28")

# Supplement figure: fig s6
ggsave("hazard_disappearance.png", haz_p2, width = 25, height = 25, unit = "cm", dpi = 300)


#====================================================================================================================
# ----------------------- FIGURE 4B ---------------------------------------------------------------------------------

# PREDICT MEDIAN SURVIVAL TIME FOR HYMENOP AND NON-HYMENOP ----------------------------------------------------------

# control the mean log(Height) and form a new data frame (keeping constant)
newdat_hyme <- data.frame(Host.order = "Hymenoptera", # reference group
                          Height.cm = exp(3.5073)) # back-transformed mean log(Height)


newdat_nonhyme <- data.frame(Host.order = "Non-Hymenoptera", # comparison group
                             Height.cm = exp(3.5073))

#--------------------------------------------------------------------------------------------------------------------
# Calculate median survival time with 95% CI


# ----- SUPPLEMENT:TABLE S7 -----------------------------------------------------
# Hymenoptera
median_hymeno <- summary(without_inter1,
                         newdata = newdat_hyme,
                         type = "quantile",
                         q = 0.5, # 0.5 = median
                         ci = TRUE)

# Non-Hymenoptera
# the median survival time should be about 58% of that of Hymenoptera
median_nonhymeno <- summary(without_inter1,
                         newdata = newdat_nonhyme,
                         type = "quantile",
                         q = 0.5, # 0.5 = median
                         ci = TRUE)

#---------------------------------------------------------------------------------------------------------
# PREDICT THE SURVIVAL TIME - INCREASED OF HEIGHT FROM 20CM TO 100CM ---------------------------------------

# formula for 5-fold increase : log(100) - log(20) = log(5)
exp(0.1776 * log(5))

# 95% CI for the survival time (5 fold increase of height)

exp(0.0512 * log(5)) # lower limit
exp(0.3041 * log(5)) # upper limit


newdat_height <- data.frame(Host.order = c("Hymenoptera", "Hymenoptera", "Non-Hymenoptera", "Non-Hymenoptera"),
                            Height.cm = c(20, 100, 20, 100)) # height from 20cm to 100cm

#IMPPRTANT: predictor is log-transformed, so pass log(Height.cm)
newdat_height$logHeight <- log(newdat_height$Height.cm)

pred_surv_20100 <- summary(without_inter1, 
                newdata = newdat_height, 
                type    = "quantile", 
                quantiles = 0.5,     # median survival
                tidy    = TRUE)

print(pred_surv_20100) # prediction of survival time when height is at 20cm and 100cm


# ==============================================================================================================

# PREDICTION OF SURVIVAL TIME ACROSS HEIGHT -------------------------------

# NOTES: need to be aware that the predicted combination may include heights that NEVER OCCURRED in one host's groups actual data range
# may create unreliable/misleading results
# create a new data frame, with a sequence of height values within each host order

# CREATE A NEW DATA FRAME - WITH PREDICTION OF SURVIVAL TIME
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

#----------------------------------------------------------------------------------
# filter the Hymenoptera
newdat_hyme_height <- newdat2 %>% 
  filter(Host.order == "Hymenoptera")

# filter the non-Hymenoptera
newdat_nonhyme_height <- newdat2 %>% 
  filter(Host.order == "Non-Hymenoptera")


# build prediction data frame separately
# IMPORTANT:best-fitted model uses log(Height.cm), so pass log-transformed values

# Hymenoptera (log scale for height)
newdat_hyme_height1 <- data.frame(
  Host.order = "Hymenoptera",
  Height.cm = newdat_hyme_height$Height.cm,
  logHeight = log(newdat_hyme_height$Height.cm) # log scale
)

# Non-Hymenoptera (log scale for height)
newdat_nonhyme_height1 <- data.frame(
  Host.order = "Non-Hymenoptera",
  Height.cm = newdat_nonhyme_height$Height.cm,
  logHeight = log(newdat_nonhyme_height$Height.cm) # log scale
)


# predict median survival for each group
# Hymenoptera
pred_hyme <- summary(without_inter1, 
        newdata = newdat_hyme_height1, 
        type    = "quantile", 
        quantiles = 0.5,     # median survival
        tidy    = TRUE)

# Non-Hymenoptera
pred_nonhyme <- summary(without_inter1, 
                     newdata = newdat_nonhyme_height1, 
                     type    = "quantile", 
                     quantiles = 0.5,     # median survival
                     tidy    = TRUE)


# add back the original height (cm) for x axis

pred_hyme$Height.cm <- newdat_hyme_height1$Height.cm

pred_nonhyme$Height.cm <- newdat_nonhyme_height1$Height.cm

print(pred_hyme)
print(pred_nonhyme)


# plotting graph
median_survival_CI <- ggplot() +
  
  # Confidence interval
  geom_ribbon(data = pred_hyme, # CI interval for Hymenop
              aes(x = Height.cm, 
                  ymin = lcl, 
                  ymax = ucl, 
                  fill = "Hymenoptera"),
              alpha = 0.3, 
              linewidth = 0, 
              color = NA) +
  geom_ribbon(data = pred_nonhyme, # CI interval for Non-Hymenop
              aes(x = Height.cm,
                  ymin = lcl, 
                  ymax = ucl, 
                  fill = "Non-Hymenoptera"),
              alpha = 0.3, 
              linewidth = 0, 
              color = NA) +
  # Lines 
  geom_line(data = pred_hyme, # Hymenoptera
            aes(x = Height.cm, 
                y = est, 
                colour = "Hymenoptera"), 
            linewidth = 1.5) + # fill is needed for the ribbons (upper and lower limit)
  geom_line(data = pred_nonhyme, # Non-Hymenoptera
            aes(x = Height.cm, 
                y = est, 
                colour = "Non-Hymenoptera"), 
            linewidth = 1.5) + 
  # Legend
  labs(x = "Height above ground (cm)", y = "Predicted median persistence time (day)", color = "Host", fill = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()

median_survival_CI2 <- median_survival_CI + 
  theme(
    legend.position = c(0.80, 0.92),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10))) +
  scale_y_continuous(
    limits = c(0, 900),
    breaks = seq(0, 900, by = 100),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(
    limits = c(0, 250), 
    breaks = seq(0, 250, by = 50))


print(median_survival_CI2)


# PREDICT SURVIVAL ------------------------------------------------------------------------------

# binding the graph with previous survival plot
combined_km_pred <- ggarrange(km.smooth.plot, median_survival_CI2, 
                               nrow = 1, ncol = 2, 
                               labels = "AUTO", 
                               font.label = list(size = 24, face = "bold"))


# FIGURE 4A AND 4B

ggsave(filename = "combined_km_pred_updated3.png", combined_km_pred, width = 40, height = 20, units = "cm", dpi = 300)
# ggsave("combined_km_pred.png", width = 60, height = 30, units = "cm", dpi = 300)

#===== CODE END HERE =======================================================================================





