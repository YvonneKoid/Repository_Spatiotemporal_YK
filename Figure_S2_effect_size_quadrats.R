# SUPPLEMETARY FIGURES: FIG.S2

# BECAUSE THE SURVIVAL ANALYSIS (FLEXSURVREG FUNCTION) DOES NOT SUPPORT
# COMPARE THE DIFFERENCES OF EFFECT SIZES IN SEPERATE MODELS
# Weibull Accelerated Failure Time survival model fitted separately for each sampling quadrats

# We first started with data cleaning
# Then seperate the data based on quadrats (3 data sets, each from one quadrat)
# Each data set was then fitted into a model (Weibull AFT, host.group*height as predictor)


# PACKAGES ----------------------------------------------------------------

library(survival) # survival analysis
library(survminer) # survival analysis
library(flexsurv) # for plotting extrapolated survival curves
library(MuMIn) # model selection
library(dplyr)
library(tidyverse)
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


# Given that flexsurvreg function cannot support the random effect
# We fitted the model separately for each quadrat
# Examine the effect size for each quadrat


# EXTRACT DATA FROM EACH QUADRAT ------------------------------------------

# Split the data based on the data
quadrat_data <- split(dis.compare, dis.compare$Quadrat)

print(quadrat_data)

# Extratc the data from quadrat N
quadrat_N <- quadrat_data[[1]]

# Extract data from quadrat V
quadrat_V <- quadrat_data[[2]]

# Extract data from quadrat Y
quadrat_Y <- quadrat_data[[3]]


# CREATE A SURVIVAL OBJECT --------------------------------------------------
# QUADRAT N
surv_obj_N <- Surv(time = quadrat_N$E_disappear,
                   time2 = quadrat_N$L_disappear,
                   type = "interval2") # interval censored

# QUADRAT V
surv_obj_V <- Surv(time = quadrat_V$E_disappear,
                   time2 = quadrat_V$L_disappear,
                   type = "interval2") # interval censored

# QUADRAT Y
surv_obj_Y <- Surv(time = quadrat_Y$E_disappear,
                   time2 = quadrat_Y$L_disappear,
                   type = "interval2") # interval censored

# FITTED MODEL SEPERATELY FOR EACH QUADRAT --------------------------------

# fitting the model using flexsurvreg
fitted_N <- flexsurvreg(surv_obj_N ~ Host.order+ log(Height.cm), dist = "weibull", data = quadrat_N)

fitted_V <- flexsurvreg(surv_obj_V ~ Host.order+ log(Height.cm), dist = "weibull", data = quadrat_V)

fitted_Y <- flexsurvreg(surv_obj_Y ~ Host.order+ log(Height.cm), dist = "weibull", data = quadrat_Y)

print(fitted_N)
print(fitted_V)
print(fitted_Y)

#--------------------------------------------------------------------------
# Create a data frame for hazard ratios from each model
accelerated_rate <- data.frame(
  Quadrant = c("N", "V", "Y"),
  Host_order = c(exp(coef(fitted_N))["Host.orderNon-Hymenoptera"], 
                 exp(coef(fitted_V))["Host.orderNon-Hymenoptera"], 
                 exp(coef(fitted_Y))["Host.orderNon-Hymenoptera"]),
  Height_cm = c(exp(coef(fitted_N))["Height.cm"], 
                exp(coef(fitted_V))["Height.cm"], 
                exp(coef(fitted_Y))["Height.cm"])
)

# Plot the accelerated_rate
ggplot(accelerated_rate, aes(x = Quadrant, y = Host_order)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_point(aes(y = Height_cm), color = "blue", size = 3) +
  labs(title = "Comparison of Hazard Ratios for Host.order and Height.cm Across Quadrats")


#---------------------------------------------------------------------------
# VISUALIZATION
# First, generate predicted survival probabilities for each model (N, Y, V)


# ------- QUADRAT N --------------------------------------------------------------------------------

new_N <- quadrat_N %>%
  group_by(Host.order) %>% 
  # get the min and max height for each host.order 
  summarise(minH = min(Height.cm), maxH = max(Height.cm)) %>% 
  rowwise() %>% # group the input by rows
  do(data.frame(
    Host.order = .$Host.order,
    Height.cm = seq(.$minH, .$maxH, length.out = 100) # each host group has 100 predicted height based on their observed height range
  )) %>%
  ungroup()

print(new_N, n=200)

# convert to data frame
as.data.frame(new_N)

new_N_hymenoptera <- new_N %>% 
  filter(Host.order == "Hymenoptera")

new_N_nonhymenoptera <- new_N %>% 
  filter(Host.order == "Non-Hymenoptera")

# build prediction data frame separately
# IMPORTANT:best-fitted model uses log(Height.cm), so pass log-transformed values

# Hymenoptera (log scale for height)
new_N_log_hyme <- data.frame(
  Host.order = "Hymenoptera",
  Height.cm = new_N_hymenoptera$Height.cm,
  logHeight = log(new_N_hymenoptera$Height.cm) # log scale
)

# Non-Hymenoptera (log scale for height)
new_N_log_nonhyme <- data.frame(
  Host.order = "Non-Hymenoptera",
  Height.cm = new_N_nonhymenoptera$Height.cm,
  logHeight = log(new_N_nonhymenoptera$Height.cm) # log scale
)


# predict median survival for each group
# Hymenoptera
pred_N_hyme <- summary(fitted_N, 
                     newdata = new_N_log_hyme, 
                     type    = "quantile", 
                     quantiles = 0.5,     # median survival
                     tidy    = TRUE)

# Non-Hymenoptera
pred_N_nonhyme <- summary(fitted_N, 
                        newdata = new_N_log_nonhyme, 
                        type    = "quantile", 
                        quantiles = 0.5,     # median survival
                        tidy    = TRUE)


# add back the original height (cm) for x axis

pred_N_hyme$Height.cm <- new_N_log_hyme$Height.cm

pred_N_nonhyme$Height.cm <- new_N_log_nonhyme$Height.cm

print(pred_N_hyme)
print(pred_N_nonhyme)

# plot
median_N <- ggplot() +
  geom_line(data = pred_N_hyme,
            aes(x = Height.cm, 
                y = est, 
                colour = "Hymenoptera"), 
            linewidth = 1.5) + # fill is needed for the ribbons (upper and lower limit)
  # geom_ribbon(data = pred_N_hyme,
  #             aes(x = Height.cm, 
  #                 ymin = lcl, 
  #                 ymax = ucl, 
  #                 fill = "Hymenoptera"),
  #             alpha = 0.3, 
  #             linewidth = 0, 
  #             color = NA) +
  geom_line(data = pred_N_nonhyme,
            aes(x = Height.cm, 
                y = est, 
                colour = "Non-Hymenoptera"), 
            linewidth = 1.5) + 
  # geom_ribbon(data = pred_N_nonhyme,
  #             aes(x = Height.cm,
  #                 ymin = lcl, 
  #                 ymax = ucl, 
  #                 fill = "Non-Hymenoptera"),
  #             alpha = 0.3, 
  #             linewidth = 0, 
  #             color = NA) +
  labs(title = "Quadrat_N", x = "Height above ground (cm)", y = "Predicted median survival time (day)", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()

median_N2 <- median_N + guides(fill = "none") + # remove ribbon legend
  theme(
    title = element_text(size = 18),
    legend.position = c(0.85, 0.92),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10))) +
  scale_y_continuous(
    limits = c(0, 1005),
    breaks = seq(0, 1005, by = 100),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(
    limits = c(0, 250), 
    breaks = seq(0, 250, by = 50))

median_N2 # quadrat N


# -------- QUADRAT V --------------------------------------------------------------------------------------

new_V <- quadrat_V %>%
  group_by(Host.order) %>% 
  # get the min and max height for each host.order 
  summarise(minH = min(Height.cm), maxH = max(Height.cm)) %>% 
  rowwise() %>% # group the input by rows
  do(data.frame(
    Host.order = .$Host.order,
    Height.cm = seq(.$minH, .$maxH, length.out = 100) # each host group has 100 predicted height based on their observed height range
  )) %>%
  ungroup()

print(new_V, n=200)

# convert to data frame
as.data.frame(new_V)

new_V_hymenoptera <- new_V %>% 
  filter(Host.order == "Hymenoptera")

new_V_nonhymenoptera <- new_V %>% 
  filter(Host.order == "Non-Hymenoptera")

# build prediction data frame separately
# IMPORTANT:best-fitted model uses log(Height.cm), so pass log-transformed values

# Hymenoptera (log scale for height)
new_V_log_hyme <- data.frame(
  Host.order = "Hymenoptera",
  Height.cm = new_V_hymenoptera$Height.cm,
  logHeight = log(new_V_hymenoptera$Height.cm) # log scale
)

# Non-Hymenoptera (log scale for height)
new_V_log_nonhyme <- data.frame(
  Host.order = "Non-Hymenoptera",
  Height.cm = new_V_nonhymenoptera$Height.cm,
  logHeight = log(new_V_nonhymenoptera$Height.cm) # log scale
)


# predict median survival for each group
# Hymenoptera
pred_V_hyme <- summary(fitted_V, 
                       newdata = new_V_log_hyme, 
                       type    = "quantile", 
                       quantiles = 0.5,     # median survival
                       tidy    = TRUE)

# Non-Hymenoptera
pred_V_nonhyme <- summary(fitted_V, 
                          newdata = new_V_log_nonhyme, 
                          type    = "quantile", 
                          quantiles = 0.5,     # median survival
                          tidy    = TRUE)


# add back the original height (cm) for x axis

pred_V_hyme$Height.cm <- new_V_log_hyme$Height.cm

pred_V_nonhyme$Height.cm <- new_V_log_nonhyme$Height.cm

print(pred_V_hyme)
print(pred_V_nonhyme)

# PLOT GRAPH
median_V <- ggplot() +
  geom_line(data = pred_V_hyme,
            aes(x = Height.cm, 
                y = est, 
                colour = "Hymenoptera"), 
            linewidth = 1.5) + # fill is needed for the ribbons (upper and lower limit)
  # geom_ribbon(data = pred_V_hyme,
  #             aes(x = Height.cm, 
  #                 ymin = lcl, 
  #                 ymax = ucl, 
  #                 fill = "Hymenoptera"),
  #             alpha = 0.3, 
  #             linewidth = 0, 
  #             color = NA) +
  geom_line(data = pred_V_nonhyme,
            aes(x = Height.cm, 
                y = est, 
                colour = "Non-Hymenoptera"), 
            linewidth = 1.5) + 
  # geom_ribbon(data = pred_V_nonhyme,
  #             aes(x = Height.cm,
  #                 ymin = lcl, 
  #                 ymax = ucl, 
  #                 fill = "Non-Hymenoptera"),
  #             alpha = 0.3, 
  #             linewidth = 0, 
  #             color = NA) +
  labs(title = "Quadrat V", x = "Height above ground (cm)", y = "Predicted median survival time (day)", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()

median_V2 <- median_V + guides(fill = "none") + # remove ribbon legend
  theme(
    title = element_text(size = 18),
    legend.position = c(0.85, 0.92),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10))) +
  scale_y_continuous(
    limits = c(0, 1005),
    breaks = seq(0, 1005, by = 100),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(
    limits = c(0, 250), 
    breaks = seq(0, 250, by = 50))

median_V2 # quadrat V


# -------- Quadrat Y ---------------------------------------------------------------------------------------

new_Y <- quadrat_Y %>%
  group_by(Host.order) %>% 
  # get the min and max height for each host.order 
  summarise(minH = min(Height.cm), maxH = max(Height.cm)) %>% 
  rowwise() %>% # group the input by rows
  do(data.frame(
    Host.order = .$Host.order,
    Height.cm = seq(.$minH, .$maxH, length.out = 100) # each host group has 100 predicted height based on their observed height range
  )) %>%
  ungroup()

print(new_Y, n=200)

# convert to data frame
as.data.frame(new_Y)

# extract the each host group for quadrat Y
new_Y_hymenoptera <- new_Y %>% 
  filter(Host.order == "Hymenoptera")

new_Y_nonhymenoptera <- new_Y %>% 
  filter(Host.order == "Non-Hymenoptera")

# build prediction data frame separately
# IMPORTANT:best-fitted model uses log(Height.cm), so pass log-transformed values

# Hymenoptera (log scale for height)
new_Y_log_hyme <- data.frame(
  Host.order = "Hymenoptera",
  Height.cm = new_Y_hymenoptera$Height.cm,
  logHeight = log(new_Y_hymenoptera$Height.cm) # log scale
)

# Non-Hymenoptera (log scale for height)
new_Y_log_nonhyme <- data.frame(
  Host.order = "Non-Hymenoptera",
  Height.cm = new_Y_nonhymenoptera$Height.cm,
  logHeight = log(new_Y_nonhymenoptera$Height.cm) # log scale
)


# predict median survival for each group
# Hymenoptera
pred_Y_hyme <- summary(fitted_Y, 
                       newdata = new_Y_log_hyme, 
                       type    = "quantile", 
                       quantiles = 0.5,     # median survival
                       tidy    = TRUE)

# Non-Hymenoptera
pred_Y_nonhyme <- summary(fitted_Y, 
                          newdata = new_Y_log_nonhyme, 
                          type    = "quantile", 
                          quantiles = 0.5,     # median survival
                          tidy    = TRUE)


# add back the original height (cm) for x axis

pred_Y_hyme$Height.cm <- new_Y_log_hyme$Height.cm

pred_Y_nonhyme$Height.cm <- new_Y_log_nonhyme$Height.cm

print(pred_Y_hyme)
print(pred_Y_nonhyme)

# PLOT GRAPH
median_Y <- ggplot() +
  geom_line(data = pred_Y_hyme,
            aes(x = Height.cm, 
                y = est, 
                colour = "Hymenoptera"), 
            linewidth = 1.5) + # fill is needed for the ribbons (upper and lower limit)
  # geom_ribbon(data = pred_Y_hyme,
  #             aes(x = Height.cm, 
  #                 ymin = lcl, 
  #                 ymax = ucl, 
  #                 fill = "Hymenoptera"),
  #             alpha = 0.3, 
  #             linewidth = 0, 
  #             color = NA) +
  geom_line(data = pred_Y_nonhyme,
            aes(x = Height.cm, 
                y = est, 
                colour = "Non-Hymenoptera"), 
            linewidth = 1.5) + 
  # geom_ribbon(data = pred_Y_nonhyme,
  #             aes(x = Height.cm,
  #                 ymin = lcl, 
  #                 ymax = ucl, 
  #                 fill = "Non-Hymenoptera"),
  #             alpha = 0.3, 
  #             linewidth = 0, 
  #             color = NA) +
  labs(title = "Quadrat Y", x = "Height above ground (cm)", y = "Predicted median survival time (day)", color = "Host") +
  scale_color_manual(values = c("black", "#0077b6")) +
  scale_fill_manual(values = c("black", "#0077b6")) +
  theme_pubr()

median_Y2 <- median_Y + guides(fill = "none") + # remove ribbon legend
  theme(
    title = element_text(size = 18),
    legend.position = c(0.85, 0.92),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10))) +
  scale_y_continuous(
    limits = c(0, 1005),
    breaks = seq(0, 1005, by = 100),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(
    limits = c(0, 250), 
    breaks = seq(0, 250, by = 50))



# ====== COMBINE THREE GRAPHS =========================================================================


combined_effect_size <- ggarrange(median_N2, median_V2, median_Y2, ncol = 3, 
          common.legend = TRUE,
          labels = "AUTO",
          font.label = list(size = 22, face = "bold"),
          legend = "top", 
          align = "hv",
          heights = c(1,1,1))



combined_effect_size 
ggsave("combined_effect_size.png", width = 40, height = 20, units = "cm", dpi = 300)

# CODE END--------------------------------------------------------------------



