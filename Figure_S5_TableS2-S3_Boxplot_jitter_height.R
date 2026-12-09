# SUPPLEMENT: FIGURE S5 
# SUPPLEMENT: TABLE S2 + TABLE S3

# BOXPLOT WITH JITTER

# Data were pooled across three sampling quadrats
# To examine the cadaver's height differences 
# Between host group (hymenopteran and non-hymenopteran cadavers)
# Host group was treated as fixed effect (predictor)
# Quadrats as the random effect
# Cadaver's height treated as response variables


# PACKAGES --------------------------------------------------------------------
library(lme4) # glmm
library(emmeans) # pairwise comparison
library(dplyr)
library(ggplot2)
library(ggpubr)

# -----SET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# -----IMPORT DATA -------------------------------------------------------------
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


# statistical test 
# Testing differences between cadaver's height between two groups

# Fit generalized linear mixed-effect model
# Quadrat as a random effect
# assume Gamma distribution
h.glm <- glmer(Height.cm ~ Host.order + (1|Quadrat), 
               family = Gamma(link ="log"), 
               data = dis.compare)

# ----- SUPPLEMENT : TABLE S2 ------------------------------------------------------
summary(h.glm)


# ----- SUPPLEMENT : TABLE S3 ------------------------------------------------------
# Pairwise comparison
# Using Tukey's HSD post-hoc
h.glm.emm <- emmeans(h.glm, pairwise ~Host.order, type = "response", adjust = "Tukey")
summary(h.glm.emm)


# ----- HEIGHT ABOVE GROUND FOR HOST GROUPS ----------------------------------------

# FIGURE S5
# BOXPLOT
diff_height <- ggplot(dis.compare, aes(x = Host.order, y = Height.cm)) +
  geom_boxplot(width = 0.3, outlier.shape = NA)+
  geom_jitter(width = 0.1, alpha = 0.5) +
  labs(x = "Host group", y = "Cadaver's height above ground (cm)") +
  scale_y_continuous(limits = c(0, 250),
                     breaks = seq(0, 250, by = 50)) +
  theme_pubr(border = T) +
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 18))

# adding multiplier 1.05, placing the label slightly above the boxplot
dff_height2 <- diff_height + 
  annotate("text", x = 1, y = 190, label = "a", size = 6) + 
  annotate("text", x = 2, y = 250, label = "b", size = 6)

diff_height

ggsave("diff_height2.png", width = 20, height = 20, units = "cm", dpi = 300)



# ------ CODE END HERE -------------------------------------------------------------------------------------------------------------



