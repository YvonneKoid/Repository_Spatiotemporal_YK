# Height above ground

# PACKAGES
library(lme4)
library(emmeans)
library(dplyr)

# -----SET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# -----IMPORT DATA: "Monitorall.csv" -------------------------------------------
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


#--------------------------------------------------------------------------------------------------------------------------
# HEIGHT ABOVE GROUND FOR HOST GROUPS
# visual compare the height.cm between two host group
#--------------------------------------------------------------------------------------------------------------------------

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


# statistical test 
# to see if there is any diff. of height between host group

h.glm <- glmer(Height.cm ~ Host.order + (1|Quadrat), 
               family = Gamma(link ="log"), 
               data = dis.compare)

summary(h.glm) 

h.glm.emm <- emmeans(h.glm, pairwise ~Host.order, type = "response", adjust = "Tukey")
summary(h.glm.emm)


#---------------------------------------------------------------------------------------------------------
# NEED TO CHECK THE VARIABILITY OF THE HEIGHT DATA ACROSS QUADRATS
# use ANOVA ANALYSIS
#----------------------------------------------------------------------------------------------------------

# ANT AND NON-ANT
p.all<- ggboxplot(data = dis.compare, x = "Quadrat", y ="Height.cm", width = 0.3) + 
  stat_summary(fun = mean, geom = "point", color = "blue") +
  labs(x = "", y = "Height above ground (cm)") +
  theme_pubr() +
  theme(axis.title = element_text(size = 26),
        axis.text = element_text(size = 24))

# ANT 
height.ant.df <- dis.compare %>% 
  filter(Host.order == "Hymenoptera")

p.ant <- ggboxplot(data = height.ant.df, x = "Quadrat", y = "Height.cm", width = 0.3) +
  stat_summary(fun = mean, geom="point", color ="blue") +
  labs(x = "", y = "Height above ground (cm)") +
  theme_pubr() +
  theme(axis.title = element_text(size = 26),
        axis.text = element_text(size = 24))

# NON-ANT
height.nonant.df <- dis.compare %>% 
  filter(Host.order == "Non-Hymenoptera")

p.nonant <- ggboxplot(data = height.nonant.df, x = "Quadrat", y = "Height.cm", width = 0.3) +
  stat_summary(fun = mean, geom = "point", color = "blue") +
  labs(x = "Quadrat", y = "Height above ground (cm)") +
  theme_pubr() +
  theme(axis.title = element_text(size = 26),
        axis.text = element_text(size = 24))


p.combine <- ggarrange(p.all, p.ant, p.nonant, 
                       nrow = 3, ncol =1, 
                       labels = "AUTO", 
                       font.label = list(size = 24, face = "bold"))

ggsave("height_in_quadrats.png", p.combine, width = 30, height = 50, units = "cm", dpi = 300)

# END -------------------------------------------------------------------------------------------------------------
