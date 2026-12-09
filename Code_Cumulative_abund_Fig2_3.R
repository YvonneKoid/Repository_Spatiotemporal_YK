# FIGURE 2

# Cadaver abundance per arthropod taxon across seven time points  
# figure of stacked bar chart
#------------------------------------------------------------------------------------------------------------------------------------
# Load packages
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpattern)
library(colorspace) # for function diverging hcl()
library(ggpubr)

# -----GET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# -----IMPORT DATASET ----------------------------------------------------------
# the "as.is" argument: listed out the data from data type class  
d.raw <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T, as.is = F)

summary(d.raw)
nrow(d.raw) # 425 observations

# check the number of records for each taxa group
table(d.raw$Host)

# record that is non-entomopathogenic fungus (not epf), will be excluded from all the analyses
# there are 8 records of non-epf samples
# total observation - non-epf samples
425 - 8 

# ABSTACT OF THE PAPER: 417 individuals were observed across 7 time points

# select the variable of interest
d.selected <-  d.raw %>%
  select(ID, Host.order, Day1, Day7, Day14, Day30, Day90, Day270, Day298) %>% 
  filter(Host.order != "not epf", Host.order != "unknown") # remove the unknown from analysis

summary(d.selected)

nrow(d.selected) # 388 =  total observation to be included in the analysis

#------------------------------------------------------------------------------------------------------------
d.change <- d.selected # assign to new name

# Select variables of interest and transform them into long format
d.sorted <- d.change %>%
  pivot_longer(cols = c("Day1", "Day7", "Day14", "Day30", "Day90", "Day270", "Day298"),
               names_to = "Day", 
               values_to = "Presence")


# the NA in the column Presence means an "empty slot" before the new, particular cadaver appear
# should excluded from the total observation
print(d.sorted, n =2716) # 2716 observations


table(d.sorted$Presence) # 1760, excluding the NA

sum(is.na(d.sorted$Presence)) # total NA

summary(d.sorted)

table(d.sorted$Host.order)

#------------------------------------------------------------------------------------------------------------------------------------
# Aggregate the data to calculate the relative abundance 
d.transformed1 <- d.sorted %>% 
  filter(!is.na(Presence)) %>%  # remove NA vlaues 
  mutate(Presence = as.numeric(as.character(Presence))) %>% 
  mutate(across(c(ID, Host.order), ~ as.character(.x))) %>%  # x indicate the column being transformed at the moment
  group_by(Day, Host.order) %>% 
  summarize(Count = sum(Presence, na.rm = TRUE), .groups = "drop") %>% 
  group_by(Day)

d.transformed1

# ------------------------------------------------------------------------------------------------------------------------------------
# Calculate number of individuals observed at each time point

total_count <- d.transformed1 %>% 
  group_by(Day) %>% 
  summarise(total_count = sum(Count), sd = sd(Count))

# calculate the number of individuals of Hemiptera at each time point
d.transformed1 %>% 
  filter(Host.order == "Hemiptera") %>% 
  group_by(Day) %>% 
  summarise(total_count_hemi = sum(Count))

#-------------------------------------------------------------------------------------------------------------------------------------
# PLOTTING STACKED BAR CHART: OVERALL

d.transformed1$Day <- factor(d.transformed1$Day, levels = c("Day1", "Day7", "Day14", "Day30", "Day90", "Day270", "Day298"))

seqcol <- diverging_hcl(n = 8, palette = "Green-Brown")

p.stacked <- ggplot(d.transformed1, aes(x = Day, y = Count, fill = Host.order, pattern = Host.order)) + 
  geom_bar(stat = "identity", color = "black", alpha = 0.7) +
  labs(x = "Survey time points (Days)", y = "Abundance of cadavers", fill = "Host order") +
  theme_pubr(border = TRUE) +
  scale_x_discrete(labels = c("1", "7", "14", "30", "90", "270", "298")) +
  scale_y_continuous(breaks = seq(0, 250, by = 50),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(legend.text = element_text(size = 18),
        legend.title = element_text(size = 20),
        legend.position = "top", 
        legend.direction = "horizontal") +
  theme(axis.title.x = element_text(size = 20, margin = margin(t = 8)), 
        axis.title.y = element_text(size = 20, margin = margin(r = 8)),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18))

stacked.monitor <- p.stacked + scale_fill_manual(values = seqcol)

print(stacked.monitor)

ggsave("stacked.monitor.png", width = 25, height = 20, unit = "cm", dpi = 300)


# END OF CODE FOR FIGURE 2


# ==============================================================================================================
# FIGURE 3
# Cumulative abundance of infected cadavers over the seven time points.
# figure of cumulative stacked bar chart separately for hymenoptera and non-hymenoptera

# PACKAGES ----------------------------------------------------------------------------------------------------
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpattern)
library(colorspace)
library(ggpubr)

# GET WORKING DIRECTORY ---------------------------------------------------------------------------------------
proj.path <- getwd()


# IMPORT DATA ---------------------------------------------------------
raw <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T)
colnames(raw)

# select variables of interest and remove cells with "not epf"
raw.clean <- raw %>% 
  select(ID, Host.order, x1, x7, x14, x30, x90, x270, x298) %>% 
  
  # remove cells that contain "not epf" and "unknown"
  filter(Host.order != "not epf", Host.order != "unknown") 

colnames(raw.clean)
str(raw.clean) # check data type

#------------------------------------------------------------------------------------------------------
# CONVERT DATA TYPE TO FACTOR LEVEL
# 0 = disappear, 1 = remain, 2 = appear, no = no event happen before the "appear"
raw.clean[, 3:9] <- lapply(raw.clean[,3:9], as.factor) 

str(raw.clean)

# convert to longer format
raw.long <- raw.clean %>% 
  pivot_longer(cols = c("x1", "x7", "x14", "x30", "x90", "x270", "x298"),
               names_to = "Day",
               values_to = "Status") %>% 
  filter(Status != "no") # remove cells that contain status = no

print(raw.long)

colnames(raw.long) # check the column names

# ABSTACT OF THE PAPER: This is the total observations across 7 time points
nrow(raw.long) # number of row

table(raw.long$Status)
table(raw.long$Host.order)

# change the non-ants taxa to non-hymenoptera
final.d <- raw.long %>% 
  mutate(Host.order = 
           ifelse(Host.order == "Hymenoptera", "Hymenoptera", "Non-Hymenoptera")) %>% 
  group_by(Day, Host.order, Status) %>% # group the Host.order and Status by Day 
  summarize(Count = n(), .groups = "drop") # then count the number of individuals based on the Day, Host.order and Status

print(final.d)
colnames(final.d)

final.d <- as.data.frame(final.d) # change to data frame format
class(final.d)

# re-order the sequence of the day and relabeled data for Day
final.d$Day <- factor(final.d$Day, 
                      levels = c("x1", "x7", "x14","x30", "x90", "x270", "x298"),
                      labels = c("1", "7", "14", "30", "90", "270", "298"))

# re-order the sequence of Status
final.d$Status <- factor(final.d$Status, 
                      levels = c("0", "2", "1")) # 0 = "disappear", 2 = "appear", 1 ="remain"

#--------------------------------------------------------------------------------------------------------------
# Hymenoptera  - count for category / status
final.d %>% 
  filter(Day == "298" & Host.order == "Hymenoptera")
  
# non-Hymenoptera  - count for category / status
final.d %>% 
  filter(Day == "298" & Host.order == "Non-Hymenoptera")



#---------------------------------------------------------------------------------------------------------------
# Hymenoptera
#---------------------------------------------------------------------------------------------------------------

# plotting the cumulative graph for Hymenoptera

ant.d <- final.d %>% 
  filter(Host.order == "Hymenoptera")

ant.stack <- ggplot(ant.d, aes(x = Day, y = Count, fill = Status)) +
  geom_col(position = "stack", alpha = 0.9, color ="white", linewidth = 0.2) +
  labs(x = "", y = "Cumulative abundance of cadavers") +
  theme_pubr(border = TRUE) + # turn off the default border
  theme(#axis.title.x = element_text(size = 20, margin = margin(t = 8)),
        axis.title.y = element_text(size = 20, margin = margin(r = 8)),
        axis.text.y = element_text(size = 18),
        axis.text.x = element_text(size = 18),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 20),
        legend.position = "none") +
        # legend.justification = c("center", "top"),
        # legend.direction = "horizontal") +
  scale_fill_manual(values = c("darkgrey", "#ffa345", "#6497b1"), 
                    labels = c("Disappear", "Appear", "Remain")) +
  scale_y_continuous(limits = c(0,250),
                     breaks = seq(0, 250, by =50),
                     expand = expansion(mult = c(0, 0.05)))

#---------------------------------------------------------------------------------------------------------------
# non-hymenoptera
#--------------------------------------------------------------------------------------------------------------

nonant.d <- final.d %>% 
  filter(Host.order == "Non-Hymenoptera")

nonant.stack <- ggplot(nonant.d, aes(x = Day, y = Count, fill = Status)) +
  geom_col(position = "stack", alpha = 0.9, color = "white", linewidth =0.2) +
  labs(x ="", y = "") +
  theme_pubr(border = TRUE) +  
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    #axis.title.x = element_text(size = 20, margin = margin(t = 8)),
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 18),
        axis.ticks.y = element_blank(),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 20),
        legend.position = "none") +
  scale_fill_manual(values = c("darkgrey", "#ffa345", "#6497b1"), 
                    labels = c("Disappear", "Appear", "Remain")) +
  scale_y_continuous(limits = c(0,250),
                     breaks = seq(0, 250, by =50),
                     expand = expansion(mult = c(0, 0.05)))




# arrange the graphs using ggarrange
monitor.cumulative <- ggarrange(ant.stack, nonant.stack, 
                                ncol = 2, 
                                common.legend = TRUE,
                                legend = "top",
                                labels = "AUTO",
                                font.label = list(size = 24, face = "bold"),
                                align = "hv") # make sure the size of the panels are the same
                                 
print(monitor.cumulative)

monitor.status <- annotate_figure(monitor.cumulative,
                                  bottom = text_grob("Survey time point (days)", # sharing the same x-axis title
                                  size = 20,
                                  vjust = -0.4))

print(monitor.status)

ggsave("monitor.status.png", width = 30, height = 20, unit = "cm", dpi = 300)


# END---------------------------------------------------------------------------------------------------------------
