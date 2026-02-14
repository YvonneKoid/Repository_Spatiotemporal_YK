

# PACKAGES ----------------------------------------------------------------
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpattern)
library(colorspace)
library(ggpubr)

# GET WORKING DIRECTORY ---------------------------------------------------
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


colnames(raw.long) # check the column names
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

# END HERE

#--------------------------------------------------------------------------------------------------------------
# save for PPT 
# bigger font size
#--------------------------------------------------------------------------------------------------------------
# PPT - USING FACET WRAP FUNCTION
#--------------------------------------------------------------------------------------------------------------
# plotting stacked bar chart
monitor.cumulative02 <- ggplot(final.d, aes(x = Day, y = Count, fill = Status)) +
  geom_col(position = "stack", alpha = 0.9, color ="white", linewidth = 0.1) +
  facet_wrap(~Host.order) +
  labs(x = "Survey time point (Day)", y = "Cumulative abundance of cadavers") +
  theme_test() +
  theme(panel.border = element_rect(colour = "black", fill = NA)) +
  theme(strip.text = element_blank(),
        axis.title = element_text(size = 24),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.title.y = element_text(margin = margin(r = 10)),
        axis.text.y = element_text(size = 22, colour = "black"),
        axis.text.x = element_text(size = 22, colour = "black"),
        legend.title = element_text(size = 24),
        legend.text = element_text(size = 22),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.margin = margin(b = 10)) +
  scale_fill_manual(values = c("darkgrey", "#ffa345", "#6497b1"),
                    labels = c("Disappear", "Appear", "Remain"))+
  scale_y_continuous(limits = c(0,250),
                     breaks = seq(0, 250, by =50),
                     expand = expansion(mult = c(0, 0.05)))

print(monitor.cumulative02)

# # Create a new data frame to hold the annotation
# 
data.anno <-data.frame(labelp = c("A) Hymenoptera", "B) non-Hymenoptera"),
                       Host.order = c("Hymenoptera", "Non-Hymenoptera"),
                       xp = c(1.6, 1.9),
                       yp = c(250, 250))

monitor.cumulative_PPT <- monitor.cumulative02 + geom_text(data = data.anno,
                                 size = 7,
                                 mapping = aes(x = xp, y = yp, label = labelp),
                                 inherit.aes = FALSE, # PREVENT USING THE AES FROM OUTPUT monitor.cumulative02
                                 hjust = 0.4)

monitor.cumulative_PPT

ggsave("monitor.cumulative_PPT.png", width = 30, height = 20, unit = "cm", dpi =300)


# END---------------------------------------------------------------------------------------------------------------

# PLOTTING OVERALL STACKED BAR CHART
#------------------------------------------------------------------------------------------------------------------------------------
# Load packages
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpattern)
library(colorspace) # for function diverging hcl()
library(ggpubr)


# example colors from color space (optional to run)
example("hcl.colors")
hcl_palettes(plot = TRUE)


# Import data set MonitorNew
d.raw <- read.csv("monitor_data.csv", as.is = FALSE, header = TRUE)
print(d.raw)

### check the number of records for each taxa group
table(d.raw$Host)

# select the variable of interest
d.selected <-  d.raw %>%
  select(ID, Host.order, Day1, Day7, Day14, Day30, Day90, Day270, Day298) %>% 
  filter(Host.order != "not epf", Host.order != "unknown")

str(d.selected)

summary(d.selected)

#------------------------------------------------------------------------------------------------------------
d.change <- d.selected # assign to new name

# Select variables of interest and transform them into long format
d.sorted <- d.change %>%
  pivot_longer(cols = c("Day1", "Day7", "Day14", "Day30", "Day90", "Day270", "Day298"),
               names_to = "Day", 
               values_to = "Presence")

print(d.sorted, n =2716)

table(d.sorted$Presence)
str(d.sorted)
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
