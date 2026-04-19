# SUPPLEMENTARY FIGURE: FIG.S4
# HISTOGRAM: abundance of infected cadavers against minimum time on substrate (day)

# PACKAGES ----------------------------------------------------------------

library(dplyr)
library(tidyverse)
library(colorspace)
library(ggplot2)

# -----GET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# -----IMPORT DATASET ----------------------------------------------------------
# the "as.is" argument: listed out the data from data type class  
monitor.raw <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T, as.is = F)

summary(monitor.raw)

# PRESENCE FOR AT LEAST xx DAYS -------------------------------------------

# Select the variable of interest and clean the data
p.data <- monitor.raw %>% 
  filter(Host.order != "not epf", Host.order != "unknown") %>% # remove cells that contain unknown and not epf
  select(ID, Host.order, presence)

# Change the data type at column "presence" to numeric data type
p.data$presence <- as.numeric(as.character(p.data$presence))
str(p.data)

# Check the number of individuals in host
table(p.data$Host.order)

# Change the cells in the column Host.order: not ants to "Non-Hymenoptera
p.data2 <- p.data %>% 
  mutate(Host.order = ifelse(Host.order == "Hymenoptera", "Hymenoptera", "Non-Hymenoptera"))

print(p.data2)


# PLOTING HISTOGRAM -------------------------------------------------------

hist.days <- ggplot(p.data2, aes(x = presence, fill = Host.order)) +
  geom_histogram(bins = 30, color = "black") + 
  facet_wrap(~Host.order) +
  labs(x = "Minimum time on substrate (Day)", y = "Abundance of infected cadavers") +
  scale_y_continuous(limits = c(0,80),
                     expand = expansion(mult = c(0.0,0.05))) +
  scale_x_continuous(breaks = seq(0, 300, by = 50),
                     expand = expansion(mult = c(0.05, 0.05))) +
  scale_fill_manual(values = c("#6497b1", "#6497b1"),
                    labels = c("Hymenoptera", "Non-Hymenoptera")) +
  theme_test() +
  theme(axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        legend.position = "none", # remove the legend
        strip.text.x = element_blank(), # rmeove the Host.order label
        panel.spacing = unit(1, "lines")) # spacing between the panels

print(hist.days) # printing the histogram

# Create an additional data frame to hold the annotations
text.label <- data.frame(label = c("A) Hymenoptera", "B) non-Hymenoptera"),
                         Host.order = c("Hymenoptera", "Non-Hymenoptera"),
                         x = c(50, 70),
                         y = c(80, 80))

hist.days2 <- hist.days + geom_text(data = text.label,
                                    size = 5.5,
                                    mapping = aes(x = x, y = y, label = label),
                                    hjust = 0.5)

print(hist.days2) # final graph


# SAVING THE GRAPH AS PNG -------------------------------------------------

ggsave("hist.days2.png", height = 20, width = 25, unit ="cm", dpi = 300)

# CODE END HERE