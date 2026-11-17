# IMPORT DATA
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(forcats) # reorder the host sequence in the chart


# GET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()

# IMPORT DATA -------------------------------------------------------------
dat_ori <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T)
colnames(dat_ori)
table(dat_ori$Host)

# clean the data
dat_update <- dat_ori %>% 
  select(Host, Host.order) %>% 
  filter(Host != "not epf", Host != "unknown") %>% 
  mutate(Host.group = ifelse(Host.order == "Hymenoptera", "Hymenoptera", "non-Hymenoptera"))

print(dat_update)

#-------------------------------------------------------------------------------------------------------
# Host order
hostOrder <- dat_update %>% 
  group_by(Host.order) %>% 
  count()

as.data.frame(hostOrder)


# Compute percentages
hostOrder$fraction = hostOrder$n / sum(hostOrder$n)


# round off the fraction to 3 decimal places
hostOrder <- hostOrder %>% 
  mutate(fraction = fraction*100) %>% 
  mutate(fraction = round(fraction, 1))

hostOrder

# Compute label (optional)
hostOrder$label <- paste0(hostOrder$Host.order, "\n", hostOrder$fraction)

#-----------------------------------------------------------------------------------------------------
# reorder host by decending percentage
hostOrder$Host.order <- fct_reorder(hostOrder$Host.order, hostOrder$fraction, .desc = TRUE)

# Create a boxplot first
bg <- ggplot(hostOrder, aes(x = "", y = fraction, fill = Host.order)) + 
  geom_bar(width = 1, stat = "identity", color = "white")

bg

# pie chart
pie <- bg + coord_polar(theta = "y", start = 0)


# create a blank theme
blank_theme <- theme_minimal()+
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )


pie2 <- pie +
  scale_fill_brewer(palette = "Set2") +
  blank_theme +
  labs(fill = "Host order")+
  theme(
    axis.text = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 22),
    legend.title = element_text(size = 24, face = "bold"))

pie2


ggsave("pie2.png", width = 30, height = 20, unit = "cm", dpi = 300)

#-------------------------------------------------------------------------------------------------------------------------------------


