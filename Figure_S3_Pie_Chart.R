# SUPPLEMENTARY FIGURES: FIG.S3:
# Individual and percentage of total abundance of infected cadavers, categorized by host order. 
# PIE CHART

# IMPORT DATA
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(forcats) # reorder the host sequence in the chart


# GET WORKING DIRECTORY ----------------------------------------------------------------------------------------
proj.path <- getwd()

# IMPORT DATA ---------------------------------------------------------------------------------------------------
dat_ori <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T)
colnames(dat_ori)
table(dat_ori$Host)

# clean the data
dat_update <- dat_ori %>% 
  select(Host, Host.order) %>% 
  filter(Host != "not epf", Host != "unknown") %>% # remove rows where the samples that are not entomopathogen and/or the identity of hosts are unknown
  mutate(Host.group = ifelse(Host.order == "Hymenoptera", "Hymenoptera", "non-Hymenoptera"))

print(dat_update)

#-----------------------------------------------------------------------------------------------------------------
# Host order
hostOrder <- dat_update %>% 
  group_by(Host.order) %>% 
  count()

as.data.frame(hostOrder)


# main host orders
main_orders <- c("Hymenoptera", "Hemiptera", "Araneae")

# Calculate percentage and create labels
hostOrder1 <- hostOrder |>
  ungroup() |>
  mutate(
    percentage = n / sum(n) * 100,
    label = if_else(
      Host.order %in% main_orders,
      paste0(n, " (", sprintf("%.2f", percentage), "%)"), # if true
      "" # if false, label nothing
    )
  )

hostOrder1

# combine count percentage for other groups

others <- hostOrder1 |>
  filter(!Host.order %in% main_orders) |>
  summarise(
    n = sum(n),
    percentage = sum(percentage)
  ) |>
  mutate(
    label = paste0(n, " (", sprintf("%.2f", percentage), "%)")
  )

others$label


sum(hostOrder1$percentage) # ensure total percentage is 100
sum(hostOrder$n) # check the total number of individuals (cross check)


# set the order of slices and legend --------------------------------------

host_levels <- c("Hymenoptera", "Hemiptera", "Araneae",
  "Diptera", "Lepidoptera", "Blattodea", "Coleoptera")

hostOrder1 <-  hostOrder1 |> 
  ungroup() |> 
  mutate(Host.order = factor(Host.order, levels = host_levels)) |> 
  arrange(desc(Host.order)) |> 
  mutate(label_position = cumsum(n) - n / 2,
        label_radius = if_else(
            Host.order == "Araneae",
            1.23, # Move Araneae outward
            1.00)) # Position of the other labels

hostOrder1




# create pie chart --------------------------------------------------------

pie_1 <- ggplot(hostOrder1, aes(x = "", y = n, fill = Host.order)) +
  geom_col(width = 1) +
  
  # labels inside the three main slices (main orders)
  geom_text(aes(
    x = label_radius,
    y = label_position,
    label = label),
  size = 5) +
  
  coord_polar(theta = "y", start = 0, clip = "off") +
  scale_y_continuous(limits = c(0, sum(hostOrder1$n)),
                    expand = c(0, 0)) +
  
  scale_fill_brewer(palette = "Set2") +
  
  labs(fill = "Host order") + 
  theme_void() +
  theme(aspect.ratio = 1,
        legend.position = "bottom",
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16, face = "bold"),
        plot.margin = margin(30, 10, 10, 10)) +
  guides(fill = guide_legend(
    nrow = 2,
    byrow = FALSE,
    title.position = "left"))
  
pie_1



# add combined labels outside the four small slices -----------------------

pie_2 <- pie_1 +
  # Left side of bracket
  annotate(
    "segment",
    x = 1.51, xend = 1.60,
    y = 0, yend = 0,
    linewidth = 0.3) +
  
  # Top of bracket spanning all four small slices
  annotate(
    "segment",
    x = 1.60, xend = 1.60,
    y = 0, yend = others$n,
    linewidth = 0.3) +
  
  # Right side of bracket
  annotate(
    "segment",
    x = 1.51, xend = 1.60,
    y = others$n, yend = others$n,
    linewidth = 0.3
  ) +
  
  # Combined count and percentage above bracket
  annotate(
    "text",
    x = 1.74,
    y = others$n / 2,
    label = others$label,
    size = 5)
  
  
pie_2

# remove excess spaces
pie_final <- pie_2 + 
  theme(
    plot.margin = margin(-10, 0, 5, 0),
    legend.margin = margin(-50, 0, 0, 0),
    legend.box.spacing = grid::unit(0, "pt"),
    plot.background = element_rect(fill = "white", colour = NA))

pie_final


# save pie chart as png
ggsave("Figure_S3.png", 
       plot = pie_final, 
       width = 2400 , 
       height = 1800, 
       unit = "px", dpi = 300, bg = "white")
  
# code end here

