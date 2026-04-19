# SPATIOTEMPORAL DISTRIBUTION: HYMENOPTERA
# To assess whether the newly appeared Hymenop. cadavers occur closer to the existing ones
# involve time points (temporal scale)

# FIGURE 6A, 6C

# -----PACKAGES ----------------------------------------------------------------

library(spatstat.geom) # sub-package from spatstat - for nearest neighbour distance
library(dplyr) 
library(ggplot2)
library(ggpubr) # use when combining multiple graphs
library(tidyr)


# -----SET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# -----IMPORT DATASET ----------------------------------------------------------

# the "as.is" argument: listed out the data from data type class  
raw <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T, as.is = F)
summary(raw)

table(raw$Host) # number of individuals per host group


# Remove NA value from coordinates, and "not epf" from Host from the data
dist.clean <-  raw %>%
  filter(x != "NA", Host != "not epf") %>% 
  select(Quadrat, ID, x, z, Host, time_appear, Day1, Day7, Day14, Day30, Day90, Day270, 
         Day1_new, Day7_new, Day14_new, Day30_new, Day90_new, Day270_new)

summary(dist.clean)



# -----HYMENOPTERA -------------------------------------------------------------

# select data where host =ant 
# convert the ant to Hymenoptera
spatial.ant <- dist.clean %>%
  mutate(Host = ifelse(Host == "ant", "Hymenoptera", "Non-Hymenoptera")) %>% 
  filter(Host == "Hymenoptera")

summary(spatial.ant) # FINAL DATA SET FOR ANT


# create a two set of data frames 
# one contain all the cadavers that remain within the quadrats
# the other contain only the newly appear individuals

# (OLD) df for all cadavers that remain
spatial.ant.old <- spatial.ant %>% 
  select(Quadrat, ID, x, z, time_appear, Day1, Day7, Day14, Day30, Day90, Day270)

str(spatial.ant.old)

# (NEW) df for newly appear cadavers
spatial.ant.new <- spatial.ant %>% 
  select(Quadrat, ID, x, z, time_appear, Day1_new, Day7_new, Day14_new, Day30_new, Day90_new, Day270_new)



# (OLD)_extract all data points (observed cadavers) for each time  --------

# Time points that need to be processed
days <- c("Day1", "Day7", "Day14", "Day30", "Day90", "Day270")

# store the result as list
data.list <- list()

# writing the loop: create data frame for each Day
# for each element in object days, 
# assign that element to the variable day [if it is not zero, and not NA]
for(day in days) {
  data.out <- spatial.ant.old %>% 
    select(Quadrat, ID, x, z, time_appear, all_of(day)) %>% # all_of = select variables (column) from character vector stored in the "days" 
    filter(!is.na(.data[[day]]) & # keeps the row of column day (e.g. Day14) that is not NA
             .data[[day]] != 0) # keep rows where value is not zero
   
  data.list[[day]] <- data.out # assign the data output to the list
  
}

print(data.list) # List of 6 (each represent a single time point)

# check the total number of rows in the list (add all the rows across days)
sum(sapply(data.list, nrow))


# (NEW) extract all the newly appear data (observed cadavers) for each time point

# time points of interest (that need to be processed)
daysNew <- c("Day1_new", "Day7_new", "Day14_new", "Day30_new", "Day90_new", "Day270_new")

# store the results as a list
data.listNew <- list()

# writing the loop: create a data frame for each day
for(daynew in daysNew) {
  data.outnew <- spatial.ant.new %>% 
    select(Quadrat, ID, x, z, time_appear, all_of(daynew)) %>% #all_of means select variables (column) from character vector that stored in "daysNew"
  filter(!is.na(.data[[daynew]]) & # keeps the rows if the value is not NA
           .data[[daynew]] != 0) # keep the rows if value is not zero
  
  data.listNew[[daynew]] <- data.outnew # assign data output
  
}

print(data.listNew)

str(data.listNew)
summary(data.listNew)



# -----OLD day PPP result: data.list ---------------------------------------------------------------------------------------------------------------------------------

# calculate and create ppp object for each time point within each quadrat

# TIME POINT
dayName <- names(data.list) # extract days from the "clean" data list

# QUADRAT
quaName <- unique(data.list$Day1$Quadrat) # given that all time point have same number of quadrats, so it is ok to select any Day (e.g. Day1)

# create an empty list to store the result
ppp.nested <- list()


for(d in dayName) {
  dfDays <- data.list[[d]] # extract day (d1 = Day1, d2 = Day7, etc) and assign to df.days
  cat("Processing", d, "-rows:", nrow(dfDays), "\n")

#initialize inner list
 ppp.nested[[d]] <- list() # create an empty list and assign to the ppp.nested[[d]] (respective time point) as a sublist
 
 for(q in quaName){
   
   #define observation window
   winRange <- owin(xrange = c(1,50), yrange = c(1, 50)) 
  
   # calculate ppp
   ppp.nested[[d]][[q]] <- ppp(dfDays$x[dfDays$Quadrat == q],
                               dfDays$z[dfDays$Quadrat == q],
                               marks = as.character(dfDays$ID[dfDays$Quadrat ==q]), # keeping ID as mark
                               window = winRange)
 }
}

print(ppp.nested) # list of 6

marks(ppp.nested$Day90$V) # extract ID for specific quadrat and day




# -----(NEW) calculate and create ppp object -----------------------------------

# for each time point within each quadrat (only newly appear individuals)

# time point 
dayName_new <- names(data.listNew)

# quadrat
quaName_new <- unique(data.listNew$Day1_new$Quadrat) # # given that all time point have same number of quadrats, so it is ok to select any Day (e.g. Day1)

# create a list to store the result
ppp.nestedNew <- list()

# loop for calculate the ppp
for(dNew in dayName_new){
  dfDays_new <- data.listNew[[dNew]]
  
  # create an empty list and assign to the ppp.nested[[dNew]] (respective time point) as a sublist
  ppp.nestedNew[[dNew]] <- list() 
  
  for(qNew in quaName_new){
    # create observation window
    winRange_new <- owin(xrange = c(1,50), yrange = c(1,50))
    
    # calculate ppp
    ppp.nestedNew[[dNew]][[qNew]] <- ppp(dfDays_new$x[dfDays_new$Quadrat == qNew],
                                         dfDays_new$z[dfDays_new$Quadrat == qNew],
                                         marks = as.character(dfDays_new$ID[dfDays_new$Quadrat == qNew]),  # extract the ID
                                         window = winRange_new)
  }
}

print(ppp.nestedNew)

## NOTE THAT SOME DAY HAS ZERO NEWLY APPEAR CADAVERS!!!


#-----------------------------------------------------------------------------------------------------------------------------------------------------------------
# 3 quadrats, each with 6 time points; 
# pairwise comparison within each quadrat across 6 consecutive days (Day1 vs Day7)

# time point for OLD 
timeOLD <- c("Day1","Day7","Day14", "Day30","Day90")

# time point for NEW
timeNEW <- c("Day7_new", "Day14_new", "Day30_new","Day90_new","Day270_new")

# quadrat name
plotName <- c("Y","V","N")

# create empty list to store the result
cross_result1 <- list()


# all pairwise combinations 
# new vs old
for(quaNew in plotName) { # take each element in plotName, store temporirly in quaNew, and run the loop
  
  # prepare for pairwise comparison
  for(tnew in timeNEW){
    
    for(told in timeOLD){
    
    day_new1 <- tnew # getting actual name for days instead of indices
    day_old1 <- told
    
    # extract the two ppp object to be ready for nncross computation
    ppp.new1 <- ppp.nestedNew[[day_new1]][[quaNew]]
    ppp.old1 <- ppp.nested[[day_old1]][[quaNew]]
    
    # check for empty ppp object
    # if there is an empty pattern skip to next
      if(ppp.new1$n == 0 | ppp.old1$n == 0) {
      message("Skipping ", quaNew, " ", day_new1, " vs ", day_old1, "because one pattern is empty")
        next
      }
    
    
    # run nncross between consecutive days for particular quadrat
    # each point in (from_ppp = "query pattern"), looks for its nndist in (to_ppp = "the target pattern)
    nn1 <- nncross(ppp.new1, 
                  ppp.old1, 
                  what = c("dist", "which"), 
                  k =1, 
                  sortby = "range")
    
    # unique character name 
    cross_name <- paste0(quaNew, "_", day_new1, "_vs_", day_old1) # 65 combinations (all 3 quadrats)
    
    # creating data frame & assigning to an element of list named "cross_result1"
    cross_result1[[cross_name]] <- data.frame(
      QuadratID = rep(quaNew, ppp.new1$n), # rep = repeats the element of the vector (i.e.day) a specified number of times (i.e. following the n of ppp.new)
      DayNew_from = rep(day_new1, ppp.new1$n),
      DayOld_to = rep(day_old1, ppp.new1$n), # repeat the day following the "new day"
      Cada_id_new = marks(ppp.new1), # picks out specify matched IDs that correspond to each "from_ppp" point
      Cada_id_old = marks(ppp.old1)[nn1$which],
      x_new = ppp.new1$x,
      y_new = ppp.new1$y,
      x_old = ppp.old1$x[nn1$which],
      y_old =ppp.old1$y[nn1$which],
      nnDistance = nn1$dist)
    }
  }
}

print(cross_result1)

#----------------------------------------------------------------------------------------------------------------------------------
# filter data: extract "new day" greater than "old day" number

name_list <- names(cross_result1) # extract all comparison of the days

# extract the new and old days number # number only
# sub means substitute; "\\1" means the replacement (whatever that matched inside ([0-9]+))
NEW_day <- as.numeric(sub(".*Day([0-9]+)_new.*", "\\1", name_list)) 
OLD_day <- as.numeric(sub(".*_vs_Day([0-9]+)*", "\\1", name_list))

# create a data frame
data.frame(name = name_list, NEW_day, OLD_day)

# filter for NEW_day > OLD_day
keep_idx <- which(NEW_day > OLD_day)

names_to_keep <- name_list[keep_idx]

# subset the list
# create a filter version
cross_result1_filtered <- cross_result1[names_to_keep]

print(cross_result1_filtered) # final result for nncross


#-----------------------------------------------------------------------------------------------------------------------------------
# combine all the data frames with the same name daypairs
names(cross_result1_filtered) <- sub("^.{2}", "", names(cross_result1_filtered))

# split the lists by name of daypairs and then merge them into data frame
resultDF_obs <- lapply(split(cross_result1_filtered, names(cross_result1_filtered)),
       function(x) do.call(rbind, x)) # merging the data frame

# final data table here
print(resultDF_obs) # THIS IS THE FINAL DATA FRAME!!!!


#-----------------------------------------------------------------------------------------------------------------------------------------
# Calculate the mean nndist for each daypair (total 15 daypairs)
paired <- names(resultDF_obs)

meanNN_obs <- list()

for(d1 in paired){
  
  cur_paired <- resultDF_obs[[d1]]
  
  # mean nndist for 15 daypairs
  meanNN_obs[[d1]] <- mean(cur_paired$nnDistance, na.rm = TRUE)
                          
}

print(meanNN_obs)

#-------------------------------------------------------------------------------------------------------------------------------------------
# convert into a single data frame
meanNN_obs2 <- data.frame(
  daypair = names(meanNN_obs),
  mean_nndist = unlist(meanNN_obs),
  row.names = NULL
)

# MEAN OBSERVED NNDIST FOR EACH DAY PAIR (FINAL RESULT)
print(meanNN_obs2) 

#------------------------------------------------------------------------------------------------------------------------------------------
# NULL HYPOTHESIS:
# to examine the spatial distribution of newly appeared cadavers across time slices,
# we expect the mean nndist between cadavers is smaller when time interval is shorter.
# on the other hand, 
# as the time interval increases, the mean nndist between cadavers is larger
# (because the turnover could be high, some individuals could already be gone; therefore the effect is not obvious)


# -----SIMULATION FOR 1000 TIMES ---------------------------------------------------------------------------------------------------------------
# because we are interested in the spatial pattern of the newly appeared cadavers
# therefore we focus the dataset that contain only "newly appeared cadavers

# time point 
dayN_sim <- names(data.listNew)

# quadrat
quaN_sim <- unique(data.listNew$Day1_new$Quadrat) # # given that all time point have same number of quadrats, so it is ok to select any Day (e.g. Day1)

# 1000 simulation
nsim <- 1000

# empty container for storing the final result of simulations
sim1000 <- vector("list", nsim)


# create observation window
Win <- owin(xrange = c(1,50), yrange = c(1,50))


# LOOP FOR SIMULATION
for(i in 1:nsim){
  
  sim1000[[i]] <- list() # container for this simulation

  # LOOP FOR DAY
  for(u in dayN_sim){ # Loop over each element in dayN_sim & assign the current element as i at each iteration
  
  # subset the current day from the ori data, then assign as "dfDays_new_sim
  dfDays_new_sim <- data.listNew[[u]] 
  
  # extract the number of rows per day
  n_points <- nrow(dfDays_new_sim)
  
  # prepare empty container
  sim1000[[i]][[u]] <- list()
  
    # LOOP FOR QUADRAT
    for(w in quaN_sim){
    
    # subset the current quadrat
    dfQua <- dfDays_new_sim[dfDays_new_sim$Quadrat == w, ]
    nrow_qua <- nrow(dfQua)
    
    # ---- Skip empty quadrats ----
    if (nrow_qua == 0) {
      sim1000[[i]][[u]][[w]] <- list(
        sim_coordinates = NULL,
        sim_ppp = NULL
      )
      next
    }
    
    
    # generate random coordinates x and y
    coords_sim <- cbind(sample(x = 1:50, size = nrow_qua, replace = TRUE),
                             sample(x = 1:50, size = nrow_qua, replace = TRUE))
    
    # assign current quadrat as marksDF
    marksID <-  as.character(dfQua$ID)
    
    
    # calculate ppp object
    ppp_object <- ppp(x = coords_sim[, 1],
        y = coords_sim[, 2],
        marks = marksID,
        window = Win)
    
    # sotre both results: coords and ppp object
    sim1000[[i]][[u]][[w]] <- list(
      sim_coordinates = coords_sim,
      sim_ppp = ppp_object)
  
    } # END OF QUADRAT LOOP
  } # END OF DAY LOOP
} # END OF SIMULATION


print(sim1000[[1]])

#--------------------------------------------------------------------------------------------------------------------------
# pairwise comparison
#--------------------------------------------------------------------------------------------------------------------------

# time point for OLD 
time.old <- c("Day1","Day7","Day14", "Day30","Day90")

# time point for NEW
time.new <- names(sim1000[[1]])
  #c("Day7_new", "Day14_new", "Day30_new","Day90_new","Day270_new")

# quadrat name
qua.Name <- c("Y","V","N")

# create empty list to store the result
cross_result1_sim <- vector("list", nsim)

for(i in 1:nsim){

  message("Processing simulation ", i)
  
  cross_result1_sim[[i]] <- list() # create container for this simulation

  for(q1 in qua.Name){
  
    for(a in time.new){
    
      for(b in time.old){
      
      day.new <- a
      day.old <- b
      
      # extract simulated ppp obejct from sim1000 
      ppp_NEW <- sim1000[[i]][[day.new]][[q1]][["sim_ppp"]]
      
      # extract ppp object from ppp.nested
      ppp_OLD <- ppp.nested[[day.old]][[q1]]
      
      # Check NULL FIRST (important!)
      if (is.null(ppp_NEW) || is.null(ppp_OLD)) {
        next
      }
      
      # check for empty ppp object
      # if there is an empty pattern skip to next
      if(ppp_NEW$n == 0 || ppp_OLD$n == 0) {
        next
      }
      
      
      # run nncross between consecutive days for particular quadrat
      # each point in (from_ppp = "query pattern"), looks for its nndist in (to_ppp = "the target pattern)
      nn2 <- nncross(ppp_NEW, 
                     ppp_OLD, 
                     what = c("dist", "which"), 
                     k =1, 
                     sortby = "range")
      
      # create output data frame
     out_df <- data.frame(
        QuadratID = rep(q1, ppp_NEW$n),
        DayNew_from = rep(day.new, ppp_NEW$n),
        DayOld_to = rep(day.old, ppp_NEW$n),
        Cada_id_new = ppp_NEW$marks,   # ID for query points
        Cada_id_old = ppp_OLD$marks[nn2$which],  # ID of matched point
        x_new = ppp_NEW$x,
        y_new = ppp_NEW$y,
        x_old = ppp_OLD$x[nn2$which],
        y_old = ppp_OLD$y[nn2$which],
        nnDistanceSim = nn2$dist)
      
      # storage name
      name_out <- paste0(q1,"_",day.new,"_vs_",day.old)
      
      cross_result1_sim[[i]][[name_out]] <- out_df
      }
    }
  }
}


cross_result1_sim[[1]] # result for the first simulation


#----------------------------------------------------------------------------------------------------------------------------------
# filter SIMULATED data: extract "new day" greater than "old day" number
#----------------------------------------------------------------------------------------------------------------------------------

nameList <- names(cross_result1_sim[[1]]) # extract all comparison of the days

# extract the new and old days number # number only
# sub means substitute; "\\1" means the replacement (whatever that matched inside ([0-9]+))
NEWday <- as.numeric(sub(".*Day([0-9]+)_new.*", "\\1", nameList)) 
OLDday <- as.numeric(sub(".*_vs_Day([0-9]+)$", "\\1", nameList))

# create a data frame
data.frame(name = nameList, NEWday, OLDday)

# filter for NEW_day > OLD_day
keep_idxSim <- which(NEWday > OLDday)

names_to_keepSim <- nameList[keep_idxSim]

# Go through each simulation in cross_result1_sim, and inside each one, 
# keep only the data frames whose names appear in names_to_keepSim
cross_result1_sim_filtered <- lapply(cross_result1_sim, function(sim){
  sim[names_to_keepSim]
})


# check the first simulation
cross_result1_sim_filtered[[1]]

# 1000 lists
View(cross_result1_sim_filtered)

#---------------------------------------------------------------------------------------------------------------------------------------------------------------
# (SIMULATED)
# go to the first simulation, 
# replace the first two characters of element name, 
# combine (group) the quadrat with the same daypair 
# then calculate the mean nndist for each daypair 

results_list <- vector("list", length = length(cross_result1_sim_filtered))

for(i in seq_along(cross_result1_sim_filtered)){
  
  # go into i simulation 
  sim <- cross_result1_sim_filtered[[i]]
  
  # replace the first two character
  new_name <- sub("^.{2}", "", names(sim))
  names(sim) <- new_name # assign the new names back to the sim
  
  # combine quadrat with same daypair
  # split the list into data frames, reassemble based on same daypair
  combined <- lapply(split(sim, names(sim)), function(dfList){
    dplyr::bind_rows(dfList)
  })
  
  # calculate the mean nndistance for each daypair
  mean_sim <- lapply(combined, function(df){
    mean(df$nnDistance, na.rm = TRUE)
  })
  
  # convert to data frame
 results_list[[i]] <- data.frame(daypair = names(mean_sim),
             meanNN = unlist(mean_sim),
             row.names = NULL)
  
}

View(results_list) # 1000 times
print(results_list) # 15 daypairs x 1000 times


#---------------------------------------------------------------------------------------------------------------------------------------------
# bind all the lists into a data frame
# then find the similar daypair, and combine them
# finallly, calculate the mean of mean nndist for that daypair

# bind all the list of data frames into a single data frame
bind_all_obs <- do.call(rbind, results_list)

print(bind_all_obs) # 15 daypairs x 1000 times

# using dplyr 
# group the daypair with same name
# calculate the mean of meanNN, median of meanNN, and the quantiles


meanNN_sim <- bind_all_obs %>% 
  group_by(daypair) %>% # group the 1000 simulation by daypair
  summarise( # the do a summary statistic
    mean_nndist = mean(meanNN), # this is the mean of mean nndist SIM
    sd = sd(meanNN),
    median_sim = median(meanNN), # optional
    quan_lower_05 = quantile(meanNN, 0.05), # quantile CI from 1000 simulations for that daypair
    quan_upper_95 = quantile(meanNN, 0.95))


# simulated mean nndist for each daypair
print(meanNN_sim)

# observed mean data table
# FINAL DATA TABLE: contain 15 rows (daypair) and mean_nndist
print(meanNN_obs2) 

#------------------------------------------------------------------------------------------------------
# BIND OBSERVED AND SIMULATED DATA FRAMES
#-----------------------------------------------------------------------------------------------------
# binding two data frames (obs and sim)

combined_df <- bind_rows(meanNN_obs2, meanNN_sim)
print(combined_df)

# FINDING THE DAY INTERVAL FOR EACH DAYPAIR
# add new column called "interval"
library(stringr) # use the function str_extract

combined_df2 <- combined_df %>% 
  separate(daypair, into = c("dayNEW", "dayOLD"), sep = "_vs_") %>% # split the daypair 
  mutate(dayNEW = as.numeric(str_extract(dayNEW, "\\d+")), # extract the numbers 
         dayOLD = as.numeric(str_extract(dayOLD, "\\d+")), # extract the numbers, + means more than 1 number
         interval = dayNEW - dayOLD)

# add type column (obs and simu)
combined_df2$type <- rep(c("obs", "simu"), each = 15)

print(combined_df2) # this data framw will be used for plotting

# STANDARDISED EFFECT SIZE (SES) ------------------------------------------

# split the data by type: obs and simu
observed <- combined_df2 %>% 
  filter(type == "obs") %>% 
  select(interval, 
         mean_nndist_obs = mean_nndist)

simulated <- combined_df2 %>% 
  filter(type == "simu") %>% 
  select(interval, 
         mean_nndist_simu = mean_nndist, 
         sd_simu = sd, 
         quan_lower_05, 
         quan_upper_95, 
         median_sim) # median is optional, acting as the diagnostic

# join by interval; then calculate the SES (OBSERVED vs SIMULATED MEAN)
ses_df <- observed %>% 
  inner_join(simulated, by = "interval") %>% 
  mutate(SES = (mean_nndist_obs - mean_nndist_simu)/sd_simu)

print(ses_df) # this is the SES for Hymenoptera

#------------------------------------------------------------------------------------------------------
# ADD P-VALUE TO THE SES_DF DATA FRAME
#------------------------------------------------------------------------------------------------------
# calculate the p-value
# Monte-Carlo p-value function (one-sided, left-tailed: obs lower than null)

mc_pvalue <- function(null_values, obs_value) {
  (sum(null_values < obs_value) + 1) / (length(null_values) + 1)
}

# Calculate p-values for each daypair
# use bind_all data (15 daypairs x 1000 times)
pval <- bind_all_obs %>% # 15000 sim
  group_by(daypair) %>% 
  summarise(p_value = mc_pvalue(meanNN, 
                                meanNN_obs2$mean_nndist[meanNN_obs2$daypair == unique(daypair)]))

# add day interval
pval2 <- pval %>% 
  separate(daypair, into = c("dayN", "dayO"), sep = "_vs_") %>% # slit the daypair
  mutate(dayN = as.numeric(str_extract(dayN, "\\d+")),
         dayO = as.numeric(str_extract(dayO, "\\d+")),
         interval = dayN - dayO)

print(pval2) # final p-value data with "interval"

#---------------------------------------------------------------------------------------------------------------------------
ses_sub <- ses_df %>% # the ses_df data frame from the previous line (~line 628) 
  select(interval, SES)

# join the ses_sub (which contain SES and day interval) with pval2
pval3 <- pval2 %>% 
  inner_join(ses_sub, by = "interval")

print(pval3) # data table with SES, p-value and day interval

#-----------------------------------------------------------------------------------------------------------------------------
# SAVE THE TABLE WITH SES, P-VALUE, AND DAY INTERVAL AS WORDS DOCUMENT
#----------------------------------------------------------------------------------------------------------------------------
# convert the tibble into a data frame
library(flextable) # data table for export to words
library(officer)

# pval3 is the final data table 
print(pval3)

# round the p-value to 3 decimal places
pval3$p_value <- round(pval3$p_value, 3)
pval3$SES <- round(pval3$SES, 3)

hyme_pval <- flextable(pval3)

hyme_pval_doc <- read_docx()

hyme_time_pval <- body_add_flextable(x = hyme_pval_doc, value = hyme_pval)

print(hyme_time_pval, target = "hyme_pvalue_corrected.docx")

#--------------------------------------------------------------------------------------------------------------------------
# PLOTTING 
# nearest neighbour distances against time interval (day)
#--------------------------------------------------------------------------------------------------------------------------

hyme_nndist_interval <- ggplot(data = combined_df2, 
                          aes(x = interval)) +
  # points for obs vs simu
  geom_errorbar(aes(ymin = quan_lower_05, 
                    ymax = quan_upper_95, 
                    color = type), 
                width = 0,
                alpha = 0.6,
                linewidth = 1.5, # thickness of the line
                show.legend = FALSE) + 
  geom_point(aes(y = mean_nndist, # use the mean NNDs for plotting the y-axis
                 color = type, 
                 shape = type), 
             size = 3.5) + 
  scale_x_continuous(limits = c(0, 270),
                     breaks = seq(0, 270, by = 30)) +
  scale_y_continuous(labels = function(x) x*10, 
                     limits = c(0, 6),
                     breaks = seq(0, 10, by = 2)) +
  labs(x = expression(Delta~"Time point (day)"), 
       y = "Nearest neighbour distance (cm)", 
       color = "", 
       shape = "") +
  scale_color_manual(values = c("obs" = "#0077b6", "simu" = "#ea7317"),
                     labels = c("Observed Mean", "Simulated Mean")) +
  scale_shape_manual(values = c("obs" = 16, "simu" = 17),
                     labels = c("Observed Mean", "Simulated Mean")) +
  theme_pubr() +
  theme(legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        legend.position = "none") # suppress the legend 

hyme_nndist_interval
  
ggsave("hyme_nndist_interval.png", 
       hyme_nndist_interval, 
       width = 25, 
       height = 20, 
       dpi = 300, units = "cm")



# SES PLOT ----------------------------------------------------------------

hyme_SES_plot <- ggplot(data = ses_df, aes(x = interval)) +
  
  # Observed points
  geom_point(aes(y = SES), size = 3.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkgrey") +
  scale_color_manual(name = NULL,
                    values = "black") +
  scale_y_continuous(limits = c(-3.0, 3.0),
                     breaks = seq(-3.0, 3.0, by = 0.5)) +
  scale_x_continuous(limits = c(0, 270),
                     breaks = seq(0, 270, by = 30)) +
  labs(x = expression(Delta~"Time point (day)"), y = "Standardised effect size (SES)") +
  theme_pubr() +
  theme(legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14))

print(hyme_SES_plot)

ggsave("hyme_SES_plot.png", hyme_SES_plot, width = 25, height = 20, unit = "cm", dpi = 300)

## end here


#----------------------------------------------------------------------------------------------------------------------------------------
# GRAPHS FOR PPT 
# bigger font size

hyme_nndist_interval_ppt <- ggplot(data = combined_df2, 
                               aes(x = interval)) +
  # points for obs vs simu
  geom_errorbar(aes(ymin = quan_lower_05, 
                    ymax = quan_upper_95, 
                    color = type), 
                width = 0,
                alpha = 0.6,
                linewidth = 2) + # thickness of the line
  geom_point(aes(y = ifelse(type == "obs", mean_nndist, median_sim), 
                 color = type, 
                 shape = type), 
             size = 3.5) + 
  scale_x_continuous(limits = c(0, 270),
                     breaks = seq(0, 270, by = 30)) +
  scale_y_continuous(labels = function(x) x*10, 
                     limits = c(0, 6),
                     breaks = seq(0, 10, by = 2)) +
  labs(x = expression(Delta~"Time point (day)"), 
       y = "Nearest neighbour distance (cm)", 
       color = "", 
       shape = "") +
  scale_color_manual(values = c("obs" = "#0077b6", "simu" = "#ea7317"),
                     labels = c("Observed Mean", "Simulated Median")) +
  scale_shape_manual(values = c("obs" = 16, "simu" = 17),
                     labels = c("Observed Mean", "Simulated Median")) +
  theme_pubr() +
  theme(legend.text = element_text(size = 24),
        axis.title = element_text(size = 24),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.title.y = element_text(margin = margin(r = 10)),
        axis.text = element_text(size = 22),
        legend.position.inside = c(0.5, 1))

hyme_nndist_interval_ppt

ggsave("hyme_nndist_interval_PPT.png", 
       hyme_nndist_interval_ppt, 
       width = 25, 
       height = 20, 
       dpi = 300, units = "cm")




# SES PLOT ----------------------------------------------------------------

hyme_SES_plot_ppt <- ggplot(data = ses_df, aes(x = interval)) +
  
  # Observed points
  geom_point(aes(y = SES), size = 3.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkgrey") +
  scale_color_manual(name = NULL,
                     values = "black") +
  scale_y_continuous(limits = c(-3.0, 3.0),
                     breaks = seq(-3.0, 3.0, by = 0.5)) +
  scale_x_continuous(limits = c(0, 270),
                     breaks = seq(0, 270, by = 30)) +
  labs(x = expression(Delta~"Time point (day)"), y = "Standardised effect size (SES)") +
  theme_pubr() +
  theme(legend.text = element_text(size = 24),
        axis.title = element_text(size = 24),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.title.y = element_text(margin = margin(r = 10)),
        axis.text = element_text(size = 22))

print(hyme_SES_plot_ppt)

ggsave("hyme_SES_plot_PPT.png", 
       hyme_SES_plot_ppt, width = 25, height = 20, unit = "cm", dpi = 300)

#===== CODE ENDS HERE =====================================================================================

  
  
  



##########-------------------------------------------------------------------------------------------------------------------------------
print(data.list) # using this data list

# OLD - FULL DATA SET -----------------------------------------------------
# use the data.list result obtain from the "old" data
dayLabel <- names(data.list)

nsim <- 1000 # simulation for 1000 times

# final container to store all meanresults per day and quadrats
sim_Meancoords_store <- list()

# 
# LOOP OVER DAYS
for(dd in dayLabel){
  
# select the current day & convert it as data frame
df_full <- as.data.frame(data.list[[dd]])
  
# skip invalid or empty day
if(is.null(df_full) || nrow(df_full) == 0){
    cat("skipping", dd, "- not valid data frame\n")
    next
    }
  
cat("Processing", dd, "- rows:", nrow(df_full), "\n")


# get all quadrats on current day
quadratLabel <- unique(df_full$Quadrat)

# container to store coordinates at selected day
sim_Meancoords_store[[dd]] <- list()
  
  # LOOP OVER QUADRATS
  for(qq in quadratLabel){
      
    # extract the column quadrat and work on the selected quadrat
    df_q <- df_full[df_full$Quadrat == qq, ] 
    n_rows <- nrow(df_q) # count the number of rows; because each day per quadrat have diff. no. of observations
    
    cat("_Quadrat:", qq, "- rows: ", n_rows, "\n")
    
    # skip of no points
    if(n_rows == 0) next
    
    # create an empty matrices to store all the simulation
    x_all_sims <- matrix(NA, nrow = n_rows, ncol = nsim) # nrow represent a single point across all 1000 sim
    y_all_sims <- matrix(NA, nrow = n_rows, ncol = nsim) # ncol means one simulation (for that quadrat)
    
      # LOOP OVER SIMULATION
      for(si in 1:nsim){
        # simulate once; store as matrices
        x_all_sims[, si] <- sample(1:50, size = n_rows, replace = T)
        y_all_sims[, si] <- sample(1:50, size = n_rows, replace = T)
      }
      
    # mean coordinates per point: across simulation
    mean_x_per_point <- rowMeans(x_all_sims)
    mean_y_per_point <- rowMeans(y_all_sims)
      
     # extract marks from original data
    marks_vec <- as.character(df_q$ID)
      
    # combine into data frame
    mean_Simcoord_df <- data.frame(
      ID = marks_vec, # make sure that ID is used not Quadrat ID
      meanX = mean_x_per_point,
      meanY = mean_y_per_point)
    
    # store result per data per quadrat
    sim_Meancoords_store[[dd]][[qq]] <- mean_Simcoord_df
    
    cat("Finished Day:", dd, "Quadrat:", qq, "\n")
    
  } # END OF QUADRAT LOOP

} # END OF DAY LOOP

print(sim_Meancoords_store)

  
# compute the ppp using simulated mean coordinates
# containers for storing the results as lists
ppp_old_simul <- list() # old, contain all existing cadavers

# LOOP THROUGH DAYS :FOR BUILDING POINT PATTERN
for(pDay in names(sim_Meancoords_store)){
  ppp_old_simul[[pDay]] <- list()
  
  # LOOP THROUGH QUADRATS
  for(qQua in names(sim_Meancoords_store[[pDay]])) {
    
    # take data from specific day and quadrat and assign as sim_meanDF
    sim_meanDF <- sim_Meancoords_store[[pDay]][[qQua]]
    
    # define window range
    Owin <- owin(xrange = c(1,50), yrange = c(1,50)) 
    
    ppp_old_simul[[pDay]][[qQua]] <- ppp(
      x = sim_meanDF$meanX,
      y = sim_meanDF$meanY,
      window = Owin,
      marks = sim_meanDF$ID)
  } # END OF QUADRAT LOOP
} # END OF DAY LOOP


print(ppp_old_simul) # overall result ppp


#---------------------------------------------------------------------------------------------------------------------------------
# NEW - ONLY NEWLY APPEAR CADAVERS ----------------------------------------

print(data.listNew) # data list that is used for calculating ppp 
    
# empty container for storing the ppp output
ppp_new_simul <- list() # new (contain only the newly appear cadavers on specific day)



for(dd2 in names(sim_Meancoords_store)){ # 
  
  dd2_new <- paste0(dd2, "_new") # match name format in the data.listNew
  if(!dd2_new %in% names(data.listNew)){
    cat("Skipping", dd2, "- no matching entry in data.listNew\n")
    next
  }
  
  df_full_new <- as.data.frame(data.listNew[[dd2_new]]) # adjust name mapping
  
   if(is.null(df_full_new) || nrow(df_full_new) == 0) {
     cat("Skipping", dd2_new, "- empty data frame\n") # if there is any day in the data set that had no rows
     next
   }
  
  quadratLabel2 <- names(sim_Meancoords_store[[dd2]])
  
  ppp_new_simul[[dd2]] <- list()
  
  for(qq2 in quadratLabel2){
    
    # extract specific quadrat
     df_q2 <- df_full_new[df_full_new$Quadrat == qq2, ]
       if(nrow(df_q2) == 0) {
       cat("Skipping", dd2, qq2, "- no rows in new data\n") # if there is any day in the data set that had no rows
       next
     }
    
    # load coordinates generated from "old" simulation
    coord_df <- sim_Meancoords_store[[dd2]][[qq2]]
    
    if(is.null(coord_df) || nrow(coord_df) == 0){
      cat("Skipping", dd2, qq2, " - no store coordinates found\n") # if there is any rows where the coordinates is null/ 0
      next
    }
    
    # make sure the ID match
    df_q2 <- df_q2[df_q2$ID %in% coord_df$ID, ] # keeps only the rows in df_q2 where the ID exists in coord_df
    coord_df <- coord_df[coord_df$ID %in% df_q2$ID, ] # keeps only the rows in coord_df where the ID exists in df_q2
    
    if(nrow(coord_df) == 0){
      cat("Skipping", dd2, qq2, "- no matching IDs between old & new\n") # if there is any not matching ID after filter
      next
    }
    
    # further diagnostic line
    cat("Day:", dd2, "Quadrat:", qq2, "→ IDs:", length(coord_df$ID), "Overlap:", sum(df_q2$ID %in% coord_df$ID), "\n")
    
    # alight order
    coord_df <- coord_df[match(df_q2$ID, coord_df$ID), ]
    
    
    # compute and create ppp object
    ppp_new_simul[[dd2]][[qq2]] <- ppp(x = coord_df$meanX,
                   y = coord_df$meanY, 
                   window = owin(c(1,50), c(1,50)),
                   marks = as.character(coord_df$ID))
    
    cat("Processed Day:", dd2, "Quadrat:", qq2, "- _n_points:", nrow(coord_df), "\n")
    
  }
   
}

print(ppp_new_simul)


#-----------------------------------------------------------------------------------------------------------------------------------------
# pairwise comparison between days 
# then calculate nncross

timeOLD_sim <- c("Day1", "Day7", "Day14", "Day30", "Day90")

timeNEW_sim <- c("Day7", "Day14", "Day30", "Day90", "Day270")

plotName_sim <- c("Y", "V", "N")

cross_result1_null <- list()

# LOOP FOR NNCROSS 

for(plotnew in plotName_sim){
  cat("\n=== Starting plot:", plotnew, "===\n")
  
  # Nested loop for pairwise comparison = QUADRAT (NEW X OLD)
  for(tnew2 in timeNEW_sim){
    for(told2 in timeOLD_sim){
      
      # getting actual names for days
      daynew2 <- tnew2
      dayold2 <- told2
      
      # monitor progress: print all possible combination
      cat("Processing: ", plotnew, "- ", tnew2, "_vs_", told2, "\n")
      
      # access and extract the nested elements inside a list of lists 
      ppp_new_current <- ppp_new_simul[[daynew2]][[plotnew]]
      ppp_old_current <- ppp_old_simul[[dayold2]][[plotnew]]
      
      # inspection:check if any element is missing n=0 (rows = 0, no point pattern)
      # checking missing value is.null
      if(is.null(ppp_new_current) || is.null(ppp_old_current)) next
      if(ppp_new_current$n == 0 || ppp_old_current$n == 0) {
        cat("Skipping:", plotnew, "- ", tnew2, "_vs_", told2, "(no points)\n")
        next
      }
      
      
      # compute nncross
      nn_sim <- nncross(ppp_new_current,
                        ppp_old_current,
                        what = c("dist", "which"),
                        k =1, 
                        sortby = "range")
      
      
      # create unique name labels (element) for the nncross result
      cross_name2 <- paste0(plotnew, "_", daynew2, "_vs_", dayold2)
      
      
      # create data frame & assign the element of list named "cross_result1_null"
      cross_result1_null[[cross_name2]] <- data.frame(
        QuadratID = rep(plotnew, ppp_new_current$n), # repeat the quadrat names according to the length of data frame in ppp_new_current
        DayNew_sim = rep(daynew2, ppp_new_current$n),
        DayOld_sim = rep(dayold2, ppp_new_current$n),
        CadaID_new_sim = marks(ppp_new_current),
        CadaID_old_sim = marks(ppp_old_current)[nn_sim$which],
        x_new_sim = ppp_new_current$x,
        y_new_sim = ppp_new_current$y,
        x_old_sim = ppp_old_current$x[nn_sim$which],
        y_old_sim = ppp_old_current$y[nn_sim$which],
        nnDistance_sim = nn_sim$dist)
      
    }
  }
}

print(cross_result1_null)

#---------------------------------------------------------------------------------------------------------------------------------
# Select pairwise comparison where NEW > OLD

name_listsim <- names(cross_result1_null)

# extract the number of days # ONLY NUMBERS
NEW_dayNumber <- as.numeric(sub(".*Day([0-9]+)_vs_.*", "\\1", name_listsim)) # .* means match any characters , as many as possible
OLD_dayNumber <- as.numeric(sub(".*_vs_Day([0-9]+)$", "\\1", name_listsim)) # $ means match the end of the string

# create a data frame from these data 
data.frame(name = name_listsim, NEW_dayNumber, OLD_dayNumber)

keep_idxSim <- which(NEW_dayNumber > OLD_dayNumber) # select rows where new > old

names_to_keepSim <- name_listsim[keep_idxSim] # assign the index to the actual name


cross_result1_null_filtered <- cross_result1_null[names_to_keepSim]

# Null pairwise comparison
print(cross_result1_null_filtered)

# OBSERVED pairwise comparison
print(cross_result1_filtered)

#---------------------------------------------------------------------------------------------------------------------------------------------------------
# CONVERT THESE "CROSS_RESULT" INTO A SINGLE TIDY DATA FRAME

# NULL
# extract the element name
uni_dayPair <- names(cross_result1_null_filtered)

# create empty container for storing results
mean_nnd_per_pair <- list()

for(da in uni_dayPair){
  
  # extract the actual value
  current_pair <- cross_result1_null_filtered[[da]]
  
  # compute the mean of nndistance per quadrat for specific day pair
  mean_nnd_per_pair[[da]] <- current_pair %>% 
    group_by(QuadratID) %>% 
    summarise(mean_nnd = mean(nnDistance_sim, na.rm = TRUE),
              n_indi = n()) %>% # calculate the number of individuals presence in that quadrat (newly appeared) per day pairs 
    mutate(DayPair = da) # create a new column name DayPair 
}

print(mean_nnd_per_pair)

# combine all day pairs into one data frame
mean_nnd_null_df <- bind_rows(mean_nnd_per_pair)
print(mean_nnd_null_df, n = 40)

# create a new column; remove the first two character in the name label of day pairs
mean_nnd_null_df$DayPair2 <- sub("^.{2}", "", mean_nnd_null_df$DayPair)
print(mean_nnd_null_df)


#--------------------------------------------------------------------------------------------------------------------------------------------------------
# OBSERVED
# extract element name in the observed result
uni_dayPair_obs <- names(cross_result1_filtered)

# create an empty list to store result
mean_nnd_per_pair_obs <- list()

for(dy in uni_dayPair_obs){
  
  # extract actual value for days
  current_pair_obs <- cross_result1_filtered[[dy]]
  
  # compute the mean nndistance per quadrat for each day pair
  mean_nnd_per_pair_obs[[dy]] <- current_pair_obs %>% 
    group_by(QuadratID) %>% 
    summarise(mean_nnd_observed = mean(nnDistance, na.rm = TRUE),
              n_indi_obs = n()) %>%  # count number of rows per quadrat per day-pair 
    mutate(DayPair = dy)
  
}


print(mean_nnd_per_pair_obs)

# combine all the day pairs into one data frame
mean_nnd_obs_df <- bind_rows(mean_nnd_per_pair_obs)
print(mean_nnd_obs_df, n = 40)

# remove the "_new" within the name label of the observed data
mean_nnd_obs_df$DayPair <- sub("_new", "", mean_nnd_obs_df$DayPair)


# create a new column, remove the first two characters in the name label of day pairs
mean_nnd_obs_df$DayPair2 <- sub("^.{2}", "", mean_nnd_obs_df$DayPair)

print(mean_nnd_obs_df)

# check the final data
print(mean_nnd_obs_df, n = 40)
print(mean_nnd_null_df, n = 40)


# joining two data frames (null and observed)
all_mean_nnd <- full_join(x = mean_nnd_obs_df, 
                          y = mean_nnd_null_df, 
                          by = "DayPair", 
                          keep = FALSE,
                          relationship = "one-to-one")

print(all_mean_nnd, n = 40)

# UNTIL HERE


###------------------------------------------------------------------------------------------------------------------------------------
# EXTRACT CODES
#----------------

sim_mean_old <- matrix(NA, nrow = nsim, ncol = 6)
colnames(sim_mean_old) <- c("Y_x", "Y_y","V_x", "V_y", "N_x", "N_y")

Owin <- owin(xrange = c(1, 50), yrange = c(1, 50))

# 1000 times simulation

for(si in 1:nsim){
  
  # LOOP OVER DAYS
  for(dd in dayLabel){
    
    # select the current day & convert it as data frame
    df_full <- as.data.frame(data.list[[dd]])
    
    # skip invalid or empty day
    if(is.null(df_full) || nrow(df_full) == 0){
      cat("skipping", dd, "- not valid data frame\n")
      next
    }
    
    cat("Processing", dd, "- rows:", nrow(df_full), "\n")
    
    # get all quadrats on current day
    quadratLabel <- unique(df_full$Quadrat)
    
    
    # container for storing coordinates at selected day
    sim_coords_store1 <- list() # reset each iteration
    
    # LOOP OVER QUADRAT
    for(qq in quadratLabel){
      
      # extract the column quadrat and work on the selected quadrat
      df_q <- df_full[df_full$Quadrat == qq, ] 
      n_rows <- nrow(df_q) # count the number of rows
      
      cat("_Quadrat:", qq, "- rows: ", n_rows, "\n")
      
      # skip of no points
      if(n_rows == 0) next
      
      # simulate once; store as matrices
      coordxy <- cbind(sample(1:50, size = n_rows, replace = T),
                       sample (1:50, size = n_rows, replace = T))
      
      # store simulated coordinates as list
      sim_coords_store1[[qq]] <- coordxy
      
    } # END OF QUADRAT LOOP
    
  } # END OF DAY LOOP
  
  
  sim_mean_old[si, ] <- c(mean(sim_coords_store1[["Y"]][,1]), 
                          mean(sim_coords_store1[["Y"]][,2]),
                          mean(sim_coords_store1[["V"]][,1]), 
                          mean(sim_coords_store1[["V"]][,2]),
                          mean(sim_coords_store1[["N"]][,1]), 
                          mean(sim_coords_store1[["N"]][,2]))
  
} # END OF SIMULATION LOOP       


#----------------------------------------------------------------------------------------------------------------------------------
#-----------------------------------------------------------------------------------------------------------------------------------------
# Define a 500cm x 500cm observation window (quadrat)
win.range <- owin(xrange = c(1,50),yrange = c(1,50))

plot(win.range)

#-----------------------------------------------------------------------------------------------------------------------------------------
# QUADRAT Y : PPP FOR DAY 1 
#-----------------------------------------------------------------------------------------------------------------------------------------
# create point pattern
# select the coordinates of cadavers present in Day1 and in Quadrat Y
pp_day1_y <- ppp(spatial.ant$x[spatial.ant$time == "day1" 
                             & spatial.ant$Quadrat == "Y"], 
               spatial.ant$z[spatial.ant$time == "day1" 
                             & spatial.ant$Quadrat == "Y"], 
               window = win.range)
pp_day1_y

# QUADRAT Y : PPP FOR DAY 7
# create point pattern
pp_day7_y <- ppp(spatial.ant$x[spatial.ant$time == "day7" 
                             & spatial.ant$Quadrat == "Y"], 
               spatial.ant$z[spatial.ant$time== "day7"
                             & spatial.ant$Quadrat =="Y"], 
               window = win.range)

pp_day7_y



# Compare day 1 and day 7
nncross.output <- nncross(pp_day7_y, pp_day1_y, what = c("dist", "which"), k=1, sortby = "range") # sortby range means sorting will occur on coords that has larger value (in Y)

print(nncross.output)

plot(superimpose(Day7 = pp_day7_y, Day1 = pp_day1_y), 
     main = "nndist of cadavers between Day 1 and Day 7 in Quadrat Y", 
     cols = c("blue", "red"))
graphics::arrows(pp_day7_y$x, pp_day7_y$y, # draw arrow from...
      pp_day1_y[nncross.output$which]$x, pp_day1_y[nncross.output$which]$y, 
      length = 0.1)


