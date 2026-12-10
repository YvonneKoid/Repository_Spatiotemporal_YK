# SPATIOTEMPORAL DISTRIBUTION: NON-HYMENOPTERA
# To assess whether the newly appeared non-Hymenop. cadavers occur closer to the existing ones
# involve time points (temporal scale)

# FIGURE 6B, 6D; 
# SUPPLEMENT: Table S10 

#------- LOAD PACKAGES -----------------------------------------------------------------------------------
library(spatstat.geom) # sub-package from spatstat - for nearest neighbour distance
library(dplyr) 
library(ggplot2)
library(cowplot) # use to combine multiple graphs
library(ggpubr) # use when combining multiple graphs
library(tidyr)

library(flextable) # data table for export to words
library(officer)
library(broom)

# -----SET WORKING DIRECTORY --------------------------------------------------------------------------------
proj.path <- getwd()


# IMPORT DATA --------------------------------------------------------------------------------------------------
# the "as.is" argument: listed out the data from data type class  
raw1 <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T, as.is = F)
summary(raw1)

table(raw1$Host) # number of individuals per host group

# clean the raw1 data
dist.clean1 <-  raw1 %>% 
  filter(x != "NA", Host != "not epf") %>% # remove NA value from coordinates, and "not epf" from Host from the data
  select(Quadrat, ID, x, z, Host, time_appear, Day1, Day7, Day14, Day30, Day90, Day270, 
         Day1_new, Day7_new, Day14_new, Day30_new, Day90_new, Day270_new) # select also the old and new day

summary(dist.clean1)

# remove the "unknown" from the data 
dist.clean2 <- dist.clean1 %>%
  filter(Host != "unknown") # remove cadavers that are unknown

table(dist.clean2$Host)

#---------------------------------------------------------------------------------------------------------------------------------------------------------
# select data where host =ant 
# convert the ant to Hymenoptera
nonhyme_df <- dist.clean2 %>%
  mutate(Host = ifelse(Host == "ant", "Hymenoptera", "Non-Hymenoptera")) %>% 
  filter(Host == "Non-Hymenoptera") # include only the Non-Hymenoptera 

print(nonhyme_df)

# convert the "Quadrat" and "ID" to character data type
nonhyme_df$Quadrat <- as.character(nonhyme_df$Quadrat)
nonhyme_df$ID <- as.character(nonhyme_df$ID)

# create a two set of data frames 
# (OLD) one contain all the cadavers that remain within the quadrats 
# (NEW) the other contain only the newly appear individuals 

# (OLD) df for all cadavers that remain
nonhyme_old <- nonhyme_df %>% 
  select(Quadrat, ID, x, z, time_appear, Day1, Day7, Day14, Day30, Day90, Day270)
str(nonhyme_old) # check data structure


# (NEW) df for newly appear cadavers
nonhyme_new <- nonhyme_df %>% 
  select(Quadrat, ID, x, z, time_appear, Day1_new, Day7_new, Day14_new, Day30_new, Day90_new, Day270_new)
str(nonhyme_new) # check data structure

#------------------------------------------------------------------------------------------------------------------------------------------------------------
# (OLD)_extract all data points (observed cadavers) for each time point
# store the observed data as list
# each element is the days, and within each day is the data frame (contain x and y coordinates, ID, Quadrat)

# time points that need to be processed
dayTag <- c("Day1", "Day7", "Day14", "Day30", "Day90", "Day270")

# empty container to store the result
# list that is indexed, i.e. [[1]], [[2]], [[3]]
day_old_list <- vector("list", length(dayTag)) # list of 6 slots (6 time points), each element is the day

# so we need to name the list
# by assigning the dayTag to the list
names(day_old_list) <- dayTag 


# (OLD) LIST OF 6: TIME POINT DATA FRAME ----------------------------------

# create data frame for each Day
# for each element in object days, assign that element to the variable day [if it is not zero, and not NA]

# (OLD) LOOP THROUGH DAYS
for(i in dayTag) {
  nonhyme_old1 <- nonhyme_old %>% 
    
    # all_of = select variables (column) from character vector stored in the "dayTag" 
    select(Quadrat, ID, x, z, time_appear, all_of(i)) %>%
    filter(!is.na(.data[[i]]) & # keeps the row of column day (e.g. Day14) that is not NA
             .data[[i]] != 0) # keep rows where value is not zero
  
  day_old_list[[i]] <- nonhyme_old1 # assign the data output to the list
}

print(day_old_list) # List of 6 (each represent a single time point)

# check the total number of rows in the list (add all the rows across days)
sum(sapply(day_old_list, nrow)) 


# (OLD) COMPUTE PPP  ------------------------------------------------------

# calculate and create ppp object for each time point within each quadrat

# time points (day)
dayName_old <- names(day_old_list) # extract days from "day_old_list"

# quadrat
# given that all time point have same number of quadrats, so it is ok to select any Day (e.g. Day1)
quaName_old <- unique(day_old_list$Day1$Quadrat) 

# create an empty list to store the result
ppp_old_nonhyme <- vector("list", length(dayName_old))

# name the list
names(ppp_old_nonhyme) <- dayName_old

# (OLD) LOOP THROUGH DAYS
for(o in dayName_old) {
  dfCurrent <- day_old_list[[o]] # extract day (d1 = Day1, d2 = Day7, etc) and assign to df.days
  cat("Processing", o, "-rows:", nrow(dfCurrent), "\n")
  
  # create an empty list and assign to the ppp.nested[[d]] (respective time point) as a sublist
  ppp_old_nonhyme[[o]] <- list() 
  
  # LOOP THROUGH QUADRAT
  for(n in quaName_old){
    
    #define observation window
    winRange <- owin(xrange = c(1,50), yrange = c(1, 50)) 
    
    # calculate ppp
    ppp_old_nonhyme[[o]][[n]] <- ppp(dfCurrent$x[dfCurrent$Quadrat == n],
                                dfCurrent$z[dfCurrent$Quadrat == n],
                                marks = dfCurrent$ID[dfCurrent$Quadrat == n], # keeping ID as mark
                                window = winRange)
  }
}

print(ppp_old_nonhyme) # list of 6



# (NEW) LIST OF 6: TIME POINT DATA FRAME ----------------------------------

# extract all the newly appear data (observed cadavers) for each time point

# time points 
dayTag1 <- c("Day1_new", "Day7_new", "Day14_new", "Day30_new", "Day90_new", "Day270_new")

# create an empty container to store the results
day_new_list <- vector("list", length(dayTag1))

# name the list
names(day_new_list) <- dayTag1

# create a data frame for each day
# for each timepoint (day), assign the rows (in data frame) in the 

# (NEW) LOOP THROUGH DAYS 
for(j in dayTag1) {
  nonhyme_new1 <- nonhyme_new %>% 
    
    #all_of means select variables (column) from character vector that stored in j
    select(Quadrat, ID, x, z, time_appear, all_of(j)) %>% 
    filter(!is.na(.data[[j]]) & # keeps the rows if the value is not NA
             .data[[j]] != 0) # keep the rows if value is not zero
  
  day_new_list[[j]] <- nonhyme_new1 # assign data output
}

print(day_new_list)

# check the total number of rows in data frame
sum(sapply(day_new_list, nrow))



# (NEW) COMPUTE PPP -------------------------------------------------------

# calculate and create ppp object for each time point within each quadrat (only newly appear individuals)

# time point
dayName_new1 <- names(day_new_list) # extract the day from day_new_list

# quadrat
quaName_new1 <- unique(day_new_list$Day1_new$Quadrat) # # given that all time point have same number of quadrats, so it is ok to select any Day (e.g. Day1)

# create a list to store the result
ppp_new_nonhyme <- vector("list", length(dayName_new1))

# name the list
names(ppp_new_nonhyme) <- dayName_new1

# LOOP THROUGH DAY
for(l in dayName_new1){
  dfCurrent1 <- day_new_list[[l]]
  cat("Processing", l, "- rows:", nrow(dfCurrent1), "\n")
  
  # create an empty list and assign to the ppp.nested[[dNew]] (respective time point) as a sublist
  ppp_new_nonhyme[[l]] <- list() 
  
  # LOOP THROUGH QUADRAT
  for(m in quaName_new1){
    # create observation window
    winRange_new <- owin(xrange = c(1,50), yrange = c(1,50))
    
    # calculate ppp
    ppp_new_nonhyme[[l]][[m]] <- ppp(dfCurrent1$x[dfCurrent1$Quadrat == m],
                                         dfCurrent1$z[dfCurrent1$Quadrat == m],
                                         marks = as.character(dfCurrent1$ID[dfCurrent1$Quadrat == m]),  # extract the ID
                                         window = winRange_new)
  }
}

print(ppp_new_nonhyme)


# (OBSERVED) PAIRWISE COMPARISON (NEW VS OLD) ----------------------------------------

# 3 quadrats, each with 6 time points
# pairwise comparison within each quadrat across 6 consecutive days (Day1 vs Day7)

# go to each quadrat
# for each quadrat, extract all the pairwise comparison between daypair
# calculate the nndist for each daypair for each quadrat (using nncross)
# ppp_old_nonhyme vs ppp_new_nonhyme

# time point for OLD
# exclude Day270
timeOLD_nonhyme <- c("Day1","Day7","Day14", "Day30","Day90")

# time point for NEW
# exclude Day1
timeNEW_nonhyme <- c("Day7_new", "Day14_new", "Day30_new","Day90_new","Day270_new")

# quadrat name
plotName_nonhyme <- c("Y","V","N")

# create empty list to store the result
cross_obs <- list()


#LOOP THROUGH QUADRAT (go to each quadrat)
for(i in plotName_nonhyme) { # take each element in plotName_nonhyme, store temporarily in i, and run the loop
  
  # prepare for pairwise comparison (new vs old)
  for(j in timeNEW_nonhyme){
    
    for(k in timeOLD_nonhyme){
      
      day_new3 <- j # getting actual name for days instead of indices
      day_old3 <- k
      
      # extract the two ppp object to be ready for nncross computation
      ppp.new3 <- ppp_new_nonhyme[[day_new3]][[i]]
      ppp.old3 <- ppp_old_nonhyme[[day_old3]][[i]]
      
      # check for empty ppp object
      # if there is an empty pattern skip to next
      if(ppp.new3$n == 0 | ppp.old3$n == 0) {
        message("Skipping ", i, " ", day_new3, " vs ", day_old3, "because one pattern is empty")
        next
      }
      
      
      # run nncross between consecutive days for particular quadrat
      # each point in (from_ppp = "query pattern"), looks for its nndist in (to_ppp = "the target pattern)
      nn3 <- nncross(ppp.new3, 
                     ppp.old3, 
                     what = c("dist", "which"), 
                     k =1, 
                     sortby = "range")
      
      # name the list
      # unique character name for list elements
      cross_name3 <- paste0(i, "_", day_new3, "_vs_", day_old3) # 65 combinations (all 3 quadrats)
      
      # creating data frame & assigning to an element of list named "cross_result1"
      cross_obs[[cross_name3]] <- data.frame(
        QuadratID = rep(i, ppp.new3$n), # rep = repeats the element of the vector (i.e.day) a specified number of times (i.e. following the n of ppp.new)
        DayNew_from = rep(day_new3, ppp.new3$n),
        DayOld_to = rep(day_old3, ppp.new3$n), # repeat the day following the "new day"
        Cada_id_new = marks(ppp.new3), # picks out specify matched IDs that correspond to each "from_ppp" point
        Cada_id_old = marks(ppp.old3)[nn3$which],
        x_new = ppp.new3$x,
        y_new = ppp.new3$y,
        x_old = ppp.old3$x[nn3$which],
        y_old =ppp.old3$y[nn3$which],
        nnDistance = nn3$dist)
    }
  }
}

print(cross_obs) # NNDIST FOR OBSERVED DATA


# (OBSERVED) EXTRACT: NEW > OLD  -----------------------------------------------------

# because it is not useful to compare the data where the OLD > NEW
# extract all comparison of the days
dayName4 <- names(cross_obs)

# extract the new and old days number # number only
# sub means substitute; "\\1" means the replacement (whatever that matched inside ([0-9]+))
NEWday4 <- as.numeric(sub(".*Day([0-9]+)_new.*", "\\1", dayName4))
OLDday4 <- as.numeric(sub(".*_vs_Day([0-9]+)*", "\\1", dayName4))

# create a data frame
data.frame(name = dayName4, NEWday4, OLDday4)

# filter for NEWday > OLDday
# the output is the index
keep_idx4 <- which(NEWday4 > OLDday4)

# assign the names to filtered index (dayName4)
names_to_keep4 <- dayName4[keep_idx4]

# subset the list
# create a filter version
cross_obs_filtered <- cross_obs[names_to_keep4]

print(cross_obs_filtered) # final result for nncross


# COMBINE DATA FRAME WITH SAME DAYPAIR ------------------------------------

# remove the quadrat label in the day name
# substitute the first two character of the day name with nothing (Day270_new_vs_Day90)
names(cross_obs_filtered) <- sub("^.{2}", "", names(cross_obs_filtered))

# split the lists by name of daypairs and then merge them into data frame
cross_obsDF <- lapply(split(cross_obs_filtered, names(cross_obs_filtered)),
                       function(x) do.call(rbind, x)) # merging the data frame

# final data table here
print(cross_obsDF)


# CALCULATE THE MEAN OF NNDIST FOR EACH DAYPAIR ---------------------------
# regardless of the quadrat

# mean nndist for each daypair (total 15 daypairs)
# extract the daypairs
paired1 <- names(cross_obsDF)

# create an empty list to store the result
meanNN_obs_nonhyme <- vector("list", 15)

# name the list
names(meanNN_obs_nonhyme) <- paired1

for(i in paired1){
  
  cur_paired1 <- cross_obsDF[[i]]
  
  # mean nndist for 15 daypairs
  meanNN_obs_nonhyme[[i]] <- mean(cur_paired1$nnDistance, na.rm = TRUE)
}

print(meanNN_obs_nonhyme) # DATA FRAME OF MEAN NNDIST

#-------------------------------------------------------------------------------------------------------------------------------------------
# convert into a single data frame
meanNN_obs_nonhyme2 <- data.frame(
  daypair = names(meanNN_obs_nonhyme), # a column named "daypair" that contains the names of daypair
  mean_nndist = unlist(meanNN_obs_nonhyme),
  row.names = NULL)

# MEAN NNDIST FOR EACH DAY PAIR (FINAL RESULT)
print(meanNN_obs_nonhyme2) # 15 daypairs

#------------------------------------------------------------------------------------------------------------------------------------------
# NULL HYPOTHESIS:
# to examine the spatial distribution of newly appeared cadavers across time slices,
# we expect the mean nndist between cadavers is smaller when time interval is shorter.
# on the other hand, 
# as the time interval increases, the mean nndist between cadavers is larger
# (because the turnover could be high, some individuals could already be gone; therefore the effect is not obvious)

#-----------------------------------------------------------------------------------------------------------------------------------------
# SIMULATION FOR 1000 TIMES ---------------------------------------------------------------------------------------------------------------
# because we are interested in the spatial pattern of the newly appeared cadavers
# therefore we focus the dataset that contain only newly appeared cadavers: "day_new_list"
# we compare the old ppp dataset with the new simulated ppp dataset (1000 times)


# time point 
dayName_sim <- names(day_new_list)

# quadrat
quaName_sim <- unique(day_new_list$Day1_new$Quadrat) # given that all time point have same number of quadrats, so it is ok to select any Day (e.g. Day1)

# 1000 simulation
nsim1 <- 1000

# empty container for storing the final result of simulations
sim_result <- vector("list", nsim1)

# create observation window
Win <- owin(xrange = c(1,50), yrange = c(1,50))

# 1-- go into each daypair, and then each quadrat
# 2-- within each quadrat, sample x and y coordinates, based on the number of rows exist within that quadrat
# 3-- then calculate the ppp of the samples within the quadrat
# 4-- after that go to second quadrat of the same daypair, perform the same thing in step2 
# 5-- after finish loop through all the quadrats of that daypair, move to another daypair (step1), then go to all quadrats (step2 and 3)
# 6-- do all the steps for 1000 times

# LOOP FOR SIMULATION
for(i in 1:nsim1){
  
  sim_result[[i]] <- list() # container for this simulation
  
  # LOOP FOR DAY
  for(u in dayName_sim){ # Loop over each element in dayName_sim & assign the current element as i at each iteration
    
    # subset the current day from the ori data
    current_newDay_sim <- day_new_list[[u]] 
    
    # prepare empty container
    sim_result[[i]][[u]] <- list()
    
    # LOOP FOR QUADRAT
    for(w in quaName_sim){
      
      # subset the current quadrat from that particular daypair
      newDayQua_sim <- current_newDay_sim[current_newDay_sim$Quadrat == w, ]
      nrow_qua1 <- nrow(newDayQua_sim)
      
      # Skip if there is any empty quadrats
      if (nrow_qua1 == 0) {
        sim_result[[i]][[u]][[w]] <- list(
          sim_coordinates = NULL,
          sim_ppp = NULL
        )
        next
      }
      
      #generate random coordinates x and y
      coords_sim <- cbind(sample(x = 1:50, size = nrow_qua1, replace = TRUE),
                          sample(x = 1:50, size = nrow_qua1, replace = TRUE))
      
      # assign current quadrat as marksDF
      marksID <-  as.character(newDayQua_sim$ID)
      
      
      # CALCULATE PPP USING RANDOMIZE SAMPLED COORDINATES
      ppp_object <- ppp(x = coords_sim[, 1],
                        y = coords_sim[, 2],
                        marks = marksID,
                        window = Win)
      
      # sotre both results: coords and ppp object
      sim_result[[i]][[u]][[w]] <- list(
        sim_coordinates = coords_sim,
        sim_ppp = ppp_object)
      
    } # END OF QUADRAT LOOP
  } # END OF DAY LOOP
} # END OF SIMULATION


View(sim_result) # contain 1000 list and each quadrat contain ppp object

print(sim_result[[1]])


 
# (SIMULATED) PAIRWISE COMPARISION (OLD VS NEW) ---------------------------------------

# 1-- pair the old vs new days --> forming the daypair
# 2-- after forming the daypair, go to each quadrat within that particular daypair to perform nndist
# 3-- nndist was perform using simulated ppp (from NEW, 1000 times) vs old ppp (from OLD, observed data)

# time point for OLD 
time.old <- c("Day1","Day7","Day14", "Day30","Day90")

# time point for NEW
time.new <- names(sim_result[[1]])
#c("Day7_new", "Day14_new", "Day30_new","Day90_new","Day270_new")

# quadrat name
qua.Name <- c("Y","V","N")

# create empty list to store the result
cross_nonhyme_sim <- vector("list", nsim1)

# the nsim1 is retrieved from previous code
# read the i-th simulation from the previously created "sim_result"
for(i in 1: nsim1){
  
  message("Processing simulation ", i)
  
  cross_nonhyme_sim[[i]] <- list() # create container for this simulation
  
  # LOOP THROUGH EACH QUADRAT
  for(q1 in qua.Name){
    
    # FORM DAYPAIR AND LOOP THROUGH THEM
    for(new in time.new){
      
      for(old in time.old){
        
        # extract simulated ppp obejct from sim1000 
        ppp_NEW <- sim_result[[i]][[new]][[q1]][["sim_ppp"]]
        
        # extract ppp object from ppp_old_nonhyme
        ppp_OLD <- ppp_old_nonhyme[[old]][[q1]]
        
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
        nn_nonhyme <- nncross(ppp_NEW, 
                       ppp_OLD, 
                       what = c("dist", "which"), 
                       k =1, 
                       sortby = "range")
        
        # create output data frame
        output_df <- data.frame(
          QuadratID = rep(q1, ppp_NEW$n),
          DayNew_from = rep(new, ppp_NEW$n),
          DayOld_to = rep(old, ppp_NEW$n),
          Cada_id_new = ppp_NEW$marks,   # ID for query points
          Cada_id_old = ppp_OLD$marks[nn_nonhyme$which],  # ID of matched point
          x_new = ppp_NEW$x,
          y_new = ppp_NEW$y,
          x_old = ppp_OLD$x[nn_nonhyme$which],
          y_old = ppp_OLD$y[nn_nonhyme$which],
          nnDistanceSim = nn_nonhyme$dist)
        
        # storage name
        name_out <- paste0(q1,"_",new,"_vs_",old)
        
        cross_nonhyme_sim[[i]][[name_out]] <- output_df
      }
    }
  } # END OF LOOP FOR QUADRAT
} # END OF LOOP (EACH SIMULATION)


cross_nonhyme_sim[[1]] # result for the first simulation

View(cross_nonhyme_sim) # 1000 simulation


# (OBSERVATION) FILTER  DAYPAIR: NEW > OLD ----------------------------------------------

# extract data where "new day" greater than "old day" number
nameList1 <- names(cross_nonhyme_sim[[1]]) # extract all comparison of the days

# extract the new and old days number # number only
# sub means substitute; "\\1" means the replacement (whatever that matched inside ([0-9]+))
NEWday1 <- as.numeric(sub(".*Day([0-9]+)_new.*", "\\1", nameList1)) 
OLDday1 <- as.numeric(sub(".*_vs_Day([0-9]+)$", "\\1", nameList1))

# create a data frame
data.frame(name = nameList1, NEWday1, OLDday1)

# filter for NEW_day > OLD_day
keep_idxSim1 <- which(NEWday1 > OLDday1)

# name the indexed list 
names_to_keepSim1 <- nameList1[keep_idxSim1]

# Go through each simulation in cross_nonhyme_sim, and inside each one, 
# keep only the data frames whose names appear in names_to_keepSim1 (filtering)
# matching and filtering
cross_sim_filtered <- lapply(cross_nonhyme_sim, function(sim){
  sim[names_to_keepSim1]
})


# check the first simulation
cross_sim_filtered[[1]]

# 1000 lists
View(cross_sim_filtered) # 45 daypairs across all 3 quadrats



# (SIMULATED) RENAME DAYPAIR + MERGE + MEAN NNDIST PER DAYPAIR + ACROSS ALL 1000 SIMULATION ------------
# go to the first simulation, 
# replace the first two characters of element name, 
# combine (group) the quadrat with the same daypair 
# then calculate the mean nndist for each daypair 

nndist_per_daypair <- vector("list", length = length(cross_sim_filtered))

for(i in seq_along(cross_sim_filtered)){
  
  # go into i simulation 
  sim <- cross_sim_filtered[[i]]
  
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
  nndist_per_daypair[[i]] <- data.frame(daypair = names(mean_sim),
                                  meanNN = unlist(mean_sim),
                                  row.names = NULL)
  
}

View(nndist_per_daypair) # 15 daypairs x 1000 times


nndist_per_daypair[[1]]


# (SIMULATED) MERGE DF WITH SAME DAYPAIR + MEAN NNDIST -----------------------------------------

# bind all the lists into a data frame
# then find the similar daypair, and combine them
# finally, calculate the mean of mean nndist for that daypair

# bind all the list of data frames into a single data frame
bind_all <- do.call(rbind, nndist_per_daypair)

print(bind_all) # 15 daypairs x 1000 times

# using dplyr 
# group the daypair with same name
# calculate the mean of meanNN and sd, with 95% CI

meanNN_sim <- bind_all %>% 
  group_by(daypair) %>% # group the 1000 simulation by daypair
  summarise( # the do a summary statistic
    mean_nndist = mean(meanNN),
    sd = sd(meanNN),
    median_sim = median(meanNN),
    quan_lower_05 = quantile(meanNN, 0.05), # quantile CI from 1000 simulations for that daypair
    quan_upper_95 = quantile(meanNN, 0.95))

print(meanNN_sim)

# FINAL DATA TABLEFOR (OBSERVED)
# observed mean data table
print(meanNN_obs_nonhyme2)

# binding two data frames (obs and sim)
com_obs_sim <- bind_rows(meanNN_obs_nonhyme2, meanNN_sim)
print(com_obs_sim)


#------------------------------------------------------------------------------------------------------------------------
mc_pvalue1 <- function(null_values1, obs_value1) {
  (sum(null_values1 < obs_value1) + 1) / (length(null_values1) + 1)
}


# Calculate p-values for each daypair
# use bind_all data (15 daypairs x 1000 times)
pval_nonhyme <- bind_all %>% 
  group_by(daypair) %>% 
  summarise(p_value = mc_pvalue1(meanNN, 
                                meanNN_obs_nonhyme2$mean_nndist[meanNN_obs_nonhyme2$daypair == unique(daypair)]))
pval_nonhyme

library(stringr)

# add day interval
pval2_nonhyme <- pval_nonhyme %>% 
  separate(daypair, into = c("dayN", "dayO"), sep = "_vs_") %>% # slit the daypair
  mutate(dayN = as.numeric(str_extract(dayN, "\\d+")),
         dayO = as.numeric(str_extract(dayO, "\\d+")),
         interval = dayN - dayO)

pval2_nonhyme # final p-value data


# FINDING THE DAY INTERVAL FOR EACH DAYPAIR -------------------------------
# add new column called "interval"
library(stringr)

com_obs_sim2 <- com_obs_sim %>% 
  separate(daypair, into = c("dayNEW", "dayOLD"), sep = "_vs_") %>% # split the daypair 
  mutate(dayNEW = as.numeric(str_extract(dayNEW, "\\d+")), # extract the numbers 
         dayOLD = as.numeric(str_extract(dayOLD, "\\d+")), # extract the numbers, + means more than 1 number
         interval = dayNEW - dayOLD)

# add type
com_obs_sim2$type <- rep(c("obs", "simu"), each = 15)

# FINAL COMBINED DATA FRAME
print(com_obs_sim2)


# SRANDARDIZE EFFECT SIZE (SES) -------------------------------------------

# split the data by type: obs and simu
observed <- com_obs_sim2 %>% 
  filter(type == "obs") %>% 
  select(interval, mean_nndist_obs = mean_nndist)

simulated <- com_obs_sim2 %>% 
  filter(type == "simu") %>% 
  select(interval, 
         mean_nndist_simu = mean_nndist, 
         sd_simu = sd, 
         quan_lower_05, 
         quan_upper_95, 
         median_sim)


# join by interval; then calculate the SES (OBSERVED vs SIMULATED MEAN)
ses_df <- observed %>% 
  inner_join(simulated, by = "interval") %>% 
  mutate(SES = (mean_nndist_obs - mean_nndist_simu)/sd_simu)

print(ses_df)

#--------------------------------------------------------------------------------------------------------
# P-VALUE, INTERVAL, SES

# combine with the ses result
ses_value <- ses_df %>% 
  select(interval, SES)

pval2_nonhyme2 <- pval2_nonhyme %>% # combined with p-value
  inner_join(ses_value, by = "interval")

pval2_nonhyme2


# ----------- SUPLEMENT: TABLE S10 ---------------------------------------------------

# SAVE THE TABLE WITH SES, P-VALUE, AND DAY INTERVAL AS WORDS DOCUMENT

library(flextable) # data table for export to words
library(officer)

# convert the p-value to 3 decimal places
pval2_nonhyme2$p_value <- round(pval2_nonhyme2$p_value, 3)
pval2_nonhyme2$SES <- round(pval2_nonhyme2$SES, 3)

# convert result into tidy table
pval_tbl2 <- flextable(pval2_nonhyme2)

nonhyme_pvalDOC <- read_docx()

doc_nonhyme_pvalue <- body_add_flextable(x = nonhyme_pvalDOC, value = pval_tbl2)

print(doc_nonhyme_pvalue, target = "nonhyme_pvalue_corrected.docx")

#------------------------------------------------------------------------------------------------------------------------

# create new grouping variable for combined legend
com_obs_sim2$legend_group <- ifelse(com_obs_sim2$type == "obs" & com_obs_sim2$interval %in% c(60,83),
                                    "Observed Mean (significant)",
                                    ifelse(com_obs_sim2$type == "obs",
                                           "Observed Mean",
                                           "Simulated Mean"))



# GGPLOT: MEAN NNDIST AGAINST DAY INTERVAL --------------------------------

nonhyme_nndist_interval <- ggplot(data = com_obs_sim2, 
                                  aes(x = interval)) +
  # null distribution
  geom_errorbar(aes(ymin = quan_lower_05, 
                    ymax = quan_upper_95, 
                    color = legend_group), 
                width = 0,
                alpha = 0.6,
                linewidth = 1.5) +
  
  # points - observed and simulated mean
  geom_point(aes(y = mean_nndist,
                 color = legend_group,
                 fill = legend_group,
                 shape = legend_group), 
             size = 3.5) + 
  
  scale_x_continuous(limits = c(0, 270),
                     breaks = seq(0, 270, by = 30)) +
  scale_y_continuous(labels = function(x) x*10,
                     limits = c(0, 30),
                     breaks = seq(0, 30, by = 5)) +
  labs(x = expression(Delta~"Time point (day)"), 
       y = "Nearest neighbour distance (cm)", 
       color = "", 
       shape = "") +
  
  # Map shapes: circles for observed, triangle for simulated
  scale_shape_manual(values = c("Observed Mean" = 16, 
                                "Observed Mean (significant)" = 16, 
                                "Simulated Mean" = 17)) +
  
  # Map colors
  scale_color_manual(values = c("Observed Mean" = "#0077b6", 
                                "Observed Mean (significant)" = "limegreen", 
                                "Simulated Mean" = "#ea7317")) +
  
  scale_fill_manual(values = c("Observed Mean" = "#0077b6", 
                               "Observed Mean (significant)" = "limegreen", 
                               "Simulated Mean" = "#ea7317")) +
  
  # Merge color and shape into one legend
  guides(fill = "none",
         color = guide_legend(title = "", byrow = TRUE),
         shape = guide_legend(title = "", byrow = TRUE)) +
  
  theme_pubr() +
  theme(legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        legend.position = "right",
        legend.direction = "vertical",
        legend.spacing.y = unit(1.0, "cm"),
        legend.key.height = unit(1.0, "cm"))

nonhyme_nndist_interval

ggsave("nonhyme_nndist_interval.png", 
       nonhyme_nndist_interval, 
       width = 25, 
       height = 20, 
       dpi = 300, 
       units = "cm")


# GGPLOT: SES GRAPH -------------------------------------------------------------------------------

# create a column for to set color for significant point (time point 60 and 83)
ses_df$point_color <- ifelse(ses_df$interval %in% c(60, 83), "limegreen", "black")

ses_df


nonhyme_SES_plot <- ggplot(data = ses_df, aes(x = interval)) +
  
  # Observed points with conditional color
  geom_point(aes(y = SES, color = point_color), 
             size = 3.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkgrey") +
  scale_color_manual(name = NULL,
                     labels = c("SES", "SES (significant)"),
                     values = c("black" = "black", "limegreen" = "limegreen")) +
  scale_y_continuous(limits = c(-3.0, 3.0),
                     breaks = seq(-3.0, 3.0, by = 0.5)) +
  scale_x_continuous(limits = c(0, 270),
                     breaks = seq(0, 270, by = 30)) +
  labs(x = expression(Delta~"Time point (day)") , 
       y = "Standardised effect size (SES)") +
  theme_pubr() +
  theme(legend.position = "right",
        legend.direction = "vertical",
        legend.key.height = unit(1.0, "cm"),
        legend.spacing.y = unit(1.0, "cm"),
        legend.text = element_text(size = 16),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14))

print(nonhyme_SES_plot)

ggsave("nonhyme_SES_plot.png", 
       nonhyme_SES_plot, 
       width = 25, 
       height = 20, 
       unit = "cm", 
       dpi = 300)

#--------------------------------------------------------------------------------------------------------------
# Merging all 4 graphs (nndist + ses) for both Hymenoptera and non-Hymenoptera
# use cowplot package here




# Extract the legends 
legend_nndist_nonhyme <- get_legend(nonhyme_nndist_interval) # for nndist non-hymenoptera
legend_ses_nonhyme <- get_legend(nonhyme_SES_plot) # for ses of non-hymenoptera

# Stack the two legends vertically
combined_legend <- plot_grid(legend_nndist_nonhyme, legend_ses_nonhyme,
                             ncol = 1,
                             rel_heights = c(1, 1))  # legend size 1:1

# Remove legends from all plots
plotA_noleg <- hyme_nndist_interval + theme(legend.position = "none")
plotB_noleg <- nonhyme_nndist_interval + theme(legend.position = "none")
plotC_noleg <- hyme_SES_plot + theme(legend.position = "none")
plotD_noleg <- nonhyme_SES_plot + theme(legend.position = "none")

# Combine panels
panels <- plot_grid(plotA_noleg, plotB_noleg,
                    plotC_noleg, plotD_noleg,
                    ncol = 2, nrow = 2,
                    align = "hv",
                    axis = "tblr",
                    labels = c("A", "B", "C", "D"),
                    label_size = 24)
plot_grid(panels)

# save the combine panels 
ggsave("panels.png", width = 30, height = 30, dpi = 300, unit = "cm")


# save the stacked legends separately
plot_grid(combined_legend)

ggsave("combined.png", width = 30, height = 30, dpi = 300, unit = "cm")


# Combine the panels and the legends externally in the inkscape program

# ========= CODE END HERE ============================================================






