# SPATIAL DISTRIBUTION
# FIGURE 5A, 5B, 5C
# data set were pooled across time


# -----PACKAGES ----------------------------------------------------------------

library(spatstat.geom) # sub-package from spatstat - for nearest neighbour distance
library(dplyr)
library(ggplot2)
library(ggpubr)
library(tidyr)

# these packages use for tidy and export tables for publication standard
library(flextable) # data table for export to words
library(officer)
library(broom)

# -----GET WORKING DIRECTORY ---------------------------------------------------
proj.path <- getwd()


# -----IMPORT DATASET ----------------------------------------------------------
# the "as.is" argument: listed out the data from data type class  
dist.raw <- read.csv(file.path(proj.path, "monitor_data.csv"), header = T, as.is = F)

summary(dist.raw) # data summary

table(dist.raw$Host)

# Remove NA value from the data (i.e. data from Day 298)
# coordinates (x and y were not recorded for day 298)
# Remove hosts that are not epf and unknown

dist.clean <-  dist.raw %>%
  filter(x != "NA", Host != "not epf", Host != "unknown") %>%
  select(Quadrat, ID, Height.cm, x, z, Host)

summary(dist.clean)

# Create new columns "x.scaled.cm" and "z.scaled.cm"
dist.clean["x.scaled.cm"] <- dist.clean["x"]*10
dist.clean["z.scaled.cm"] <- dist.clean["z"]*10

summary(dist.clean) # clean data!

# each quadrat contains different number of individuals!
summary(dist.clean$Quadrat) 


# -----HYEMNOPTERA: SPATIAL DISTRIBUTION (SNAPSHOT) ----------------------------

ant.data <- dist.clean %>%  # clean the data set
  filter(Host == "ant") %>% 
  mutate(Host = ifelse(Host == "ant", "Hymenoptera", "non-Hymenoptera"))

summary(ant.data)

# Calculate the nearest neighbour distance (nndist)  for all the ant cadavers, 
# SEPERATELY FOR ALL 3 QUADRATS
# regardless of the time point (whether the indiv. appear on day 1 or day 7, or day 270)


# -----HYMENOPTERA: OBSERVED DATA : PREPARE FOR LOOP  --------------------------

# extract the unique quadrats (Total 3 quadrats)
qua_names_ant <- unique(ant.data$Quadrat) 
str(qua_names_ant) # note that names are factor

# change to character data type because the names of the quadrats are not factor level
# also avoid assigning number e.g. Y=1, V=2, N=3
qua_names_label <- as.character(qua_names_ant)
print(qua_names_label) # label as character for each of the quadrat

# to inspect the nn_dists for each quadrat
nndist_list.ant <- list()

# empty container for storing the nndist for each quadrat
df_all_ant <- vector()


# -----HYMENOPTERA OBSERVED DATA: LOOP FOR EACH QUADRAT --------------------------------------

# calculate the nndist of each individuals, seperately for each quadrat
# each quadrat contains diff. number of individuals
for(b in seq_along(qua_names_label)) {
  current_quadrat.ant <- qua_names_label[b] # assign name of the current quadrat that I am working on; e.g. Y to Y 
  
  # subset the cadavers (data) from current plot, assign it into a new data frame name df
  subset.ant <- subset(ant.data, Quadrat == current_quadrat.ant)
  
  # compute nearest neighbour distance
  nndist_list.ant[[current_quadrat.ant]] <- nndist(subset.ant$x, subset.ant$z, k =1)
  
  df_all_ant[[current_quadrat.ant]] <- data.frame(nndistance.ant = nndist_list.ant[[current_quadrat.ant]])
  
}

# data list of nndist of each individuals for each quadrat
print(df_all_ant)

# binding all three list; using do.call
# as data frame
bind_ant <- do.call(what = "rbind", args = df_all_ant)

# -----HYMENOPTERA OBSERVED MEAN NNDIST ----------------------------------------

# calculate the observed mean and sd of nndist after combinding all quadrats
obs.meanAnt <- sapply(bind_ant, function(x) c(mean = mean(x), sd = sd(x)))

print(obs.meanAnt) 

# extract the observed mean nndist, used for p-value calculation
mean_antOBS <- obs.meanAnt[1,] 

# observed mean nndist END HERE


# -----HYMENOPTERA: NULL MODEL DISTRIBUTION TEST STATISTIC ---------------------
# perform null model test with Monte Carlo simulation

# -----HYMENOPTERA: NULL: PREPARE FOR LOOP -------------------------------------

# select quadrat label; total should be 3 
qua_names_ant2 <- unique(ant.data$Quadrat) 
str(qua_names_ant2)

# change to character data type because the names of the quadrats are not factor level
# also avoid assigning number e.g. Y=1, V=2, N=3
qua_names_antchar <- as.character(qua_names_ant2)

# create a vector to store the simulated coordinates for ants
ant.coords <- list()

# indicates 1000 times simulations (use later in the loop)
nrepAnt <- 1000

# create an empty list for storing the mean of simulated/null nndist 
null.meanAnt <- vector(length = nrepAnt)


# -----HYEMNOPTERA: NULL MODEL SIMULATION --------------------------------------

# LOOP FOR SIMULATION (1 TO 1000)
for(w in 1:nrepAnt) {
  
  # LOOP FOR EACH QUADRAT
  for(s in seq_along(qua_names_antchar)) {
  current_quadrat_ant2 <- qua_names_antchar[s]
  
  # subset the data, to get the no. of individuals in current_quadrat2
  simul.ant.df <- subset(ant.data, Quadrat == current_quadrat_ant2)
  
  # select the number of rows occur within current quadrat
  n.ant.points <- nrow(simul.ant.df)  
  
  # simulate random coordinates; store in ant.coords
    ant.coords[[current_quadrat_ant2]] <- cbind(
      sample(x = 1:50, size = n.ant.points, replace = TRUE),
      sample(x = 1:50, size = n.ant.points, replace = TRUE))
  }
  
# calculate the nndist for each individual within each quadrat
# then, bind all 3 quadrats and calculate their mean nndist 
# perform the previous steps for 1000 times
null.meanAnt[[w]] <- mean(c(nndist(ant.coords$Y, k = 1),
                            nndist(ant.coords$V, k = 1),
                            nndist(ant.coords$N, k = 1)))
  
}

# 1000 nndist, simulated through Monte Carlo simulation
print(null.meanAnt)# vector list

m <- sapply(null.meanAnt, mean)

# mean of mean nndist, standard deviation, and standard error (how precise is the estimated mean -- null mean)
c(mean = mean(m), sd = sd(m), se = sd(m)/sqrt(length(m)))


# -----CALCULATE THE STANDARDISE EFFECT SIZE (SES) -----------------------------

# the observed mean nndist (Hymenoptera)
mean_antOBS
# the null mean nndist
mean(null.meanAnt)

# calculate the SES
ses_ant <- (mean_antOBS - mean(null.meanAnt))/sd(null.meanAnt)
ses_ant


# -----CALCULATING THE P-VALUE -------------------------------------------------

# one-tailed test 
# Hypothesis: obs nndist < null nndist = aggregation

# where does the observed statistic fall in the null distribution
# how often the null values are as extreme as the observed
(sum(null.meanAnt < mean_antOBS) + 1)/(1000 +1)


# -----GGPLOT: HISTOGRAM 1: HYMENOPTERA ----------------------------------------

df.null.meanAnt <- data.frame(nndist_valueAnt = null.meanAnt)

# calculate the number of bins needed
sqrt(nrow(df.null.meanAnt)) # abut 32 bins

# calculate the binwidth (use for plotting historgam)
(max(df.null.meanAnt$nndist_valueAnt)-min(df.null.meanAnt$nndist_valueAnt))/sqrt(nrow(df.null.meanAnt))
# so it is about 0.03 or 0.04

# ggplot histogram
# assing the observed mean as blue
blue.observed <- "#266ca9"
grey4 <- "#b4b4b4"

# HYMENOPTERA
hist.ant <- ggplot(data = df.null.meanAnt, aes(x = nndist_valueAnt)) +
  geom_histogram(binwidth = 0.025, color = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     limits = c(0, 100),
                     breaks = seq(0, 100, by = 20),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_x_continuous(limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     labels = function(x) x*10, # relabel the x-axis without changing the original data
                     name = "") +
  theme_pubr()
  

hist.ant2 <- hist.ant + 
  geom_vline(xintercept = mean_antOBS, 
             linetype = "dashed", 
             color = blue.observed, 
             linewidth = 1.1) +
  geom_vline(xintercept = mean(df.null.meanAnt$nndist_valueAnt), 
             linetype = "solid", 
             color = "black", 
             linewidth = 1.1) +
  # add labels
  annotate("text",
           x = mean_antOBS,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 8) +
  annotate("text",
           label = "*",
           color = "red",
           x = 2.2,
           y = 85,
           size = 10) +
  annotate("text",
           x = mean(df.null.meanAnt$nndist_valueAnt),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 8) +
  theme(axis.title.y  = element_text(size = 24),
        axis.text.y = element_text(size = 22),
        axis.text.x = element_blank())

print(hist.ant2)


# --------------HYMENOPTERA SPATIAL DISTRIBUTION END HERE---------------------------------
# ========================================================================================

# -----NON-HYMENOPTERA: SPATIAL DISTRIBUTION (SNAPSHOT) ------------------------

summary(dist.clean)

# clean the data and select rows with host = non-ants
nonant.data <- dist.clean %>% 
  filter(Host != "unknown") %>% 
  mutate(Host = ifelse(Host == "ant", "Hymenoptera", "Non-Hymenoptera")) %>% 
  filter(Host == "Non-Hymenoptera")

summary(nonant.data)


# Calculate the nearest neighbour distance (nndist)  for all the non-ant cadavers, 
# SEPERATELY FOR ALL 3 QUADRATS
# regardless of the time point (whether the indiv. appear on day 1 or day 7, or day 270)

# -----NON-HYMENOPTERA: OBSERVED: PREPARE FOR LOOP ---------------------------------------------

# extract the unique quadrats (Total 3 quadrats)
qua_names_nonant <- unique(nonant.data$Quadrat) 

# change to character data type because the names of the quadrats are not factor level
# also avoid assigning number e.g. Y=1, V=2, N=3
qua_names_nonantlabel <- as.character(qua_names_nonant)
print(qua_names_nonantlabel) # label as character for each of the quadrat

# prepare a vector to store nndist for each quadrat
nndist_list.nonant <- list()

# create an empty vector to store result nndist nonant from data frame 
df_all_nonant <- vector()


# -----NON-HYMENOPTERA: OBSERVED DATA: LOOP FOR EACH QUADRAT ---------------------------------------

# LOOP FOR QUADRAT
for(c in seq_along(qua_names_nonantlabel)) {
  current_quadrat.nonant <- qua_names_nonantlabel[c] # assign name of the current quadrat that I am working on; e.g. Y to Y 
  
  # subset the cadavers (data) from current plot, assign it into a new data frame name df
  df.subset.nonant <- subset(nonant.data, Quadrat == current_quadrat.nonant)
  
  # compute nearest neighbour distance
   nndist_list.nonant[[current_quadrat.nonant]] <- nndist(df.subset.nonant$x, df.subset.nonant$z, k =1)
   
   df_all_nonant[[current_quadrat.nonant]] <- data.frame(nndistance.nonant = nndist_list.nonant[[current_quadrat.nonant]])

}

# nndist for each individuals within each quadrat
print(df_all_nonant)

# binding all the rows from 3 data set (3 quadrats)
bind.nonant <- do.call(what = "rbind", args = df_all_nonant)

# calculate the mean and sd for non-Hyme (nndist)
obs.meanNonant <- sapply(bind.nonant, function(x) c(mean = mean(x), sd = sd(x)))

print(obs.meanNonant)

# extract the observed mean nndist for non-hymenop
mean_nonantOBS <- obs.meanNonant[1, ]
# observed mean nndist for non-Hymenoptera end here


# -----NON-HYMENOPTERA: LOOP FOR NULL MODEL DISTRIBUTION -----------------------
# perform null model test with Monte Carlo simulation


# -----NON-HYMENOPTERA: NULL: PREPARE FOR LOOP ---------------------------------

# select quadrat label; total should be 3 
qua_names_nonant2 <- unique(nonant.data$Quadrat) 
str(qua_names_nonant2)

# change to character data type because the names of the quadrats are not factor level
# also avoid assigning number e.g. Y=1, V=2, N=3
qua_names_nonantchar <- as.character(qua_names_nonant2)
print(qua_names_nonantchar)

# an empty list to store the randomized coordinates
nonant.coords <- list()

nrepNonant <- 1000

null.meanNonant<- vector(length = nrepNonant)


# -----NON-HYMENOPTERA:NULL: LOOP FOR 3 QUADRATS -----------------------------------

# LOOP FOR SIMULATION (1 TO 1000)
for(f in 1:nrepNonant){
  
  # LOOP FOR EACH QUADRAT
  for(g in seq_along(qua_names_nonantchar)) {
  current_quadrat_nonant2 <- qua_names_nonantchar[g]
  
  # subset the data, to get the no. of individuals in current_quadrat2
  simul.nonant.df <- subset(nonant.data, Quadrat == current_quadrat_nonant2)
  
  # select the number of rows occur within current quadrat 
  n.nonant.points <- nrow(simul.nonant.df) 
  
  # random coordinates and calculate the mean NND
  nonant.coords[[current_quadrat_nonant2]] <- cbind(sample(x = 1:50, size = n.nonant.points, replace = TRUE),
                        sample(x = 1:50, size = n.nonant.points, replace = TRUE))
  
  }

# calculate the nndist for each individual within each quadrat
# then, bind all 3 quadrats and calculate their mean nndist 
# perform the previous steps for 1000 times  
null.meanNonant[f] <- mean(c(nndist(nonant.coords$Y, k = 1), 
                             nndist(nonant.coords$V, k =1),
                             nndist(nonant.coords$N, k =1)))
}

# 1000 nndist simulated through Monte Carlo simulation
print(null.meanNonant)


# -----CALCULATE THE P-VALUE ---------------------------------------------------

# observed mean nndist for non-ants
mean_nonantOBS

# NULL: calculate the mean of mean nndist (non-Hymen) + sd + se 
mn <- sapply(null.meanNonant, mean)
c(mean = mean(mn), sd = sd(mn), se = sd(mn)/sqrt(length(mn)))

# one-tailed test
# hypothesis obs < null = aggregation
# to check the total number of simulation that has the nndist value less then the obs mean
(sum(null.meanNonant < mean_nonantOBS) + 1)/ (1000 + 1)


# -----CALCULATE THE STANDARDISE EFFECT SIZE (SES) -----------------------------

(mean_nonantOBS - mean(null.meanNonant))/sd(null.meanNonant)


# -----GGPLOT: HISTOGRAM 2: NON-HYMENOPTERA ------------------------------------

# convert the null mean non-ant from vector to data frame
df_null_meanNonant <- data.frame(nndist_valueNonant = null.meanNonant)

# calculate the number of bins 
sqrt(nrow(df_null_meanNonant)) # about 32 bins 

# calculate the binwidth need for histogram plotting
(max(df_null_meanNonant$nndist_valueNonant)-min(df_null_meanNonant$nndist_valueNonant))/sqrt(nrow(df_null_meanNonant))
# binwidth about 0.04 or 0.05 

# NON-HYMENOPTERA
hist.nonant <- ggplot(data = df_null_meanNonant, aes(x = nndist_valueNonant)) +
  geom_histogram(binwidth = 0.03, colour = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     breaks = seq(0, 100, by = 20),
                     limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(labels = function(x) x*10, # relabel the x-axis without changing the original data
                     limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     name = "") +
  theme_pubr()


hist.nonant2 <- hist.nonant + 
  geom_vline(xintercept = mean_nonantOBS, 
             linetype = "dashed", 
             color = blue.observed, 
             linewidth = 1.1) +
  geom_vline(xintercept = mean(df_null_meanNonant$nndist_valueNonant), 
             linetype = "solid", 
             color = "black", 
             linewidth = 1.1) +
  # add labels
  annotate("text",
           x = mean_nonantOBS,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 8) +
  annotate("text",
           x = 3.0,
           y = 85,
           color = "red",
           size = 10,
           label = "*") + # p< 0.003
  annotate("text",
           x = mean(df_null_meanNonant$nndist_valueNonant),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 8) +
  theme(axis.title = element_text(size = 24),
        axis.text.y = element_text(size = 22),
        axis.text.x = element_blank())

print(hist.nonant2)


# ----- NON-HYMENOPTERA SPATIAL DISTRIBUTION END HERE------------------------------------------------
#====================================================================================================

# -----HYMENOPTERA VS NON-HYMENOPTERA: SPATIAL DISTRIBUTION (SNAPSHOT) ------------------------------

# TO CHECK THE NNDIST BETWEEN ANT AND NON-ANT : 3 quadrats
# HYPOTHESIS: 
# If the observed nndist between (ant vs obs_non-ant) are lower than expected (ant (OBS) vs null_non-ant)

# finding the nndist using nncross 
# SCENARIO 1: nncross(ant, non-ant) = finding the distance of each ant to the nearest non-ant (ant is the focal species)
# SCENARIO 2: nncross(non-ant, ant) = finding the distance of each non-ant to the nearest ant (non-ant is the focal species)

# EMPLOYED SCENARIO 1: nncross(ant, non-ant)

# NEED TO USE THE OVERALL DATA (THAT CONTAINS ANT AND NON-ANT)
# extract the x and y coordinates for each individuals (ant and non-ant) in each quadrat
# then create a ppp object (observed) for ant and non-ant respectively
# after that, compute the nndist (using nncross) per quadrat 
# a list of nndist for each quadrat with rows of observed individuals for that quadrat

# OBSERVED DATA :LOOP THROUGH EACH QUADRAT 
# (note: each quadrat has different number of individuals)


# USE THE FULL DATA SET: dist.clean
print(dist.clean)

# clean the data set
df_new <- dist.clean %>% 
  filter(Host != "unknown") %>%  # filter out unknown host
  mutate(Host = ifelse(Host == "ant", "Hymenoptera", "Non-Hymenoptera")) # rename the host group


# extract the x and y coordinates for ant
df_hyme <- df_new %>% 
  filter(Host == "Hymenoptera")


# -----HYMENOPTERA (VS NON-HYME) : PREPARE FOR LOOP ----------------------------

# extract the unique quadrats (Total 3 quadrats)
quadrat_hyme <- as.character(unique(df_hyme$Quadrat))

# create an empty container to store the ppp object
# assigning the quadrat name (the element) to the ppp object
ppp_hyme <- vector("list", length(quadrat_hyme))


# HYMENOPTERA (VS NON-HYME): OBSERVED :LOOP FOR EACH QUADRAT ------------------------

for(k in seq_along(quadrat_hyme)) { # because quadrat is a character vector(strings) - so use seq_along()
  
  current_qua <- quadrat_hyme[k] # assign actual name to the current quadrat, instead of using the indexed value
  
  subsetted <- subset(df_hyme, Quadrat == current_qua) # subseting the current quadrat
  
  # define the observation window
  obs_win <- owin(xrange = c(1,50), yrange = c(1,50))
  
  # compute ppp (planar point patterns)
  ppp_hyme[[k]] <- ppp(subsetted$x, 
                       subsetted$z, 
                       marks = subsetted$ID, 
                       window = obs_win)
}

# assign quadrat names to list elements
names(ppp_hyme) <- quadrat_hyme # names of quadrat

# planar point patterns for each quadrat
print(ppp_hyme)


# -----NON-HYME (VS HYME) :  -----------------------------------
# extract data for non-hymenoptera
df_nonhyme <- df_new %>% 
  filter(Host == "Non-Hymenoptera")


# -----NON-HYME (VS HYME) : PREPARE FOR LOOP -----------------------------------
# extract unique quadrat from the df_nonhyme
qua_nonhyme <- as.character(unique(df_nonhyme$Quadrat))

# empty container for storing ppp_nonhyme result
ppp_nonhyme <- vector("list", length(qua_nonhyme))


# -----NON-HYME (VS HYME) : OBSERVED DATA: LOOP FOR EACH QUADRAT ---------------

for(m in seq_along(qua_nonhyme)){
  
  # assign actual name for quadrat
  current_qua2 <- qua_nonhyme[m]
  
  # subsetting the current quadrat from data frame
  subsetted2 <- subset(df_nonhyme, Quadrat == current_qua2)
  
  # define observation window
  obs_win2 <- owin(xrange = c(1,50), yrange = c(1,50))
  
  # compute ppp object
  ppp_nonhyme[[m]] <- ppp(subsetted2$x, 
                     subsetted2$z, 
                     marks = subsetted2$ID, 
                     window = obs_win2)
}

names(ppp_nonhyme) <- qua_nonhyme # assing quadrat names to the ppp list

# planar point pattern for non-hymenoptera within each quadrat
print(ppp_nonhyme)


# -----(OBSERVED) COMPUTING NNDIST BETWEEN ANT VS NON-ANT USING NNCROSS --------
# quadrat id
qua_id <- c("Y", "V", "N")

# empty container to store the result
df_cross_nndist <- list()

# LOOP THROUGH QUADRAT
for(i in qua_id){
  
  # extract the ppp result from each quadrat
  pppHyme <- ppp_hyme[[i]]
  pppnonHyme <- ppp_nonhyme[[i]]
  
  # compute the cross nndist between ant vs non-ant
  cross_nndist <- nncross(pppHyme,
          pppnonHyme,
          what = c("dist", "which"),
          k =1, 
          sortby = "range")
  
  # store as data frame
  df_cross_nndist[[i]] <- data.frame(
    Quadrat = rep(i, pppHyme$n),
    Hyme_id = marks(pppHyme),
    nonHyme_id = marks(pppnonHyme)[cross_nndist$which],
    nn_distance = cross_nndist$dist)
}

# nndist between hymenoptera and non-hymenoptera
print(df_cross_nndist)

# combine all the data frames into one
final_cross <- do.call(rbind, df_cross_nndist)

print(final_cross) # observed cross nndist of Hymenoptera to its neighbous non-Hymenoptera

# observed mean (Hymenop. vs non-hymenop)
mean_obs <- mean(final_cross$nn_distance)

# standard deviation
sd(final_cross$nn_distance)

print(mean_obs) # FINAL OBS MEAN VALUE


# -----SIMULATION FOR NON-HYME (CROSS) ----------------------------------------

# to compare (observed nndist between ant vs non-ant) vs (simulated nndist between ant vs non-ant) NOTE. simulation (non-ant only)
# start with simulating the x and y coordinates of non-ant (1000 times)
# then calculate the ppp object (non-ant) using these simulated x and y coordinates
# after that, calculate nndist between ant vs sim_non-ant (x 1000) using ppp_ant vs ppp_nonant (x1000)
# result:  no.of rows per quadrat (ant) x 1000


# -----NON-HYME: SIMULATION FOR CROSS :PREPARE FOR LOOP ------------------------
# extract the name of the quadrats
qua_nonant <- as.character(unique(df_nonhyme$Quadrat))

# 1000 times simulation
run1000 <- 1000

# empty container to store the simulated ppp result
ppp_nonhymeSim <- vector("list", run1000)

# START THE LOOP
# LOOP THROUGH 1000 TIMES
for(i in 1:run1000){
  
  ppp_nonhymeSim[[i]] <- list() # empty container for each simulation
  
  # LOOP THROUGH QUADRAT
  for(j in seq_along(qua_nonant)){
  
  # extract the actual name of quadrat
  cur <- qua_nonant[j]
  
  # subset the current quadrat
  subsetted_cur <- subset(df_nonhyme, Quadrat == cur)
  n_rows <- nrow(subsetted_cur) # count the number of rows for each quadrat
  
  # sample a set of random coordinates x and z(from 1 to 50)
  simcoords <- cbind(sample(x = 1:50, size = n_rows , replace = TRUE),
                     sample(x = 1:50, size = n_rows, replace =TRUE))
  
  
  # define observation window
  win_sim <- owin(xrange = c(1,50), yrange = c(1,50))
  
  # compute ppp
  ppp_nonhymeSim[[i]][[cur]] <- ppp(simcoords[, 1],
                                  simcoords[, 2],
                                  marks = as.character(subsetted_cur$ID),
                                  window = win_sim)
  } # END OF QUADRAT LOOP
} # END OF SIMULATION LOOP

# show one of the ppp simulation out of 1000 simulations
print(ppp_nonhymeSim[[1]])



# -----COMPUTE CROSS NNDIST: OBSERVED PPP OF HYMEN WITH 1000 SIMULATED PPP OF NON-HYME  --------

# PREPARE FOR LOOP
# quadrat ID
qua3 <- c("Y", "V", "N")

# empty container storing list of 1000
cross_sim <- vector("list", run1000)

# START THE LOOP
# LOOP FOR SIMULATION (1 TO 1000)
for(s in 1:run1000){
  
  cross_sim[[s]] <- list()

  # LOOP THROUGH QUADRAT
  for(r in seq_along(qua3)){
  
  cur3 <- qua3[r] # extract actual name for current quadrat
  
  # extract the ppp
  ppp_hyme3 <- ppp_hyme[[cur3]]
  ppp_nonhyme3 <- ppp_nonhymeSim[[s]][[cur3]]
  
  # compute nncross
  nn_cross3 <- nncross(ppp_hyme3,
          ppp_nonhyme3,
          k = 1, 
          what = c("dist", "which"),
          sortby = "range")
  
  # convert into data frame
  cross_sim[[s]][[cur3]] <- data.frame(Quadrat = rep(cur3, ppp_hyme3$n),
                          Hymen_id = ppp_hyme3$marks,
                          nonHyme_id = ppp_nonhyme3$marks[nn_cross3$which],
                          nn_distance = nn_cross3$dist)
  
  }
}

print(cross_sim) # a list 1000, each list contain the nndist for each quadrat

# binding all the rows in data frame
# add new column that assign simulation id
single_df <- bind_rows(
  lapply(cross_sim, function(x) bind_rows(x)), # for each element in cross_sim, bind all the three quadrats (df)
  .id = "simulation" # this is a new column named "simulation" - showing which run it came from
)

print(single_df) # 1000 simulations x nrow for each quadrats
single_df$simulation <- as.numeric(single_df$simulation)

# group by simulation ID and then find the mean nndist
meanNNDIST_df <- single_df %>% 
  group_by(simulation) %>% 
  summarise(meanNNDIST_sim = mean(nn_distance))

# null mean (cross)
mean(meanNNDIST_df$meanNNDIST_sim)


# calculate the sd and se
c(mean = mean(meanNNDIST_df$meanNNDIST_sim), 
  sd = sd(meanNNDIST_df$meanNNDIST_sim), 
  se = sd(meanNNDIST_df$meanNNDIST_sim)/length(meanNNDIST_df$meanNNDIST_sim))


# -----CALCULATING THE P-VALUE -------------------------------------------------
# observed mean nndist (cross hymen vs non-hyme)
mean_obs

# one-tailed test
# hypothesis: obs < null
(sum(meanNNDIST_df$meanNNDIST_sim < mean_obs) +1)/(1000 +1)


# -----CALCULATE THE STANDARDISE EFFECT SIZE (SES) -----------------------------
(mean_obs - mean(meanNNDIST_df$meanNNDIST_sim))/sd(meanNNDIST_df$meanNNDIST_sim)


# -----GGPLOT：HISTOGRAM 3: HYMENOPTERA CROSSED NON-HYMENOPTERA -----------------

# convert the null mean non-ant from vector to data frame
meanNNDIST_df <- as.data.frame(meanNNDIST_df)

# calculate the number of bins 
sqrt(nrow(meanNNDIST_df)) # about 32 bins 

# calculate the binwidth need for histogram plotting
(max(meanNNDIST_df$meanNNDIST_sim)-min(meanNNDIST_df$meanNNDIST_sim))/sqrt(nrow(meanNNDIST_df))
# binwidth about 0.08


# assing the observed mean as blue
blue.observed <- "#266ca9"
grey4 <- "#b4b4b4"


# HYMENOPTERA CROSSED NON-HYMENOPTERA
hist.nonant3 <- ggplot(data = meanNNDIST_df, aes(x = meanNNDIST_sim)) +
  geom_histogram(binwidth = 0.025, colour = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     breaks = seq(0, 100, by = 20),
                     limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(labels = function(x) x*10, # relabel the x-axis without changing the original data
                     limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     name = "Mean Nearest Neighbour Distance (cm)") +
  theme_pubr()


hist.nonant4 <- hist.nonant3 + 
  geom_vline(xintercept = mean(final_cross$nn_distance), 
             linetype = "dashed", 
             color = blue.observed, 
             linewidth = 1.1) +
  geom_vline(xintercept = mean(meanNNDIST_df$meanNNDIST_sim), 
             linetype = "solid", 
             color = "black", 
             linewidth = 1.1) +
  # add labels
  annotate("text",
           x = mean(final_cross$nn_distance) + 0.2,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 8) +
  annotate("text",
           x = mean(meanNNDIST_df$meanNNDIST_sim),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 8) +
  theme(axis.title = element_text(size = 24),
        axis.text = element_text(size = 22))

print(hist.nonant4)



# -----MERGE ALL THREE DISTRIBUTION INTO ONE PANEL -----------------------------
threeHist.combined <- ggarrange(hist.ant2, 
                                hist.nonant2, 
                                hist.nonant4, 
                                ncol = 1, 
                                nrow = 3,
                                labels = "AUTO", 
                                font.label = list(size = 24, 
                                                  face = "bold")
                               )

print(threeHist.combined)

ggsave("threeHist.combined.png", 
       width = 40, 
       height = 40, 
       unit ="cm", 
       dpi = 300)




# --------------------CODE END HERE FOR MANUSCRIPT------------------------------


# -----FOR PPT : ALL THREE HISTOGRAMS ------------------------------------------
# ggplot histogram
# assing the observed mean as blue
blue.observed <- "#266ca9"
grey4 <- "#b4b4b4"

# HYMENOPTERA
hist.ant_ppt <- ggplot(data = df.null.meanAnt, aes(x = nndist_valueAnt)) +
  geom_histogram(binwidth = 0.025, color = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     limits = c(0, 100),
                     breaks = seq(0, 100, by = 20),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_x_continuous(limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     labels = function(x) x*10, # relabel the x-axis without changing the original data
                     name = "") +
  theme_pubr()


hist.ant2_ppt <- hist.ant_ppt + 
  geom_vline(xintercept = mean_antOBS, 
             linetype = "dashed", 
             color = blue.observed, 
             linewidth = 1.5) +
  geom_vline(xintercept = mean(df.null.meanAnt$nndist_valueAnt), 
             linetype = "solid", 
             color = "black", 
             linewidth = 1.5) +
  # add labels
  annotate("text",
           x = mean_antOBS,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 9) +
  annotate("text",
           label = "*",
           color = "red",
           x = 2.2,
           y = 85,
           size = 10) +
  annotate("text",
           x = mean(df.null.meanAnt$nndist_valueAnt),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 9) +
  theme(axis.title.y  = element_text(size = 30, margin = margin(r = 10)),
        axis.text.y = element_text(size = 26),
        axis.text.x = element_blank())

print(hist.ant2_ppt)


# NON-HYMENOPTERA
hist.nonant_ppt <- ggplot(data = df_null_meanNonant, aes(x = nndist_valueNonant)) +
  geom_histogram(binwidth = 0.03, colour = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     breaks = seq(0, 100, by = 20),
                     limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(labels = function(x) x*10, # relabel the x-axis without changing the original data
                     limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     name = "") +
  theme_pubr()


hist.nonant2_ppt <- hist.nonant_ppt + 
  geom_vline(xintercept = mean_nonantOBS, 
             linetype = "dashed", 
             color = blue.observed, 
             linewidth = 1.5) +
  geom_vline(xintercept = mean(df_null_meanNonant$nndist_valueNonant), 
             linetype = "solid", 
             color = "black", 
             linewidth = 1.5) +
  # add labels
  annotate("text",
           x = mean_nonantOBS,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 9) +
  annotate("text",
           x = 3.0,
           y = 85,
           color = "red",
           size = 10,
           label = "*") + # p< 0.003
  annotate("text",
           x = mean(df_null_meanNonant$nndist_valueNonant),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 9) +
  theme(axis.title.y = element_text(size = 30, margin = margin(r = 10)),
        axis.text.y = element_text(size = 26),
        axis.text.x = element_blank())

print(hist.nonant2_ppt)


# HYMENOPTERA CROSSED NON-HYMENOPTERA
hist.nonant3_ppt <- ggplot(data = meanNNDIST_df, aes(x = meanNNDIST_sim)) +
  geom_histogram(binwidth = 0.025, colour = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     breaks = seq(0, 100, by = 20),
                     limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(labels = function(x) x*10, # relabel the x-axis without changing the original data
                     limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     name = "Mean Nearest Neighbour Distance (cm)") +
  theme_pubr()


hist.nonant4_ppt <- hist.nonant3_ppt + 
  geom_vline(xintercept = mean(final_cross$nn_distance), 
             linetype = "dashed", 
             color = blue.observed, 
             linewidth = 1.5) +
  geom_vline(xintercept = mean(meanNNDIST_df$meanNNDIST_sim), 
             linetype = "solid", 
             color = "black", 
             linewidth = 1.5) +
  # add labels
  annotate("text",
           x = mean(final_cross$nn_distance) + 0.3,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 9) +
  annotate("text",
           x = mean(meanNNDIST_df$meanNNDIST_sim),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 9) +
  theme(axis.title = element_text(size = 30),
        axis.title.y = element_text(margin = margin(r = 10)),
        axis.title.x = element_text(margin = margin(t = 10)),
        axis.text = element_text(size = 26))

print(hist.nonant4_ppt)


# MERGE ALL THREE DISTRIBUTION INTO ONE PANEL
threeHist.combined_ppt <- ggarrange(hist.ant2_ppt, 
                                hist.nonant2_ppt, 
                                hist.nonant4_ppt, 
                                ncol = 1, 
                                nrow = 3,
                                labels = "AUTO", 
                                font.label = list(size = 24, 
                                                  face = "bold")
)

print(threeHist.combined_ppt)

ggsave("threeHist.combined_ppt.png", 
       width = 40, 
       height = 40, 
       unit ="cm", 
       dpi = 300)




# -----HYMENOPTERA VS NON-HYMENOPTERA END HERE---------------------------------------------------
#================================================================================================



# OPTIONAL
# NOT INCLUDED IN THE ANALYSES
#--------------------------------------------------------------------------------------------------------------------------------------
# COMBINED : HYMENOPTERA + NON-HYMENOPTERA
#--------------------------------------------------------------------------------------------------------------------------------------
# Calculated nearest neighbour distance for all the data points, SEPERATELY FOR ALL 3 PLOTS
# NOTE: EACH QUADRAT CONTAINS DIFFERENT NUMBER OF INDIVIDUALS

quadrat_names <- unique(dist.clean$Quadrat) # extract the unique quadrats (Total 3 quadrats)

str(quadrat_names) # the quadrat is at factor level

# CHANGE TO CHARACTER BECAUSE THE NAMEA OF THE QUADRATS ARE NOT FACTOR
# ALSO TO AVOIDN ASSIGNING NUMBER E.G. Y =1, V=2, N= 3
quadrat_names_label <- as.character(quadrat_names)
print(quadrat_names_label)

# to inspect the nn_dists for each quadrat
nndist_list <- list()

df_all_nndist <- list()

#--------------------------------------------------------------------------------------------------------------------------------
# loop through each plot

for(a in seq_along(quadrat_names_label)) {
  current_quadrat <- quadrat_names_label[a] # assign name of the current quadrat that I am working on; e.g. Y to Y 
  
  # subset the cadavers (data) from current plot, assign it into a new data frame name df
  df <- subset(dist.clean, Quadrat == current_quadrat)
  
  # total number of rows for each df (total observation)
  no.of.rows <- nrow(df)
  
  # compute nearest neighbour distance
  nn_dists <- nndist(df$x, df$z, k = 1)
  
  # save the nndists for inspection
  nndist_list[[current_quadrat]] <- nn_dists
  
  # create a new column name (nndistance) and then add to data frame of "current quadrat"
  df_all_nndist[[current_quadrat]]<- data.frame(nndistance = nndist_list[[current_quadrat]]) 
}


print(df_all_nndist)

# combine all data (from a list of 3) into a single data frame
df_single <- do.call(what = rbind, args = df_all_nndist)
print(df_single)


# calculate the mean of the nndistance + sd
obs.nndist.mean <- sapply(df_single, function(x) c(mean = mean(x), sd = sd(x)))

print(obs.nndist.mean)

obs.combined.mean <- obs.nndist.mean[1, ]

#--------------------------------------------------------------------------------------------------------------
# Crete a loop for randomization and computing the mean of mean of nearest neighbor distance.
#--------------------------------------------------------------------------------------------------------------

quadrat_names2 <- unique(dist.clean$Quadrat)
str(quadrat_names2)

# CHANGE TO CHARACTER BECAUSE THE NAMEA OF THE QUADRATS ARE NOT FACTOR
# ALSO TO AVOIDN ASSIGNING NUMBER E.G. Y =1, V=2, N= 3
quadrat_names_char <- as.character(quadrat_names2)

# create a vector to store the simulated NND results for each "current_quadrat2"
sim_list <- list()


# 1000 times simulation
nrep <- 1000

# create an empty vector to store the results (simulated mean for 1000 times)
null.mean <- vector(length = nrep)

# need to calculate the same a the observed
for(k in 1:nrep){
  
  for(i in seq_along(quadrat_names_char)) {
    current_quadrat2 <- quadrat_names_char[i]
    
    # subset the data, to get the no. of individuals in current_quadrat2
    simul.df <- subset(dist.clean, Quadrat == current_quadrat2)
    
    # count the number of rows (observation ) for each quadrat
    n.points <- nrow(simul.df)
    
    
    # simulate 1 time: random coordinates from the respective quadrat 
    coordinates <- cbind(sample(x = 1:50, size = n.points, replace = TRUE),
                         sample(x = 1:50, size = n.points, replace = TRUE))
    
    #store simulated coordinates in a list
    sim_list[[current_quadrat2]] <- coordinates
  }
  
  # calculate the nndist for each plot 
  null.mean[k] <- mean(c(nndist(sim_list$Y, k=1), 
                         nndist(sim_list$V, k=1), 
                         nndist(sim_list$N, k=1)))
}

# print the simulated coordinates for each quadrat (Y, V, N)
print(sim_list)



# print the simulated mean of nndist for all quadrats (1000 simulated)
print(null.mean) # should be 1000 simulated nndist values

# calculate the mean of mean + se (combined)
mm <- sapply(null.mean, mean)
c(mean = mean(mm), se = sd(mm)/sqrt(length(mm)))

#-----------------------------------------------------
hist(null.mean) # distribution of the simulated mean

#-----------------------------------------------------
# calculate the p-value
# one-tail test
# aggregation: mean < null
(sum(null.mean < obs.combined.mean) + 1)/ (1000 +1)
#-----------------------------------------------------

# create a new data frame to store the vector result
df.null.mean <- data.frame(simulated_nndist = null.mean)

# GGPLOT NULL AND OBSEVRED NNDIST -----------------------------------------

# calculate the number of bins; square root of the total number of data set
sqrt(nrow(df.null.mean)) # so it is about 32 bins

# calculate the binwidth: range of data (max-min) divided by the number of bins
(max(df.null.mean$simulated_nndist) - min(df.null.mean$simulated_nndist))/ sqrt(nrow(df.null.mean))



# HISTOGRAM 1: COMBINE ALL
all.histo <- ggplot(data = df.null.mean , aes(x = simulated_nndist)) +
  geom_histogram(binwidth = 0.015, boundary = 1.9, color = grey4, fill = grey4) +
  scale_y_continuous(name = "Frequency",
                     limits = c(0, 100), 
                     breaks = seq(0, 100, by = 20),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(limits = c(1.9, 7.0),
                     breaks = seq(1.9, 7.0, by = 0.5),
                     labels = function(x) x*10, # relabel the x-axis without changing the original data
                     name = "")

all.histo2 <- all.histo + 
  geom_vline(xintercept = obs.nndist.mean, linetype = "dashed", color = blue.observed, linewidth =0.8) +
  geom_vline(xintercept = mean(df.null.mean$simulated_nndist), linetype = "solid", color ="black", linewidth = 0.8) +
  # add labels
  annotate("text",
           x = obs.nndist.mean,
           y = 85, 
           label = "Obs",
           angle = 90,
           vjust = -0.6, # adjust vertical justification
           size = 6) +
  annotate("text",
           x = mean(df.null.mean$simulated_nndist),
           y = 85,
           label = "Null",
           angle = 90,
           vjust = -0.6,
           size = 6) +
  theme_pubr() +
  theme(axis.title = element_text(size = 24),
        axis.text.y = element_text(size = 22),
        axis.text.x = element_blank())

print(all.histo2)


