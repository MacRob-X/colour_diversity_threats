# dev for Chapter 2 - colour loss mechanisms/threats to colour diversity

# 12/12/2025 -----
# Obtain threat info from IUCN redlist
# Bastardised/updated code from Stewart et al 2025

# Functions ----

# create or append CSV of threat data
handle_csv <- function(iucn_species, binomial_name, csv_writepath, threats_df){
  
  # if first species in list, initialise CSV to save into
  if(which(iucn_species %in% binomial_name) == 1){
    
    # check if file already exists - if it does, ask user if they want to overwrite
    # cancel operation if they don't
    if(file.exists(csv_writepath)){
      message("Warning: CSV file of this name already exists.")
      response <- readline(prompt = "Do you want to overwrite it? (y/n): ")
      clean_response <- tolower(substr(response, 1, 1)) # handle Y, y, Yes, yes, YES etc
      if(clean_response == "y"){
        message("Overwriting CSV.")
      } else {
        stop("Operation cancelled by user")
      }
    }
    
    # initialise csv
    message("Creating CSV.")
    write.csv(threats_df, file = csv_writepath)
    
  } else {
    
    # otherwise append to existing CSV
    message("Appending to CSV.")
    write.table(threats_df, file = csv_writepath, append = TRUE, col.names = FALSE, sep = ",")
    
  }
  
}

# function to deal with species that have no IUCN data (e.g. Cacicus leucoramphus)
handle_missing_species <- function(binomial_name, threats_skeleton, csv_writepath = NULL){
  
  warning("No IUCN data for ", binomial_name, ". Returning NA row with 'no_data' in notes.")
  
  # assign threat skeleton
  threat_data <- threats_skeleton
  
  # remove "description" column as we don't need it and it contains commas, which messes with
  # CSV writing
  threat_data$description <- NULL
  
  # initialise df for data (following IUCN threat classification scheme)
  # https://www.iucnredlist.org/resources/threat-classification-scheme
  assessment_year <- NA
  iucn_cat <- NA
  notes <- "no_data"
  threats_df <- cbind(binomial_name, threat_data, assessment_year, iucn_cat, notes)
  # save CSV if required
  if(!is.null(csv_writepath)){
    handle_csv(iucn_species = iucn_species, binomial_name = binomial_name, csv_writepath = csv_writepath, threats_df = threats_df)
  }
  # 2 second delay makes API work better - recommended by IUCN
  Sys.sleep(2)
  return(threats_df)
  
}

# Function to deal with species which have no 'latest' data (e.g. Calliphlox_evelynae)
# These are probably mostly invalid taxa, e.g. Calliphlox_evelynae was moved to Nesophlox_evelynae 
# and subsequently split into two taxa, N. evelynae and N. lyrura). We will keep these species in 
# but put in the notes that they are now reassigned to other taxa
handle_no_latest_data <- function(binomial_name, species_history, year_cutoff, csv_writepath = NULL){
  
  warning("No 'latest' IUCN data for ", binomial_name, ". Returning most recent data with 'no_latest_data' in notes.")
  
  # use the data from the latest pre-cutoff assessment
  # first check if there is data from before the cutoff year
  if(any(species_history$year_published <= year_cutoff)){
    # should already be in reverse date order but let's order just in case
    ordered_history <- species_history[order(species_history$year_published, decreasing = T), ]
    # get assessment id for relevant year
    assess_id <- ordered_history[which(ordered_history$year_published <= year_cutoff)[1], "assessment_id"]
    # get data
    species_data <- rredlist::rl_assessment(id = assess_id, key = api)
    
    
    # create and populate threats df
    
    # extract threat data
    threat_data <- species_data$threats
    # if there are no threats then we use the threats skeleton - this will then populate the threat matrix with NA
    # for this species
    if(length(threat_data) == 0){
      threat_data <- threats_skeleton
    }
    # remove "description" column as we don't need it and it contains commas, which messes with
    # CSV writing
    threat_data$description <- NULL
    
    notes <- "no_latest_data"
    assessment_year <- species_data$year_published
    iucn_cat <- species_data$red_list_category$code
    threats_df <- cbind(binomial_name, threat_data, assessment_year, iucn_cat, notes)
    
  } else {
    # if there isn't, use the skeleton but with "no_precutoff_data" in notes column
    warning("No IUCN data pre-cutoff year for ", binomial_name, ". Returning NA row with 'no_precutoff_data' in notes.")
    threat_data <- threats_skeleton
    # remove "description" column as we don't need it and it contains commas, which messes with
    # CSV writing
    threat_data$description <- NULL
    notes <- "no_precutoff_data"
    assessment_year <- NA
    iucn_cat <- NA
    threats_df <- cbind(binomial_name, threat_data, assessment_year, iucn_cat, notes)
    
  }
  
  # save CSV if required
  if(!is.null(csv_writepath)){
    handle_csv(iucn_species = iucn_species, binomial_name = binomial_name, csv_writepath = csv_writepath, threats_df = threats_df)
  }
  # 2 second delay makes API work better - recommended by IUCN
  Sys.sleep(2)
  return(threats_df)
  
}

# get specific threat data for all species
# note that this gets the latest data - this may be different to the 2023-1 IUCN Red List version
# I used in Chapter 1 for some species
# There seem to be a lot of species that were reassessed in 2024
# Probably the easiest way is to use the latest IUCN Red List data and rerun Chapter 1 global 
# diversity loss analysis with the newest IUCN version - this should show that the results are 
# near-identical and it's fine to use the newest version of the threats as well
get_threat_data <- function(binomial_name, threats_skeleton, latest = TRUE, year_cutoff = NULL, csv_writepath = NULL){
  
  # print species processing
  cat("\r", paste("Processing ", which(iucn_species %in% binomial_name), " of ", length(iucn_species), ": ",  binomial_name, sep = ""))
  
  
  # set genus and species names
  genus_name <- strsplit(binomial_name, split = "_")[[1]][1]
  species_name <- strsplit(binomial_name, split = "_")[[1]][2]
  

  # if using latest threat data
  if(latest == TRUE){
    # get species data
    species_data <- try(rredlist::rl_species_latest(genus = genus_name, species = species_name, key = api))
    notes <- NA
    if(class(species_data) == "try-error"){ # check if there is actually any IUCN data for the species - if not, return threats skeleton with explanatory note
      threats_df <- handle_missing_species(binomial_name, threats_skeleton, csv_writepath)
      return(threats_df)
    }
  } else if(latest == FALSE){
    # if not using latest data
    
    # get list of all assessments for species
    species_history <- try(rredlist::rl_species(genus = genus_name, species = species_name, key = api))
    if(class(species_history) == "try-error"){ # check if there is actually any IUCN data for the species - if not, return threats skeleton with explanatory note
      threats_df <- handle_missing_species(binomial_name, threats_skeleton, csv_writepath)
      return(threats_df)
    } else {
      species_history <- species_history$assessments
    }
    # check if the latest assessment is from pre-cutoff year
    # note some species seem to have multiple marked as 'latest' - use the first of these
    # note also some species (e.g. Calliphlox_evelynae) have no records marked as 'latest' - 
    # these are invalid taxa (e.g. Calliphlox_evelynae was moved to Nesophlox_evelynae and subsequently
    # split into two taxa, N. evelynae and N. lyrura). We will keep these species in but put in the notes
    # that they are now reassigned to other taxa
    if(!(any(species_history$latest == TRUE))){
      threats_df <- handle_no_latest_data(binomial_name, species_history, year_cutoff, csv_writepath)
      return(threats_df)
    }
    if(species_history[species_history$latest == TRUE, "year_published"][1] <= year_cutoff){
      # if it is, just use the latest assessment
      species_data <- rredlist::rl_species_latest(genus = genus_name, species = species_name, key = api)
      notes <- NA
    } else {
      # if it isn't, use the data from the first pre-cutoff assessment
      # first check if there is data from before the cutoff year
      if(any(species_history$year_published <= year_cutoff)){
        # should already be in reverse date order but let's order just in case
        ordered_history <- species_history[order(species_history$year_published, decreasing = T), ]
        # get assessment id for relevant year
        assess_id <- ordered_history[which(ordered_history$year_published <= year_cutoff)[1], "assessment_id"]
        # get data
        species_data <- rredlist::rl_assessment(id = assess_id, key = api)
        notes <- NA
      } else {
        # if there isn't, use the skeleton but with "no_precutoff_data" in notes column
        warning("No IUCN data pre-cutoff year for ", binomial_name, ". Returning NA row with 'no_precutoff_data' in notes.")
        threat_data <- threats_skeleton
        # remove "description" column as we don't need it and it contains commas, which messes with
        # CSV writing
        threat_data$description <- NULL
        notes <- "no_precutoff_data"
        assessment_year <- NA
        iucn_cat <- NA
        threats_df <- cbind(binomial_name, threat_data, assessment_year, iucn_cat, notes)
        # save CSV if required
        if(!is.null(csv_writepath)){
          handle_csv(iucn_species = iucn_species, binomial_name = binomial_name, csv_writepath = csv_writepath, threats_df = threats_df)
        }
        # 2 second delay makes API work better - recommended by IUCN
        Sys.sleep(2)
        return(threats_df)
      }
      
    }
  }
  
  
  # extract threat data
  threat_data <- species_data$threats
  # if there are no threats then we use the threats skeleton - this will then populate the threat matrix with NA
  # for this species
  if(length(threat_data) == 0){
    threat_data <- threats_skeleton
    notes <- "no_threats"
  }
  # remove "description" column as we don't need it and it contains commas, which messes with
  # CSV writing
  threat_data$description <- NULL
  
  # restrict to second-level threat classification (after Stewart et al 2025)
  #threat_data <- stringr::str_extract(threat_data, "[^_]*_[^_]*") # keep first two levels and remove second underscore and everything after
  # keep only unique second-level threat classifications
  #threat_data <- unique(threat_data)
  
  # initialise df for data (following IUCN threat classification scheme)
  # https://www.iucnredlist.org/resources/threat-classification-scheme
  assessment_year <- species_data$year_published
  iucn_cat <- species_data$red_list_category$code
  threats_df <- cbind(binomial_name, threat_data, assessment_year, iucn_cat, notes)
  # for second-order threats only
  # threats_df <- matrix(NA, nrow = 1, ncol = length(iucn_threat_types) + 3)
  # colnames(threats_df) <- c("species", "iucn_cat", "assessment_year", iucn_threat_types)
  # threats_df[, "species"] <- binomial_name
  # threats_df[, "iucn_cat"] <- species_data$red_list_category$code
  # threats_df[, "assessment_year"] <- species_data$year_published
  
  # threats_df[, iucn_threat_types] <- unlist(lapply(colnames(threats_df), function(col){
  #   if(!(col %in% c("species", "iucn_cat", "assessment_year")) & col %in% threat_data){
  #     threats_df[, col] <- 1
  #   } else if(!(col %in% c("species", "iucn_cat", "assessment_year")) & !(col %in% threat_data)){
  #     threats_df[, col] <- 0
  #   } 
  #   
  # }))
  
  # 2 second delay makes API work better - recommended by IUCN
  Sys.sleep(2)
  
  # save CSV if required
  if(!is.null(csv_writepath)){
    
    handle_csv(iucn_species = iucn_species, binomial_name = binomial_name, csv_writepath = csv_writepath, threats_df = threats_df)
    
  }
  
  
  return(threats_df)
  
}

# Workflow ----

# set iucn API key
api <- "zNXM3miBBknHAGv5mKZraLuhPg2sUTs5c2Ay"

# get full list of birds in IUCN data
#iucn_aves = rredlist::rl_class(class = "aves", key = api)

# save, if necessary
# saveRDS(
#   iucn_aves,
#   file = here::here(
#     "3_output_data", "iucn_data_class_aves.RDS"
#     
#   )
# )

# read in again, if necessary
iucn_aves <- readRDS(
  here::here(
  "03_output_data", "iucn_data_class_aves.RDS"
  )
)

# get data
aves_data <- iucn_aves$assessments

# get unique species names with underscore
iucn_species <- unique(gsub(" ", "_", aves_data$taxon_scientific_name))
# keep only full species
iucn_species <- iucn_species[which(stringr::str_count(iucn_species, "_") == 1)]

# get IUCN threat classification scheme
iucn_threat_types <- rredlist::rl_threats(key = api)$threats
# restrict to second-level classification (after Stewart et al 2025)
# second_ord_threats <- stringr::str_extract(iucn_threat_types$code, "[^_]*_[^_]*")
# second_ord_threats <- unique(second_ord_threats[!is.na(second_ord_threats)])


# debug(get_threat_data)

# set up threat skeleton - we will use this for species which have no threats
# use a species which has threats, but set them to NA
# let's use the assessment ID for the 2023 assessment of Aburria aburri
am_assess <- rredlist::rl_species(genus = "Aburria", species = "aburri", key = api)$assessments
a_a_assess_id <- am_assess[am_assess$year_published == "2023", "assessment_id"]
threats_skeleton <- rredlist::rl_assessment(id = a_a_assess_id, key = api)$threats[1, ]
threats_skeleton[1, ] = NA

# get threat data for all species - with a 2023 cutoff
# this will write to a new CSV if the specified filename and path doesn't exist yet, or append if
# it already exists
cutoff_year <- 2023
filename <- paste("iucn_threat_matrix", cutoff_year, "cutoff_year.csv", sep = "_")
writepath <- here::here(
  "03_output_data", filename
)
allspec_threat_data <- lapply(iucn_species[1501:length(iucn_species)], get_threat_data, latest = FALSE, year_cutoff = cutoff_year, csv_writepath = writepath, threats_skeleton = threats_skeleton)
threat_matrix <- do.call(rbind, allspec_threat_data)

# troubleshoot individual species
# Problem species: 606; 1163
# 606 (Apalis_karamojae): no data pre-2023
# 1163 (Cacicus leucoramphus): no data at all
# 1214 (Calliphlox_evelynae):
debug(get_threat_data)
get_threat_data(iucn_species[1214], latest = F, threats_skeleton = threats_skeleton, year_cutoff = cutoff_year)
try_res <- try(rredlist::rl_species_latest(genus = "Cacicus", species = "leucoramphus", key = api))
rredlist::rl_species(genus = "Cacicus", species = "leucoramphus", key = api)
# Cacicus leucoramphus doesn't seem to have any assessment data even though it's in the big IUCN
# species list - it looks like it's now conspecific with C. chrysonotus, but they're split in 
# the colour data so ideally I'd like to get the C. leucoramphus assessment if possible
# for now let's add a "try" to the species data retrieval

# get threat data for all species - latest data
filename <- paste("iucn_threat_matrix_latest_", Sys.Date(), ".csv")
writepath <- here::here(
  "03_output_data", filename
)
allspec_threat_data <- lapply(iucn_species, get_threat_data, latest = TRUE, csv_writepath = writepath, threats_skeleton = threats_skeleton)
threat_matrix <- do.call(rbind, allspec_threat_data)




# Match taxonomies ----






# Regress distance to centroid against threat type ----

library(dplyr)
library(ggplot2)

# load threat matrix
cutoff_year <- 2023
filename <- paste("jetz_threat_matrix", cutoff_year, "cutoff_year.csv", sep = "_")
threat_matrix <- read.csv(
  here::here(
    "03_output_data", filename
  )
)

# load colour pattern space (created in Chapter 1 - patch-pipeline)
colspace_path <- "G:/My Drive/patch-pipeline/2_Patches/3_OutputData/Passeriformes/2_PCA_ColourPattern_spaces/1_Raw_PCA/Passeriformes.matchedsex.patches.250716.PCAcolspaces.rds"
colour_space <- readRDS(colspace_path)[["lab"]][["x"]]

# add second-order threat codes
threat_matrix$second_ord_code <- stringr::str_extract(threat_matrix$code, "[^_]*_[^_]*")

# assign second-order IUCN threat types to grouped 'driver of extinction' categories
# same system as Stewart et al 2025 Nat Ecol Evol - grouping is provided in Supplementary Dataset 1
# of that paper
# There are many threats that aren't assigned to one of these groups - this is because these
# threats were non-significant in predicting IUCN threat level in Stewart et al 2025
# We assign these as 'FLAG' in case we want to do anything with them later

# Groups
# Accidental mortality and disturbance
acc_mort_codes <- c("4_2", "5_4", "6_3")
# Climate change and severe weather
clim_chan_codes <- c("11_1", "11_4")
# Habitat loss and degradation
hab_loss_codes <- c("1_2", "1_3", "2_1", "2_2", "2_3", "5_3", "7_1", "7_2")
# Hunting and collecting
hunt_col_codes <- "5_1"
# Invasive species and disease
invas_spec_codes <- c("8_1", "8_2")
# Other ["Threats that affected ten or fewer species were grouped with other threats"]
other_codes <- c("10_1", "10_2", "10_3", "12_1")
# Pollution
pollut_codes <- "9_3"

threat_matrix <- threat_matrix |> 
  mutate(
    ex_driver = second_ord_code
  ) |> 
  mutate( # surely there's a more elegant way to do this
    ex_driver = ifelse(
      ex_driver %in% acc_mort_codes,
      "acc_mort",
      ifelse(
        ex_driver %in% clim_chan_codes,
        "clim_chan",
        ifelse(
          ex_driver %in% hab_loss_codes,
          "hab_loss",
          ifelse(
            ex_driver %in% hunt_col_codes,
            "hunt_col",
            ifelse(
              ex_driver %in% invas_spec_codes,
              "invas_spec",
              ifelse(
                ex_driver %in% other_codes,
                "other",
                ifelse(
                  ex_driver %in% pollut_codes,
                  "pollut",
                  ifelse(
                    is.na(ex_driver),
                    NA,
                    "FLAG"
                  )
                )
              )
            )
          )
        )
      )
    )
  )


# For now, let's make all the flagged threats (i.e. those which are not significant predictors
# of extinction risk) NA, as we're not interested them
threat_matrix <- threat_matrix |> 
  mutate(
    ex_driver = ifelse(
      ex_driver == "FLAG",
      NA,
      ex_driver
    )
  )

# DECISION: let's also make ALL threats for non-threatened (i.e., LC) species NA, as we're not
# interested in threats to LC species
# threat_matrix <- threat_matrix |> 
#   mutate(
#     ex_driver = ifelse(
#       iucn_cat == "LC",
#       NA,
#       ex_driver
#     )
#   )

# Plot 
threat_matrix |>
  ggplot(aes(x = ex_driver)) + 
  geom_bar()


# calculate distance to centroid from colourspace
centr_dists <- dispRity::dispRity(colour_space, metric = dispRity::centroids)$disparity[[1]][[1]]
centr_dists <- data.frame(
  species = sapply(strsplit(rownames(colour_space), split = "-"), "[", 1),
  sex = sapply(strsplit(rownames(colour_space), split = "-"), "[", 2),
  centr_dists = centr_dists
  )

# add distance to centroid onto threat matrix
threat_centr <- threat_matrix |> 
  inner_join(centr_dists, by = join_by("jetz_species" == "species"))
# this throws a warning but it's just because we have male and female centroid distance data together
# - it's not a problem

# remove duplicates based on second-order code
threat_centr_clean <- threat_centr |> 
  distinct(second_ord_code, jetz_species, sex, .keep_all = TRUE)

# boxplot of centroid distances by threat type - exclude LC species
threat_centr_clean |> 
  filter(
    !is.na(sex),
    !is.na(ex_driver)
 #   iucn_cat != "LC"
  ) |> 
  ggplot(aes(x = ex_driver, y = centr_dists, fill = ex_driver)) + 
  geom_boxplot(outliers = F) + 
  facet_grid(~ sex)

# ANOVA to check if mean centroid distances of each extinction driver are different
an_m <- aov(centr_dists ~ ex_driver, data = threat_centr_clean[threat_centr_clean$sex == "M", ])
summary(an_m)
# post-hoc Tukey test
lm_m <- lm(centr_dists ~ ex_driver, data = threat_centr_clean[threat_centr_clean$sex == "M", ])
av_m <- aov(lm_m)
TukeyHSD(av_m)

an_f <- aov(centr_dists ~ ex_driver, data = threat_centr_clean[threat_centr_clean$sex == "F", ])
summary(an_f)
# post-hoc Tukey test
lm_f <- lm(centr_dists ~ ex_driver, data = threat_centr_clean[threat_centr_clean$sex == "F", ])
av_f <- aov(lm_f)
TukeyHSD(av_f)


log_mod_f <- lm(centr_dists ~ ex_driver - 1, data = threat_centr_clean[threat_centr_clean$sex == "F", ])
summary(log_mod_f)









# Junk ------------------------------------

rl_species <- rl_sp$assessments

species_list=unique(rl_species$taxon_scientific_name)
find_length=function(sp){
  return(length(stringr::str_split(sp," ")[[1]]))
}
split=sapply(species_list, find_length)


get_species=function(sp){
  return(paste(str_split(sp," ")[[1]][1],str_split(sp," ")[[1]][2], sep=" "))
}

probs=species_list[split!=2]
prob_res=sapply(probs, get_species)

sp_list_res=c(species_list_whole=species_list[split==2],
              prob_res[!prob_res %in% species_list])

threats_skeleton=rredlist::rl_threats(species_list[1], key = api)$result[1,]
threats_skeleton[1,]="NA"


# try extracting threat data for a single species
sp_data <- rredlist::rl_species_latest(genus = "Daubentonia", species = "madagascariensis", key = api)
threat_data <- sp_data$threats$code
# restrict to second-level threat classification (after Stewart et al 2025)
threat_data <- stringr::str_extract(threat_data, "[^_]*_[^_]*") # keep first two levels and remove second underscore and everything after
# keep only unique second-level threat classifications
threat_data <- unique(threat_data)

# now extract species data for all avian species


# 2026-09-22 ----

# Recode threat data as binary variables for modelling against centroid distance

# Clear environment
rm(list=ls())

# Load custom functions
source(
  here::here(
    "02_scripts", "R", 
    "03_colour_threats_functions.R"
  )
)

# Load libraries ----
library(dplyr)
library(ggplot2)
library(parallel)

## EDITABLE CODE ##
# Use latest IUCN assessment data or use most recent assessment data pre- specified cutoff year?
latest <- TRUE
# If not using latest assessment data, specify a cutoff year. Set to NULL if using latest.
cutoff_year <- NULL
# Clade to focus on ("Aves", "Neognaths", "Neoaves", "Passeriformes")
clade <- "Aves"

# Load data ----

# Load threat data (Jetz taxonomy version)
if(latest == TRUE){
  jetz_threat_filename <- paste0("jetz_threat_matrix_latest_2026-01-07.csv")
} else if(latest == FALSE){
  jetz_threat_filename <- paste("jetz_threat_matrix", cutoff_year, "cutoff_year.csv", sep = "_")
}
threat_matrix <- read.csv(
  file = here::here(
    "03_output_data", jetz_threat_filename
  )
)

# load colour pattern space (created in Chapter 1 - patch-pipeline)
colspace_path <- paste0("G:/My Drive/patch-pipeline/2_Patches/3_OutputData/", clade, "/2_PCA_ColourPattern_spaces/1_Raw_PCA/", clade, ".matchedsex.patches.250716.PCAcolspaces.rds")
colour_space <- readRDS(colspace_path)[["lab"]][["x"]]


# Data preparation ----

# add second-order threat codes to threat matrix (derived from third-order codes)
threat_matrix$second_ord_code <- stringr::str_extract(threat_matrix$code, "[^_]*_[^_]*")

# inspect species with missing threat data
missing_data_spp <- threat_matrix[which(is.na(threat_matrix$second_ord_code) & threat_matrix$notes != "no_threats"),]
# no missing data species
rm(missing_data_spp)

# Remove problem taxon (Cecropis hyperythra) 
# Hirundo_daurica is in there twice, because it corresponds to two BirdLife species
# but is an 'imperfect match' according to AVONET. It's a slightly complicated one also involving
# Hirundo_striolata
# Jetz spp H. striolata and H. daurica correspond to BL spp Cecropis daurica and C. hyperythra
# but in non-straightforward ways
# Essentially C. hyperythra only exists in Sri Lanka so is a subpopulation of the daurica/striolata complex
# The upshot I think is that I just remove the profile for C. hyperythra as in Jetz it is part of 
# daurica/striolata and these are both threatened by the same threat
# Each BL species has different threat profile (Cecropis_hyperythra has no threats, Cecropis_daurica
# is threatened by invasive species)
# ACTION TAKEN : remove the threat profile of C. hyperythra 
# This means I'm using the profile of the nominate one, so is in keeping with my approach to taxonomy matching
# I do this earlier in the pipeline
threat_matrix <- threat_matrix %>% 
  filter(
    species_birdlife != "Cecropis_hyperythra"
  )

# assign second-order IUCN threat types to grouped 'driver of extinction' categories
# same system as Stewart et al 2025 Nat Ecol Evol - grouping is provided in Supplementary Dataset 1
# of that paper
# There are many threats that aren't assigned to one of these groups - this is because these
# threats were non-significant in predicting IUCN threat level in Stewart et al 2025
# We assign these as 'FLAG' in case we want to do anything with them later
threat_matrix <- assign_ext_drivers(threat_matrix)

# For now, let's make all the flagged threats (i.e. those which are not significant predictors
# of extinction risk) have "no_sig_threats", as we might want to use them later
threat_matrix <- threat_matrix |> 
  mutate(
    ex_driver = ifelse(
      ex_driver == "FLAG",
      "no_sig_threats",
      ex_driver
    )
  )

## NOT RUN
# DECISION: let's also make ALL threats for non-threatened (i.e., LC) species NA, as we're not
# interested in threats to LC species
# threat_matrix <- threat_matrix |>
#   mutate(
#     ex_driver = ifelse(
#       iucn_cat == "LC",
#       NA,
#       ex_driver
#     )
#   )

# Pivot wider to get binary extinction driver variables
wide_threat_matrix <- threat_matrix %>% 
  select(
    jetz_species,
    iucn_cat,
    notes,
    ex_driver
  ) %>% 
  distinct() %>% 
  mutate(dummy = 1) %>% 
  tidyr::pivot_wider(
    names_from = ex_driver, values_from = dummy, values_fill = 0
  )



# calculate distance to centroid from colourspace
centr_dists <- dispRity::dispRity(colour_space, metric = dispRity::centroids)$disparity[[1]][[1]]
centr_dists <- data.frame(
  species = sapply(strsplit(rownames(colour_space), split = "-"), "[", 1),
  sex = sapply(strsplit(rownames(colour_space), split = "-"), "[", 2),
  centr_dist = centr_dists
)

# add distance to centroid onto threat matrix
threat_centr <- wide_threat_matrix |> 
  inner_join(centr_dists, by = join_by("jetz_species" == "species"))
# this throws a warning but it's just because we have male and female centroid distance data together
# - it's not a problem

# I no longer need the 'notes' column as it only contains info about species with no threats, which is now in
# the 'no_threats' column
threat_centr <- threat_centr %>% 
  select(
    -notes
  )

## Data analysis ----

# Dropout threatened species in a null distribution framework

# Let's plot th distributions of centroid distances for species threatened by accidental mortality
# vs those not threatened by this driver
threat_centr %>% 
  ggplot(aes(x = centr_dist, fill = factor(acc_mort))) + 
  geom_density(alpha = 1/3, position = "stack")

acc_mort_mod <- lm(centr_dist ~ acc_mort, data = threat_centr)
hunt_col_mod <- lm(centr_dist ~ hunt_col, data = threat_centr)
hab_loss_mod <- lm(centr_dist ~ hab_loss, data = threat_centr)
clim_chan_mod <- lm(centr_dist ~ clim_chan, data = threat_centr)
pollut_mod <- lm(centr_dist ~ pollut, data = threat_centr)
invas_spec_mod <- lm(centr_dist ~ invas_spec, data = threat_centr)
no_threats_mod <- lm(centr_dist ~ no_threats, data = threat_centr)

summary(acc_mort_mod)
summary(hunt_col_mod)
summary(hab_loss_mod)
summary(clim_chan_mod)
summary(pollut_mod)
summary(invas_spec_mod)
summary(no_threats_mod)


# 2026-10-01 ----

# Examine how colour pattern diversity is distributed among Extinction Drivers
# BOOTSTRAPPING VERSION - uses bootstrapping rather than permutation testing so I can get 95% confidence
# intervals on the effect size
# 2026-09-29
# Robert MacDonald

# Clear environment
rm(list=ls())

# Load custom functions
source(
  here::here(
    "02_scripts", "R", 
    "03b_threat_centroid_SES_functions.R"
  )
)

# Load libraries ----
library(dplyr)
library(ggplot2)
library(parallel)
library(dispRity)

## EDITABLE CODE ##
## Parameters of data to load
# Use latest IUCN assessment data or use most recent assessment data pre- specified cutoff year?
latest <- TRUE
# If not using latest assessment data, specify a cutoff year. Set to NULL if using latest.
cutoff_year <- NULL
# Clade to focus on ("Aves", "Neognaths", "Neoaves", "Passeriformes")
clade <- "Aves"
# Exclude past threats?
exclude_past_threats <- FALSE
# Remove extinct (EX) species?
# Remove extinct species?
remove_extinct <- TRUE
## Parameters for current analysis
# Choose number of bootstraps
n_sims <- 1000
# select sex ("M", "F", "All")
sex <- "All"
# select metric ("centr-dist", "nn-k", "nn-count")
# note that nn-k is EXTREMELY slow to run - needs parallelisation (but will probably still
# be too slow to run)
metric <- "centr-dist"

# Load data ----

# Load threat data with centroid distances
if(remove_extinct){
  ext_par <- "remove_extinct_"
} else {
  ext_par <- "keep_extinct_"
}
if(exclude_past_threats) {
  past_threat_par <- "exclude_past_threats_"
} else {
  past_threat_par <- NULL
}
if(latest == TRUE){
  filename <- paste0(ext_par, past_threat_par, "centroid_jetz_threat_matrix_latest_2026-01-07.csv")
} else if(latest == FALSE){
  filename <- paste0(ext_par, past_threat_par, "centroid_jetz_threat_matrix_", cutoff_year, "_cutoff_year.csv")
}
threat_data <- read.csv(
  here::here(
    "03_output_data", "03a_threat_centroid",
    filename
  )
)

# Prepare data ----

# create copy of trait data to use in analyses
trait <- threat_data %>% 
  rename(
    species = jetz_species
  )

# Subset to chosen sex
if(sex != "All"){
  trait <- trait[trait[, "sex"] == sex, ]
  species <- species[species[, "sex"] == sex, ]
  unique_species <- NULL # so the parallelisation cluster export doesn't throw an error
} else {
  # get unique species (to subset species/sex pairs later)
  unique_species <- unique(trait[["species"]])
}

# set extinction drivers
ext_drivers <- c("clim_chan", "hab_loss", "pollut", "hunt_col", "acc_mort", "invas_spec")

# Initialise data frame to write results to
results <- as.data.frame(matrix(NA, nrow = 1, ncol = 6))
colnames(results) <- c("ex_driver", "species_richness", "obs_mean", "effect_size", "lower_95", "upper_95")
results$ex_driver <- c("all_species")

# Get PC matrix (with species/sex as rownames)
# needs to be matrix for input to dispRity
traits <- trait %>% 
  select(
    starts_with("PC")
  ) %>% 
  as.matrix()
rownames(traits) <- paste(trait$species, trait$sex, sep = "-")  


# get collections of species/sex with those threatened by each extinction driver trimmed OUT
# these will be used to subset the trait data
trimmed_species <- list(
  all_species = paste(trait[, "species"], trait[, "sex"], sep = "-"),
  clim_chan = paste(trait[trait$clim_chan == 0, "species"], trait[trait$clim_chan == 0, "sex"], sep = "-"),
  hab_loss = paste(trait[trait$hab_loss == 0, "species"], trait[trait$hab_loss == 0, "sex"], sep = "-"),
  pollut = paste(trait[trait$pollut == 0, "species"], trait[trait$pollut == 0, "sex"], sep = "-"),
  hunt_col = paste(trait[trait$hunt_col == 0, "species"], trait[trait$hunt_col == 0, "sex"], sep = "-"),
  acc_mort = paste(trait[trait$acc_mort == 0, "species"], trait[trait$acc_mort == 0, "sex"], sep = "-"),
  invas_spec = paste(trait[trait$invas_spec == 0, "species"], trait[trait$invas_spec == 0, "sex"], sep = "-")
)

# set dispRity metric
if(metric == "centr-dist"){
  metric_get <- "centroids"
} else if (metric == "nn-k"){
  metric_get <- "mean.nn.dist"
}else if (metric == "nn-count"){
  metric_get <- "count.neighbours"
}


## Run analysis ----

# Get colour diversity (mean distance to centroid) and species richness of all species
# extract traits for species in this community
trait_vec <- traits[trimmed_species[["all_species"]], ]
allspp_sr <- get_spec_rich(trait_vec, sex)
results[results$ex_driver == "all_species", "species_richness"] <- allspp_sr
allspp_mean <- mean(dispRity(trait_vec, metric = get(metric_get))$disparity[[1]][[1]])
results[results$ex_driver == "all_species", "obs_mean"] <- allspp_mean



# First set up a non-parallelised lapply to apply across the extinction drivers
threat_results <- lapply(
  ext_drivers,
  function(focal_driver){
    
    # extract traits for species in the focal community
    trimmed_trait_vec <- traits[trimmed_species[[focal_driver]], ]
    spec_rich <- get_spec_rich(trimmed_trait_vec, sex)
    obs_mean <- mean(dispRity(trimmed_trait_vec, metric = get(metric_get))$disparity[[1]][[1]])
    obs_es <- obs_mean - allspp_mean
    
    # get species not threatened by focal driver
    trimmed_spp <- rownames(trimmed_trait_vec)
    
    # Use parLapply to parallelise the simulated distributions
    
    # Set up a cluster using the number of cores (2 less than total number of laptop cores)
    no_cores <- parallel::detectCores() - 2
    cl <- parallel::makeCluster(no_cores)
    
    # export necessary objects to the cluster
    parallel::clusterExport(cl, 
                            c(
                              "trimmed_species", 
                              "traits", 
                              "trait_vec", 
                              "unique_species", 
                              "trimmed_spp",
                              "sex",
                              "get_random_species", 
                              "metric_get"
                            ),
                            envir = environment()
    )
    parallel::clusterEvalQ(cl, library(dispRity))
    
    sims <- unlist(
      parallel::parLapply(
        cl = cl,
        1:n_sims, 
        function(j) {
          
          # resample random species rows with replacement
          random_resample <- get_random_species(trait_vec, unique_species, sex, replace_par = TRUE)
          
          # get trait vector from random species sample
          random_trait_vec <- traits[random_resample, ]
          # remove species threatened by focal driver
          trimmed_random_trait_vec <- random_trait_vec[rownames(random_trait_vec) %in% trimmed_spp, ]
          
          # Calculate the disparity value for the full random resample
          full_random_disp <- mean(dispRity(random_trait_vec, metric = get(metric_get))$disparity[[1]][[1]])
          # and for the trimmed random resample
          trimmed_random_disp <- mean(dispRity(trimmed_random_trait_vec, metric = get(metric_get))$disparity[[1]][[1]])
          
          # calculate bootstrap effect size
          bootstrap_es <- trimmed_random_disp - full_random_disp
          
          return(bootstrap_es)
        }
      )
    )
    
    parallel::stopCluster(cl)
    
    # Calculate 95% CIs from distirbution of bootstrap effect sizes
    cis <- quantile(sims, probs = c(0.025, 0.975))
    lower_95 <- cis[[1]]
    upper_95 <- cis[[2]]
    
    to_return <- c(
      focal_driver,
      spec_rich,
      obs_mean,
      obs_es,
      lower_95,
      upper_95
    )
    
    return(to_return)
    
  }
)

threat_results <- do.call(rbind, threat_results)
colnames(threat_results) <- colnames(results)

results <- rbind(results, threat_results)

# convert relevant columns to numeric
results <- results %>% 
  mutate(
    across(species_richness:upper_95, as.numeric)
  )

# Save as CSV
if(latest == TRUE){
  res_filename <- paste0(ext_par, past_threat_par, "_bootstrap_centroid_threat_reduction_SES_latest_2026-01-07.csv")
} else if(latest == FALSE){
  res_filename <- paste(ext_par, past_threat_par, "_bootstrap_centroid_threat_reduction_SES", cutoff_year, "cutoff_year.csv", sep = "_")
}
write.csv(
  results,
  here::here(
    "03_output_data", "03b_threat_centroid_SES",
    res_filename
  ),
  row.names = FALSE
)

## Plotting ----

# Plot results
# plot significant meanshift drivers - horizontal bars
results_plot <- results %>% 
  filter(
    ex_driver != "all_species"
  ) %>% 
  mutate(
    signif = ifelse(abs(ses) > 2, "y", "n")
  ) %>% 
  ggplot(aes(y = ex_driver, x = ses, fill = signif)) + 
  geom_col() + 
  geom_vline(xintercept = 0) + 
  geom_vline(xintercept = -2, linetype = "dashed") + 
  labs(y = "Extinction driver", x = paste0("Standardised Effect Size")) + 
  scale_y_discrete(
    labels = c(
      "pollut" = "Pollution",
      "invas_spec" = "Invasive species",
      "hunt_col" = "Hunting & Collection",
      "hab_loss" =  "Habitat Loss",
      "clim_chan" =  "Climate Change",
      "acc_mort" = "Accidental Mortality"
    )
  ) + 
  scale_fill_discrete(palette = c("grey70", "grey25")) + 
  theme_bw() + 
  theme(legend.position = "none")
results_plot

# 2026-11-24 ----
## Check if PC distributions of species threatened by different Extinction Drivers are correlated

# Clear environment
rm(list=ls())

# Load libraries ----
library(dplyr)
library(ggplot2)

# Load custom functions ----
source(
  here::here(
    "02_scripts", "R", "06_pc_axes_threat_functions.R"
  )
)

## EDITABLE CODE ##
# Use latest IUCN assessment data or use most recent assessment data pre- specified cutoff year?
latest <- TRUE
# If not using latest assessment data, specify a cutoff year. Set to NULL if using latest.
cutoff_year <- NULL
# Clade to focus on ("Aves", "Neognaths", "Neoaves", "Passeriformes")
clade <- "Aves"
# Colour space to use
space <- "lab"
# Exclude past threats?
exclude_past_threats <- FALSE
# Remove extinct (EX) species?
remove_extinct <- TRUE

# Load data ----

# Load threat data with centroid distances (binary variables version)
if(remove_extinct){
  ext_par <- "remove_extinct_"
} else {
  ext_par <- "keep_extinct_"
}
if(exclude_past_threats) {
  past_threat_par <- "exclude_past_threats_"
} else {
  past_threat_par <- NULL
}
if(latest == TRUE){
  filename <- paste0(ext_par, past_threat_par, "centroid_jetz_threat_matrix_latest_2026-01-07.csv")
} else if(latest == FALSE){
  filename <- paste0(ext_par, past_threat_par, "centroid_jetz_threat_matrix_", cutoff_year, "_cutoff_year.csv")
}
threat_data <- read.csv(
  here::here(
    "03_output_data", "03a_threat_centroid",
    filename
  )
)

# load colour pattern space UMAP (created in Chapter 1 - patch-pipeline)
umap_path <- paste0("G:/My Drive/patch-pipeline/2_Patches/3_OutputData/", clade, "/2_PCA_ColourPattern_spaces/2_UMAP/", clade, ".matchedsex.patches.nn.25.mindist.0.1.", space, ".UMAP.rds")
umap <- readRDS(umap_path)[["layout"]]

# Data preparation ----


# Exclude Data Deficient (DD) species (already done at taxonomy matching stage,
# duplicating here for completeness)
threat_data <- threat_data %>%
  filter(
    !(iucn_cat %in% c("DD"))
  )

# get wide threat data with UMAP axes
umap_sppsex <- data.frame(species = sapply(strsplit(rownames(umap), split = "-"), "[", 1),
                          sex = sapply(strsplit(rownames(umap), split = "-"), "[", 2), 
                          umap)


threat_umap <- threat_data %>% 
  inner_join(umap_sppsex, by = join_by("jetz_species" == "species", "sex")) %>% 
  rename(
    UMAP1 = X1,
    UMAP2 = X2
  )

## Analysis ----

### Get multidimensional frequency density ----

# set PCs to use
dims <- paste0("PC", 1:3)
names(dims) <- dims
n_dims <- length(dims)

# set number of bins
n_bins <- 100

# get bins for each dimension
pc_bins <- lapply(
  dims,
  function(dim){
    
    pc <- threat_umap[, dim]
    
    dim_bin <- seq(floor(min(pc)), ceiling(max(pc)), length = n_bins)
    
  }
)

# get frequency for each dimension
freq <- lapply(
  dims,
  function(dim){
    
    pc <- threat_umap[, dim]
    
    freq <- findInterval(pc, pc_bins[[dim]])
    
  }
)
# format as df
freq <- as.data.frame(
  table(
    freq
  )
)
# convert PC columns to numeric
freq[, dims] <- sapply(freq[, dims], as.numeric)

# get empty multidimensional array
freq_multid <- array(0, dim = c(rep(n_bins, times = (n_dims))))
# populate with frequencies
freq_multid[as.matrix(freq[, dims])] <- freq[, n_dims + 1]

# plot (for 2D only)
image(pc_bins[["PC1"]], pc_bins[["PC2"]], freq_multid, col = topo.colors(max(freq_multid)))

# functionalise
get_multid_freq <- function(
    dat, 
    dims, 
    n_bins, 
    threat = "all_species", 
    normalise = TRUE, 
    proportionate = TRUE, 
    freq_allspec = NULL,
    sep_bins = TRUE # use separate bins for each PC axis or the same bins for all (based on grand min/max)
    ){
  
  # if looking at all species, can't do proportionate
  if(threat == "all_species" & proportionate){
    
    warning("All-species frequency cannot be computed proportionately, setting proportionate to FALSE")
    proportionate <- FALSE
    
  }
  
  # if proportionate representation, need frequency for all species to compare to
  # also check that this has been normalised (or non-normalised) to match
  if(proportionate){
    if(is.null(freq_allspec)){
      stop("If calculating frequencies proportionate to frequencies of all species, please supply frequencies of all species via freq_allspec parameter")
    } else {
      if(normalise){
        if(max(freq_allspec) != 1){
          message("Normalising all-species frequencies")
          freq_allspec <- freq_allspec / max(freq_allspec)
        }
      } else {
        if(max(freq_allspec) == 1){
          stop("All-species frequencies have been normalised but parameter normalise is set to FALSE. Please supply non-normalised all-species frequencies or change paramater normalise to TRUE.")
        }
      }
    }
  }
  
  names(dims) <- dims
  n_dims <- length(dims)
  
  if(sep_bins){
    # get bins separately for each dimension
    pc_bins <- lapply(
      dims,
      function(dim){
        
        pc <- dat[, dim]
        
        dim_bin <- seq(floor(min(pc)), ceiling(max(pc)), length = n_bins)
        
      }
    )
  } else {
    # use the grand min/max to generate the same bins for all dimensions
    pc_bins <- seq(floor(min(dat[, dims])), ceiling(max(dat[, dims])), length = n_bins)
    pc_bins <- rep(list(pc_bins), n_dims)
    names(pc_bins) <- dims
  }
  
  
  # get frequency for each dimension
  freq <- lapply(
    dims,
    function(dim){
      
      if(threat == "all_species"){
        # frequency of all species
        pc <- dat[, dim]
        
      } else {
        # frequency of only species threatened by focal threat
        pc <- threat_umap[threat_umap[[threat]] == 1, dim]
        
      }
      
      freq <- factor(findInterval(pc, pc_bins[[dim]], rightmost.closed = TRUE), levels = 1:n_bins)
      
    }
  )
  
  # format as df
  freq <- as.data.frame(
    table(
      freq
    )
  )
  
  # find missing pixels and assign as zero
  # all_pixels <- expand.grid(rep(list(1:(n_bins-1)), n_dims))
  # all_pixels <- do.call(paste, c(all_pixels, sep = "_"))
  # freq_pixels <- freq[, dims]
  # freq_pixels <- do.call(paste, c(freq_pixels, sep = "_"))
  # missing_pixels <- all_pixels[which(!all_pixels %in% freq_pixels)]
  
  # normalise
  if(normalise){
    
    freq[, "Freq"] <- freq[, "Freq"] / max(freq[, "Freq"])
    
  }
  
  # convert PC columns to numeric
  freq[, dims] <- sapply(freq[, dims], as.numeric)
  
  # get empty multidimensional array
  freq_multid <- array(0, dim = c(rep(n_bins, times = (n_dims))))
  # populate with frequencies
  freq_multid[as.matrix(freq[, dims])] <- freq[, "Freq"]
  
  # make proportionate to all-species frequencies
  if(proportionate){
    
    freq_multid <- freq_multid - freq_allspec
    
  }
  
  return(freq_multid)
  
}

# now do the same but only for species threatened by focal threats
threat_1 <- "hunt_col"
threat_2 <- "acc_mort"
n_bins <- 10

freq_allspec <- get_multid_freq(
  dat = threat_umap, 
  dims = dims, 
  n_bins = n_bins, 
  threat = "all_species", 
  normalise = TRUE, 
  proportionate = FALSE,
  sep_bins = FALSE
  )
freq_threat1 <- get_multid_freq(
  dat = threat_umap, 
  dims = dims, 
  n_bins = n_bins, 
  threat = threat_1, 
  normalise = TRUE,
  proportionate = TRUE,
  freq_allspec = freq_allspec,
  sep_bins = FALSE
  )
freq_threat2 <- get_multid_freq(
  dat = threat_umap, 
  dims = dims, 
  n_bins = n_bins, 
  threat = threat_2, 
  normalise = TRUE,
  proportionate = TRUE, 
  freq_allspec = freq_allspec
)

# create symmetrical colour palette
neg_colour <- "darkblue"
pos_colour <- "darkred"
col_max <- 1
n_cols <- 100
col_min <- -(col_max)
col_breaks <- seq(col_min, col_max, length.out = n_cols + 1)
col_pal_neg <- colorRampPalette(c(neg_colour, "white"))(n_cols / 2)
col_pal_pos <- colorRampPalette(c("white", pos_colour))(n_cols / 2)
col_pal <- c(col_pal_neg, col_pal_pos)

image(pc_bins[["PC1"]], pc_bins[["PC2"]], freq_allspec, col = col_pal, breaks = col_breaks,)
image(pc_bins[["PC1"]], pc_bins[["PC2"]], freq_threat1, col = col_pal, breaks = col_breaks,)
image(pc_bins[["PC1"]], pc_bins[["PC2"]], freq_threat2, col = col_pal, breaks = col_breaks,)

# now do for all threats
threats <- c("hab_loss", "hunt_col", "clim_chan", "invas_spec", "acc_mort", "pollut")
names(threats) <- threats
freq_allspec <- get_multid_freq(
  dat = threat_umap, 
  dims = dims, 
  n_bins = n_bins, 
  threat = "all_species", 
  normalise = TRUE, 
  proportionate = FALSE,
  sep_bins = TRUE
  )
threat_freqs <- lapply(
  threats,
  get_multid_freq,
  dat = threat_umap,
  dims = dims, 
  n_bins = n_bins,
  normalise = TRUE,
  proportionate = TRUE, 
  freq_allspec = freq_allspec,
  sep_bins = TRUE
)

# get as vectors so we can do a simple correlation test
threat_vecs <- lapply(
  threat_freqs,
  as.vector
)

# convert to matrix
threat_freq_mat <- do.call(cbind, threat_vecs)

# set values as NA if proportional frequency is zero for all threats so the correlation isn't artificially inflated
# this effect will get bigger with more dimensions as most cells will have no species present
threat_freq_mat[which(rowSums(threat_freq_mat) == 0), ] <- NA


# check correlation between any two threats
# NOTE I should probably weight the PCs' density by variance explained to stop the higher, noisy axes
# killing the correlation
threat_1 <- "hab_loss"
threat_2 <- "hunt_col"
cor.test(threat_freq_mat[, threat_1], threat_freq_mat[, threat_2])

# test all combinations
threat_mat <- expand.grid(threats, threats)
threat_mat <- threat_mat[threat_mat$Var1 != threat_mat$Var2, ]

correlations <- apply(
  threat_mat,
  MARGIN = 1,
  FUN = function(row){
    
    thr_1 <- row[1]
    thr_2 <- row[2]
    
    cor <- cor.test(threat_freq_mat[, thr_1], threat_freq_mat[, thr_2])
    
  }
)
cor_vals <- lapply(
  correlations,
  function(cor){
    val <- cor[["estimate"]]
    return(val)
  }
)
cor_vals <- unlist(cor_vals)
threat_mat$cor <- cor_vals
