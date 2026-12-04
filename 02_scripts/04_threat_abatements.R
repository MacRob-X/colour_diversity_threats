# Effects of abatement of threat groups on colour pattern diversity
# Robert MacDonald

# Clear environment
rm(list=ls())

# Load libraries ----
library(dplyr)
library(ggplot2)
library(gt)

# Load custom functions ----
source(
  here::here(
    "02_scripts", "R", "04_threat_abatements_functions.R"
  )
)


## EDITABLE CODE ##
# Use latest IUCN assessment data or use most recent assessment data pre- specified cutoff year?
latest <- TRUE
# If not using latest assessment data, specify a cutoff year. Set to NULL if using latest.
cutoff_year <- NULL
# Clade to focus on ("Aves", "Neognaths", "Neoaves", "Passeriformes")
clade <- "Aves"
# Colour space to use (e.g. "lab" [CIELAB], "srgb" [sRGB], "xyz" [TCSxyz], "jndxyzlum" [JND with xyz and luminance])
space <- "lab"

# Load data ----

# load colour pattern space (created in Chapter 1 - patch-pipeline)
colspace_path <- paste0("G:/My Drive/patch-pipeline/2_Patches/3_OutputData/", clade, "/2_PCA_ColourPattern_spaces/1_Raw_PCA/", clade, ".matchedsex.patches.250716.PCAcolspaces.rds")
colour_space <- readRDS(colspace_path)[[space]][["x"]]

# Load raw species extinction matrices (1=extant, 0=extinct) for 100% abatement scope
extinctions = read.csv(
  here::here("01_input_data", "all_pamat_all_threats_1000.csv"), 
  row.names = 1
  ) # 100% scope

# Load IUCN threat categories
iucn <- read.csv(
  "G:/My Drive/patch-pipeline/4_SharedInputData/iucn_data/aves_iucn_2025_nominate.csv"
)

# Analysis ----

## Calculate avoided loss ----

# calculate distance to centroid from colourspace
centr_dists <- dispRity::dispRity(colour_space, metric = dispRity::centroids)$disparity[[1]][[1]]
centr_dists <- data.frame(
  species = sapply(strsplit(rownames(colour_space), split = "-"), "[", 1),
  sex = sapply(strsplit(rownames(colour_space), split = "-"), "[", 2),
  centr_dists = centr_dists
)

# get species and sex with colourspace values
colour_space_sppsex <- data.frame(species = sapply(strsplit(rownames(colour_space), split = "-"), "[", 1),
                                  sex = sapply(strsplit(rownames(colour_space), split = "-"), "[", 2), 
                                  colour_space)

# trim extinctions data to only species inluded in colour dataset
ext <- extinctions[, colnames(extinctions) %in% colour_space_sppsex$species]

# trim colour space data to only species included in extinctions dataset
colour_space_sppsex <- colour_space_sppsex[colour_space_sppsex$species %in% colnames(ext), ]

# trim centroid distance data to only species included in extincitons dataset
centr_dists <- centr_dists[centr_dists$species %in% colnames(ext), ]

# put centroid distance rows in the same order as extinction matrix columns
ext <- ext[, order(colnames(ext))]
centr_dists <- centr_dists[order(centr_dists$species), ]

# convert to true matrix
ext <- as.matrix(ext)

# Remove the 'full' (extant) row from the extinction matrix
# ext = ext[rownames(ext) != "full", ]

# get extinction matrix with centroid distances as values, with NA if species are extinct
# separately for males and females
cd_vector_m <- centr_dists[centr_dists$sex == "M", "centr_dists"]
cd_vector_f <- centr_dists[centr_dists$sex == "F", "centr_dists"]
# multiple extinction matrix by centroid distance vector (this is an optimised way to run this
# matrix/vector calculation)
ext_centr_matrix_m <- sweep(ext, 2, cd_vector_m, `*`)
ext_centr_matrix_m[ext_centr_matrix_m == 0] <- NA
colnames(ext_centr_matrix_m) <- paste(colnames(ext_centr_matrix_m), "M", sep = "_")
ext_centr_matrix_f <- sweep(ext, 2, cd_vector_f, `*`)
ext_centr_matrix_f[ext_centr_matrix_f == 0] <- NA
colnames(ext_centr_matrix_f) <- paste(colnames(ext_centr_matrix_f), "F", sep = "_")

# I can now use rowMeans to get the mean distance to centroid in
# each scenario, which I can compare to the baseline
# use mean of male and female means (same as binding the columns and doing rowMeans)
ext_means <- (rowMeans(ext_centr_matrix_m, na.rm = T) + rowMeans(ext_centr_matrix_f, na.rm = T)) / 2
names(ext_means) <- rownames(ext_centr_matrix_m)

# Do the same for species richness
ext_sr_values <- rowSums(ext)
names(ext_sr_values) <- rownames(ext)


# Calculate mean distance to centroid loss (as a percentage of the full assemblage mean
# distance to centroid)
# first sanity check that there are no extinctions in the 'full' scenario
all(extinctions["full", ] == 1)
all(ext["full", ] == 1)
# all good

# first get the mean distance to centroid and species richness of the full extant assemblage
ext_cd_mean_full <- ext_means["full"]
ext_sr_full <- ext_sr_values["full"]

# now calculate the loss percentage as the mean distance to centroid for each abatement simulation,
# as a percentage of full extant assemblage centroid distance
# compared to EXTANT ASSEMBLAGE - so this is actual loss, not loss avoided
mean_cd_loss_abs = ext_cd_mean_full - ext_means
cd_pc_loss <- 100 * (ext_cd_mean_full - ext_means) / ext_cd_mean_full
sr_loss_abs <- ext_sr_full - ext_sr_values
ext_sr_loss_pc <- 100 * (ext_sr_full - ext_sr_values) / ext_sr_full
centr_dist_sims <- data.frame(
  code = gsub('(.*)_\\w+', '\\1', names(ext_means)),
  mean_centr_dist = ext_means,
  mean_cd_loss_abs,
  cd_pc_loss = cd_pc_loss,
  cd_loss_avoided_abs = NA,
  cd_loss_avoided_pc = NA,
  sr = ext_sr_values,
  sr_loss_abs,
  sr_pc_loss = ext_sr_loss_pc,
  sr_loss_avoided_abs = NA,
  sr_loss_avoided_pc = NA
)
# remove the 'full' row, as there's by definition zero loss
centr_dist_sims <- centr_dist_sims[centr_dist_sims$code != "full", ]



# Calculate absolute mean distance to centroid loss avoided compared with no abatement scenario
# positive number means higher mean distance to centroid under specific abatement than no abatement
centr_dist_sims[centr_dist_sims$code != "none", "cd_loss_avoided_abs"] = rep(centr_dist_sims[centr_dist_sims$code == "none", "mean_cd_loss_abs"], times = 7) - centr_dist_sims[centr_dist_sims$code != "none", "mean_cd_loss_abs"]

# Calculate absolute species richness loss AVOIDED compared with no abatement scenario
# positive number mean higher species richness under specific abatement compared with no abatement
centr_dist_sims[centr_dist_sims$code != "none", "sr_loss_avoided_abs"] = rep(centr_dist_sims[centr_dist_sims$code == "none", "sr_loss_abs"], times = 7) - centr_dist_sims[centr_dist_sims$code != "none", "sr_loss_abs"]



# Now get as percentages for easier comparison
centr_dist_sims[centr_dist_sims$code != "none", "cd_loss_avoided_pc"] <- rep(centr_dist_sims[centr_dist_sims$code == "none", "cd_pc_loss"], times = 7) - centr_dist_sims[centr_dist_sims$code != "none", "cd_pc_loss"]

# And the same for species richness loss
centr_dist_sims[centr_dist_sims$code != "none", "sr_loss_avoided_pc"] <- rep(centr_dist_sims[centr_dist_sims$code == "none", "sr_pc_loss"], times = 7) - centr_dist_sims[centr_dist_sims$code != "none", "sr_pc_loss"]

# Store this to use in LMM to test disproportionality of loss from each driver
sims_filename <- "colpat_div_loss_sims_ext_drivers.csv"
write.csv(
  centr_dist_sims,
  here::here(
    "03_output_data", "04_threat_abatements", sims_filename
  )
)

 ## Calculate Cohen's D ----

# function to calculate Cohen's D for a specific threat, compared to no abatement scenario (code == "none")
get_cohens_d <- function(focal_driver, loss_df, diversity_type = c("spec_rich", "colour_pattern")){
  
  # set diversity loss column (actual loss, not avoided loss)
  if(diversity_type == "spec_rich"){
    # percentage species richness loss
    div_col <- "sr_pc_loss"
  } else if(diversity_type == "colour_pattern"){
    # percentage colour pattern diversity loss
    div_col <- "cd_pc_loss"
  } else{
    stop("Please input a valid diversity type ('spec_rish' for species richness, 'colour_pat' for colour pattern diversity)")
  }
  
  # get baseline percentage colour-pattern diversity loss 
  baseline_loss <- loss_df[loss_df$code == "none", div_col]
  
  # get loss under complete abatement of focal driver
  focal_loss <- loss_df[loss_df$code == focal_driver, div_col]
  
  # calculate Cohen's D (measure of magnitude of difference of means between two groups)
  cohens_d <- lsr::cohensD(baseline_loss, focal_loss)
  
  return(cohens_d)
}

# test on a single extinction driver
# debug(get_cohens_d)
# get_cohens_d("cli", centr_dist_sims, diversity_type = "spec_rich")

# apply across extinction drivers (including abatement of all threats) for species richness
abatement_scenarios <- c("all", "hab", "exp", "cli", "inv", "dis", "pol")
cohens_d_sr <- lapply(
  abatement_scenarios,
  get_cohens_d,
  loss_df = centr_dist_sims,
  diversity_type = "spec_rich"
)
names(cohens_d_sr) <- abatement_scenarios
# for colour pattern diversity
cohens_d_cd <- lapply(
  abatement_scenarios,
  get_cohens_d,
  loss_df = centr_dist_sims,
  diversity_type = "colour_pattern"
)
names(cohens_d_cd) <- abatement_scenarios

# combine into dataframe
cohens_d_df <- data.frame(
  abated_threat = abatement_scenarios,
  cohens_d_sr = as.numeric(unlist(cohens_d_sr)),
  cohens_d_cd = as.numeric(unlist(cohens_d_cd))
) 

# save as Word table
d_table <- cohens_d_df %>% 
  gt() %>% 
  tab_header("Predicted effect (Cohen’s D) of driver-specific complete abatement") %>% 
  tab_footnote("1000 iterations for each extinction scenario (* = small to medium impact [0.2 < Cohens D < 0.5], ** = medium to large impact [0.5 < Cohens D < 0.8], *** = large impact [Cohens D > 0.8]).") %>% 
  fmt_number(
    columns = where(is.numeric),
    decimals = 2
  ) %>%
  # set text alignment
  cols_align(
    align = "center",
    columns = everything()
  )
d_table
# save to word doc
d_table %>% 
  gtsave(
    here::here(
      "05_output_tables", "04_threat_abatements", "cohens_d.docx"
    )
  )

# save results as CSV
cohens_d_filename <- "cohens_d_values_driver_specific_complete_abatement.csv"
write.csv(
  cohens_d_df,
  here::here(
    "03_output_data", "04_threat_abatements",
    cohens_d_filename
  ), 
  row.names = FALSE
)

# Plotting ----

## reload results ----
sims_filename <- "colpat_div_loss_sims_ext_drivers.csv"
centr_dist_sims <- read.csv(
  here::here(
    "03_output_data", "04_threat_abatements", sims_filename
  )
)

# Plot absolute species richness loss vs absolute species richness loss
centr_dist_sims |> 
  filter(
    code != "none"
  ) |> 
  ggplot(aes(x = sr_loss_abs, y = mean_cd_loss_abs, colour = code)) + 
  geom_point() + 
  geom_smooth(method = "lm")
# we can see that the line for 'exp' - hunting & collection - is lower than the others, which means
# colour pattern diversity loss per number of species lost is lower when hunting & collection is
# abated

# plot absolute centroid distance loss AVOIDED vs absolute species richness loss AVOIDED
centr_dist_sims |> 
  filter(
    code != "none"
  ) |> 
  ggplot(aes(x = sr_loss_avoided_abs, y = cd_loss_avoided_abs, colour = code)) + 
  geom_point() + 
  geom_smooth(method = "lm")
# we can see that the line for 'exp' (Hunting & collection) is above the other lines - so abatement of
# hunting and collection avoids disproportionately more loss of colour pattern diversity accounting for
# decrease in species richness than abatement of other specific threats


# plot percentage centroid distance loss avoided vs percentage species richness loss avoided
centr_dist_sims |> 
  filter(
    code != "none"
  ) |> 
  ggplot(aes(x = sr_loss_avoided_pc, y = cd_loss_avoided_pc, colour = code)) + 
  geom_point() + 
  geom_smooth(method = "lm")
# we can see that the line for 'exp' (Hunting & collection) is above the other lines - so abatement of
# hunting and collection avoids disproportionately more loss of colour pattern diversity accounting for
# decrease in species richness than abatement of other specific threats

## SR loss avoided vs CD loss avoided ----

# FOR DOTTED LINE SHOWING MEAN COLOUR PATTERN DIVERSITY LOSS AVOIDANCE PER SPECIES RICHNESS UNDER FULL ABATEMENT

# Get mean species loss avoided in full abatement ('all') scenario
n_sp <- ncol(ext)
sp_loss_av_all <- centr_dist_sims |> 
  filter(
    code == "all"
  ) |> 
  pull(
    sr_loss_avoided_abs
  ) |> 
  mean()
# Get mean colour pattern diversity loss avoided in full abatement ('all') scenario
cd_loss_av_all <- centr_dist_sims |> 
  filter(
    code == "all"
  ) |> 
  pull(
    cd_loss_avoided_abs
  ) |> 
  mean()
# Use to calculate gradient of line
all_ab_grad <- cd_loss_av_all / sp_loss_av_all
# Set intercept to 0
all_ab_int <- 0

## ######################### NOT RUN ###########################
# # ALTERNATIVE APPROACH TO GET DOTTED LINE
# # Get gradient and intercept of line from all 'all' simulations
# all_ab_mod <- lm(cd_loss_avoided_pc ~ sr_loss_avoided_pc, data = centr_dist_sims)
# all_ab_grad <- all_ab_mod$coefficients[[2]]
# all_ab_int <- all_ab_mod$coefficients[[1]]
# 
# # ALTERNATIVE #2 FOR DOTTED LINE
# # Use null simulations to get regression line of colour pattern diversity loss ~ species loss
# # Remove 50, 100, 150, 200, 250, 300, 350 random species and see how colour pattern diversity changes 
# # (actual range of species loss is about 100 - 300 )
# 
# # set sample numbers
# n_sample_set <- seq(100, 300, by = 50)
# sr_loss_range <- range(ext_sr_full - ext_sr_values[which(rownames(ext) != "full")])
# n_sample_set <- sample(sr_loss_range[1]:sr_loss_range[2], size = 1000, replace = TRUE)
# #n_sample_set <- sample(100:500, size = 1000, replace = TRUE)
# # n_sample_set <- rnorm(1000, mean = 4000, sd = 1000)
# # get list of species for which we have both extinction and colour data
# spp_list <- colnames(ext)
# 
# # Simulate colour pattern diversity loss for given species richness loss samples
# res_random_sample <- lapply(
#   n_sample_set,
#   simulate_cd_loss,
#   spp_list = spp_list,
#   centr_dists = centr_dists, 
#   sex = "M", 
#   n_iter = 1,
#   threatened_spp_only = TRUE,
#   iucn_dat = iucn
# )
# res_random_sample <- as.data.frame(do.call(rbind, res_random_sample))
# 
# # view results
# res_random_sample |> 
#   # group_by(sr_loss_abs) |> 
#   # summarise(
#   #   grand_mean_centr_dist = mean(mean_centr_dist),
#   #   grand_mean_cd_loss_abs = mean(mean_cd_loss_abs),
#   #   sd_cd_loss_abs = sd(mean_cd_loss_abs)
#   # ) |> 
#   ggplot(aes(x = sr_loss_abs, y = mean_cd_loss_abs)) + 
#   geom_point() + 
#   # geom_errorbar(aes(ymin = grand_mean_cd_loss_abs - sd_cd_loss_abs, ymax = grand_mean_cd_loss_abs + sd_cd_loss_abs), width = 0.2) + 
#   geom_smooth(method = 'lm', formula= y ~ x)
# # Looks like actually with random species extinction we don't expect ANY increase in loss
# # of colour pattern diversity - how does this fit with the results I have? Does it mean that
# # there's only an increase in colour pattern diversity loss when THREATENED species go extinct,
# # because these are the ones that have higher distance to centroid?
# 
# # Convert to SR loss/CD loss AVOIDED by subtracting from baseline (no abatement) scenario
# res_random_sample$sr_loss_avoided_abs <- centr_dist_sims[centr_dist_sims$code == "none", "sr_loss_abs"] - res_random_sample$sr_loss_abs
# res_random_sample$cd_loss_avoided_abs <- centr_dist_sims[centr_dist_sims$code == "none", "mean_cd_loss_abs"] - res_random_sample$mean_cd_loss_abs
# 
# res_random_sample |> 
#   # group_by(sr_loss_abs) |> 
#   # summarise(
#   #   grand_mean_centr_dist = mean(mean_centr_dist),
#   #   grand_mean_cd_loss_abs = mean(mean_cd_loss_abs),
#   #   sd_cd_loss_abs = sd(mean_cd_loss_abs)
#   # ) |> 
#   ggplot(aes(x = sr_loss_abs, y = mean_cd_loss_abs)) + 
#   geom_point() + 
#   # geom_errorbar(aes(ymin = grand_mean_cd_loss_abs - sd_cd_loss_abs, ymax = grand_mean_cd_loss_abs + sd_cd_loss_abs), width = 0.2) + 
#   geom_smooth(method = 'lm', formula= y ~ x)
# 
## ############################### END NOT RUN ########################

# Now plot the same (absolute centroid distance loss avoided vs absolute species richness loss avoided)
# but with means instead of full simulation distributions 
p <- centr_dist_sims |> 
  filter(
    code != "none",
  #  code != "all"
  ) |> 
  mutate(
    code = factor(code, levels = c("all", "cli", "dis", "exp", "hab", "inv", "pol"))
  ) %>% 
  group_by(code) |> 
  summarise(
    mean_cd_loss_avoided = mean(cd_loss_avoided_abs),
    sd_cd_loss_avoided = sd(cd_loss_avoided_abs),
    mean_sr_loss_avoided = mean(sr_loss_avoided_abs),
    sd_sr_loss_avoided = sd(sr_loss_avoided_abs)
  ) |> 
  ggplot(aes(x = mean_sr_loss_avoided, y = mean_cd_loss_avoided, fill = code)) + 
  #### DIAGONAL LINE 
  geom_abline(intercept = 0, slope = all_ab_grad, lty = 2) +
  geom_errorbar(aes(xmin = mean_sr_loss_avoided - 0.5*sd_sr_loss_avoided, xmax = mean_sr_loss_avoided + 0.5*sd_sr_loss_avoided), colour = "black", width = 0.002) + 
  geom_errorbar(aes(ymin = mean_cd_loss_avoided - 0.5*sd_cd_loss_avoided, ymax = mean_cd_loss_avoided + 0.5*sd_cd_loss_avoided), colour = "black", width = 2) + 
  geom_point(shape = 21, size = 5) + 
  xlab("Avoided species richness loss") + ylab("Avoided colour-pattern diversity loss") + 
  labs(fill = "Driver-specific abatement") + 
  # scale_fill_discrete(labels = c("All", "Climate", "Disturbance", "Hunting", "Habitat", "Invasive", "Pollution")) + 
  scale_fill_discrete(labels = c("All drivers", "Climate change and severe weather", "Accidental mortality", "Hunting and collection","Habitat loss and degradation", "Invasive species and disease", "Pollution")) +
#  coord_fixed() + # to fix the aspect ratio
  theme_minimal() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
p
# 2025-01-12
# It's strange that my percentage avoided species loss figure fro habitat loss abatement
# is about half the figure in Kerry's paper
# OK - having gone through my figures and Kerry's figures, I suspect it's because of the 
# relatively limited and possibly skewed species sampling of our colour dataset
# We are working with 7609 species (that we have both colour and extinction data for) compared with
# 9873 that Kerry has extinction data for
# If the missing ~2000 species tend to be those at higher risk of extinction, which is a fair
# assumption as these are probably less likely to be present in the NHM collection, then it could
# affect the absolute loss values we see with species extinctions
# However, this shouldn't be a problem as I am only interested in the colour pattern diversity loss relative
# to the species richness loss - not the absolute values
# It does mean I can't directly compare figures with Kerry's paper, but I can compare the patterns
# (and actually it looks like the patterns are very similar, comparing the above plot with
# Fig. 1b in Stewart et al 2025)
# What is still strange though is that the difference only seems to be present for the 'hab'-threatened
# species (so the species loss avoided under the 'hab' abatement scenario is about half that seen in 
# Kerry's paper, but not for the other ones)
# Have just used Kerry's code to calculate SR loss, but limited to species in the colour data - this
# confirms that it is the limited species sampling that is producing the discrepancy, but not why the discrepancy
# is much higher for 'hab' - it presumably must be because habitat loss is such a big threat, most of 
# the species which are both endangered and missing from the colour dataset are threatened by habitat loss
# Again, shouldn't be a problem as I'm only interested in the ratio of colour diversity loss to 
# species richness loss


# save as SVG
ggsave(
  here::here(
    "04_output_plots", "02_driver_specific_abatements", "avoided_centroid_dist_sr_loss.svg"
  ),
  plot = p,
  device = "svg", 
  width = 7, height = 4
)


## Plot actual SR loss vs CD loss ----

# Don't add a diagonal line - it's confusing and not robust
# No matter where I plot it, it will be extrapolating data from one
# end of SR loss to the other
# 
# # make diagonal line the gradient of SR vs CD loss under no abatement
# 
# # Get mean species loss in no abatement ('none') scenario
# n_sp <- ncol(ext)
# sp_loss_none <- centr_dist_sims |> 
#   filter(
#     code == "none"
#   ) |> 
#   pull(
#     sr_loss_abs
#   ) |> 
#   mean()
# # Get mean colour pattern diversity loss avoided in full abatement ('all') scenario
# cd_loss_none <- centr_dist_sims |> 
#   filter(
#     code == "none"
#   ) |> 
#   pull(
#     mean_cd_loss_abs
#   ) |> 
#   mean()
# # Use to calculate gradient of line
# none_ab_grad <- cd_loss_none / sp_loss_none
# # Set intercept to 0
# none_ab_int <- 0
# 
# # alternative - use an lm to get gradient and intercept for 'none' scenario
# full_cd <- ext_means["full"]
# full_sr <- ext_sr_values["full"]
# none_dat <- data.frame(cd = ext_means, sr = ext_sr_values)
# none_dat <- none_dat[grepl("none", rownames(none_dat)), ]
# none_dat$cd_loss <- full_cd - none_dat$cd
# none_dat$sr_loss <- full_sr - none_dat$sr
# plot(cd_loss ~ sr_loss, data = none_dat)
# none_mod <- lm(cd_loss ~ sr_loss, data = none_dat)
# summary(none_mod)
# none_ab_grad <- summary(none_mod)[["coefficients"]][["sr_loss", "Estimate"]]
# none_ab_int <- summary(none_mod)[["coefficients"]][["(Intercept)", "Estimate"]]
# 
# # alternative 2 - extract slope and intercept from model in 04a_threat_abatement_loss_disp_model.R
# # model using LOSS (rather than avoided loss) and including code "none"
# # slope = sr_loss_av estimate, intercept = none estimate
# none_ab_grad <- 0.0007527121
# none_ab_int <- 0.0367021

# Now plot the same (absolute centroid distance loss avoided vs absolute species richness loss avoided)
# but with means instead of full simulation distributions 
p_2 <- centr_dist_sims |> 
  filter(
  #  code != "none",
    #  code != "all"
  ) |> 
  mutate(
    code = factor(code, levels = c("none", "all", "cli", "dis", "exp", "hab", "inv", "pol"))
  ) %>% 
  group_by(code) |> 
  summarise(
    mean_cd_loss = mean(mean_cd_loss_abs),
    sd_cd_loss = sd(mean_cd_loss_abs),
    mean_sr_loss = mean(sr_loss_abs),
    sd_sr_loss = sd(sr_loss_abs)
  ) |> 
  ggplot(aes(x = mean_sr_loss, y = mean_cd_loss, fill = code)) + 
  #### DIAGONAL LINE 
  # geom_abline(intercept = none_ab_int, slope = none_ab_grad, lty = 2) +
  geom_errorbar(aes(xmin = mean_sr_loss - 0.5*sd_sr_loss, xmax = mean_sr_loss + 0.5*sd_sr_loss), colour = "black", width = 0.002) + 
  geom_errorbar(aes(ymin = mean_cd_loss - 0.5*sd_cd_loss, ymax = mean_cd_loss + 0.5*sd_cd_loss), colour = "black", width = 2) + 
  geom_point(shape = 21, size = 5) + 
  xlab("Species richness loss") + ylab("Colour-pattern diversity loss") + 
  labs(fill = "Driver-specific abatement") + 
  # scale_fill_discrete(labels = c("All", "Climate", "Disturbance", "Hunting", "Habitat", "Invasive", "Pollution")) + 
  scale_fill_discrete(labels = c("Baseline (no abatement)", "All drivers abated", "Climate change and severe weather", "Accidental mortality", "Hunting and collection","Habitat loss and degradation", "Invasive species and disease", "Pollution")) +
  #  coord_fixed() + # to fix the aspect ratio
  theme_minimal() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
p_2


# save as SVG
ggsave(
  here::here(
    "04_output_plots", "02_driver_specific_abatements", "centroid_dist_sr_loss.svg"
  ),
  plot = p_2,
  device = "svg", 
  width = 7, height = 4
)



# Save results as CSV
res <- centr_dist_sims |> 
  filter(
    code != "none",
    #  code != "all"
  ) |> 
  group_by(code) |> 
  summarise(
    abs_mean_cd_loss_avoided = mean(cd_loss_avoided_abs),
    abs_sd_cd_loss_avoided = sd(cd_loss_avoided_abs),
    abs_mean_sr_loss_avoided = mean(sr_loss_avoided_abs),
    abs_sd_sr_loss_avoided = sd(sr_loss_avoided_abs),
    pc_mean_cd_loss_avoided = mean(cd_loss_avoided_pc),
    pc_sd_cd_loss_avoided = sd(cd_loss_avoided_pc),
    pc_mean_sr_loss_avoided = mean(sr_loss_avoided_pc),
    pc_sd_sr_loss_avoided = sd(sr_loss_avoided_pc)
  )
write.csv(
  res,
  file = here::here(
    "03_output_data", "04_threat_abatements",
    "mean_sd_diversity_loss_avoided_specific_abatements.csv"
  )
)

# Save as Word table
div_table <- res %>% 
  mutate(
    code_text = stringr::str_replace_all(
      code,
      c(
        "all" = "All drivers abated",
        "cli" = "Climate change",
        "dis" = "Disturbance",
        "exp" = "Exploitation",
        "hab" = "Habitat loss",
        "inv" = "Invasive species",
        "pol" = "Pollution"
      )
    )
  ) %>% 
  select(
    code_text, abs_mean_sr_loss_avoided, abs_sd_sr_loss_avoided, abs_mean_cd_loss_avoided, abs_sd_cd_loss_avoided
  ) %>% 
  gt() %>% 
  cols_label(
    code_text = "Driver-specific abatement",
    abs_mean_sr_loss_avoided = "Mean species richness loss avoided",
    abs_sd_sr_loss_avoided = "Std. dev.",
    abs_mean_cd_loss_avoided = "Mean colour-pattern diversity loss avoided",
    abs_sd_cd_loss_avoided = "Std. dev."
  ) %>% 
  tab_header("Maximum avoidable contributions") %>% 
  tab_footnote("1000 iterations for each extinction scenario") %>% 
  fmt_number(
    columns = where(is.numeric),
    decimals = 2
  ) %>%
  # set text alignment
  cols_align(
    align = "center",
    columns = everything()
  )
div_table
# save to word doc
div_table %>% 
  gtsave(
    here::here(
      "05_output_tables", "04_threat_abatements", "avoided_loss.docx"
    )
  )
