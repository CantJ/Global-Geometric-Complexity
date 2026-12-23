# This script is a compilation of analyses exploring the relationship between variables of structural 
# complexity across terrestrial and marine habitats.
#
# Author: James Cant
# Last Modified: Dec 2026
# ------------------------------------------------------------------------------------

# Define monte carlo INLA regression function with a Matern spatial field to account for spatial autocorrelation
MCbrm <- function(dat, n) {
  
  # define spatial resolution
  res <- L0/100
  
  # Extract random data sample
  TmpData <- RawData %>% dplyr::select(Lon, Lat, D, R2, H2) %>% collect() %>% sample_n(size = N, replace = FALSE) 
  
  # Convert coordinates from metres to km once
  TmpData$x <- TmpData$Lon / 1000
  TmpData$y <- TmpData$Lat / 1000
  
  # Isolate point coordinates
  coords <- cbind(TmpData$x, TmpData$y)
  # Isolate only the handful of outer points
  coords <- coords[chull(coords), , drop = FALSE]
  
  # Establish a spatial mesh around selected points.
  mesh <- fm_mesh_2d(
    loc.domain = coords,
    max.edge = c(res * 2, res * 8),   # ~3.74 km inner, ~15 km outer
    offset = c(res * 4, res * 15),    # ~7.5 km inner, ~28 km outer buffer
    cutoff = res * 1.5,               # ~2.8 km minimum edge
    max.n = c(2500, 1000)
  )
  
  # Determine pairwise residuals between variables
  sd_residRH <- sd(residuals(lm(R2 ~ H2, data = TmpData)), na.rm = TRUE)
  sd_residHD <- sd(residuals(lm(H2 ~ D, data = TmpData)), na.rm = TRUE)
  sd_residRD <- sd(residuals(lm(R2 ~ D, data = TmpData)), na.rm = TRUE)
  
  # Set up matérn SPDE fields with penalised Complexity (PC) priors at the desired resolution (2xres)
  # Rugosity ~ Height range
  spdeRH <- inla.spde2.pcmatern(
    mesh = mesh,
    prior.range =  c(res * 2, 0.05),
    prior.sigma = c(sd_residRH, 0.05)
  )
  # Rugosity ~ Fractal Dimension
  spdeRD <- inla.spde2.pcmatern(
    mesh = mesh,
    prior.range =  c(res * 2, 0.05),
    prior.sigma = c(sd_residRD, 0.05)
  )
  # Height Range ~ Fractal Dimension
  spdeHD <- inla.spde2.pcmatern(
    mesh = mesh,
    prior.range =  c(res * 2, 0.05),
    prior.sigma = c(sd_residHD, 0.05)
  )
  
  # Run Bayesian regression model for each pairwise combination
  mod1 <- quiet(bru(R2 ~ H2 + I(H2^2) + space(cbind(x, y), model = spdeRH), family = 'gaussian', data = TmpData))
  mod2 <- quiet(bru(H2 ~ D + space(cbind(x, y), model = spdeHD), family = 'gaussian', data = TmpData))
  mod3 <- quiet(bru(R2 ~ D + space(cbind(x, y), model = spdeRD), family = 'gaussian', data = TmpData))
  
  # Extract model fits
  R <- TmpData$R2
  H <- TmpData$H2
  mu1 <- mod1$summary.fitted.values$mean[seq_len(nrow(TmpData))]
  mu2 <- mod2$summary.fitted.values$mean[seq_len(nrow(TmpData))]
  mu3 <- mod3$summary.fitted.values$mean[seq_len(nrow(TmpData))]
  mod1R <- cor(R[!is.na(R) & !is.na(mu1)], mu1[!is.na(R) & !is.na(mu1)])^2 
  mod2R <- cor(H[!is.na(H) & !is.na(mu2)], mu2[!is.na(H) & !is.na(mu2)])^2 
  mod3R <- cor(R[!is.na(R) & !is.na(mu3)], mu3[!is.na(R) & !is.na(mu3)])^2 
  
  # Predict complexity values using assessed relationship
  pred1 <- predict(mod1,
                   newdata = data.frame(H2 = seq(min(TmpData$H2, na.rm = TRUE), max(TmpData$H2, na.rm = TRUE), length.out = 100)),
                   formula = ~ Intercept + H2 + I)$mean
  pred2 <- predict(mod2,
                   newdata = data.frame(D = seq(min(TmpData$D, na.rm = TRUE), max(TmpData$D, na.rm = TRUE), length.out = 100)),
                   formula = ~ Intercept + D)$mean
  pred3 <- predict(mod3,
                   newdata = data.frame(D = seq(min(TmpData$D, na.rm = TRUE), max(TmpData$D, na.rm = TRUE), length.out = 100)),
                   formula = ~ Intercept + D)$mean

  # Collate and return outputs
  return(list(RH = pred1, DH = pred2, DR = pred3, RH_R = mod1R, DH_R = mod2R, DR_R = mod3R))
}

# Function for computing vector confidence intervals.
CI95 <- function(vector) {
  # Standard deviation of sample
  s <- sd(vector)
  # Sample size
  n <- length(vector)
  # Mean of sample
  vmean <- mean(vector)
  # Error according to t distribution
  error <- qt(0.975, df = n - 1) * s / sqrt(n)
  # summary stats as a vector
  result <- c('Mean' = vmean, '2_5%' = vmean - error, '97_5%' = vmean + error)
  return(result)
}

######################################
# STEP 1: Data Cleaning
######################################

# Set random number seed
set.seed(45560)

# Define number of Monte Carlo simulations
mcSim <- 100

# Define sample size for plotting (This is to speed up plot processing times)
Nsize <- 2e+07 # 10% sample
# Define sample size for mcmc Bayesian regression analysis
N <- 100000

# Define spatial resolution and CRS
L0 <- 187

# If this script is being run for the first time there are a few steps of data cleaning required. However, these can take a while to complete so if 
# these have been run in the past this step can be skipped with the already processed data loaded directly instead.
if(FirstRun == TRUE) { 
  
  # Load in the Complexity Data (needs initial processing using functions that aren't compatible with arrow)
  RawData <- read_parquet(paste0(FilePath, 'GlobalComplexity.parquet'), as_data_frame = T)
  # Omit entries for which R = 0, H = 0 and D = 2. These locations are not truly fractal so will be excluded from further analysis.
  RawData %>% filter(D==2) %>% dim()
  RawData <- RawData %>% mutate(R = replace(R, D==2, NA)) # drop corresponding rugosity entries
  RawData <- RawData %>% mutate(H = replace(H, D==2, NA)) # drop corresponding height range entries
  RawData <- RawData %>% mutate(D = replace(D, D==2, NA)) # finally drop fractal dimension entries
  # Remove all pixels with missing complexity data
  # This will also remove pixels outside mollweide projection boundaries for which complexity estimates were never estimated.
  RawData <- RawData %>% filter(complete.cases(H,R,D))
  
  # Confirm data ranges of complexity variables
  # Also a good way to check there are no NA's
  RawData %>% 
    summarise(Hmin = min(H), # shouldn't be below or equal to 0
              Rmin = min(R), # shouldn't be below or equal to 1
              Dmin = min(D), # shouldn't be below or equal to 2
              Hmax = max(H),
              Rmax = max(R),
              Dmax = max(D)) # shouldn't be higher than 3
  
  # Height Range and Rugosity need to be converted into their standardized form to ensure they are on a consistent plane to fractal dimension.
  RawData <- RawData %>%
    mutate(H2 = H/(sqrt(2)*L0),
           R2 = (R^2)-1) 
  
  # Check distributions
  # Height range
  RawData %>% with(hist(H2)) # Height Range requires transformation
  RawData %>% with(hist(log10(H2)))
  # Rugosity
  RawData %>% with(hist(R2)) # Rugosity requires transformation
  RawData %>% with(hist(log10(R2)))
  # Fractal Dimension
  RawData %>% with(hist(D)) # slight skew
  
  # Apply necessary transformations
  RawData <- RawData %>%
    mutate(H2 = log10(H2),
           R2 = log10(R2))
  
  # Return data to memory saving parquet format
  write_parquet(RawData, paste0(FilePath, 'ProcessedData.parquet')) # overwrite output to memory efficient object
  # Reload updated parquet file
  RawData <- read_parquet(paste0(FilePath,'ProcessedData.parquet'), as_data_frame = F)
  # clean memory space
  gc()
  
} else {
  
  # Load the already processed data frame in a memory efficient format.
  RawData <- read_parquet(paste0(FilePath,'ProcessedData.parquet'), as_data_frame = F)
  
}


######################################
# STEP 2: Test for Spatial Autocorrelation
######################################

# Estimating spatial autocorrelation takes a short while so can be skipped if already done.
if(FirstRun == TRUE) {
  
  # Load complexity rasters
  DRast <- rast(paste0(FilePath,'GlobalFractalDimension.tif'))
  RRast <- rast(paste0(FilePath,'GlobalRugosity.tif'))
  HRast <- rast(paste0(FilePath,'GlobalHeightRange.tif'))
  
  # Define nearest neighbor matrix (queens format - diagonals included)
  w <- matrix(c(1,1,1,1,0,1,1,1,1), nrow = 3)
  # test for spatial autocorrelation using Moran's I (-1 < I > 1)
  # Estimate Moran's I (can take a while to complete)
  D_I <- autocor(DRast, w, method = 'moran', global = TRUE)
  R_I <- autocor(RRast, w, method = 'moran', global = TRUE)  
  H_I <- autocor(HRast, w, method = 'moran', global = TRUE) 
  
}

######################################
# STEP 3: Quantify geometric relationships
######################################

# 1. Compare complexities across Terrestrial and Marine ecoregions.
# Extract desired variables
plotdata <- RawData %>% dplyr::select(Realm, D, R2, H2) %>% collect() %>% sample_n(size = Nsize, replace = FALSE)

# generate plots

# Fractal Dimension
ggplot(plotdata, aes(x = factor(Realm), y = D, fill = factor(Realm))) +
  stat_eye(adjust = 0.5, show.legend = FALSE, .width = 0, point_colour = NA) +
  scale_x_discrete(labels = c('Marine', 'Terrestrial')) +
  scale_fill_manual(values = c('#00008B','#BCAF6FFF'),
                    guide = NULL) +
  xlab('\nRealm') +
  ylab('Fractal Dimension\n') +
  theme_bw() + theme(panel.grid.major = element_blank(),
                     panel.grid.minor = element_blank(),
                     axis.title = element_text(size = 15, colour = 'black'),
                     axis.text.x = element_text(size = 15, colour = "black"), 
                     axis.text.y = element_text(size = 15, colour = "black"),
                     panel.border = element_blank()) +
  theme(axis.line = element_line(color = 'black'))

# Rugosity
ggplot(plotdata, aes(x = factor(Realm), y = R2, fill = factor(Realm))) +
  stat_eye(adjust = 0.5, show.legend = FALSE, .width = 0, point_colour = NA) +
  scale_x_discrete(labels = c('Marine', 'Terrestrial')) +
  scale_y_continuous(labels = function(i) 10^i) +
  scale_fill_manual(values = c('#00008B','#BCAF6FFF'),
                    guide = NULL) +
  xlab('\nRealm') +
  ylab('Rugosity\n') +
  theme_bw() + theme(panel.grid.major = element_blank(),
                     panel.grid.minor = element_blank(),
                     axis.title = element_text(size = 15, colour = 'black'),
                     axis.text.x = element_text(size = 15, colour = "black"), 
                     axis.text.y = element_text(size = 15, colour = "black"),
                     panel.border = element_blank()) +
  theme(axis.line = element_line(color = 'black'))

# Height Range
ggplot(plotdata, aes(x = factor(Realm), y = H2, fill = factor(Realm))) +
  stat_eye(adjust = 0.5, show.legend = FALSE, .width = 0, point_colour = NA) +
  scale_x_discrete(labels = c('Marine', 'Terrestrial')) +
  scale_y_continuous(labels = function(i) format(10^i, digits = 1, scientific = TRUE)) +
  scale_fill_manual(values = c('#00008B','#BCAF6FFF'),
                    guide = NULL) +
  xlab('\nRealm') +
  ylab('Height Range\n') +
  theme_bw() + theme(panel.grid.major = element_blank(),
                     panel.grid.minor = element_blank(),
                     axis.title = element_text(size = 15, colour = 'black'),
                     axis.text.x = element_text(size = 15, colour = "black"), 
                     axis.text.y = element_text(size = 15, colour = "black"),
                     panel.border = element_blank()) +
  theme(axis.line = element_line(color = 'black'))

# Determine statistical significance of differences between complexity distributions
# Collate required data
dat <- rbind(data.frame(D = RawData %>% filter(Realm == 1) %>% pull(D, as_vector = TRUE), R = RawData %>% filter(Realm == 1) %>% pull(R2, as_vector = TRUE), H = RawData %>% filter(Realm == 1) %>% pull(H2, as_vector = TRUE), Realm = 'T'),
             data.frame(D = RawData %>% filter(Realm == 0) %>% pull(D, as_vector = TRUE), R = RawData %>% filter(Realm == 0) %>% pull(R2, as_vector = TRUE), H = RawData %>% filter(Realm == 0) %>% pull(H2, as_vector = TRUE), Realm = 'M'))
# ensure data is in correct format
dat$Realm <- as.factor(dat$Realm)

# Run analyses
# Fractal Dimension
# Bayesian anova with resampling
FDMod <- ttestBF(formula = D~Realm, data = dat)
FDMod

# Rugosity
# Bayesian anova with resampling
RMod <- ttestBF(formula = R~Realm, data = dat)
RMod

# Height Range
# Bayesian anova with resampling
HRMod <- ttestBF(formula = H~Realm, data = dat)
HRMod

# clear memory
rm(dat)
gc()

# 2. Quantify the pairwise relationships between each complexity variable

# Firstly, visualise the relationships.
# Rugosity and Height range
(RH_plot <- ggplot(plotdata, aes(x=H2, y=R2)) +
    geom_hex(bins = 250) +
    xlab('\nHeight Range') +
    ylab('Rugosity\n') +
    scale_y_continuous(labels = function(i) 10^i) +
    scale_x_continuous(labels = function(i) format(10^i, digits = 1, scientific = TRUE)) +
    scale_fill_gradientn(colours = viridis(n = 50, option = 'cividis'),
                         guide = guide_colorbar(ticks = F, title = 'Density',
                                                reverse = F, label = T,
                                                na.value = "white")) +
    theme_bw() + theme(panel.grid.major = element_blank(),
                       panel.grid.minor = element_blank(),
                       axis.title = element_text(size = 15, colour = 'black'),
                       axis.text.x = element_text(size = 15, colour = "black"), axis.text.y = element_text(size = 15, colour = "black"),
                       legend.background = element_blank(),
                       legend.box.background = element_rect(colour = "black")))

# Height range and Fractal Dimension
(DH_plot <- ggplot(plotdata, aes(x=D, y=H2)) +
    geom_hex(bins = 250) +
    xlab('\nFractal Dimension') +
    ylab('Height Range\n') +
    scale_y_continuous(labels = function(i) format(10^i, digits = 1, scientific = TRUE)) +
    scale_fill_gradientn(colours = viridis(n = 50, option = 'cividis'),
                         guide = guide_colorbar(ticks = F, title = 'Density',
                                                reverse = F, label = T,
                                                na.value = "white")) +
    theme_bw() + theme(panel.grid.major = element_blank(),
                       panel.grid.minor = element_blank(),
                       axis.title = element_text(size = 15, colour = 'black'),
                       axis.text.x = element_text(size = 15, colour = "black"), axis.text.y = element_text(size = 15, colour = "black"), 
                       legend.background = element_blank(),
                       legend.box.background = element_rect(colour = "black")))

# Rugosity and Fractal Dimension
(DR_plot <- ggplot(plotdata, aes(x=D, y=R2)) +
    geom_hex(bins = 250) +
    xlab('\nFractal Dimension') +
    ylab('Rugosity\n') +
    scale_y_continuous(labels = function(i) 10^i) +
    scale_fill_gradientn(colours = viridis(n = 50, option = 'cividis'),
                         guide = guide_colorbar(ticks = F, title = 'Density',
                                                reverse = F, label = T,
                                                na.value = "white")) +
    theme_bw() + theme(panel.grid.major = element_blank(),
                       panel.grid.minor = element_blank(),
                       axis.title = element_text(size = 15, colour = 'black'),
                       axis.text.x = element_text(size = 15, colour = "black"), axis.text.y = element_text(size = 15, colour = "black"),
                       legend.background = element_blank(),
                       legend.box.background = element_rect(colour = "black")))

# Next determine the most appropriate model structure for each of the pairwise comparisons.
if(FirstRun == FALSE){
  # Extract random data sample
  TmpData <- RawData %>% dplyr::select(Lon, Lat, D, R2, H2) %>% collect() %>% sample_n(size = N, replace = FALSE)
  
  # Compare linear and non-linear formats for each pairwise complexity variable combination (using a quick brms run-through)
  # Rugosity versus Height Range
  RH_brm_mod <- qbrms(formula = R2 ~ H2, family = gaussian(), # GPS details included as fixed effects variables to accommodate spatial autocorrelation
                      data = TmpData)
  RH_brm_mod2 <- qbrms(formula = R2 ~ H2 + I(H2^2), family = gaussian(),
                      data = TmpData)
  # Height Range versus Fractal Dimension
  DH_brm_mod <- qbrms(formula = H2 ~ D, family = gaussian(),
                                  data = TmpData)
  DH_brm_mod2 <- qbrms(formula = H2 ~ D + I(D^2), family = gaussian(),
                                   data = TmpData)
  # Rugosity versus Fractal Dimension
  DR_brm_mod <- qbrms(formula = R2 ~ D, family = gaussian(),
                                  data = TmpData)
  DR_brm_mod2 <- qbrms(formula = R2 ~ D + I(D^2), family = gaussian(),
                                   data = TmpData)
  
  # Access model fit
  qbrms::loo_compare(RH_brm_mod, RH_brm_mod2) # Non-linear is a significantly better fit.
  qbrms::loo_compare(DH_brm_mod, DH_brm_mod2) # No significant difference between fits, linear will be used as it is a simpler model
  qbrms::loo_compare(DR_brm_mod, DR_brm_mod2) # No significant difference between fits, linear will be used as it is a simpler model
}

#--- Run pairwise analyses
# Evaluate relationship using Monte Carlo Resampling
modList <- lapply(1:mcSim, function(x) { print(x)
  MCbrm(dat = RawData, n = N) })
saveRDS(modList, paste0(FilePath, "modList.rds")) # save as a checkpoint

# Extract R squared statistics
RH_R <- CI95(unlist(lapply(modList,'[[', 'RH_R')))
DH_R <- CI95(unlist(lapply(modList,'[[', 'DH_R')))
DR_R <- CI95(unlist(lapply(modList,'[[', 'DR_R')))

# Extract predicted relationships for plotting
RH <- do.call(rbind, lapply(modList, '[[', 'RH')) %>% apply(MARGIN = 2, CI95) %>% t() %>% as.data.frame() %>% mutate(H = seq(min(plotdata$H2, na.rm = TRUE), max(plotdata$H2, na.rm = TRUE), length.out = 100)); names(RH) <- c('R', 'Lower', 'Upper', 'H') # Rugosity and Height Range
DH <- do.call(rbind, lapply(modList, '[[', 'DH')) %>% apply(MARGIN = 2, CI95) %>% t() %>% as.data.frame() %>% mutate(D = seq(min(plotdata$D, na.rm = TRUE), max(plotdata$D, na.rm = TRUE), length.out = 100)); names(DH) <- c('H', 'Lower', 'Upper', 'D') # Fractal Dimension and Height Range
DR <- do.call(rbind, lapply(modList, '[[', 'DR')) %>% apply(MARGIN = 2, CI95) %>% t() %>% as.data.frame() %>% mutate(D = seq(min(plotdata$D, na.rm = TRUE), max(plotdata$D, na.rm = TRUE), length.out = 100)); names(DR) <- c('R', 'Lower', 'Upper', 'D') # Fractal Dimension and Rugosity

# Add details to plots
# Rugosity and Height Range
# determine smoothed relationships
RH_plot +
  geom_ribbon(aes(x = H, ymin = Lower, ymax = Upper), fill = 'red', alpha = 0.2, data = RH, inherit.aes = FALSE) +
  geom_line(aes(x = H, y = R), col = 'red', linewidth = 1, data = RH, inherit.aes = FALSE)

# Fractal Dimension and Height range
# determine smoothed relationships
DH_plot +
  geom_ribbon(aes(x = D, ymin = Lower, ymax = Upper), fill = 'red', alpha = 0.2, data = DH, inherit.aes = FALSE) +
  geom_line(aes(x = D, y = H), col = 'red', linewidth = 1, data = DH, inherit.aes = FALSE)

# Fractal Dimension and Height Range
# determine smoothed relationships
DR_plot +
  geom_ribbon(aes(x = D, ymin = Lower, ymax = Upper), fill = 'red', alpha = 0.2, data = DR, inherit.aes = FALSE) +
  geom_line(aes(x = D, y = R), col = 'red', linewidth = 1, data = DR, inherit.aes = FALSE)

# ----------------------------------------------------- End of Code ---------------------------------