###################################################
##### Running Gradient Forest and Genetic Gap #####
###################################################

## Important notes about pre-requisite codes 
## The run_gf and gf_pred are functions from this paper: https://doi.org/10.1093/molbev/msad140. 
## The source code is available at: https://github.com/bcm-uga/geneticgap/blob/master/R/offset.R 
# or http://membres-timc.imag.fr/Olivier.Francois/LEA/files/Spatial_Prediction_Genomic_Offset.html 

## The Gradient Forest portion of their 'offset.R' code must be run before the current script!!

## This is an optional edit to the above script, which is relevant if you run my code as-is:

## var_name <- sapply(seq(1,nb_env_var), function(x) paste("X",x, sep="")) # this line in the source code names the env variables arbitrarily, like X1
## var_name <- sapply(seq(1,nb_env_var), function(x) paste(var.order[x])) # my edit, so the variables are given useful names, like bio12


########################################################

library(gradientForest)
library(gtools)
library(ggpmisc)
library(ggplot2)
library(terra)
library(dplyr)
library(tidyr)
library(LEA)
library(data.table)
library(ggplot2)
library(vegan)

setwd("")

# Read in the imputed SNP dataset
imputed <- read.lfmm("NP_HD_LD_maf05.lfmm_imputed.K3.lfmm")
bims <- fread("NP_HD_LD_maf05.bim")
IDs <- as.vector(bims$V2) # SNP names
NP.SNPs <- as.data.frame(imputed) # convert to dataframe
colnames(NP.SNPs) <- IDs # use real SNP names
rm(imputed)
NP <- read.csv("NP_long_lat_ordered.csv") # tree metadata

## characteristics for calculations
pops <- NP$Population
pop.order <- c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14",
               "15", "16", "17", "18", "19", "20")
pops <- factor(pops, levels = pop.order)
yrs <- c("2041-2070", "2071-2100")
yr.ssp <- c("4170.126", "4170.370", "4170.585", "7100.126", "7100.370", "7100.585")
ssps <- c("ssp126","ssp370","ssp585")

# past environmental variables: unscaled
var.order <- c("bio12", "bio15", "bio3",  "gst",  "scd")  # same order as GCMs/RDA
envs.unscaled <- read.csv("./Environment/Env_past_unscaled_trees.csv")
bio.red.unscaled <- envs.unscaled[,c(var.order)] # dataframe without population or tree ID

# read in candidate set from GEA overlap analysis & make a vector
assoc <- read.csv("./Genetic/all_associated_SNPs.csv") # SNPs identified by at least 1 GEA method
CS <- as.vector(assoc$snp) 
NP.SNPs.names <- colnames(NP.SNPs)
candidates <- which(NP.SNPs.names %in% CS)
K = 3

# create an LFMM object (used for latent factors in other analyses)
Y = NP.SNPs
X = bio.red.unscaled 
mod_lfmm2 <- lfmm2(input = Y,
                   env = X,
                   K = K,
                   effect.sizes = T)

# environmental effect sizes (used for weighting the projections)
B <- mod_lfmm2@B

##### running genetic.gap #####
lf_future_trees = list.files(path = "./Environment", pattern="Ensemble_future_trees_2", full.names = TRUE) # unscaled future climate data at tree locations
future_trees = setNames(lapply(lf_future_trees, read.csv), # read in csv files
                        nm = tools::file_path_sans_ext(basename(lf_future_trees))) # check that they're in the right order
names(future_trees) <- yr.ssp # rename the individual dataframes with their models

# run genetic gap for all 6 combinations in the list
gg_ensemble <- list()

for (i in yr.ssp){
  fut <- future_trees[[i]]
  X.pred <- fut[,var.order] # subset to bioclim columns
  gg_ensemble[[i]] <- genetic.gap(input=Y, 
                                  env = X, 
                                  pred.env = X.pred, 
                                  K=K,
                                  candidate.loci=candidates) 
}

# Concatenate outputs
offsets_gg <- data.frame(lapply(gg_ensemble, function(x) x$offset))
names(offsets_gg) <- names(gg_ensemble)
NP.offsets_gg <- cbind(NP, offsets_gg) # Add population metadata
# write.csv(NP.offsets_gg, "GeneticGap_trees_unscaled_wide.csv", row.names = FALSE)
NP.offsets_gg_long <- pivot_longer(NP.offsets_gg, cols=yr.ssp, names_to="yr.ssp")
# write.csv(NP.offsets_gg_long, "GeneticGap_trees_unscaled_long.csv", row.names = FALSE)
plot(NP.offsets_gg$Population, NP.offsets_gg$`4170.370`)

## Past environment for full range
past <- read.csv("./Environment/Env_past_unscaled_range.csv")
xy <- past[,c("x", "y")] # extract just the coordinates for use later
env.past <- past[,c(var.order)] # select only bioclim columns

## Future environment for full range
env_future_r_files = list.files(path = "./Environment", pattern="Ensemble_future_range_2", full.names = TRUE) 
env_future_r = setNames(lapply(env_future_r_files, read.csv), nm = tools::file_path_sans_ext(basename(env_future_r_files)))
names(env_future_r) <- yr.ssp

## Run genetic gap on all 6 scenarios
gg.6 <- list()
gg.6.xy <- list()
for (i in yr.ssp){
  fut <- env_future_r[[i]] # choose 1 tp-ssp scenario
  env.fut <- fut[,var.order] # subset to bioclim columns
  diff <- as.matrix(env.fut - env.past) # calculate environmental difference
  gg = NULL
  for (j in 1:nrow(diff)){
    gg[j] = mean((diff[j,] %*% t(B[candidates,]))^2, na.rm = TRUE) # calculate weighted environmental distance using effect sizes on candidate loci (code from http://membres-timc.imag.fr/Olivier.Francois/LEA/files/Spatial_Prediction_Genomic_Offset.html)
  }
  
  output <- as.data.frame(gg) # plain results
  gg.6[[i]] <- output # write results into list
  
  gg.xy <- cbind(xy, output)  # add x-y coordinates so we can create rasters
  gg.6.xy[[i]] <- gg.xy # write results into a list
}

## combine plain results into one dataframe
gg.6.df <- do.call(cbind.data.frame, gg.6) # turn into a dataframe = _gradientforest_GainFrancois
names(gg.6.df) <- names(gg.6)
gg.6.df.xy <- cbind(past[,c("cell", "x", "y")], gg.6.df) # here we also want the cell value, for pairing with extracted elevation data
write.csv(gg.6.df.xy, "GG_range_unscaled_candidates_cxy.csv", row.names=FALSE)
plot(gg.6.df.xy$y, gg.6.df.xy$`4170.370`)

## write out rasters
out.rasts <- lapply(gg.6.xy, function(df) {rast(df, type = "xyz")}) # turn the dataframes into rasters
# plot(out.rasts[[2]]) # sanity check of 1 graph
for (i in yr.ssp) {
  writeRaster(out.rasts[[i]],
              filename = paste0("GG_", i, "_unscaled_candidates.tif"),
              overwrite = TRUE)
}

##########################
#### Gradient Forest #####
##########################

## define variables for the custom functions 
Y = NP.SNPs 
X = bio.red.unscaled 
snps.set = candidates
lfmm.obj = mod_lfmm2

# create gradient forest object using the latent factors (uses past information only)
gf <- run_gf(Y, 
             X, 
             causal_set=candidates, 
             confounding_var=mod_lfmm2@U)

gforest <- gf$gf # choose just the gradientforest object. 

# cumulative importance graph (Supplemental Figure)
plot(gforest, plot.type="C",
     show.species=F,
     common.scale=T,
     imp.vars=names(sort(gforest$overall.imp2, decreasing = T)),
     lwd=2,
     col="blue",
     cex.lab=1.5,
     cex.axis=0.6,
     line.ylab=0.9,
     par.args=list(mgp=c(1.5, 0.5, 0),
                   mar=c(2.5,1.0,1,1),
                   omi=c(0,0.3,0,0)))

## The gf_pred function converts environmental variables into allelic composition value 
## then predicts the genetic offset using the euclidean distance between
## allelic composition of current and future environmental variables 
gfp <- list()
for (i in yr.ssp){
  fut <- future_trees[[i]] # choose 1 tp-ssp scenario
  X.pred <- fut[,var.order] # subset to bioclim columns
  gfp.t <- gf_pred(gforest, X, X.pred, var.order) # forward prediction using the same "gforest" model trained on past data
  gfp[[i]] <- gfp.t # write the gradient forest object into the list
}

## combine all model-ssp into one dataframe
gf_ensemble <- do.call(cbind.data.frame, gfp) 
gf_NP <- cbind(NP, gf_ensemble)
# write.csv(gf_NP, "GF_trees_unscaled_candidate_wide.csv", row.names=FALSE) 

gf_ensemble_long <- pivot_longer(gf_NP, cols=yr.ssp, names_to="yr.ssp")
# write.csv(gf_ensemble_long, "GF_trees_unscaled_candidate_long.csv", row.names=FALSE) 

plot(gf_NP$Population, gf_NP$`4170.370`)

##### Gradient Forest - spatial projections ####

# We need to create a presence/absence faster mask that we'll use for populating values
climRasts.full <- terra::rast("CHELSA_gst_1981-2010_V.2.1.tif") # I used the gst raster because it has the most NA values
range <- vect("./SD_Argentina/Argentina_distribution_only.shp") # range shapefile
climRasts.crop <- terra::crop(climRasts.full, range, snap="in") # crop the raster (to a rectangular area)
climRasts <- terra::mask(climRasts.crop, range) # mask the rasters (keep only species distribution)
names(climRasts) <- c("gst") # shorten the name (optional)
mask <- climRasts$gst > 0 # create a presence/absence raster
# plot(mask) # sanity check
pred <- predict(gforest, env.past) 

## create an empty dataframe for loop population
gforest_range <- data.frame(matrix(ncol=6, nrow=nrow(past)))
colnames(gforest_range) <- yr.ssp # column names
gforest_range$cell <- past$cell

for (j in yr.ssp){
  scenario <- j
  future_scenario <- env_future_r[[scenario]] # choose one scenario dataframe
  trans <- predict(gforest, future_scenario[,-1]) # transform future environment variables (remove cell column)
  diff.GF <- sqrt(rowSums((trans-pred)^2))  # calculate Euclidean distance between current and future variables
  genOffset.df <- as.data.frame(mask, cell=TRUE) # turn the species distribution layer into a dataframe
  genOffset.df[2] <- diff.GF # insert genomic offset values
  genOffset2 <- rast(mask) # duplicate the raster mask 
  genOffset2[genOffset.df$cell] <- genOffset.df[,-1] # subset the new duplicated mask by cell in the dataframe and replace values
  plot(genOffset2, col=heat.colors(1000)[1000:1]) # plot
  writeRaster(genOffset2, paste("GF_", scenario, "_unscaled_candidates.tif"), overwrite=TRUE)
  
  gfextract <- terra::extract(genOffset2, gforest_range$cell) # extract all values.
  gforest_range[,scenario] <- gfextract$gst # header is gst because that's what the mask was named
}

gforest_range_meta <- left_join(past[,c("cell", "x", "y")], gforest_range) 
# write.csv(gforest_range_meta, "GradientForest_range_unscaled_candidates_wide.csv", row.names = FALSE)

gforest_range_long <- pivot_longer(gforest_range_meta, cols=yr.ssp, names_to="yr.ssp")
# write.csv(gforest_range_long, "GradientForest_range_unscaled_candidates_long.csv", row.names = FALSE)
