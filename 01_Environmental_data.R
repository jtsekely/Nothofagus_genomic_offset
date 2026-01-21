##################################################
##### Loading & extracting climate scenarios #####
##################################################

## Scripts to extract values from CHELSA environment layers
## and to create ensemble means of future CMIP6 projections

library(terra)
library(dplyr)
library(tidyr)
library(FactoMineR)
library(cowplot)
library(factoextra)

setwd("")

###############################
##### Past/current layers #####
###############################

## Read in the past layers, crop and mask to ARGENTINA distribution.
climRasts.list <- list.files("./Spatial/Chosen_bioclim_tifs",
                             pattern = "CHELSA", full.names = T)
climRasts.full <- terra::rast(climRasts.list) # read in the rasters
range <- vect("./SD_Argentina/Argentina_distribution_only.shp") # range shapefile
climRasts.crop <- terra::crop(climRasts.full, range, snap="in") # crop the rasters (to a rectangular area)
climRasts <- terra::mask(climRasts.crop, range) # mask the rasters (keep only species distribution)
var.order <- c("bio12", "bio15", "bio3",  "gst",  "scd")  # same order as GCMs/RDA
names(climRasts) <- var.order # shorten the names
plot(climRasts) # optional sanity check

## Extract past environment values for the sampled trees.
# CSV of sampled sites
NP <- read.csv("NP_tree_metadata_vcf_order_elev.csv")

# simple dataframe of just longitude and latitude (longitude must be first for terra::extract)
ll <- NP[,c("longitude", "latitude")] 
extr <- terra::extract(climRasts, ll, method="bilinear", ID=FALSE, xy=TRUE)
extr$tree.id <- NP$full.id # add sample IDs
extr$Population <- NP$pop
extr <- extr[,c("tree.id", "Population", "x", "y", var.order)] # reorder
# write.csv(extr, "Env_past_unscaled_trees.csv", row.names = FALSE)

## Scale the environmental predictors for the GEA analysis.
extr.sc <- extr # duplicate
extr.sc[,c(var.order)] <- scale(extr.sc[,c(var.order)], scale=TRUE, center=TRUE)
# write.csv(extr, "Env_past_scaled_trees.csv", row.names = FALSE)
coef <- scale(extr[,c(var.order)], scale=TRUE, center=TRUE) # here we obtain the coefficients 
ce <- attr(coef, "scaled:center")
sc <- attr(coef, "scaled:scale")
out <- data.frame(center=ce, scale=sc, row.names=var.order)
# write.csv(out, "scaling_coefficients.csv")

## Finally, extract environment data for the entire species range (spatial projection). 
# Extract the raw (unscaled) data
argentina <- na.omit(as.data.frame(climRasts, # we remove any cells that have an NA value in ANY of the env layers
                                   cells=TRUE, xy=TRUE)) #xy=TRUE includes lat/long. Here we do not want the bilinear option.
argentina$Population <- "argentina"
# write.csv(argentina, "Env_past_unscaled_range_argentina.csv", row.names = FALSE)

# and scale the data. We use the same coefficients as in the tree dataset.
range.sc <- argentina # duplicate
range.sc[,c(var.order)] <- scale(range.sc[,c(var.order)], scale=sc, center=ce)
# write.csv(range.sc, "Env_past_scaled_range_argentina.csv", row.names = FALSE)

#########################
##### Future layers #####
#########################
## Now, we want to extract data for all future scenarios X time periods. Since we are using 5 GCM, we first create one ensemble mean
## per year-ssp-bioclim combination (2 time periods x 3 SSP x 5 bioclims = 30 rasters), 
## then extract values from those new rasters for trees and full range

cmip6wd <- "" # filepath
yrs <- c("2041-2070", "2071-2100")
models <- c("GFDL-ESM4", "IPSL-CM6A-LR", "MPI-ESM1-2-HR", "MRI-ESM2-0", "UKESM1-0-LL")
ssps <- c("ssp126","ssp370","ssp585")

for (k in yrs){
  yr <- k
  for (i in ssps){
    ssp <- i
    for (n in var.order){
      var <- n
      cmip6Rasts.list.all <- NULL # empty vector to fill in the j-loop
      for (j in models){
        model <- j
        cmip6Rasts.list <- list.files(paste(cmip6wd, yr, model, ssp, "bio", sep="/"),
                                      pattern = var, full.names = T)
        cmip6Rasts.list.all <- c(cmip6Rasts.list.all, cmip6Rasts.list)
        cmip6Rasts.full <- terra::rast(cmip6Rasts.list.all) # read in the 5 GCM rasters
        cmip6Rasts.crop <- terra::crop(cmip6Rasts.full, range, snap="in") # crop the rasters to a smaller area (this makes the subsequent mask command much faster)
        cmip6Rasts.mean <- terra::mean(cmip6Rasts.crop, na.rm=FALSE) # calculate the mean (1 raster)
        cmip6Rasts <- terra::mask(cmip6Rasts.mean, range) # mask the raster to the species range
        nm <- paste(var, yr, ssp, sep="_")
        names(cmip6Rasts) <- nm # rename
        writeRaster(cmip6Rasts, paste("Ensemble", nm,"unscaled.tif", sep="_"), overwrite=TRUE) # write out the mean rasters
      }
    }
  }
}

## Now we extract values from the new Ensemble rasters: 
## once for the LFMM analysis (bilinear information at tree locations) 
## and once for the Gradient Forest (pure cell values at all locations)

Ens <- list.files(pattern = "Ensemble", full.names = T)
Ens.rasts <- terra::rast(Ens) # read in the rasters
plot(Ens.rasts[[1]]) # sanity check

## extract values at tree locations (for LFMM genetic.gap function)
extracted <- terra::extract(Ens.rasts, ll, method="bilinear", ID=FALSE) # extract values 
extracted$tree.id <- NP$full.id # add real sample IDs
extracted$Population <- NP$pop
extracted.long <- pivot_longer(extracted, cols=1:30, names_to=c("var", "year", "ssp"), names_sep="_")
# write.csv(extracted.long, "Ensemble_future_trees_unscaled_long.csv", row.names = FALSE)

# Write out individual .csv files for each ssp x year combination 
for (i in ssps){
  ssp <- i
  for (j in yrs){
    yr <- j
    temp <- filter(extracted.long, year == j & ssp ==i)
    temp2 <- pivot_wider(temp, id_cols=tree.id, names_from=var, values_from=value)
    write.csv(temp2, paste("Ensemble_future_trees", yr, ssp, "unscaled.csv", sep="_"), row.names = FALSE)
  }
}

## extract values for full range (for Gradient Forest)
extracted_gf <- terra::as.data.frame(Ens.rasts, cells=TRUE, xy=TRUE)
extracted_gf_na <- na.omit(extracted_gf) # removes the NAs - useful if doing PCAs
extracted_gf_equal <- extracted_gf_na %>%
  filter(cell %in% env_extr_na$cell) # remove NAs while ensuring the dimensions are the same as the current layers
extracted_gf.long <- pivot_longer(extracted_gf_equal, cols=4:33, names_to=c("var", "year", "ssp"), names_sep="_")
# write.csv(extracted_gf.long, "Ensemble_future_range_unscaled.csv", row.names = FALSE)

# Write out individual .csv files for each ssp x year combination 
for (i in ssps){
  ssp <- i
  for (j in yrs){
    yr <- j
    temp <- filter(extracted_gf.long, year == j & ssp == i)
    temp2 <- pivot_wider(temp, id_cols=cell, names_from=var, values_from=value)
    write.csv(temp2, paste("Ensemble_future_range", yr, ssp, "unscaled.csv", sep="_"), row.names = FALSE)
  }
}
