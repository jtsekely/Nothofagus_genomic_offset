############################################################################
##### Identifying putatively adaptive SNPs for genomic offset analysis #####
############################################################################

## Identifying additional candidate SNPs using updated environmental parameters with LFMM
## "candidates_paper1" are those identified here: https://doi.org/10.1002/ppp3.10504 

library(data.table)
library(dplyr)
library(gaston)
library(ggplot2)
library(ggVennDiagram)
library(LEA)
library(lfmm)
library(pedtools)
library(qvalue)
library(stats)
library(stringr)
library(tibble)
library(tidyr)

#### Set the data path ####
setwd("")

## reading in the imputed dataset if not already done
imputed <- read.lfmm("NP_HD_LD_maf05.lfmm_imputed.K3.lfmm")
bims <- fread("NP_HD_LD_maf05.bim")
IDs <- as.vector(bims$V2)
NP.SNPs <- as.data.frame(imputed)
colnames(NP.SNPs) <- IDs
rm(imputed)

## Read in the scaled, past environmental data for the tree locations.
bio.meta <- read.csv("Env_past_unscaled_trees.csv")
bio <- bio.meta[,c(5:9)] # dataframe without population or tree ID

# write out as env file 
write.env(bio, "GO_past_scaled_ordered.env")

# otherwise read the .env file 
env <- read.env("GO_past_scaled_ordered.env")

#################################
##### Run LEA, MULTIVARIATE #####
#################################

# imputed lfmm file
Y <- NP.SNPs
K = 3

# FDR threshold
fdr.output <- 0.01

# run LFMM2
mod.all <- LEA::lfmm2(input = Y, env = env, K = K,
                      effect.sizes = TRUE) # Return vector of effect sizes (B)

# Adjust p-values based on BOTH latent factors AND genomic inflation factor (genomic.control=TRUE).
lfmm.all <- lfmm2.test(object = mod.all, 
                       input = Y, 
                       env = env, 
                       genomic.control=TRUE,
                       full=TRUE) 

# pull out p-values
pvals <- data.frame(bims$V2, lfmm.all$pvalues, row.names=NULL)
colnames(pvals) <- c("snp", "pval")

# histogram of pvalues 
hist(as.numeric(pvals$pval), col="red", main="P-values (auto-calibrated by gif)")

# qqplot
qqplot(rexp(length(pvals$pval), rate=log(10)), -log10(as.numeric(pvals$pval)), 
       xlab="Expected quantile", pch=19, cex=.4)
abline(0,1)

# Manhattan plot
plot(-log10(pvals$pval), cex = .3, xlab = "Locus",  ylab = "-Log(P)", col = "blue")

# calculate qvalues
qv_lfmm2 <- qvalue::qvalue(pvals$pval, fdr.level=0.01)

# add q-value to output table
pvals$qval <- qv_lfmm2$qvalues

# data frame with the qvalues
# output <- data.frame(names, qv_lfmm2$qvalues)

# subset to the important ones
output.sub <- subset(pvals, pvals$qval < 0.01)

# write out
# write.csv(output.sub, "LFMM_K3_associated_SNPs_GO.csv",row.names = FALSE)

# SNP names
lfmmsnps <- output.sub$snp

# Compare with SNPs from paper 1 
cand1 <- read.csv("candidates_paper1.csv")
cand1snps <- cand1$snp

# visualize
comp <- list(original = cand1snps,
             new = lfmmsnps)

ggVennDiagram(comp)

# simple list of all associated SNPs for downstream GO analysis
cand.all <- union(comp$new, comp$original)
writeLines(cand.all, "candidate_SNPs_GO.txt")

# recover names of 45 additional SNPs (Table S2):
a <- setdiff(comp$new, comp$original)

# subset 
new.SNPs <- output.sub %>%
  filter(snp %in% a)
