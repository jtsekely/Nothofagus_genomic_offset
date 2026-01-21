# *Nothofagus pumilio* genomic offset analysis

This is the pipeline used to run the genomic offset analysis for the tree species *Nothofagus pumilio*.

Four scripts are provided:

- 01: Extract climate data from CHELSA files and create ensemble means
- 02: Run LFMM2 genotype-environment association analysis to identify potential candidate SNPs
- 03: Run genomic offset (LFMM's genetic gap and Gradient Forest). 
- 04: Create figures

All code is run in R. No new functions were created, and in some cases you will need to source code chunks from other 
authors' Githubs (sources are provided)

Input datasets are also provided, intended to recreate the analysis or learn how the pipeline works. Raw data 
for this study was initially published with the first paper in the project: https://doi.org/10.1002/ppp3.10504 
and raw data is uploaded here: https://doi.org/10.5281/zenodo.7930351 
