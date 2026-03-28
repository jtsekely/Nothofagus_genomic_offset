# *Nothofagus pumilio* genomic offset analysis

This is the pipeline used to run the genomic offset analysis for the tree species *Nothofagus pumilio*: Sekely, J., P.Marchelli, M. V.Arana, et al. 2026. “A Mosaic of Future Maladaptation Predicted for the Widespread Tree Nothofagus pumilio.” Evolutionary Applications19, no. 3: e70227. https://doi.org/10.1111/eva.70227. Please cite this paper if you use these materials.


Four scripts are provided:

- 01: Extract climate data from CHELSA files and create ensemble means
- 02: Run LFMM2 genotype-environment association analysis to identify potential candidate SNPs
- 03: Run genomic offset (LFMM's genetic gap and Gradient Forest). 
- 04: Create figures

Some input files are also provided, intended to recreate this analysis or for learning purposes. 

- Environment folder: Already-extracted data from the CHELSA files and created Ensemble means
- Genetic folder: .bim and imputed .lfmm file, and the list of candiate SNPs from the first paper
- Geographic folder: metadata for sampled trees
- SD_Argentina: Species distribution map for Argentina forests only in WGS84 (shapefile)
- GO_results_with_elev.zip: Outputs from the offset analyses, including extracted elevation data

Raw data for this study was initially published with the first paper in the project: https://doi.org/10.1002/ppp3.10504 
and raw data is available here: https://doi.org/10.5281/zenodo.7930351 

All code is run in R. No new functions were created, and in some cases you will need to source code chunks from other 
authors' Githubs (sources are provided)


