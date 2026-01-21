###########################################
##### Figures: Genomic offset outputs #####
###########################################

## Codes for creating the graphs in the paper

library(cowplot)
library(dplyr)
library(ggpmisc)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)
library(stringr)
library(terra)
library(tidyr)

setwd("")

##### Graphing elements #####
# ssp-time period labels for facet plots
st.labs <- as_labeller(c('4170.126'="2041-2070 + SSP 126", 
                         '4170.370'="2041-2070 + SSP 370", 
                         '4170.585'="2041-2070 + SSP 585",
                         '7100.126'="2071-2100 + SSP 126", 
                         '7100.370'="2071-2100 + SSP 370", 
                         '7100.585'="2071-2100 + SSP 585")
)

# for setting factor levels
pop.order <- c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14",
               "15", "16", "17", "18", "19", "20") 
el.order <- c("unpaired", "low", "middle", "high")
site.order <- c("Epulaufquen", "San Martín dl Andes",
                "Cerro Otto", "La Hoya", "Trevelin",
                "Lago Guacho", "José de San Martín",
                "El Triana", "El Chaltén", "El Calafate",
                "Ushuaia")

# One Color Per site (Unique)
ocpu <- c("#FF6E3A", "#787878", "#006d73",  "#FFAC3B", "#FF5AAF",
          "#00306F",  "#FFDC3D", "#A700FC", "#48d7ff",  "#FFCCFE", "#58f4ab")

# elevation-based shapes (scatter plots)
elev.shapes <- c("high"=17, "middle"= 18, "low"=15, "ungrouped"=8)
elev.color <- c("high" = "#FF5AAF", middle = "grey" , "low" = "blue", "ungrouped" = "grey")
elev.shapes.all <- c(8,17,0,17,0,8,17,18,0,17,0,8,17,0,17,0,17,0,17,0)

#### Reading in data ###########################################################################################################################################
## Genetic Gap
# trees
genetic_gap_long <- read.csv("GeneticGap_trees_unscaled_long.csv", colClasses = c("yr.ssp"='character')) %>%
  rename(gg.value=value) # rename a column

# full range
genetic_gap_range <- read.csv("GG_range_unscaled_candidates_cxy.csv", check.names = FALSE)

## Gradient Forest ##
# trees
gradient_forest_long <- read.csv("GF_trees_unscaled_candidate_long.csv", colClasses = c("yr.ssp"='character')) %>%
  rename(gf.value=value) # rename a column

# full range
gradient_forest_range <- read.csv("GradientForest_range_unscaled_candidates_long.csv", colClasses = c("yr.ssp"='character'))

## combined dataframe for the two methods (trees)
gg.gf <- left_join(genetic_gap_long, gradient_forest_long)

## create a summary that groups values by climate scenario and creates a mean value per sampling site, for both GF and GG methods
gg.gf.means <- gg.gf %>%
  group_by(pop, yr.ssp) %>%
  summarise(mean_gf = mean(gf.value, na.rm = TRUE), mean_gg = mean(gg.value, na.rm = TRUE))

NP.site.meta <- read.csv("./Inputs/NP_sites_geog.csv") %>% # average geographic data per population
  rename(pop=site.num)
gg.gf.means.meta <- left_join(gg.gf.means, NP.site.meta) # join
gg.gf.means.meta$Site.area <- factor(gg.gf.means.meta$Site.area, levels=site.order)

## Note: elevation information was extracted from a proprietary DEM file. I provide already-extracted data in the following files.
gforest_elev <- read.csv("GradientForest_range_unscaled_candidates_elev.csv", check.names=FALSE)
gforest_elev_long <- read.csv("GradientForest_range_unscaled_candidates_long_elev.csv", colClasses = c(
  yr.ssp = "character"))
GG_elev_long<- read.csv("GeneticGap_range_unscaled_candidates_long_elev.csv", colClasses = c(
  yr.ssp = "character"))

##### Plots: in-text ##############################################################################################################################
## Figure 1: Single graph of mid-century, 3-7.0 SSP
ggplot(data=subset(gg.gf.means.meta, gg.gf.means.meta$yr.ssp %in% c("4170.370")), 
       aes(x=latitude, y=mean_gf, shape=El.class, color=El.class))+
  geom_smooth(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high" & gg.gf.means.meta$yr.ssp %in% c("4170.370")), method=lm, se=FALSE)+ 
  stat_poly_eq(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high" & gg.gf.means.meta$yr.ssp %in% c("4170.370")), method=lm, use_label(c("R2", "p")),
               label.y = "top", label.x = "right") + # to show the R2 and p-values
  geom_point(size=3)+
  scale_shape_manual(values=elev.shapes, name="Elevation Class")+
  scale_color_manual(values=elev.color, name="Elevation Class")+ # toggle for greyscale
  scale_x_reverse()+
  ylim(0, 0.018)+
  theme_bw()+
  labs(x="Site latitude (°)", y="Gradient Forest Genomic Offset")+
  theme(legend.position="bottom", legend.box="vertical")+
  guides(color=guide_legend(nrow=3, byrow=TRUE)) # control lines in legend

ggsave("./Figures/Fig1.pdf", 
       width=5, height=4, dpi=300, units=c("in"))

## Figure 2: One scenario of latitude x Gradient Forest value, and color is elevation. ###############################################
ggplot(GF_out_elev, aes(x=y, color=elev, y=`4170.370`))+
  geom_point(size=0.4)+
  scale_color_viridis_b(begin = 1, end=0, option="mako", name="elevation \n (m a.s.l.)")+
  stat_poly_line(color="white", se=FALSE, linewidth=2)+
  stat_poly_line(color="black", se=FALSE, linewidth=1)+
  stat_poly_eq(use_label(c("R2", "p")), label.y="top", label.x="right") + # to show the R2 and p-values
  scale_x_reverse()+
  theme_bw()+
  theme(text = element_text(size = 14))+
  labs(x="Latitude (°)", y="Gradient Forest Genomic Offset", title="2041-2070, SSP 3-7.0")
ggsave("./Figures/Fig2.pdf", width=6, height=5, dpi=300, units=c("in"))

## Note: Figure 3 was made with QGIS

## Supplemental figures ##############################################################################################################

## Figure S4: only plots lines based on p-values
ggplot(gg.gf.means.meta, aes(x=latitude, y=mean_gf, shape=El.class, color=El.class))+
  geom_smooth(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high" & gg.gf.means.meta$yr.ssp %in% c("4170.585", "4170.126", "4170.370", "7100.585")), method=lm, se=FALSE)+ # only plot high lines (no low ones significant)
  geom_smooth(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high" & gg.gf.means.meta$yr.ssp %in% c("7100.126", "7100.370")), method=lm, se=FALSE, linetype="dashed", size=0.5)+
  stat_poly_eq(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high"), method=lm, use_label(c("R2", "p")),
               label.y = "top", label.x = "right") + # to show the R2 and p-values
  geom_point(size=3)+
  scale_shape_manual(values=elev.shapes, name="Elevation Class")+
  scale_color_manual(values=elev.color, name="Elevation Class")+ # toggle for greyscale
  scale_x_reverse()+
  ylim(0, 0.018)+
  theme_bw()+
  labs(x="Site latitude (°)", y="Gradient Forest Genomic Offset", title="Gradient Forest")+
  theme(legend.position="bottom", legend.box="vertical")+
  guides(color=guide_legend(nrow=3, byrow=TRUE))+ # control lines in legend
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller=st.labs)

ggsave("./Figures/Fig_S4.png", 
       width=8, height=9, dpi=300, units=c("in"))

## Figure S5 with chosen lines:
ggplot(gg.gf.means.meta, aes(x=latitude, y=mean_gg, shape=El.class, color=El.class))+
  geom_smooth(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high" & gg.gf.means.meta$yr.ssp %in% c("4170.585", "7100.370")), method=lm, se=FALSE, linetype="dashed", size=0.5)+
  stat_poly_eq(data=subset(gg.gf.means.meta, gg.gf.means.meta$El.class == "high" & gg.gf.means.meta$yr.ssp %in% c("4170.585", "7100.370")), method=lm, use_label(c("R2", "p")),
               label.y = "top", label.x = "right") + # to show the R2 and p-values
  geom_point(size=3)+
  scale_shape_manual(values=elev.shapes, name="Elevation Class")+
  scale_color_manual(values=elev.color, name="Elevation Class")+ # toggle for greyscale
  scale_x_reverse()+
  # ylim(0, 0.018)+
  theme_bw()+
  labs(x="Site latitude (°)", y="LFMM Genomic Offset", title = "LFMM")+
  theme(legend.position="bottom", legend.box="vertical")+
  guides(color=guide_legend(nrow=3, byrow=TRUE))+ # control lines in legend
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller=st.labs)
ggsave("./Figures/Fig_S5.png", 
       width=8, height=9, dpi=300, units=c("in"))

## Figure S6: Gradient Forest, ungrouped by local elevation class
ggplot(gg.gf.means.meta, aes(x=latitude, y=mean_gf))+
  # stat_poly_line(color="black", se=FALSE, linewidth=1)+ # turn the next two lines on to see all relationships
  # stat_poly_eq(use_label(c("R2", "p")), label.y="top", label.x="right")+
  geom_smooth(data=subset(gg.gf.means.meta, gg.gf.means.meta$yr.ssp %in% c("7100.585")), method=lm, se=FALSE, color="black")+ # p-value =< 0.05
  geom_smooth(data=subset(gg.gf.means.meta, gg.gf.means.meta$yr.ssp %in% c("7100.126")), method=lm, se=FALSE, linetype="dashed", color="black", size=0.5)+ # p-value =< 0.1
  stat_poly_eq(data=subset(gg.gf.means.meta, gg.gf.means.meta$yr.ssp %in% c("7100.585", "7100.126")), method=lm, use_label(c("R2", "p")),
               label.y = "top", label.x = "right") + # to show the R2 and p-values
  geom_point(aes(shape= El.class, color=Site.area), size=3)+
  scale_shape_manual(values=elev.shapes, name="Elevation Class")+
  scale_color_manual(values=ocpu, name="Site area")+ # toggle for greyscale
  scale_x_reverse()+
  # ylim(0, 0.018)+
  theme_bw()+
  labs(x="Site latitude (°)", y="Gradient Forest Genomic Offset", title="Gradient Forest")+
  theme(legend.position="bottom", legend.box="vertical")+
  guides(color=guide_legend(nrow=3, byrow=TRUE))+ # control lines in legend
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller=st.labs)
ggsave("./Figures/Fig_S6.png", 
       width=8, height=9, dpi=300, units=c("in"))

## Figure S7 - All 6 scenarios for latitude x Gradient Forest (color=elevation) ##
GF_out_elev_long <- filter(gforest_elev_long, elev > 0) # remove sub-0 and erroneous 0 elevations
ggplot(GF_out_elev_long, aes(x=y, y=value))+
  geom_point(size=0.1, aes(color=elev))+
  scale_color_viridis_b(begin = 1, end=0, option="mako", name="Elevation")+
  stat_poly_line(color="white", se=FALSE, linewidth=2)+
  stat_poly_line(color="black", se=FALSE, linewidth=1)+
  stat_poly_eq(use_label(c("R2", "p")), label.y="top", label.x="right") + # to show the R2 and p-values
  scale_x_reverse()+
  theme_bw()+
  labs(x="Latitude (°)", y="Gradient Forest Genomic Offset", title= "Gradient Forest")+
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller = st.labs)

ggsave("./Figures/FigS7_GradientForest_range_lat_GO.png", 
       width=8, height=10, dpi=300, units=c("in"))

## Figure S8: Genetic Gap x latitude (color=elevation) for all 6 scenarios
ggplot(GG_elev_long, aes(x=y, y=value))+
  geom_point(size=0.1, aes(color=elev))+
  scale_color_viridis_b(begin = 1, end=0, option="rocket", name="Elevation")+
  stat_poly_line(color="white", se=FALSE, linewidth=2)+
  stat_poly_line(color="black", se=FALSE, linewidth=1)+
  stat_poly_eq(use_label(c("R2", "p")), label.y="top", label.x="right") + # to show the R2 and p-values
  scale_x_reverse()+
  theme_bw()+
  labs(x="Latitude (°)", y="LFMM Genomic Offset", title = "LFMM")+
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller = st.labs)

ggsave("./Figures/FigS8_GeneticGap_range_lat_GO.png",
       width=8, height=10, dpi=300, units=c("in"))


## Figure S9: latitude x elevation (color = Gradient Forest value)
ggplot(GF_out_elev_long, aes(x=y, color=value, y=elev))+
  geom_point(size=0.2)+
  scale_color_viridis_b(begin = 0.95, end=0, option="inferno", 
                        n.breaks=8, breaks=c(0.005, 0.010, 0.015, 0.020, 0.025, 0.030, 0.035), 
                        name="GradientForest \n genomic offset")+
  scale_x_reverse()+
  theme_bw()+
  labs(x="Latitude (°)", y="Elevation (m a.s.l.)", title = "Gradient Forest")+
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller = st.labs)

ggsave("./Figures/FigS9_GradientForest_range_lat_elev.png", 
       width=8, height=10, dpi=300, units=c("in"))

## Figure S10: elevation x latitude (color= Genetic Gap) for all 6 scenarios
ggplot(GG_elev_long, aes(x=y, color=value, y=elev))+
  geom_point(size=0.2)+
  scale_color_viridis_b(begin = 1, end=0, option="viridis", 
                        n.breaks=8, breaks=c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45),
                        name="Genetic Gap \n genomic offset")+
  scale_x_reverse()+
  theme_bw()+
  labs(x="Latitude (°)", y="Elevation (m a.s.l.)", title = "Genetic Gap")+
  facet_wrap(~yr.ssp, ncol=2, dir="v", labeller = st.labs)

ggsave("./Figures/FigS10_GeneticGap_range_lat_elev.png",
       width=8, height=10, dpi=300, units=c("in"))

## Figures S11-S13 made with QGIS