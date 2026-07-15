setwd("C:/Users/z81277kj/Documents/CBM experimentation/Human-GEM/Work performed in R/PCA of FBA of GIMME, iMAT and INTEGRATE in 6 individual models/")

###############
#Load Libraries
###############

library(DESeq2)
library(ggplot2)

##################################
#Load flux data for Integrate
##################################


INTEGRATE_wt <- read.csv("../../Integrate_flux_distr_WT.csv", header = TRUE)
INTEGRATE_n3 <- read.csv("../../Integrate_flux_distr_N3.csv", header = TRUE)
INTEGRATE_fluxes <- merge(INTEGRATE_wt, INTEGRATE_n3)
colnames(INTEGRATE_fluxes) <- c('Reaction', "df_n3_rep1_INTEGRATE", "df_n3_rep2_INTEGRATE", "df_n3_rep3_INTEGRATE",
                                "df_wt_rep1_INTEGRATE", "df_wt_rep2_INTEGRATE", "df_wt_rep3_INTEGRATE")



###################################
############Integrate##############
###################################


rownames(INTEGRATE_fluxes) <- INTEGRATE_fluxes$Reaction
INTEGRATE_fluxes$Reaction <- NULL

colnames(INTEGRATE_fluxes) <- c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3",
                           "df_wt_rep1", "df_wt_rep2", "df_wt_rep3")

INTEGRATE_fluxes$N3_mean <- rowMeans(INTEGRATE_fluxes[, c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3")])
INTEGRATE_fluxes$WT_mean <- rowMeans(INTEGRATE_fluxes[, c("df_wt_rep1", "df_wt_rep2", "df_wt_rep3")])
INTEGRATE_fluxes$FluxDifference <- INTEGRATE_fluxes$N3_mean - INTEGRATE_fluxes$WT_mean

N3_higher <- INTEGRATE_fluxes[INTEGRATE_fluxes$FluxDifference > 0,]
WT_higher <- INTEGRATE_fluxes[INTEGRATE_fluxes$FluxDifference < 0,]


N3_higher <- N3_higher[order(N3_higher$FluxDifference, decreasing = TRUE),]
WT_higher <- WT_higher[order(WT_higher$FluxDifference),]


colour_ss_mp <- read.csv("../../l2fc_flux_distr_IMAT.csv", header = TRUE)
colour_ss_mp <- colour_ss_mp[, -(2:10)] # keep for colour scheme of the heatmap

colnames(colour_ss_mp) <- c('Reaction', 'Subsystem', 'Major Pathways')
rownames(colour_ss_mp) <- colour_ss_mp$Reaction
colour_ss_mp$Reaction <- NULL

colour_ss_mp_n3 <- colour_ss_mp[rownames(N3_higher),]
colour_ss_mp_wt <- colour_ss_mp[rownames(WT_higher),]
N3_higher$MajorPathway <- colour_ss_mp_n3$'Major Pathways'
N3_higher$Subsystem <- colour_ss_mp_n3$Subsystem
N3_higher <- N3_higher[N3_higher$MajorPathway != "Transport",]

WT_higher$MajorPathway <- colour_ss_mp_wt$'Major Pathways'
WT_higher$Subsystem <- colour_ss_mp_wt$Subsystem
WT_higher <- WT_higher[WT_higher$MajorPathway != "Transport",]

top10_N3_integrate <- N3_higher[
  1:10,
  c("N3_mean",
    "WT_mean",
    "FluxDifference",
    "Subsystem",
    "MajorPathway")
]

top10_WT_integrate <- WT_higher[
  1:10,
  c("N3_mean",
    "WT_mean",
    "FluxDifference",
    "Subsystem",
    "MajorPathway")
]