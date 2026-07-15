setwd("C:/Users/z81277kj/Documents/CBM experimentation/Human-GEM/Work performed in R/PCA of FBA of GIMME, iMAT and INTEGRATE in 6 individual models/")

###############
#Load Libraries
###############

library(DESeq2)
library(ggplot2)

##################################
#Load flux data for GIMME and iMAT
##################################

GIMME_fluxes <- read.csv("../../GIMME_6_models_flux_distr.csv", header = TRUE)
GIMME_fluxes <- GIMME_fluxes[, -(8:12)]
colnames(GIMME_fluxes) <- c('Reaction', 'df_n3_rep1_GIMME', "df_n3_rep2_GIMME", "df_n3_rep3_GIMME",
                            "df_wt_rep1_GIMME", "df_wt_rep2_GIMME", "df_wt_rep3_GIMME")

IMAT_fluxes <- read.csv("../../l2fc_flux_distr_IMAT.csv", header = TRUE)
IMAT_fluxes <- IMAT_fluxes[, -(8:12)]
colnames(IMAT_fluxes) <- c('Reaction', "df_n3_rep1_IMAT", "df_n3_rep2_IMAT", "df_n3_rep3_IMAT",
                           "df_wt_rep1_IMAT", "df_wt_rep2_IMAT", "df_wt_rep3_IMAT")

Integrate_fluxes <- read.csv("../../l2fc_flux_distr_Integrate.csv", header = TRUE)
Integrate_fluxes <- Integrate_fluxes[, -(8:12)]
colnames(Integrate_fluxes) <- c('Reaction', "df_n3_rep1_INTEGRATE", "df_n3_rep2_INTEGRATE", "df_n3_rep3_INTEGRATE",
                                "df_wt_rep1_INTEGRATE", "df_wt_rep2_INTEGRATE", "df_wt_rep3_INTEGRATE")



###################################
##############GIMME################
###################################

GIMME_fluxes <- read.csv("../../GIMME_6_models_flux_distr.csv", header = TRUE)
GIMME_fluxes <- GIMME_fluxes[, -(8:12)]
colnames(GIMME_fluxes) <- c('Reaction', 'df_n3_rep1_GIMME', "df_n3_rep2_GIMME", "df_n3_rep3_GIMME",
                            "df_wt_rep1_GIMME", "df_wt_rep2_GIMME", "df_wt_rep3_GIMME")

rownames(GIMME_fluxes) <- GIMME_fluxes$Reaction
GIMME_fluxes$Reaction <- NULL

colnames(GIMME_fluxes) <- c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3",
                            "df_wt_rep1", "df_wt_rep2", "df_wt_rep3")

GIMME_fluxes$N3_mean <- rowMeans(GIMME_fluxes[, c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3")])
GIMME_fluxes$WT_mean <- rowMeans(GIMME_fluxes[, c("df_wt_rep1", "df_wt_rep2", "df_wt_rep3")])
GIMME_fluxes$FluxDifference <- GIMME_fluxes$N3_mean - GIMME_fluxes$WT_mean

N3_higher <- GIMME_fluxes[GIMME_fluxes$FluxDifference > 0,]
WT_higher <- GIMME_fluxes[GIMME_fluxes$FluxDifference < 0,]

N3_higher <- N3_higher[order(N3_higher$FluxDifference, decreasing = TRUE),]
WT_higher <- WT_higher[order(WT_higher$FluxDifference),]


colour_ss_mp <- read.csv("../../l2fc_flux_distr_GIMME.csv", header = TRUE)
colour_ss_mp <- colour_ss_mp[, -(2:10)] # keep for colour scheme of the heatmap

colnames(colour_ss_mp) <- c('Reaction', 'Subsystem', 'Major Pathways')
rownames(colour_ss_mp) <- colour_ss_mp$Reaction
colour_ss_mp$Reaction <- NULL

colour_ss_mp_n3 <- colour_ss_mp[rownames(N3_higher),]
colour_ss_mp_wt <- colour_ss_mp[rownames(WT_higher),]
N3_higher$MajorPathway <- colour_ss_mp_n3$'Major Pathways'
N3_higher$Subsystem <- colour_ss_mp_n3$Subsystem

WT_higher$MajorPathway <- colour_ss_mp_wt$'Major Pathways'
WT_higher$Subsystem <- colour_ss_mp_wt$Subsystem

top10_N3 <- N3_higher[
  1:10,
  c("N3_mean",
    "WT_mean",
    "FluxDifference",
    "Subsystem",
    "MajorPathway")
]

top10_WT <- WT_higher[
  1:10,
  c("N3_mean",
    "WT_mean",
    "FluxDifference",
    "Subsystem",
    "MajorPathway")
]
]
