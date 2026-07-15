###############
#Load Libraries
###############

library(DESeq2)
library(ggplot2)

setwd("C:/Users/z81277kj/Documents/CBM experimentation/Human-GEM/Work performed in R/Hierarchical clustering try/")

#########################
#Load flux data for GIMME
#########################

GIMME_fluxes <- read.csv("../../l2fc_flux_distr_GIMME.csv", header = TRUE)
colour_ss_mp <- read.csv("../../l2fc_flux_distr_GIMME.csv", header = TRUE)
colour_ss_mp <- colour_ss_mp[, -(2:10)] # keep for colour scheme of the heatmap
GIMME_fluxes <- GIMME_fluxes[, -(8:12)]
colnames(GIMME_fluxes) <- c('Reaction', 'N3_Rep1', "N3_Rep2", "N3_Rep3",
                            "WT_Rep1", "WT_Rep2", "WT_Rep3")
rownames(GIMME_fluxes) <- GIMME_fluxes$Reaction
GIMME_fluxes$Reaction <- NULL

###remove zeros (variance) across all reactions
sample_cols <- c("N3_Rep1", "N3_Rep2", "N3_Rep3", "WT_Rep1", "WT_Rep2","WT_Rep3")

GIMME_fluxes <- GIMME_fluxes[apply(GIMME_fluxes[,sample_cols], 1, var) > 0,]

#####create a matrix for the heatmap
library(ComplexHeatmap)
library(circlize)

mat <- as.matrix(GIMME_fluxes[,sample_cols])

dim(mat)

Heatmap(
  mat,
  name = "Flux using GIMME",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = FALSE
)

###introduced scaling
mat_scaled <- t(scale(t(mat)))


Heatmap(
  mat_scaled,
  name = "Z-score",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = FALSE
)


)

####add colour scheme
colnames(colour_ss_mp) <- c('Reaction', 'Subsystem', 'Major Pathways')
rownames(colour_ss_mp) <- colour_ss_mp$Reaction
colour_ss_mp$Reaction <- NULL

colour_ss_mp_filtered <- colour_ss_mp[rownames(GIMME_fluxes),]

##check that the rows is 1032

####assign each pathway to a colour

pathway_colours <- c(
  "Lipid Metabolism" = "#00BFC4",
  "Carbohydrate Metabolism" = "#D55E00",
  "Amino Acid Metabolism" = "#4DAF4A",
  "Energy Metabolism" = "#FF7F00",
  "Nucleotide Metabolism" = "#984EA3",
  "Metabolism of vitamins and cofactors" = "#A65628",
  "Glycan Metabolism" = "#F781BF",
  "Transport" = "#66C2A5",
  "External Exchange" = "#FFD92F",
  "Other" = "#999999"
)

row_ha <- rowAnnotation(Pathway = colour_ss_mp_filtered[["Major Pathways"]],
                        col = list(Pathway = pathway_colours))

Heatmap(
  mat_scaled,
  name = "Z-score",
  left_annotation = row_ha,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = FALSE
)

#####split heatmap by pathway
ht_GIMME <- Heatmap(
  mat_scaled,
  name = "Z-score",
  left_annotation = row_ha,
  row_split = colour_ss_mp_filtered[['Major Pathways']],
  row_title = NULL,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = FALSE
)

png("GIMME_clustermap.png",
    width = 1800,
    height = 2400,
    res = 300)
draw(ht)
dev.off()


############################
##########top20#############
############################

WT_mean <- rowMeans(GIMME_fluxes[, c("WT_Rep1","WT_Rep2","WT_Rep3")])
N3_mean <- rowMeans(GIMME_fluxes[, c("N3_Rep1","N3_Rep2","N3_Rep3")])

results <- data.frame(
  Pathway = colour_ss_mp_filtered[["Major Pathways"]],
  WT_mean = WT_mean,
  N3_mean = N3_mean,
  Difference = N3_mean - WT_mean
  
)

top20_up <- results[order(results$Difference, decreasing = TRUE),]
top20_up <- head(top20_up,20)

top20_down <- results[order(results$Difference),]
top20_down <- head(top20_down,20)


write.csv(top20_up,
          "GIMME_top20_up.csv",
          row.names = TRUE)

write.csv(top20_down,
          "GIMME_top20_down.csv",
          row.names = TRUE)
