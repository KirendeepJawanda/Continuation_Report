setwd("C:/Users/z81277kj/Documents/CBM experimentation/Human-GEM/Work performed in R/PCA of FBA of GIMME, iMAT and INTEGRATE in 6 individual models/")

###############
#Load Libraries
###############

library(DESeq2)
library(ggplot2)

##################################
#Load flux data for GIMME and iMAT
##################################

GIMME_fluxes <- read.csv("../../l2fc_flux_distr_GIMME.csv", header = TRUE)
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

fluxes = merge(GIMME_fluxes, IMAT_fluxes, by = "Reaction", sort = FALSE)
fluxes = merge(fluxes, Integrate_fluxes, by = "Reaction", sort = FALSE)
rownames(fluxes) <- fluxes$Reaction
fluxes$Reaction <- NULL

class(fluxes)

##############
#Load metadata
##############

metadata <- read.csv("Flux_distr_metadata.csv", header = TRUE, row.names = 1)
metadata$Condition <- factor(metadata$Condition)
metadata$Algorithm <- factor(metadata$Algorithm)
all(colnames(fluxes) == rownames(metadata))

##transpose so that reactions are columns
fluxes_t <- t(fluxes)

#convert to a dataframe
fluxes_t <- as.data.frame(fluxes_t)

#sanity check, it is now true
all(rownames(fluxes_t) == rownames(metadata))

########################
#Run base R PCA
########################

###check everything is in order
str(fluxes_t)
str(metadata)

###run PCA
pca <- prcomp(fluxes_t, center = TRUE, scale. = TRUE)

#error because of 0s. 

zero_var <- apply(fluxes_t, 2, sd, na.rm = TRUE) == 0
sum(zero_var) #7312 zeros-variance columns

##remove zeros
fluxes_t_filt <- fluxes_t[, !zero_var]

#re-run pca
pca <- prcomp(fluxes_t_filt, center = TRUE, scale. = TRUE)

###double check that the rownames are the same after filtering table
all(rownames(fluxes_t_filt) == rownames(metadata))

#obtain pca scores
pca_df <- as.data.frame(pca$x)

#add metadata for plot
pca_df$Algorithm <- metadata$Algorithm
pca_df$Condition <- metadata$Condition
pca_df$Replicate <- metadata$Replicate

summary(pca)

var <- (pca$sdev^2)/sum(pca$sdev^2)
percentVar <- round(var * 100,1)

pca_plot <- ggplot(pca_df, aes(
  x = PC1, 
  y = PC2,
  colour = Algorithm,
  shape = Condition
)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "PCA of Flux Distribution in different algorithms",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  )+
  theme(
    plot.title = element_text(hjust = 0.5)
  )

ggsave(
  "PCA_plot_fluxdistr_GIMMEvsIMATvsINTEGRATE.png",
  plot = pca_plot,
  width = 6,
  height = 6,
  dpi= 300,
  bg = "white"
)

###################################
##############GIMME################
###################################

rownames(GIMME_fluxes) <- GIMME_fluxes$Reaction
GIMME_fluxes$Reaction <- NULL

metadata <- read.csv("Flux_distr_metadata_GIMME.csv", header = TRUE, row.names = 1)
metadata$Condition <- factor(metadata$Condition)
colnames(GIMME_fluxes) <- c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3",
                          "df_wt_rep1", "df_wt_rep2", "df_wt_rep3")

#GIMME_flux_t <- t(GIMME_flux)
all(colnames(GIMME_fluxes) == rownames(metadata))

zero_var <- apply(GIMME_fluxes, 1, sd, na.rm = TRUE) == 0
sum(zero_var) #11939 zeros-variance columns

##remove zeros
GIMME_t_filt <- GIMME_fluxes[!zero_var,]

#re-run pca
pca <- prcomp(t(GIMME_t_filt), center = TRUE, scale. = TRUE)

#get variance

var <- (pca$sdev^2) / sum(pca$sdev^2)
percentVar <- round(var * 100, 1)

#prep dataframe 
pca_GIMME <- as.data.frame(pca$x)
pca_GIMME$Name <- rownames(pca_GIMME)
pca_GIMME$Condition <- metadata[colnames(GIMME_t_filt), "Condition"]

library(ggrepel)
pca_plot_GIMME <- ggplot(pca_GIMME, aes(
  x = PC1, 
  y = PC2,
  colour = Condition,
)) +
  geom_point(size = 3,alpha=0.9) +
  geom_text_repel(aes(label = Name), size = 3, point.padding = 5)+
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA of Flux Distribution in GIMME",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  )+
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.background = element_rect(fill = "white")
  )


print(pca_plot_GIMME)

ggsave(
  "PCA_plot_GIMME_fd.png",
  plot = pca_plot_GIMME,
  width = 6,
  height = 6,
  dpi= 300,
  bg = "white"
)

###################################
###############IMAT################
###################################

rownames(IMAT_fluxes) <- IMAT_fluxes$Reaction
IMAT_fluxes$Reaction <- NULL

metadata <- read.csv("Flux_distr_metadata_IMAT.csv", 
                     header = TRUE, row.names = 1)
metadata$Condition <- factor(metadata$Condition)
colnames(IMAT_fluxes) <- c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3",
                         "df_wt_rep1", "df_wt_rep2", "df_wt_rep3")

all(colnames(IMAT_fluxes) == rownames(metadata))

zero_var <- apply(IMAT_fluxes, 1, sd, na.rm = TRUE) == 0
sum(zero_var) #  9067

IMAT_t_filt <- IMAT_fluxes[!zero_var,]

#####run pca
pca <- prcomp(t(IMAT_t_filt), center = TRUE, scale. = TRUE)

###get variance
var <- (pca$sdev^2)/sum(pca$sdev^2)
percentVar <- round(var * 100,1)

#must be in a df
pca_IMAT <- as.data.frame(pca$x)
pca_IMAT$Name <- rownames(pca_IMAT)

#need to add condition into the dataframe to separate in PCA
pca_IMAT$Condition <- metadata[colnames(IMAT_t_filt), "Condition"]

library(ggrepel)
pca_plot_IMAT <- ggplot(pca_IMAT, aes(
  x = PC1, 
  y = PC2,
  colour = Condition,
)) +
  geom_point(size = 3, alpha=0.9) +
  geom_text_repel(aes(label = Name), size = 3, point.padding = 5)+
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA of Flux Distribution in iMAT",
    x = paste0("PC1:",percentVar[1], "% variance"),
    y = paste0("PC2:", percentVar[2], "% variance")
  )+
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.background = element_rect(fill = "white")
  )
print(pca_plot_IMAT)

ggsave(
  "PCA_plot_IMAT_fd.png",
  plot = pca_plot_IMAT,
  width = 6,
  height = 6,
  dpi= 300,
  bg = "white"
)

###################################
############INTEGRATE##############
###################################

rownames(Integrate_fluxes) <- Integrate_fluxes$Reaction
Integrate_fluxes$Reaction <- NULL

metadata <- read.csv("Flux_distr_metadata_INTEGRATE.csv", 
                     header = TRUE, row.names = 1)
metadata$Condition <- factor(metadata$Condition)
colnames(Integrate_fluxes) <- c("df_n3_rep1", "df_n3_rep2", "df_n3_rep3",
                           "df_wt_rep1", "df_wt_rep2", "df_wt_rep3")

all(colnames(Integrate_fluxes) == rownames(metadata))

zero_var <- apply(Integrate_fluxes, 1, sd, na.rm = TRUE) == 0
sum(zero_var) #  10760

Integrate_t_filt <- Integrate_fluxes[!zero_var,]

#####run pca
pca <- prcomp(t(Integrate_t_filt), center = TRUE, scale. = TRUE)

###get variance
var <- (pca$sdev^2)/sum(pca$sdev^2)
percentVar <- round(var * 100,1)

#must be in a df
pca_Integrate <- as.data.frame(pca$x)
pca_Integrate$Name <- rownames(pca_Integrate)

#need to add condition into the dataframe to separate in PCA
pca_Integrate$Condition <- metadata[colnames(Integrate_t_filt), "Condition"]

library(ggrepel)
pca_plot_Integrate <- ggplot(pca_Integrate, aes(
  x = PC1, 
  y = PC2,
  colour = Condition,
)) +
  geom_point(size = 3, alpha=0.9) +
  geom_text_repel(aes(label = Name), size = 3, point.padding = 5)+
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA of Flux Distribution in Integrate",
    x = paste0("PC1:",percentVar[1], "% variance"),
    y = paste0("PC2:", percentVar[2], "% variance")
  )+
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.background = element_rect(fill = "white")
  )
print(pca_plot_Integrate)

ggsave(
  "PCA_plot_Integrate_fd.png",
  plot = pca_plot_Integrate,
  width = 6,
  height = 6,
  dpi= 300,
  bg = "white"
)


