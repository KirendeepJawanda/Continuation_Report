setwd("C:/Users/z81277kj/Documents/CBM experimentation/Human-GEM/Work performed in R/Initial PCA and Volcano of all RNASeq values/")

#####################
#Load Libraries
#####################

library(DESeq2)
library(ggplot2)

################
#Load raw count matrix
################

counts <- read.csv("RNAseq Raw Gene Counts_R.csv", header = TRUE)
sum(duplicated(counts))
counts_filtered <- counts[grepl("^ENSG", counts$Ensembl_ID),]
rownames(counts_filtered) <- counts_filtered$Ensembl_ID
counts_filtered$Ensembl_ID <- NULL
head(counts_filtered)

##############
#Load metadata
##############

metadata <- read.csv("RNASeq_metadata.csv", header = TRUE,row.names = 1)
metadata$Condition <- factor(metadata$Condition)
all(colnames(counts_filtered) == rownames(metadata))

########################
#Create DESeq2 dataset
########################

dds <- DESeqDataSetFromMatrix(
  countData = counts_filtered,
  colData = metadata,
  design = ~ Condition)

########################
#CPM normalisation
########################

library(edgeR)
counts_mat <- counts(dds) #extract raw counts
cpm_mat = cpm(counts_mat)

#keep genes with CPM > 1 in atleast 2 samples
keep <- rowSums(cpm_mat > 1) >= 2

#apply filter
dds <- dds[keep,]

#####################
#Run DESeq2
#####################

dds <- DESeq(dds)

########################################
#Variance Stabilising Transformation
########################################

vsd <- vst(dds, blind=TRUE)

###############
#PCA (manually)
###############

###################################DO NOT DO THIS##############################

mat <- assay(vsd)
mat_t <- t(mat)
pca <- prcomp(mat_t)
percent_var <- (pca$sdev^2) / sum(pca$sdev^2) * 100
pca_df <- as.data.frame(pca$x)
pca_df$Condition <- metadata$Condition
pca_df$Sample <- rownames(pca_df)

##################
#PCA plot
##################

#################################DO THIS!!!!!!!!!!!!!!!!!##########################


#plot pca
colnames(vsd) <- c('N3_High1','N3_High2', 'N3_High3', 'WT_High1','WT_High2', 'WT_High3')
pca_plot_df <- plotPCA(vsd, intgroup="Condition",returnData = TRUE)

library(ggplot2)
library(ggrepel)

pca_plot <- ggplot(pca_plot_df, aes(PC1, PC2, color = Condition)) +
  geom_point(size = 3, alpha = 0.9)+
  geom_text_repel(aes(label = name), size = 3, point.padding = 5)+
  theme_minimal(base_size = 14)+
  labs(
    title = "PCA of RNA-seq Samples after CPM normalisation (VST)",
    x = paste0("PC1: ", round((attributes(pca_plot_df)$percentVar[1])*100), "% variance"),
    y = paste0("PC2: ", round((attributes(pca_plot_df)$percentVar[2])*100), "% variance")
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.background = element_rect(fill = "white")
  )
print(pca_plot)

#save pca plot
ggsave(
  "PCA_plot_cpm_normalisation.png",
  plot = pca_plot,
  width = 6,
  height = 6,
  dpi= 300,
  bg = "white"
)

########################
#Save PCA plot as png/df
########################

ggsave(
  "PCA_plot.png",
  plot = pca_plot,
  width = 6,
  height = 6,
  dpi= 300,
  bg = "white"
)

ggsave(
  "PCA_plot.pdf",
  plot = pca_plot,
  width = 6,
  height = 6,
  bg = "white"
)

##################
#Volcano plots
##################

#####################
#Run DESeq2
#####################

dds <- DESeq(dds)

#extract results from dds
res <- results(dds)

#convert to dataframe and add gene names
res_df <- as.data.frame(res)
#res_df <- rownames(res_df)

#removes any values where padj is NA
res_df <- res_df[!is.na(res_df$padj),]

#add a column for significance and work out 
#which ones are significant or not significant

res_df$significance <- "Not significant"
res_df$significance[res_df$padj < 0.05 &
                      res_df$log2FoldChange > 1] <- "Upregulated"
res_df$significance[res_df$padj < 0.05 &
                      res_df$log2FoldChange < -1] <- "Downregulated"

#make the volcano plot
volcano_plot <- ggplot(res_df, aes(x = log2FoldChange,
                                   y= -log10(padj),
                                   color = significance))+
  geom_point(alpha = 0.6, size = 1.5)+
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c(
    "Upregulated" = "blue",
    "Downregulated" = "red",
    "Not significant" = "grey"
  ))+
  labs(
    title = "Volcano plot of all genes (WT vs Notch3)",
    x = "Log2 Fold Change",
    y = "-log10 adjusted p-value",
    colour = "Gene category"
  )+
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.background = element_rect(fill = "white")
  )+
  xlim(min(res_df$log2FoldChange) - 0.5,
       max(res_df$log2FoldChange) + 0.5
  )
volcano_plot <- volcano_plot +
  coord_cartesian(ylim = c(0,175))
  
print(volcano_plot)

#nice table to show differences
table(res_df$significance)

ggsave(
  filename = "Volcano_plot_all_genes.png",
  plot = volcano_plot,
  width = 6,
  height = 6, 
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = "Volcano_plot_all_genes.pdf",
  plot = volcano_plot,
  width = 6,
  height = 6,
  bg = "white"
)


#################################################
#####################GSEA########################
#################################################

library("BiocManager")

BiocManager::install(c(
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot"
))
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

res_gsea <- as.data.frame(res)
