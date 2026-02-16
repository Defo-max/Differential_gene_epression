library(SummarizedExperiment)
library(ggplot2)
library(DESeq2)
library(tidyverse)
library(pheatmap)
library(readxl)
library(plotly)
library(sva)

############### Data input on cell free RNA gene counts from featureCounts ##############
setwd("C:/Users/Joel/OneDrive - University of Cape Town/Desktop/code_rna_seq/")
count_data <- read.delim("output.txt")
metadata <- read_excel("clinical_data.xls", col_types = c("text", "text", "text", "text", "numeric",  "numeric", "text", "text"))
#metadata <- read.delim("clin.txt")

rownames(metadata) <- metadata$Sample
metadata <- metadata[colnames(count_data), ]
metadata <- metadata[rowSums(is.na(metadata)) != ncol(metadata), ]


count_data <- count_data %>% remove_rownames %>% column_to_rownames(var="GeneId")
metadata <- metadata %>% remove_rownames %>% column_to_rownames(var="Sample")
all(colnames(count_data) %in% rownames(metadata))
all(colnames(count_data) == rownames(metadata))

metadata$anot = NA
metadata$liab = NA
for (i in 1:nrow(metadata)) {
  metadata$anot[i] = paste0(row.names(metadata[i,]),":",metadata$AGE[i]," yrs")
  metadata$liab[i] = paste0(row.names(metadata[i,]),"/",metadata$Liability_Classing[i])
}

################## Batch correction using sva ############################

batch = metadata$BATCH
effect = metadata$CRC_status
adjusted_count <- sva::ComBat_seq(counts = as.matrix(count_data), batch = batch, group=effect)
adjusted_count <- as.data.frame(adjusted_count)

############# set up DEseq objects for each group ##########################

dds_con <- DESeq2::DESeqDataSetFromMatrix(countData = adjusted_count, colData = metadata, design = ~CRC_status)

# filter any counts less than 10 (it depends....)
keep <- rowSums(counts(dds_con)>= 10) >= 10
dds_con <- dds_con[keep,]

################### Variance stabilization ###############################
#rld_con <- DESeq2::vst(dds_con, blind = FALSE)
rld_con <- DESeq2::varianceStabilizingTransformation(dds_con, blind = F)
rld_con_mat <- assay(rld_con)
rld_con_mat <- scale(rld_con_mat)
pca <- prcomp(t(rld_con_mat), center = T, scale. = F)



############## hierarchical clustering heatmap for sample similarities #########
rld_con_mat <- assay(rld_con)
rld_cor <- cor(rld_con_mat)
head(rld_cor)

annotation_col <- data.frame( CRC_status = metadata$CRC_status) # Make sure row names match the column names of your correlation matrix 
rownames(annotation_col) <- colnames(rld_cor)
ann_colors <- list(CRC_status = c(Control = "skyblue", Affected = "salmon"))

pheatmap(rld_cor, annotation_col = annotation_col, annotation_colors = ann_colors, show_colnames = FALSE, show_rownames = FALSE)

df_out <- as.data.frame(pca$x)
df_out$group <- metadata[,1]
df_out$liab <- metadata$anot
custom_colors <- c("Control" = "green", "Affected" = "red")

# compute variance explained and plot 2D PCA ############
percentvar <- round(pca$sdev^2 / sum((pca$sdev)^2)*100, 2)
p <- ggplot(df_out, aes(x = PC1, y = PC2, color = group))
p <- p + geom_point() + theme() + geom_text(aes(label = rownames(df_out)), vjust = 1, size = 3, show.legend = FALSE) + scale_color_manual(values = custom_colors) +  xlab(paste0("PC1: ",percentvar[1],"% variance")) + ylab(paste0("PC2: ",percentvar[2],"% variance")) + ggtitle("2D PCA of the Mbali's Sample")
print(p) #### plot PCA with all genes
DESeq2::plotPCA(rld_con, intgroup = "CRC_status")
# Create a 3D PCA plot with plotly ##########
p3d <- plotly::plot_ly(df_out, x = ~PC1, y = ~PC2, z = ~PC3, color = ~group, mode = "markers", marker = list(size = 5), colors = c("red", "green", "gold"),  text = metadata$liab , size = 5) # text = metadata$liab
p3d <- p3d %>% plotly::add_markers()
p3d <- p3d %>% plotly::add_text(textfont = list(family = "sans serif",size = 14), textposition = "top right", showlegend = F)
p3d <- p3d %>% plotly::layout(
  title = "3D SCATTERPLOT PCA", 
  scene = list(
    xaxis = list(title = paste0("PC1: ",percentvar[1],"%")),
    yaxis = list(title = paste0("PC2: ",percentvar[2],"%")), 
    zaxis = list(title = paste0("PC3: ",percentvar[3],"%"))))
p3d  # Display the plot
htmlwidgets::saveWidget(widget = p3d, "results/3D_scatter_plot.html")

################# DEseq2 analysis #################

seq <- DESeq2::DESeq(dds_con)
res <- DESeq2::results(seq)
DESeq2::summary(res)
sum(res$padj < 0.05 & abs(res$log2FoldChange) > 2 , na.rm = TRUE)
data_con <- data.frame(res)
data_con <- data_con %>%
  mutate(
    Expression = case_when(log2FoldChange >= 2 & padj <= 0.05 ~ "Up-regulated",
                           log2FoldChange <= -2 & padj <= 0.05 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_con[order(data_con$padj, decreasing = F), ])
data_con <- data_con[order(data_con$padj, decreasing = F), ]
openxlsx::write.xlsx(data_con, file =paste0("results/aff_con.xlsx"), rowNames = T)

top<- 500
top_genes <- bind_rows(
  data_con %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_con %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

top_hits <- head(arrange(data_con,padj),500) ## top hits

data_con$label = if_else(rownames(data_con) %in% rownames(top_hits), rownames(data_con), "")
ggplot(data_con, aes(log2FoldChange, -log(padj,10))) + geom_point(aes(color = Expression), size = 2/5) + xlab(expression("log"[2]*"FC")) + ylab(expression("-log"[10]*"P-Value(Adjusted)")) + scale_color_manual(values = c("dodgerblue3", "black", "firebrick3")) + xlim(-8, 8) + ylim(0,7) + geom_vline(xintercept=c(-2, 2), col="black", linetype="dashed") + geom_hline(yintercept=-log10(0.05), col="blue", linetype= "dashed") + geom_text(aes(x = log2FoldChange, label = label), size = 2.5)+ ggtitle("DGE Control vs Affected") #effect of HLA in 
