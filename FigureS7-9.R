##This code can be used as a template to reproduce Figure S7 from the paper:
##Chimeric Antigen Receptor-induced Antigen Loss Protects CD5.CART Cells From 
##Fratricide Without Compromising On-target Cytotoxicity

#Load dependencies
library(dplyr)
library(Seurat)
library(circlize)
library(ComplexHeatmap)
library(EnhancedVolcano)
library(miloR)
library(igraph)
library(SingleCellExperiment)
library(ggraph)
library(RColorBrewer)
#using Seurat v5.02

CD19arrayD3=subset(CD19scells,Donor=='donor_3')
CD5arrayD3=subset(CD5scells,Donor=='donor_3')
#saveRDS(CD19arrayD3,"CD19arrayD3.rds")
#saveRDS(CD5arrayD3,"CD5arrayD3.rds")

#Remove TCR genes
mask=c("TRBV.","TRAV.","TRDV.","TRDC.","TRDJ.","TRDD.","TRGJ.","TRGD.","TRGV.","TRBC.","TRGC.","TRDC")
for(c in 1:length(mask)){
  Allgenes=row.names(CD19arrayD3)
  Gset=Allgenes[grep(mask[c],Allgenes)]
  NewGeneSet=setdiff(Allgenes,Gset)
  IndexesGTR=match(NewGeneSet,row.names(CD19arrayD3))
  CD19arrayD3 <- CD19arrayD3[IndexesGTR,]
}
for(c in 1:length(mask)){
  Allgenes=row.names(CD5arrayD3)
  Gset=Allgenes[grep(mask[c],Allgenes)]
  NewGeneSet=setdiff(Allgenes,Gset)
  IndexesGTR=match(NewGeneSet,row.names(CD5arrayD3))
  CD5arrayD3 <- CD5arrayD3[IndexesGTR,]
}
set.seed(123)
immune.list <- list(CD19arrayD3,CD5arrayD3)
# normalize and identify variable features for each dataset independently
immune.list <- lapply(X = immune.list, FUN = function(x) {
  x <- Seurat::NormalizeData(x)
  x <- Seurat::FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})


# select features that are repeatedly variable across datasets for integration
features <- Seurat::SelectIntegrationFeatures(object.list = immune.list)
immune.anchors <- Seurat::FindIntegrationAnchors(object.list = immune.list, anchor.features = features)
rm(immune.list)

immune.integrated <- Seurat::IntegrateData(anchorset = immune.anchors)
rm(immune.anchors)
Seurat::DefaultAssay(immune.integrated) <- "integrated"

# Run the standard workflow for visualization and clustering
###Plots###
D3<-subset(immune.integrated,Donor=="donor_3")
D3<-Seurat::FindVariableFeatures(D3)
D3 <- Seurat::ScaleData(D3, verbose = FALSE)
D3 <- Seurat::RunPCA(D3, npcs = 20, verbose = FALSE)
D3 <- Seurat::RunUMAP(D3, reduction = "pca", dims = 1:20, min.dist=.2 ,n.neighbors=30,spread=.1)
D3 <- Seurat::FindNeighbors(D3, reduction = "pca", dims = 1:20)
D3 <- Seurat::FindClusters(D3, resolution = 0.5)
clusters_noTCRs<-D3$seurat_clusters


Nc=length(D3$orig.ident)
Jval=rep(0,Nc)
all_df=data.frame(allcells=D3$orig.ident,
                  allclusterno=D3$seurat_clusters)
#' Jaccard similarity calculator
for(L in 1:Nc){
  #print(L)
  if(D3$orig.ident[L]=="CD5"){
    numerator=length(subset(all_df,allcells=="CD5" & allclusterno==all_df$allclusterno[L])$allcells)
    denominator=length(subset(all_df,allcells=="CD5")$allcells)-length(subset(all_df,allcells=="CD5" & allclusterno==all_df$allclusterno[L])$allcells)+length(subset(all_df,allclusterno==all_df$allclusterno[L])$allcells)
    Jval[L]=numerator/denominator
  }
  else if(D3$orig.ident[L]=="CD19"){
    numerator=length(subset(all_df,allcells=="CD19" & allclusterno==all_df$allclusterno[L])$allcells)
    denominator=length(subset(all_df,allcells=="CD19")$allcells)-length(subset(all_df,allcells=="CD19" & allclusterno==all_df$allclusterno[L])$allcells)+length(subset(all_df,allclusterno==all_df$allclusterno[L])$allcells)
    Jval[L]=numerator/denominator
  }
  else{
    print("Error")
  }
}
D3$Jval<-round(Jval, 4)


pdf("Figures/FigureS7A.pdf",width=5,height=4)
Seurat::DimPlot(D3, group.by = 'seurat_clusters',pt.size=1.5)
dev.off()

levels(factor(D3$Jval))
colfunc <- colorRampPalette(c("gray","lightblue", "lightskyblue","deepskyblue","black"))
jaccol=colfunc(24)
library(ggplot2)
p = Seurat::DimPlot(D3, split.by = 'orig.ident',group.by = 'Jval',cols = adjustcolor( jaccol, alpha.f = 0.35),pt.size=1)

pdf("Figures/FigureS7B.pdf",width=9.5,height=4)
p 
dev.off()



###Put the TCR genes back in for the heatmap, but plot the clusters that were identified without them
CD19arrayD3=subset(CD19scells,Donor=='donor_3')
CD5arrayD3=subset(CD5scells,Donor=='donor_3')
immune.list <- list(CD19arrayD3,CD5arrayD3)
# normalize and identify variable features for each dataset independently
immune.list <- lapply(X = immune.list, FUN = function(x) {
  x <- Seurat::NormalizeData(x)
  x <- Seurat::FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})


# select features that are repeatedly variable across datasets for integration
features <- Seurat::SelectIntegrationFeatures(object.list = immune.list)
immune.anchors <- Seurat::FindIntegrationAnchors(object.list = immune.list, anchor.features = features)
rm(immune.list)

immune.integrated <- Seurat::IntegrateData(anchorset = immune.anchors)
rm(immune.anchors)
Seurat::DefaultAssay(immune.integrated) <- "integrated"

# Run the standard workflow for visualization and clustering
###Plots###
D3<-subset(immune.integrated,Donor=="donor_3")
D3$seurat_clusters2<-clusters_noTCRs
genesD3inRNA<-c('CCR7', 'SELL', 'LEF1', 'TCF7', 'IL7R',
                'LAG3', 'TIGIT', 'CTLA4',
                'GNLY', 'GZMA', 'GZMB', 'GZMH', 'GZMK', 'PRF1', 'CST7', 'CTSC', 'CTSH', 'CTSW', 'FCGR3A',
                'NKG7', 'NCR3', 'CD69', 'KLRB1', 'KLRC1', 'KLRC2', 'KLRC3', 'KLRC4', 'KLRD1', 'KLRF1', 'KLRG1', 'KLRK1', 'KIR2DL1', 'KIR2DL3', 'KIR2DL4', 'KIR3DL1',
                'IL2RA', 'IL2RB', 'IL2RG', 'IL4R','IL10RA', 'IL15RA', 'IL27RA', 'TNFRSF1B','TNFRSF4','TNFRSF9','TNFRSF14', 'TNFRSF18','TNFSF8','TNFSF12',
                'IFNG','TNF','TGFBR3','IL32',
                'CCL3','CCL4','CCL5','CCL3L1','CCL4L2','CCR4','CCR5','CXCL9','CXCL10','CX3CR1','CXCR3','CXCR6',
                'IRF1', 'IRF4', 'IRF7', 'IRF8', 'IRF9',
                'LAT', 'ICAM1', 'ICAM2', 'ICAM3', 'CD6', 'CD37', 'CD44', 'CD63', 'CD81', 'CD82', 'CD99', 'CD164',
                'TRAF1', 'TRAF3', 'TRAF4', 'TRAFD1', 'TANK', 'SOCS1', 'SOCS3', 'CD2', 'CD7', 'CD28', 'LCK', 'FYN', 'ZAP70', 'CSK', 'CD247', 'CD58', 'CD3D', 'CD3E', 'CD3G', 'CD53', 'CD96', 'CD226',
                'CD52', 'CD55',
                'BATF', 'BATF3', 'EOMES', 'GATA3', 'JUN', 'JUNB',
                'CD4', 'CD8A', 'CD8B', 'CD5', 'FOXP3',
                'CD74', 'CD83',
                'SLAMF1', 'CD48', 'CD244', 'SLAMF7', 'FAS',
                'TRAV12-2', 'TRAV17', 'TRAC', 'TRBV5-6', 'TRBV6-1', 'TRBV6-5', 'TRBV7-9', 'TRBV20-1', 'TRBC1', 'TRBC2', 'TRDV1', 'TRDC', 'TRGV2', 'TRGV3', 'TRGV4', 'TRGV5', 'TRGV7', 'TRGV8', 'TRGV9', 'TRGC2', 'TRG-AS1')
Idents(D3)<-'seurat_clusters2'

D3<-JoinLayers(D3, assay = 'RNA')


fc0<-FoldChange(D3, ident.1 = '0' , features = genesD3inRNA, assay = 'RNA')
fc2<-FoldChange(D3, ident.1 = '2' , features = genesD3inRNA, assay = 'RNA')
fc1<-FoldChange(D3, ident.1 = '1' , features = genesD3inRNA, assay = 'RNA')
fc4<-FoldChange(D3, ident.1 = '4' , features = genesD3inRNA, assay = 'RNA')
fc5<-FoldChange(D3, ident.1 = '5' , features = genesD3inRNA, assay = 'RNA')

heatmapdatafc<-data.frame(row.names = genesD3inRNA, 
                          cluster0=fc0$avg_log2FC,
                          cluster1=fc1$avg_log2FC,
                          cluster2=fc2$avg_log2FC,
                          cluster4=fc4$avg_log2FC, 
                          cluster5=fc5$avg_log2FC)


col_fun = colorRamp2(c(-2, 0, 2), c("magenta", "black", "yellow"))
draftgenes_d3_rowsplits<-c(rep('A', 5), rep('B', 3), rep('C', 11), rep('D',16), rep('E', 14), rep('F', 4), rep('G', 12), rep('H', 5), rep('I', 12), rep('J', 22), rep('K',2), rep('L', 6), rep('M',5), rep('N', 2), rep('O', 5), rep('P', 21))

pdf("Figures/FigureS7D.pdf",width=5,height=20)
Heatmap(as.matrix(heatmapdatafc), col = col_fun, row_names_gp = grid::gpar(fontsize = 8), row_order = genesD3inRNA, row_split = draftgenes_d3_rowsplits, column_order = c('cluster0', 'cluster2', 'cluster1', 'cluster5', 'cluster4'))
dev.off()
