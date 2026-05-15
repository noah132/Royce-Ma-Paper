##This code can be used as a template to reproduce Figure S6B-C from the paper:
##Chimeric Antigen Receptor-induced Antigen Loss Protects CD5.CART Cells From 
##Fratricide Without Compromising On-target Cytotoxicity
##Exact replication of Milo analysis is found in the code Milo.R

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

CD4_MD=D2SSEHTO@assays@data$logcounts[1,]
CD8_MD=D2SSEHTO@assays@data$logcounts[2,]
CD45RA_MD=D2SSEHTO@assays@data$logcounts[5,]
CD62L_MD=D2SSEHTO@assays@data$logcounts[7,]
CD5_MD=D2SSEHTO@assays@data$logcounts[3,]
CD5_mRNAindex=match("CD5",row.names(D2SSE_milo))
CD5mRNA_MD=D2SSE_milo@assays@data$logcounts[CD5_mRNAindex,]

#Add the col data to the integrated SSE object
D2SSE_milo@colData$CD4 = ifelse(log(unname(CD4_MD)+1)<3,3,ifelse(log(unname(CD4_MD)+1)>6,6,log(unname(CD4_MD)+1)))
D2SSE_milo@colData$CD8 = ifelse(log(unname(CD8_MD)+1)<2,2,ifelse(log(unname(CD8_MD)+1)>7,7,log(unname(CD8_MD)+1)))
D2SSE_milo@colData$CD45RA = ifelse(log(unname(CD45RA_MD)+1)<2,2,ifelse(log(unname(CD45RA_MD)+1)>6,6,log(unname(CD45RA_MD)+1)))
D2SSE_milo@colData$CD62L = ifelse(log(unname(CD62L_MD)+1)<3,3,ifelse(log(unname(CD62L_MD)+1)>7,7,log(unname(CD62L_MD)+1)))
D2SSE_milo@colData$CD5 = ifelse(log(unname(CD5_MD)+1)<3,3,ifelse(log(unname(CD5_MD)+1)>5,5,log(unname(CD5_MD)+1)))
D2SSE_milo@colData$CD5mRNA = ifelse(log(unname(CD5mRNA_MD)+1)<0,0,ifelse(log(unname(CD5mRNA_MD)+1)>1.25,1.25,log(unname(CD5mRNA_MD)+1)))

#Extract barcodes to split SSE UMAP by experiment
Cbc_df=data.frame(bc=D2SSE_milo@colData$CellName,o.ident=D2SSE_milo@colData$orig.ident)
bc_cd19=subset(Cbc_df,o.ident=='CD19')$bc
bc_cd5=subset(Cbc_df,o.ident=='CD5')$bc

D2SSE_miloCD19=D2SSE_milo[,bc_cd19]
D2SSE_miloCD5=D2SSE_milo[,bc_cd5]

##Remember to set current working directory to session directory. Save data to PDFs
testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD19CD4.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD19,color_by="CD4",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD5CD4.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD4",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD19CD8.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD19,color_by="CD8",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD5CD8.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD8",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD19CD45RA.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD19,color_by="CD45RA",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD5CD45RA.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD45RA",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD19CD62L.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD19,color_by="CD62L",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD5CD62L.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD62L",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD19CD5_log.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD19,color_by="CD5",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol  <- colorRampPalette(c('yellow','orange','red','black'))
pdf("Figures/Citeseq/CD5CD5_log.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD5",point_size=3)+scale_colour_gradientn(colors=testcol(10))
dev.off()

testcol_green  <- colorRampPalette(c('lightgreen','lightgreen','darkgreen','black'))
pdf("Figures/Citeseq/CD19CD5mRNA.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD19,color_by="CD5mRNA")+scale_colour_gradientn(colors=testcol_green(10))
dev.off()

testcol_green  <- colorRampPalette(c('lightgreen','lightgreen','darkgreen','black'))
pdf("Figures/Citeseq/CD5CD5mRNA.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD5mRNA")+scale_colour_gradientn(colors=testcol_green(10))
dev.off()

pdf("Figures/Citeseq/Donor2CD5CD5mRNA_cm3.pdf",width=5,height=5)
plotUMAP(D2SSE_miloCD5,color_by="CD5mRNA")+scale_colour_gradientn(colours = cm.colors(3))
dev.off()
