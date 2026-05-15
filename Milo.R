##This code can be used to replicate the figures from the paper:
##Chimeric Antigen Receptor-induced Antigen Loss Protects CD5.CART Cells From 
##Fratricide Without Compromising On-target Cytotoxicity

library(dplyr)
library(Seurat)
library(SeuratObject)
library(SeuratDisk)
library(SingleCellExperiment)
library(S4Vectors)
library(miloR)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
library(ComplexHeatmap)
library(circlize)



plotNhoodGroups_redbluecolorscale_tosatisfy_reviewer <- function(x, milo_res, show_groups=NULL, ... ){
 # if(!.valid_graph(nhoodGraph(x))){
 #   stop("Not a valid Milo object - neighbourhood graph is missing. Please run buildNhoodGraph() first.")
 # }
  if (is.character(layout)) {
    if (!layout %in% names(reducedDims(x))) {
      stop(layout, "is not in reducedDim(x) - choose a different layout")
    }
  }
  
  if (!"NhoodGroup" %in% colnames(milo_res)) {
    stop("'NhoodGroup' columns is missing from milo_res. Please run groupNhoods() or define neighbourhood groupings otherwise.")
  }
  
  ## Add groups to colData
  # signif_res <- milo_res
  # signif_res[signif_res$SpatialFDR > alpha,res_column] <- 0
  if (!is.null(show_groups)) {
    plot_groups <- show_groups
  } else {
    plot_groups <- unique(milo_res$NhoodGroup)
  }
  colData(x)["NhoodGroup"] <- NA
  groups_res <- milo_res[milo_res$NhoodGroup %in% plot_groups,]
  colData(x)[unlist(nhoodIndex(x)[groups_res$Nhood]),"NhoodGroup"] <- groups_res$NhoodGroup
  
  ## Plot logFC
  # allow override of colour_by aesthetic
  if(length(list(...))){
    if(any(names(list(...)) %in% c("colour_by"))){
      pl <- plotNhoodGraph_modify(x, ... )
    } else{
      pl <- plotNhoodGraph_modify(x, colour_by = "NhoodGroup", ... )
    }
  } else{
    pl <- plotNhoodGraph_modify(x, colour_by = "NhoodGroup", ... )
  }
  
  return(pl)
}


#' 
#' 
plotNhoodGraph_modify <- function(x, layout="UMAP", colour_by=NA, subset.nhoods=NULL, size_range=c(0.5,6),
                                  node_stroke= 0.3, ... ){
  ## Check for valid nhoodGraph object
  
  if (is.character(layout)) {
    if (!layout %in% names(reducedDims(x))) {
      stop(layout, "isn't in readucedDim(x) - choose a different layout")
    }
  }
  nh_graph <- nhoodGraph(x)
  
  ## Subset
  if (!is.null(subset.nhoods)) {
    nh_graph <- igraph::induced_subgraph(nh_graph, vids = which(as.numeric(V(nh_graph)$name) %in% unlist(nhoodIndex(x)[subset.nhoods])))
  }
  
  
  ## Order vertex ids by size (so big nhoods are plotted first)
  nh_graph <- igraph::permute(nh_graph, order(vertex_attr(nh_graph)$size, decreasing=TRUE))
  
  ## Define layout
  if (is.character(layout)) {
    redDim <- layout
    layout <- reducedDim(x, redDim)[as.numeric(vertex_attr(nh_graph)$name),]
    # make sure this is a matrix!
    if(!any(class(layout) %in% c("matrix"))){
      warning("Coercing layout to matrix format")
      layout <- as(layout, "matrix")
    }
  }
  
  ## Define node color
  if (!is.na(colour_by)) {
    if (colour_by %in% colnames(colData(x))) {
      if(is.factor(colData(x)[, colour_by])){
        col_levels <- levels(colData(x)[, colour_by])
        col_vals <- as.character(colData(x)[as.numeric(vertex_attr(nh_graph)$name), colour_by])
        col_vals <- factor(col_vals, levels=col_levels)
      } else{
        col_vals <- colData(x)[as.numeric(vertex_attr(nh_graph)$name), colour_by]
      }
      
      if(!is.factor(col_vals)){
        if(!is.numeric(col_vals)) {
          col_vals <- as.character(col_vals)
        }
      }
      V(nh_graph)$colour_by <- col_vals
    } else {
      stop(colour_by, "is not a column in colData(x)")
    }
  } else {
    V(nh_graph)$colour_by <- V(nh_graph)$size
    colour_by <- "Nhood size"
  }
  
  if(colour_by %in% c("logFC")){
    plot.g <- simplify(nh_graph)
    
    pl <- ggraph(simplify(nh_graph), layout = layout) +
      geom_edge_link0(aes(width = weight), edge_colour = "grey66", edge_alpha=0.025) +
      geom_node_point(aes(fill = colour_by, size = size), shape=21, stroke=node_stroke) +
      scale_size(range =size_range, name="Nhood size") +
      scale_edge_width(range = c(0.2,3), name="overlap size") +
      theme_classic(base_size=14) +
      theme(axis.line = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), axis.title = element_blank())
    # theme_graph()
    
  } else{
    pl <- ggraph(simplify(nh_graph), layout = layout) +
      geom_edge_link0(aes(width = weight), edge_colour = "grey66", edge_alpha=0.025) +
      geom_node_point(aes(fill = colour_by, size = size), shape=21, stroke=node_stroke) +
      scale_size(range = size_range, name="Nhood size") +
      scale_edge_width(range = c(0.2,3), name="overlap size") +
      theme_classic(base_size=14) +
      theme(axis.line = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), axis.title = element_blank())
    # theme_graph()
  }
  
  if (is.numeric(V(nh_graph)$colour_by)) {
    #pl <- pl + scale_fill_gradient2(name=colour_by)
    mycolors <- colorRampPalette(c("navy","blue","lightblue","white","lavenderblush2","pink","pink","indianred1","red","red4"))(length(unique(V(nh_graph)$colour_by)))
    pl <- pl + scale_fill_gradientn(colors=mycolors, name=colour_by, na.value="white")
  } else {
    if(is.factor(V(nh_graph)$colour_by)){
      mycolors <- colorRampPalette(brewer.pal(11, "Spectral"))(length(levels(V(nh_graph)$colour_by)))
    } else{
      mycolors <- colorRampPalette(brewer.pal(11, "Spectral"))(length(unique(V(nh_graph)$colour_by)))
    }
    pl <- pl + scale_fill_manual(values=mycolors, name=colour_by, na.value="white")
  }
  return(pl)
}


#' @import igraph
plotNhoodGraphDA_redbluecolorscale_tosatisfy_reviewer <- function(x, milo_res, alpha=0.05, res_column = "logFC", ... ){
  
  if (is.character(layout)) {
    if (!layout %in% names(reducedDims(x))) {
      stop(layout, "is not in readucedDim(x) - choose a different layout")
    }
  }
  
  ## Add milo results to colData
  signif_res <- milo_res
  signif_res[signif_res$SpatialFDR > alpha,res_column] <- 0
  colData(x)[res_column] <- NA
  
  # this needs to handle nhood subsetting.
  if(any(names(list(...)) %in% c("subset.nhoods"))){
    subset.nhoods <- list(...)$subset.nhoods
    sub.indices <- nhoodIndex(x)[subset.nhoods]
    colData(x)[unlist(sub.indices[signif_res$Nhood]), res_column] <- signif_res[,res_column]
  } else{
    colData(x)[unlist(nhoodIndex(x)[signif_res$Nhood]),res_column] <- signif_res[,res_column]
  }
  
  
  ## Plot logFC
  plotNhoodGraph_modify(x, colour_by = res_column, ... )
}

denom_fn <- function(inputmat,nvar,pos) 
{
  matrixStats::product((subset(inputmat,inputmat[,pos]>0)[,pos]))^(1/nvar)
}

clrfn <- function(j)
{
  log(temp[,j]/Denom_arr[j])
}


e_step <- function(x, mu.vector, sd.vector, alpha.vector) {
  comp1.prod <- dnorm(x, mu.vector[1], sd.vector[1]) * alpha.vector[1]
  comp2.prod <- dnorm(x, mu.vector[2], sd.vector[2]) * alpha.vector[2]
  sum.of.comps <- comp1.prod + comp2.prod
  comp1.post <- comp1.prod / sum.of.comps
  comp2.post <- comp2.prod / sum.of.comps
  
  sum.of.comps.ln <- log(sum.of.comps, base = exp(1))
  sum.of.comps.ln.sum <- sum(na.omit(sum.of.comps.ln))
  
  list("loglik" = sum.of.comps.ln.sum,
       "posterior.df" = cbind(comp1.post, comp2.post))
}


m_step <- function(x, posterior.df) {
  comp1.n <- sum(na.omit(posterior.df[, 1]))
  comp2.n <- sum(na.omit(posterior.df[, 2]))
  
  comp1.mu <- 1/comp1.n * sum(na.omit(posterior.df[, 1] * x))
  comp2.mu <- 1/comp2.n * sum(na.omit(posterior.df[, 2] * x))
  
  comp1.var <- sum(na.omit(posterior.df[, 1] * (x - comp1.mu)^2)) * 1/comp1.n
  comp2.var <- sum(na.omit(posterior.df[, 2] * (x - comp2.mu)^2)) * 1/comp2.n
  
  comp1.alpha <- comp1.n / length(x)
  comp2.alpha <- comp2.n / length(x)
  
  list("mu" = c(comp1.mu, comp2.mu),
       "var" = c(comp1.var, comp2.var),
       "alpha" = c(comp1.alpha, comp2.alpha))
}  

################################################################
######END FUNCTIONS#############################################
################################################################
CAR_T.data <- Seurat::Read10X(data.dir = "Data/CD5/")
Total_T5Cells=length(CAR_T.data$`Gene Expression`@p)
pbmc.htos <- CAR_T.data$`Antibody Capture`

#doublets v singlets
temp=t(as.matrix(pbmc.htos))+1
tempqp=temp

tempqp[,8]=log(temp[,8]/matrixStats::product((subset(temp,temp[,8]>0)[,8])^(1/Total_T5Cells)))
tempqp[,9]=log(temp[,9]/matrixStats::product((subset(temp,temp[,9]>0)[,9])^(1/Total_T5Cells)))
tempqp[,10]=log(temp[,10]/matrixStats::product((subset(temp,temp[,10]>0)[,10])^(1/Total_T5Cells)))

Denom_arr=c(denom_fn(temp,Total_T5Cells,1),
            denom_fn(temp,Total_T5Cells,2),
            denom_fn(temp,Total_T5Cells,3),
            denom_fn(temp,Total_T5Cells,4),
            denom_fn(temp,Total_T5Cells,5),
            denom_fn(temp,Total_T5Cells,6),
            denom_fn(temp,Total_T5Cells,7),
            denom_fn(temp,Total_T5Cells,8),
            denom_fn(temp,Total_T5Cells,9),
            denom_fn(temp,Total_T5Cells,10))

Denom_arr=c(temp[,1],
            temp[,2],
            temp[,3],
            temp[,4],
            temp[,5],
            temp[,6],
            temp[,7],
            denom_fn(temp,Total_T5Cells,8),
            denom_fn(temp,Total_T5Cells,9),
            denom_fn(temp,Total_T5Cells,10))

tempqp=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
tempqp=lapply(list(1:10), clrfn)[[1]]
tempqp[!is.finite(tempqp)] <- NA

#K means clustering for the multinomial distribution
#Perform this on each normalized hashtag
#Vector of hashtags
h=c(8,9,10)

wait <- tempqp[,h[1]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data.frame(x = na.omit(wait), num=dplyr::row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df1 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df1 %>%
  select(cluster,mu, variance, std)
wait.summary.df1 <- wait.summary.df1 %>%
  mutate(alpha = size / sum(size))
wait.summary.df1 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df1[["mu"]], wait.summary.df1[["std"]],
                     wait.summary.df1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step1[["mu"]], sqrt(m.step1[["var"]]), 
                     m.step1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}

##Display fit and prior probabilities
m.step1

wait <- tempqp[,h[2]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)
wait.summary.df2 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df2 %>%
  select(cluster,mu, variance, std)
wait.summary.df2 <- wait.summary.df2 %>%
  mutate(alpha = size / sum(size))
wait.summary.df2 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df2[["mu"]], wait.summary.df2[["std"]],
                     wait.summary.df2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step2[["mu"]], sqrt(m.step2[["var"]]), 
                     m.step2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
##Display fit and prior probabilities
m.step2

wait <- tempqp[,h[3]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df3 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df3 %>%
  select(cluster,mu, variance, std)
wait.summary.df3 <- wait.summary.df3 %>%
  mutate(alpha = size / sum(size))
wait.summary.df3 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df3[["mu"]], wait.summary.df3[["std"]],
                     wait.summary.df3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step3[["mu"]], sqrt(m.step3[["var"]]), 
                     m.step3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
##Display fit and prior probabilities
m.step3


##compute probabilities loop
Mhash1=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash2=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash3=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

donorlabel=rep("unassigned",length(tempqp[,1]))

for(j in 1:length(tempqp[,1])){
  
  for(k in c(8,9,10)){
    
    if(k==8){
      if(wait.summary.df1$mu[2]>wait.summary.df1$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df1$alpha[1]
        high=wait.summary.df1$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df1$alpha[2]
        high=wait.summary.df1$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    else if(k==9){
      if(wait.summary.df2$mu[2]>wait.summary.df2$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[1]
        high=wait.summary.df2$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[2]
        high=wait.summary.df2$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    else if(k==10){
      if(wait.summary.df3$mu[2]>wait.summary.df3$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[1]
        high=wait.summary.df3$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[2]
        high=wait.summary.df3$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    
  }
  
  P1=K1Pz_ihighgiven_x*K2Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P2=K2Pz_ihighgiven_x*K1Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P3=K3Pz_ihighgiven_x*K1Pz_ilowgiven_x*K2Pz_ilowgiven_x
  MultiP=1-P1-P2-P3
  
  
  if(is.na(P1)==TRUE){}
  else{
    
    if((P1>P2)&(P1>P3)&(P1>MultiP)){
      Mhash1[j,8]=1
      donorlabel[j]="donor_1"
    }
    else if((P2>P1)&(P2>P3)&(P2>MultiP)){
      Mhash2[j,9]=1
      donorlabel[j]="donor_2"
    }
    else if((P3>P1)&(P3>P2)&(P3>MultiP)){
      Mhash3[j,10]=1
      donorlabel[j]="donor_3"
    }
    else{
      donorlabel[j]="none"
    }
    
  }
}

Hhash1=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash2=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash3=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(Mhash1[j,8]>0){
      Hhash1[j,k]=temp[j,k]
    }
    else if(Mhash2[j,9]>0){
      Hhash2[j,k]=temp[j,k]
    }
    else if(Mhash3[j,10]>0){
      Hhash3[j,k]=temp[j,k]
    }
    else{}
    
  }
}

Full=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(((is.na(Hhash1[j,k])==FALSE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==FALSE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==FALSE))){
      Full[j,k]=temp[j,k]
    }
    else{
      
    }
    
  }
  
}

#doublets v singlets
rejected=sum(is.na(Full[,10]))
percentaccepted=100-((Total_T5Cells-rejected)/Total_T5Cells)*100

#Subset gene expression data based on GMMdemux of the HTO matrix
colnames(Full) <- colnames(temp)
row.names(Full) <- row.names(temp)
Full1=na.omit(Full)
#Full1=Full
donormat <- t(as.matrix(donorlabel))
colnames(donormat) <- row.names(temp)

#quality control
CAR_T5 <- Seurat::CreateSeuratObject(counts = CAR_T.data$`Gene Expression`,project = "CD5")
CAR_T5 <- Seurat::PercentageFeatureSet(CAR_T5, "^MT-", col.name = "percent_mito")
CAR_T5 <- Seurat::PercentageFeatureSet(CAR_T5, "^RP[SL]", col.name = "percent_ribo")
feats <- c("nFeature_RNA","nCount_RNA","percent_mito","percent_ribo")


VlnPlot(CAR_T5, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)


selected_c <- Seurat::WhichCells(CAR_T5, expression = nFeature_RNA > 200)


CAR_T5 <- subset(CAR_T5, cells=selected_c)
high.det.v3 <- Seurat::WhichCells(CAR_T5, expression = nFeature_RNA > 5000)
CAR_T5 <- subset(CAR_T5, cells=setdiff(Seurat::WhichCells(CAR_T5),high.det.v3))

selected_mito <- Seurat::WhichCells(CAR_T5, expression = percent_mito < 5)
#selected_ribo <- Seurat::WhichCells(CAR_T5, expression = percent_ribo > 5)


# and subset the object to only keep those cells
CAR_T5 <- subset(CAR_T5, cells = selected_mito)
CAR_T5 <- subset(CAR_T5, cells = selected_ribo)

RnaStore=CAR_T5@assays$RNA$counts
joint.bcs <- intersect(colnames(RnaStore), colnames(t(Full1)))
pbmc.umis <- RnaStore[, joint.bcs]
pbmc.htos <- t(Full1)[, joint.bcs]
pbmc.hashtag <- Seurat::CreateSeuratObject(counts = pbmc.umis,project = "CD5")
pbmc.hashtag[["HTO"]] <- Seurat::CreateAssayObject(counts = pbmc.htos)
CD5scs=pbmc.hashtag
donorlabs=donormat[,joint.bcs]
#Add donor metadata here
CD5scells=Seurat::AddMetaData(CD5scs, donorlabs, col.name = 'Donor')
CD5arrayD1=subset(CD5scells,Donor=='donor_1')
CD5arrayD2=subset(CD5scells,Donor=='donor_2')
CD5arrayD3=subset(CD5scells,Donor=='donor_3')

###CD19 demuxing



##This file loads a list of two S4 vectors. One with RNA counts & GEM barcodes,
#and another with HTOs & barcodes
# Load the CAR-T dataset
CAR_T.data <- Seurat::Read10X(data.dir = "Data/CD19/")
Total_T19Cells=length(CAR_T.data$`Gene Expression`@p)
pbmc.htos <- CAR_T.data$`Antibody Capture`

#doublets v singlets
temp=t(as.matrix(pbmc.htos))+1
tempqp=temp

tempqp[,8]=log(temp[,8]/matrixStats::product((subset(temp,temp[,8]>0)[,8])^(1/Total_T19Cells)))
tempqp[,9]=log(temp[,9]/matrixStats::product((subset(temp,temp[,9]>0)[,9])^(1/Total_T19Cells)))
tempqp[,10]=log(temp[,10]/matrixStats::product((subset(temp,temp[,10]>0)[,10])^(1/Total_T19Cells)))

Denom_arr=c(denom_fn(temp,Total_T19Cells,1),
            denom_fn(temp,Total_T19Cells,2),
            denom_fn(temp,Total_T19Cells,3),
            denom_fn(temp,Total_T19Cells,4),
            denom_fn(temp,Total_T19Cells,5),
            denom_fn(temp,Total_T19Cells,6),
            denom_fn(temp,Total_T19Cells,7),
            denom_fn(temp,Total_T19Cells,8),
            denom_fn(temp,Total_T19Cells,9),
            denom_fn(temp,Total_T19Cells,10))

Denom_arr=c(temp[,1],
            temp[,2],
            temp[,3],
            temp[,4],
            temp[,5],
            temp[,6],
            temp[,7],
            denom_fn(temp,Total_T19Cells,8),
            denom_fn(temp,Total_T19Cells,9),
            denom_fn(temp,Total_T19Cells,10))

tempqp=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
tempqp=lapply(list(1:10), clrfn)[[1]]
tempqp[!is.finite(tempqp)] <- NA

#K means clustering for the multinomal distribution
#Perform this on each normalized hashtag
#Vector of hasthags
h=c(8,9,10)

wait <- tempqp[,h[1]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df1 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df1 %>%
  select(cluster,mu, variance, std)
wait.summary.df1 <- wait.summary.df1 %>%
  mutate(alpha = size / sum(size))
wait.summary.df1 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df1[["mu"]], wait.summary.df1[["std"]],
                     wait.summary.df1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step1[["mu"]], sqrt(m.step1[["var"]]), 
                     m.step1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}

##Display fit and prior probabilities
m.step1

wait <- tempqp[,h[2]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)
wait.summary.df2 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df2 %>%
  select(cluster,mu, variance, std)
wait.summary.df2 <- wait.summary.df2 %>%
  mutate(alpha = size / sum(size))
wait.summary.df2 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df2[["mu"]], wait.summary.df2[["std"]],
                     wait.summary.df2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step2[["mu"]], sqrt(m.step2[["var"]]), 
                     m.step2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
##Display fit and prior probabilities
m.step2

wait <- tempqp[,h[3]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df3 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df3 %>%
  select(cluster,mu, variance, std)
wait.summary.df3 <- wait.summary.df3 %>%
  mutate(alpha = size / sum(size))
wait.summary.df3 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df3[["mu"]], wait.summary.df3[["std"]],
                     wait.summary.df3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step3[["mu"]], sqrt(m.step3[["var"]]), 
                     m.step3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
Mhash1=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash2=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash3=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

donorlabel=rep("unassigned",length(tempqp[,1]))

for(j in 1:length(tempqp[,1])){
  
  for(k in c(8,9,10)){
    
    if(k==8){
      if(wait.summary.df1$mu[2]>wait.summary.df1$mu[1]){
        x=tempqp[j,k]
        
        low=wait.summary.df1$alpha[1]
        high=wait.summary.df1$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
        if(is.na(K1Pz_ihighgiven_x)==TRUE){
          print("j")
          print(j)
          print("k")
          print(k)
          print("tempqp[j,k]")
          print(tempqp[j,k])
          print("m.step1$mu[2]")
          print(m.step1$mu[2])
          print("m.step1$mu[1]")
          print(m.step1$mu[1])
          print("m.step1$var[1]")
          print(m.step1$var[1])
          print("m.step1$var[2]")
          print(m.step1$var[2])
          print(K1Pz_ihighgiven_x)
          print(K2Pz_ilowgiven_x)
          print(K3Pz_ilowgiven_x)
          print(wait.summary.df1$alpha[1])
          print(wait.summary.df1$alpha[2])
        }
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df1$alpha[2]
        high=wait.summary.df1$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
        
        if(is.na(K1Pz_ihighgiven_x)==TRUE){
          print("j")
          print(j)
          print("k")
          print(k)
          print("tempqp[j,k]")
          print(tempqp[j,k])
          print("m.step1$mu[2]")
          print(m.step1$mu[2])
          print("m.step1$mu[1]")
          print(m.step1$mu[1])
          print("m.step1$var[1]")
          print(m.step1$var[1])
          print("m.step1$var[2]")
          print(m.step1$var[2])
          print(K1Pz_ihighgiven_x)
          print(K2Pz_ilowgiven_x)
          print(K3Pz_ilowgiven_x)
          print(wait.summary.df1$alpha[1])
          print(wait.summary.df1$alpha[2])
        }
      }
    }
    else if(k==9){
      if(wait.summary.df2$mu[2]>wait.summary.df2$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[1]
        high=wait.summary.df2$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[2]
        high=wait.summary.df2$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    else if(k==10){
      if(wait.summary.df3$mu[2]>wait.summary.df3$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[1]
        high=wait.summary.df3$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[2]
        high=wait.summary.df3$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    
  }
  
  P1=K1Pz_ihighgiven_x*K2Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P2=K2Pz_ihighgiven_x*K1Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P3=K3Pz_ihighgiven_x*K1Pz_ilowgiven_x*K2Pz_ilowgiven_x
  MultiP=1-P1-P2-P3
  
  
  if(is.na(P1)==TRUE){
    print("j")
    print(j)
    print("k")
    print(k)
    print("tempqp[j,k]")
    print(tempqp[j,k])
    print("m.step1$mu[2]")
    print(m.step1$mu[2])
    print("m.step1$mu[1]")
    print(m.step1$mu[1])
    print("m.step1$var[1]")
    print(m.step1$var[1])
    print("m.step1$var[2]")
    print(m.step1$var[2])
    print(K1Pz_ihighgiven_x)
    print(K2Pz_ilowgiven_x)
    print(K3Pz_ilowgiven_x)
    print(wait.summary.df1$alpha[1])
    print(wait.summary.df1$alpha[2])
  }
  else{
    
    if((P1>P2)&(P1>P3)&(P1>MultiP)){
      Mhash1[j,8]=1
      donorlabel[j]="donor_1"
    }
    else if((P2>P1)&(P2>P3)&(P2>MultiP)){
      Mhash2[j,9]=1
      donorlabel[j]="donor_2"
    }
    else if((P3>P1)&(P3>P2)&(P3>MultiP)){
      Mhash3[j,10]=1
      donorlabel[j]="donor_3"
    }
    else{
      donorlabel[j]="none"
    }
    
  }
}

Hhash1=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash2=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash3=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(Mhash1[j,8]>0){
      Hhash1[j,k]=temp[j,k]
    }
    else if(Mhash2[j,9]>0){
      Hhash2[j,k]=temp[j,k]
    }
    else if(Mhash3[j,10]>0){
      Hhash3[j,k]=temp[j,k]
    }
    else{}
    
  }
}

Full=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(((is.na(Hhash1[j,k])==FALSE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==FALSE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==FALSE))){
      Full[j,k]=temp[j,k]
    }
    else{
      
    }
    
  }
  
}
rejected=sum(is.na(Full[,10]))
percentaccepted=100-((Total_T19Cells-rejected)/Total_T19Cells)*100

#Subset gene expression data based on GMMdemux of the HTO matrix
colnames(Full) <- colnames(temp)
row.names(Full) <- row.names(temp)
Full1=na.omit(Full)
donormat <- t(as.matrix(donorlabel))
colnames(donormat) <- row.names(temp)

#QC
CAR_T19 <- Seurat::CreateSeuratObject(counts = CAR_T.data$`Gene Expression`,project = "CD19")
CAR_T19 <- Seurat::PercentageFeatureSet(CAR_T19, "^MT-", col.name = "percent_mito")
CAR_T19 <- Seurat::PercentageFeatureSet(CAR_T19, "^RP[SL]", col.name = "percent_ribo")
feats <- c("nFeature_RNA","nCount_RNA","percent_mito","percent_ribo")

selected_c <- Seurat::WhichCells(CAR_T19, expression = nFeature_RNA > 200)

CAR_T19 <- subset(CAR_T19, cells=selected_c)
high.det.v3 <- Seurat::WhichCells(CAR_T19, expression = nFeature_RNA > 5000)
CAR_T19 <- subset(CAR_T19, cells=setdiff(Seurat::WhichCells(CAR_T19),high.det.v3))

selected_mito <- Seurat::WhichCells(CAR_T19, expression = percent_mito < 5)
#selected_ribo <- Seurat::WhichCells(CAR_T19, expression = percent_ribo > 5)

# and subset the object to only keep those cells
CAR_T19 <- subset(CAR_T19, cells = selected_mito)
CAR_T19 <- subset(CAR_T19, cells = selected_ribo)




RnaStore=CAR_T19@assays$RNA$counts
joint.bcs <- intersect(colnames(RnaStore), colnames(t(Full1)))
pbmc.umis <- RnaStore[, joint.bcs]
pbmc.htos <- t(Full1)[, joint.bcs]
pbmc.hashtag <- Seurat::CreateSeuratObject(counts = pbmc.umis,project = "CD19")
pbmc.hashtag[["HTO"]] <- Seurat::CreateAssayObject(counts = pbmc.htos)
CD19scs=pbmc.hashtag
donorlabs=donormat[,joint.bcs]
#Add donor metadata here
CD19scells=Seurat::AddMetaData(CD19scs, donorlabs, col.name = 'Donor')

CD19arrayD1=subset(CD19scells,Donor=='donor_1')
CD19arrayD2=subset(CD19scells,Donor=='donor_2')
CD19arrayD3=subset(CD19scells,Donor=='donor_3')

###Integration###
set.seed(123)
# split the dataset into a list of 2 seurat objects
immune.list <- list(CD19arrayD2,CD5arrayD2)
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
Seurat::DefaultAssay(immune.integrated) <- "RNA"
D2<-subset(immune.integrated,Donor=="donor_2")
D2[['CellName']]<-colnames(D2)

##Sampling step

sampleCD5cells<-sample(colnames(subset(D2,orig.ident=="CD5")),1641,replace=FALSE)
sampCD5<-split(sampleCD5cells, 1:3)

sampleCD19cells<-sample(colnames(subset(D2,orig.ident=="CD19")),1641,replace=FALSE)
sampCD19<-split(sampleCD19cells, 1:3)

samp1<-subset(D2, CellName%in%sampCD5$'1' | CellName%in%sampCD19$'1')
samp2<-subset(D2, CellName%in%sampCD5$'2' | CellName%in%sampCD19$'2')
samp3<-subset(D2, CellName%in%sampCD5$'3' | CellName%in%sampCD19$'3')

samp1$Sample<-'sample1_19'
samp1$Sample[samp1$orig.ident=='CD5']<-'sample1_5'
samp2$Sample<-'sample2_19'
samp2$Sample[samp2$orig.ident=='CD5']<-'sample2_5'
samp3$Sample<-'sample3_19'
samp3$Sample[samp3$orig.ident=='CD5']<-'sample3_5'

D2sampled<-merge(samp1, c(samp2, samp3))

DefaultAssay(D2sampled) <- "HTO"
obj.multi.hto <- D2sampled
obj.multi.hto[["RNA"]] <- NULL
obj.multi.hto.sce <- as.SingleCellExperiment(obj.multi.hto)
DefaultAssay(D2sampled) <- "integrated"
obj.multi.rna <- D2sampled
obj.multi.rna[["HTO"]] <- NULL
obj.multi.rna[["RNA"]] <- NULL
obj.multi.rna.sae <- as.SingleCellExperiment(obj.multi.rna)

D2SSEHTO <- obj.multi.hto.sce
D2SSE<-obj.multi.rna.sae
D2SSE <- scater::runPCA(D2SSE)
D2SSE <- scater::runUMAP(D2SSE)
D2SSE_milo <- Milo(D2SSE)
reducedDim(D2SSE_milo, "UMAP") <- reducedDim(D2SSE_milo, "UMAP")
D2SSE_milo <- buildGraph(D2SSE_milo, k = 20, d = 30)
D2SSE_milo <- makeNhoods(D2SSE_milo, prop = 0.2, k = 20, d=30, refined = TRUE)
D2SSE_milo <- countCells(D2SSE_milo, meta.data = data.frame(colData(D2SSE_milo)), samples='Sample')
D2SSE_design <- data.frame(colData(D2SSE_milo))[,c("Sample", "orig.ident")]
D2SSE_design <- distinct(D2SSE_design)

D2SSE_milo <- calcNhoodDistance(D2SSE_milo, d=30)
rownames(D2SSE_design) <- D2SSE_design$Sample
D2da_results <- testNhoods(D2SSE_milo, design = ~ orig.ident, design.df = D2SSE_design)
D2SSE_milo <- buildNhoodGraph(D2SSE_milo)

pdf("Figures/Figure4G.pdf",width=5,height=4)
plotNhoodGraphDA_redbluecolorscale_tosatisfy_reviewer(D2SSE_milo, D2da_results, alpha=0.05)
dev.off()


D2da_results$NhoodGroup <- as.numeric(D2da_results$SpatialFDR < 0.1 & D2da_results$logFC >0 )
da_nhood_markers <- findNhoodGroupMarkers(D2SSE_milo, D2da_results,aggregate.samples = TRUE, sample_col = "Sample")

head(da_nhood_markers)
## Find groups
D2da_results <- groupNhoods(D2SSE_milo, D2da_results, max.lfc.delta = 10)

pdf("Figures/FigureS6A.pdf",width=5,height=4)
plotNhoodGroups_redbluecolorscale_tosatisfy_reviewer(D2SSE_milo, D2da_results, layout="UMAP")
dev.off()

nhood_markers <- findNhoodGroupMarkers(D2SSE_milo, D2da_results,  
                                       aggregate.samples = TRUE, sample_col = "Sample")
gr1_markers <- nhood_markers[c("logFC_4", "adj.P.Val_4")] 
colnames(gr1_markers) <- c("logFC", "adj.P.Val")
rownames(gr1_markers)<-nhood_markers$GeneID

Genelist=read.csv("MarkerGenes.csv")[,]

# markers <- nhood_markers$GeneID
# markers1<-(gr1_markers[order(gr1_markers$adj.P.Val), ])
# 
# library(EnhancedVolcano)
# pdf("Figures/ClusterMarkers.pdf",width=10,height=8)
# EnhancedVolcano(markers1,
#                 lab=rownames(markers1),
#                 selectLab = Genelist,
#                 drawConnectors = TRUE,
#                 x = 'logFC',
#                 y = 'adj.P.Val', pCutoff = .01,FCcutoff = 0.25)
# dev.off()

D2da_results$NhoodGroup <- as.numeric(D2da_results$SpatialFDR < 0.25 & D2da_results$logFC > 0.25 )
da_nhood_markers2 <- findNhoodGroupMarkers(D2SSE_milo, D2da_results,aggregate.samples = TRUE, sample_col = "Sample")
markers2<-(da_nhood_markers2[order(da_nhood_markers2$adj.P.Val_1), ])

Genelist2=read.csv("AllMarkerGenes.csv")[,]
pdf("Figures/Figure4H.pdf",width=10,height=8)
EnhancedVolcano(markers2,
                lab=markers2$GeneID,
                drawConnectors = TRUE,
                selectLab = union(intersect(Genelist,markers2$GeneID),Genelist2),
                x = 'logFC_1',
                y = 'adj.P.Val_1', pCutoff = .05,FCcutoff = 0.25)
dev.off()

genes<-c('CCR7', 'SELL', 'LEF1', 'TCF7', 'IL7R',
          'LAG3', 'TIGIT', 'CTLA4',
          'GNLY', 'GZMA', 'GZMB', 'GZMH', 'GZMK', 'PRF1', 'CST7', 'CTSA', 'CTSB', 'CTSC', 'CTSH', 'CTSW', 'FCGR3A',
          'NKG7', 'NCR3', 'CD69', 'KLRB1', 'KLRC1', 'KLRC2', 'KLRC3', 'KLRC4', 'KLRD1', 'KLRF1', 'KLRG1', 'KLRK1', 'KIR2DL1', 'KIR2DL3', 'KIR2DL4', 'KIR3DL1',
          'IFNGR1', 'IL2RA', 'IL2RB','IL4R', 'TNFRSF1B','TNFRSF4','TNFRSF9','TNFRSF18','TNFSF8','TNFSF12',
          'IFNG','TNF','TGFBR3','IL13','IL32',
          'CCR4','CCR5','CCL3','CCL3L1','CCL4','CCL4L2','CCL5','CXCL9','CXCL10','CX3CR1','CXCR3','CXCR6',
          'IRF1', 'IRF4', 'IRF7', 'IRF8',
          'LAT', 'ICAM1', 'CD63', 'CD82',
          'TRAF1', 'TRAF4', 'SOCS1', 'SOCS3', 'CD2', 'CD7', 'CD28', 'CD58', 'CD226',
          'CD52',
          'BATF', 'BATF3', 'HIF1A', 'EOMES', 'GATA3', 'JUN', 'JUNB',
          'CD4', 'CD8A', 'CD8B', 'CD5', 'FOXP3',
          'BCL2',
          'CD74', 'CD83',
          'SLAMF1', 'CD48', 'SLAMF7', 'FAS')

markers_pared<-nhood_markers[nhood_markers$GeneID%in%genes,]
markers_pared<-markers_pared[order(factor(markers_pared$GeneID,levels=genes)),]
rownames(markers_pared)<-markers_pared$GeneID
heatmapdata<-markers_pared[,c('logFC_1', 'logFC_2', 'logFC_3', 'logFC_4', 'logFC_5')]
col_fun = colorRamp2(c(-1, 0, 1), c("magenta", "black", "yellow"))
rowsplits<-c(rep('A', 5), rep('B', 3), rep('C', 13), rep('D', 16), rep('E', 10), rep('F', 5), rep('G', 12), rep('H', 4), rep('I', 4), rep('J', 9), rep('K', 1), rep('L', 7), rep('M',5), rep('N',1), rep('O',2), rep('P',4))
pdf("Figures/FigureS6D.pdf",width=5,height=20)
Heatmap(as.matrix(heatmapdata), col = col_fun, row_names_gp = grid::gpar(fontsize = 8), cluster_rows = TRUE)
dev.off()


################################################################
######CLEAR FUNCTIONS###########################################
################################################################



##This code can be used to replicate the figures from the paper:
##Chimeric Antigen Receptor-induced Antigen Loss Protects CD5.CART Cells From 
##Fratricide Without Compromising On-target Cytotoxicity
library(dplyr)
library(Seurat)
library(SeuratObject)
library(SingleCellExperiment)
library(S4Vectors)
library(miloR)
library(scater)
library(scran)
library(patchwork)
library(ComplexHeatmap)
library(circlize)

plotNhoodGraph_modify <- function(x, layout="UMAP", colour_by=NA, subset.nhoods=NULL, size_range=c(0.5,4),
                                  node_stroke= 0.3, ... ){
  ## Check for valid nhoodGraph object
  
  if (is.character(layout)) {
    if (!layout %in% names(reducedDims(x))) {
      stop(layout, "isn't in readucedDim(x) - choose a different layout")
    }
  }
  nh_graph <- nhoodGraph(x)
  
  ## Subset
  if (!is.null(subset.nhoods)) {
    nh_graph <- igraph::induced_subgraph(nh_graph, vids = which(as.numeric(V(nh_graph)$name) %in% unlist(nhoodIndex(x)[subset.nhoods])))
  }
  
  
  ## Order vertex ids by size (so big nhoods are plotted first)
  nh_graph <- igraph::permute(nh_graph, order(vertex_attr(nh_graph)$size, decreasing=TRUE))
  
  ## Define layout
  if (is.character(layout)) {
    redDim <- layout
    layout <- reducedDim(x, redDim)[as.numeric(vertex_attr(nh_graph)$name),]
    # make sure this is a matrix!
    if(!any(class(layout) %in% c("matrix"))){
      warning("Coercing layout to matrix format")
      layout <- as(layout, "matrix")
    }
  }
  
  ## Define node color
  if (!is.na(colour_by)) {
    if (colour_by %in% colnames(colData(x))) {
      if(is.factor(colData(x)[, colour_by])){
        col_levels <- levels(colData(x)[, colour_by])
        col_vals <- as.character(colData(x)[as.numeric(vertex_attr(nh_graph)$name), colour_by])
        col_vals <- factor(col_vals, levels=col_levels)
      } else{
        col_vals <- colData(x)[as.numeric(vertex_attr(nh_graph)$name), colour_by]
      }
      
      if(!is.factor(col_vals)){
        if(!is.numeric(col_vals)) {
          col_vals <- as.character(col_vals)
        }
      }
      V(nh_graph)$colour_by <- col_vals
    } else {
      stop(colour_by, "is not a column in colData(x)")
    }
  } else {
    V(nh_graph)$colour_by <- V(nh_graph)$size
    colour_by <- "Nhood size"
  }
  
  if(colour_by %in% c("logFC")){
    plot.g <- simplify(nh_graph)
    
    pl <- ggraph(simplify(nh_graph), layout = layout) +
      geom_edge_link0(aes(width = weight), edge_colour = "grey66", edge_alpha=0.025) +
      geom_node_point(aes(fill = colour_by, size = size), shape=21, stroke=node_stroke) +
      scale_size(range =size_range, name="Nhood size") +
      scale_edge_width(range = c(0.2,3), name="overlap size") +
      theme_classic(base_size=14) +
      theme(axis.line = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), axis.title = element_blank())
    # theme_graph()
    
  } else{
    pl <- ggraph(simplify(nh_graph), layout = layout) +
      geom_edge_link0(aes(width = weight), edge_colour = "grey66", edge_alpha=0.025) +
      geom_node_point(aes(fill = colour_by, size = size), shape=21, stroke=node_stroke) +
      scale_size(range = size_range, name="Nhood size") +
      scale_edge_width(range = c(0.2,3), name="overlap size") +
      theme_classic(base_size=14) +
      theme(axis.line = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), axis.title = element_blank())
    # theme_graph()
  }
  
  if (is.numeric(V(nh_graph)$colour_by)) {
    #pl <- pl + scale_fill_gradient2(name=colour_by)
    mycolors <- colorRampPalette(c("navy","blue4","blue","lightblue","white","lavenderblush2","indianred1","red","red",'red4'))(length(unique(V(nh_graph)$colour_by)))
    pl <- pl + scale_fill_gradientn(colors=mycolors, name=colour_by, na.value="white")
  } else {
    if(is.factor(V(nh_graph)$colour_by)){
      mycolors <- colorRampPalette(c('red','blue','green'))(length(levels(V(nh_graph)$colour_by)))
    } else{
      mycolors <- colorRampPalette(c('red','blue','green'))(length(unique(V(nh_graph)$colour_by)))
    }
    pl <- pl + scale_fill_manual(values=mycolors, name=colour_by, na.value="white")
  }
  return(pl)
}


plotNhoodGraphDA_modify <- function(x, milo_res, alpha=0.05, res_column = "logFC", ... ){
  
  if (is.character(layout)) {
    if (!layout %in% names(reducedDims(x))) {
      stop(layout, "is not in readucedDim(x) - choose a different layout")
    }
  }
  
  ## Add milo results to colData
  signif_res <- milo_res
  signif_res[signif_res$SpatialFDR > alpha,res_column] <- 0
  colData(x)[res_column] <- NA
  
  # this needs to handle nhood subsetting.
  if(any(names(list(...)) %in% c("subset.nhoods"))){
    subset.nhoods <- list(...)$subset.nhoods
    sub.indices <- nhoodIndex(x)[subset.nhoods]
    colData(x)[unlist(sub.indices[signif_res$Nhood]), res_column] <- signif_res[,res_column]
  } else{
    colData(x)[unlist(nhoodIndex(x)[signif_res$Nhood]),res_column] <- signif_res[,res_column]
  }
  
  
  ## Plot logFC
  plotNhoodGraph_modify(x, colour_by = res_column, ... )
}

denom_fn <- function(inputmat,nvar,pos) 
{
  matrixStats::product((subset(inputmat,inputmat[,pos]>0)[,pos]))^(1/nvar)
}

clrfn <- function(j)
{
  log(temp[,j]/Denom_arr[j])
}

#' Expectation Step of the EM Algorithm
#'
#' Calculate the posterior probabilities (soft labels) that each component
#' has to each data point.
#'
e_step <- function(x, mu.vector, sd.vector, alpha.vector) {
  comp1.prod <- dnorm(x, mu.vector[1], sd.vector[1]) * alpha.vector[1]
  comp2.prod <- dnorm(x, mu.vector[2], sd.vector[2]) * alpha.vector[2]
  sum.of.comps <- comp1.prod + comp2.prod
  comp1.post <- comp1.prod / sum.of.comps
  comp2.post <- comp2.prod / sum.of.comps
  
  sum.of.comps.ln <- log(sum.of.comps, base = exp(1))
  sum.of.comps.ln.sum <- sum(na.omit(sum.of.comps.ln))
  
  list("loglik" = sum.of.comps.ln.sum,
       "posterior.df" = cbind(comp1.post, comp2.post))
}

#' Maximization Step of the EM Algorithm
#'
#' Update the Component Parameters
#'
m_step <- function(x, posterior.df) {
  comp1.n <- sum(na.omit(posterior.df[, 1]))
  comp2.n <- sum(na.omit(posterior.df[, 2]))
  
  comp1.mu <- 1/comp1.n * sum(na.omit(posterior.df[, 1] * x))
  comp2.mu <- 1/comp2.n * sum(na.omit(posterior.df[, 2] * x))
  
  comp1.var <- sum(na.omit(posterior.df[, 1] * (x - comp1.mu)^2)) * 1/comp1.n
  comp2.var <- sum(na.omit(posterior.df[, 2] * (x - comp2.mu)^2)) * 1/comp2.n
  
  comp1.alpha <- comp1.n / length(x)
  comp2.alpha <- comp2.n / length(x)
  
  list("mu" = c(comp1.mu, comp2.mu),
       "var" = c(comp1.var, comp2.var),
       "alpha" = c(comp1.alpha, comp2.alpha))
}  

################################################################
######END FUNCTIONS#############################################
################################################################
CAR_T.data <- Seurat::Read10X(data.dir = "Data/CD5/")
Total_T5Cells=length(CAR_T.data$`Gene Expression`@p)
pbmc.htos <- CAR_T.data$`Antibody Capture`

#doublets v singlets
temp=t(as.matrix(pbmc.htos))+1
tempqp=temp

tempqp[,8]=log(temp[,8]/matrixStats::product((subset(temp,temp[,8]>0)[,8])^(1/Total_T5Cells)))
tempqp[,9]=log(temp[,9]/matrixStats::product((subset(temp,temp[,9]>0)[,9])^(1/Total_T5Cells)))
tempqp[,10]=log(temp[,10]/matrixStats::product((subset(temp,temp[,10]>0)[,10])^(1/Total_T5Cells)))

Denom_arr=c(denom_fn(temp,Total_T5Cells,1),
            denom_fn(temp,Total_T5Cells,2),
            denom_fn(temp,Total_T5Cells,3),
            denom_fn(temp,Total_T5Cells,4),
            denom_fn(temp,Total_T5Cells,5),
            denom_fn(temp,Total_T5Cells,6),
            denom_fn(temp,Total_T5Cells,7),
            denom_fn(temp,Total_T5Cells,8),
            denom_fn(temp,Total_T5Cells,9),
            denom_fn(temp,Total_T5Cells,10))

Denom_arr=c(temp[,1],
            temp[,2],
            temp[,3],
            temp[,4],
            temp[,5],
            temp[,6],
            temp[,7],
            denom_fn(temp,Total_T5Cells,8),
            denom_fn(temp,Total_T5Cells,9),
            denom_fn(temp,Total_T5Cells,10))

tempqp=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
tempqp=lapply(list(1:10), clrfn)[[1]]
tempqp[!is.finite(tempqp)] <- NA

#K means clustering for the multinomial distribution
#Perform this on each normalized hashtag
#Vector of hashtags
h=c(8,9,10)

wait <- tempqp[,h[1]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data.frame(x = na.omit(wait), num=dplyr::row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df1 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df1 %>%
  select(cluster,mu, variance, std)
wait.summary.df1 <- wait.summary.df1 %>%
  mutate(alpha = size / sum(size))
wait.summary.df1 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df1[["mu"]], wait.summary.df1[["std"]],
                     wait.summary.df1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step1[["mu"]], sqrt(m.step1[["var"]]), 
                     m.step1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}

##Display fit and prior probabilities
m.step1

wait <- tempqp[,h[2]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)
wait.summary.df2 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df2 %>%
  select(cluster,mu, variance, std)
wait.summary.df2 <- wait.summary.df2 %>%
  mutate(alpha = size / sum(size))
wait.summary.df2 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df2[["mu"]], wait.summary.df2[["std"]],
                     wait.summary.df2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step2[["mu"]], sqrt(m.step2[["var"]]), 
                     m.step2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
##Display fit and prior probabilities
m.step2

wait <- tempqp[,h[3]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df3 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df3 %>%
  select(cluster,mu, variance, std)
wait.summary.df3 <- wait.summary.df3 %>%
  mutate(alpha = size / sum(size))
wait.summary.df3 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df3[["mu"]], wait.summary.df3[["std"]],
                     wait.summary.df3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step3[["mu"]], sqrt(m.step3[["var"]]), 
                     m.step3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
##Display fit and prior probabilities
m.step3


##compute probabilities loop
Mhash1=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash2=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash3=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

donorlabel=rep("unassigned",length(tempqp[,1]))

for(j in 1:length(tempqp[,1])){
  
  for(k in c(8,9,10)){
    
    if(k==8){
      if(wait.summary.df1$mu[2]>wait.summary.df1$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df1$alpha[1]
        high=wait.summary.df1$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df1$alpha[2]
        high=wait.summary.df1$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    else if(k==9){
      if(wait.summary.df2$mu[2]>wait.summary.df2$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[1]
        high=wait.summary.df2$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[2]
        high=wait.summary.df2$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    else if(k==10){
      if(wait.summary.df3$mu[2]>wait.summary.df3$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[1]
        high=wait.summary.df3$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[2]
        high=wait.summary.df3$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    
  }
  
  P1=K1Pz_ihighgiven_x*K2Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P2=K2Pz_ihighgiven_x*K1Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P3=K3Pz_ihighgiven_x*K1Pz_ilowgiven_x*K2Pz_ilowgiven_x
  MultiP=1-P1-P2-P3
  
  
  if(is.na(P1)==TRUE){}
  else{
    
    if((P1>P2)&(P1>P3)&(P1>MultiP)){
      Mhash1[j,8]=1
      donorlabel[j]="donor_1"
    }
    else if((P2>P1)&(P2>P3)&(P2>MultiP)){
      Mhash2[j,9]=1
      donorlabel[j]="donor_2"
    }
    else if((P3>P1)&(P3>P2)&(P3>MultiP)){
      Mhash3[j,10]=1
      donorlabel[j]="donor_3"
    }
    else{
      donorlabel[j]="none"
    }
    
  }
}

Hhash1=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash2=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash3=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(Mhash1[j,8]>0){
      Hhash1[j,k]=temp[j,k]
    }
    else if(Mhash2[j,9]>0){
      Hhash2[j,k]=temp[j,k]
    }
    else if(Mhash3[j,10]>0){
      Hhash3[j,k]=temp[j,k]
    }
    else{}
    
  }
}

Full=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(((is.na(Hhash1[j,k])==FALSE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==FALSE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==FALSE))){
      Full[j,k]=temp[j,k]
    }
    else{
      
    }
    
  }
  
}

#doublets v singlets
rejected=sum(is.na(Full[,10]))
percentaccepted=100-((Total_T5Cells-rejected)/Total_T5Cells)*100

#Subset gene expression data based on GMMdemux of the HTO matrix
colnames(Full) <- colnames(temp)
row.names(Full) <- row.names(temp)
Full1=na.omit(Full)
#Full1=Full
donormat <- t(as.matrix(donorlabel))
colnames(donormat) <- row.names(temp)

#quality control
CAR_T5 <- Seurat::CreateSeuratObject(counts = CAR_T.data$`Gene Expression`,project = "CD5")
CAR_T5 <- Seurat::PercentageFeatureSet(CAR_T5, "^MT-", col.name = "percent_mito")
CAR_T5 <- Seurat::PercentageFeatureSet(CAR_T5, "^RP[SL]", col.name = "percent_ribo")
feats <- c("nFeature_RNA","nCount_RNA","percent_mito","percent_ribo")

selected_c <- Seurat::WhichCells(CAR_T5, expression = nFeature_RNA > 200)


CAR_T5 <- subset(CAR_T5, cells=selected_c)
high.det.v3 <- Seurat::WhichCells(CAR_T5, expression = nFeature_RNA > 5000)
CAR_T5 <- subset(CAR_T5, cells=setdiff(Seurat::WhichCells(CAR_T5),high.det.v3))

selected_mito <- Seurat::WhichCells(CAR_T5, expression = percent_mito < 5)
selected_ribo <- Seurat::WhichCells(CAR_T5, expression = percent_ribo > 5)


# and subset the object to only keep those cells
CAR_T5 <- subset(CAR_T5, cells = selected_mito)
CAR_T5 <- subset(CAR_T5, cells = selected_ribo)

RnaStore=CAR_T5@assays$RNA$counts
joint.bcs <- intersect(colnames(RnaStore), colnames(t(Full1)))
pbmc.umis <- RnaStore[, joint.bcs]
pbmc.htos <- t(Full1)[, joint.bcs]
pbmc.hashtag <- Seurat::CreateSeuratObject(counts = pbmc.umis,project = "CD5")
pbmc.hashtag[["HTO"]] <- Seurat::CreateAssayObject(counts = pbmc.htos)
CD5scs=pbmc.hashtag
donorlabs=donormat[,joint.bcs]
#Add donor metadata here
CD5scells=Seurat::AddMetaData(CD5scs, donorlabs, col.name = 'Donor')
CD5arrayD1=subset(CD5scells,Donor=='donor_1')
CD5arrayD2=subset(CD5scells,Donor=='donor_2')
CD5arrayD3=subset(CD5scells,Donor=='donor_3')

###CD19 demuxing



##This file loads a list of two S4 vectors. One with RNA counts & GEM barcodes,
#and another with HTOs & barcodes
# Load the CAR-T dataset
CAR_T.data <- Seurat::Read10X(data.dir = "Data/CD19/")
Total_T19Cells=length(CAR_T.data$`Gene Expression`@p)
pbmc.htos <- CAR_T.data$`Antibody Capture`

#doublets v singlets
temp=t(as.matrix(pbmc.htos))+1
tempqp=temp

tempqp[,8]=log(temp[,8]/matrixStats::product((subset(temp,temp[,8]>0)[,8])^(1/Total_T19Cells)))
tempqp[,9]=log(temp[,9]/matrixStats::product((subset(temp,temp[,9]>0)[,9])^(1/Total_T19Cells)))
tempqp[,10]=log(temp[,10]/matrixStats::product((subset(temp,temp[,10]>0)[,10])^(1/Total_T19Cells)))

Denom_arr=c(denom_fn(temp,Total_T19Cells,1),
            denom_fn(temp,Total_T19Cells,2),
            denom_fn(temp,Total_T19Cells,3),
            denom_fn(temp,Total_T19Cells,4),
            denom_fn(temp,Total_T19Cells,5),
            denom_fn(temp,Total_T19Cells,6),
            denom_fn(temp,Total_T19Cells,7),
            denom_fn(temp,Total_T19Cells,8),
            denom_fn(temp,Total_T19Cells,9),
            denom_fn(temp,Total_T19Cells,10))

Denom_arr=c(temp[,1],
            temp[,2],
            temp[,3],
            temp[,4],
            temp[,5],
            temp[,6],
            temp[,7],
            denom_fn(temp,Total_T19Cells,8),
            denom_fn(temp,Total_T19Cells,9),
            denom_fn(temp,Total_T19Cells,10))

tempqp=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
tempqp=lapply(list(1:10), clrfn)[[1]]
tempqp[!is.finite(tempqp)] <- NA

#K means clustering for the multinomal distribution
#Perform this on each normalized hashtag
#Vector of hasthags
h=c(8,9,10)

wait <- tempqp[,h[1]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df1 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df1 %>%
  select(cluster,mu, variance, std)
wait.summary.df1 <- wait.summary.df1 %>%
  mutate(alpha = size / sum(size))
wait.summary.df1 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df1[["mu"]], wait.summary.df1[["std"]],
                     wait.summary.df1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step1[["mu"]], sqrt(m.step1[["var"]]), 
                     m.step1[["alpha"]])
    m.step1 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}

##Display fit and prior probabilities
m.step1

wait <- tempqp[,h[2]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)
wait.summary.df2 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df2 %>%
  select(cluster,mu, variance, std)
wait.summary.df2 <- wait.summary.df2 %>%
  mutate(alpha = size / sum(size))
wait.summary.df2 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df2[["mu"]], wait.summary.df2[["std"]],
                     wait.summary.df2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step2[["mu"]], sqrt(m.step2[["var"]]), 
                     m.step2[["alpha"]])
    m.step2 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
##Display fit and prior probabilities
m.step2

wait <- tempqp[,h[3]]
wait.kmeans <- kmeans(na.omit(wait), 2)
wait.kmeans.cluster <- wait.kmeans$cluster
wait.df <- data_frame(x = na.omit(wait), num=row_number(na.omit(wait)), cluster = wait.kmeans.cluster)

wait.summary.df3 <- wait.df %>%
  group_by(cluster) %>%
  dplyr::summarize(mu = mean(x), variance = var(x), std = sd(x),size=n())
wait.summary.df3 %>%
  select(cluster,mu, variance, std)
wait.summary.df3 <- wait.summary.df3 %>%
  mutate(alpha = size / sum(size))
wait.summary.df3 %>%
  select(cluster, size, alpha)

for (i in 1:50) {
  if (i == 1) {
    # Initialization
    e.step <- e_step(wait, wait.summary.df3[["mu"]], wait.summary.df3[["std"]],
                     wait.summary.df3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    cur.loglik <- e.step[["loglik"]]
    loglik.vector <- e.step[["loglik"]]
  } 
  else {
    # Repeat E and M steps till convergence
    e.step <- e_step(wait, m.step3[["mu"]], sqrt(m.step3[["var"]]), 
                     m.step3[["alpha"]])
    m.step3 <- m_step(wait, e.step[["posterior.df"]])
    loglik.vector <- c(loglik.vector, e.step[["loglik"]])
    
    loglik.diff <- abs((cur.loglik - e.step[["loglik"]]))
    if(loglik.diff < 1e-6) {
      break
    } else {
      cur.loglik <- e.step[["loglik"]]
    }
  }
}
Mhash1=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash2=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Mhash3=matrix(0, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

donorlabel=rep("unassigned",length(tempqp[,1]))

for(j in 1:length(tempqp[,1])){
  
  for(k in c(8,9,10)){
    
    if(k==8){
      if(wait.summary.df1$mu[2]>wait.summary.df1$mu[1]){
        x=tempqp[j,k]
        
        low=wait.summary.df1$alpha[1]
        high=wait.summary.df1$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
        if(is.na(K1Pz_ihighgiven_x)==TRUE){
          print("j")
          print(j)
          print("k")
          print(k)
          print("tempqp[j,k]")
          print(tempqp[j,k])
          print("m.step1$mu[2]")
          print(m.step1$mu[2])
          print("m.step1$mu[1]")
          print(m.step1$mu[1])
          print("m.step1$var[1]")
          print(m.step1$var[1])
          print("m.step1$var[2]")
          print(m.step1$var[2])
          print(K1Pz_ihighgiven_x)
          print(K2Pz_ilowgiven_x)
          print(K3Pz_ilowgiven_x)
          print(wait.summary.df1$alpha[1])
          print(wait.summary.df1$alpha[2])
        }
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df1$alpha[2]
        high=wait.summary.df1$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
        
        if(is.na(K1Pz_ihighgiven_x)==TRUE){
          print("j")
          print(j)
          print("k")
          print(k)
          print("tempqp[j,k]")
          print(tempqp[j,k])
          print("m.step1$mu[2]")
          print(m.step1$mu[2])
          print("m.step1$mu[1]")
          print(m.step1$mu[1])
          print("m.step1$var[1]")
          print(m.step1$var[1])
          print("m.step1$var[2]")
          print(m.step1$var[2])
          print(K1Pz_ihighgiven_x)
          print(K2Pz_ilowgiven_x)
          print(K3Pz_ilowgiven_x)
          print(wait.summary.df1$alpha[1])
          print(wait.summary.df1$alpha[2])
        }
      }
    }
    else if(k==9){
      if(wait.summary.df2$mu[2]>wait.summary.df2$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[1]
        high=wait.summary.df2$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df2$alpha[2]
        high=wait.summary.df2$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    else if(k==10){
      if(wait.summary.df3$mu[2]>wait.summary.df3$mu[1]){
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[1]
        high=wait.summary.df3$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=tempqp[j,k]
        low=wait.summary.df3$alpha[2]
        high=wait.summary.df3$alpha[1]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
    }
    
  }
  
  P1=K1Pz_ihighgiven_x*K2Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P2=K2Pz_ihighgiven_x*K1Pz_ilowgiven_x*K3Pz_ilowgiven_x
  P3=K3Pz_ihighgiven_x*K1Pz_ilowgiven_x*K2Pz_ilowgiven_x
  MultiP=1-P1-P2-P3
  
  
  if(is.na(P1)==TRUE){
    print("j")
    print(j)
    print("k")
    print(k)
    print("tempqp[j,k]")
    print(tempqp[j,k])
    print("m.step1$mu[2]")
    print(m.step1$mu[2])
    print("m.step1$mu[1]")
    print(m.step1$mu[1])
    print("m.step1$var[1]")
    print(m.step1$var[1])
    print("m.step1$var[2]")
    print(m.step1$var[2])
    print(K1Pz_ihighgiven_x)
    print(K2Pz_ilowgiven_x)
    print(K3Pz_ilowgiven_x)
    print(wait.summary.df1$alpha[1])
    print(wait.summary.df1$alpha[2])
  }
  else{
    
    if((P1>P2)&(P1>P3)&(P1>MultiP)){
      Mhash1[j,8]=1
      donorlabel[j]="donor_1"
    }
    else if((P2>P1)&(P2>P3)&(P2>MultiP)){
      Mhash2[j,9]=1
      donorlabel[j]="donor_2"
    }
    else if((P3>P1)&(P3>P2)&(P3>MultiP)){
      Mhash3[j,10]=1
      donorlabel[j]="donor_3"
    }
    else{
      donorlabel[j]="none"
    }
    
  }
}

Hhash1=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash2=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 
Hhash3=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(Mhash1[j,8]>0){
      Hhash1[j,k]=temp[j,k]
    }
    else if(Mhash2[j,9]>0){
      Hhash2[j,k]=temp[j,k]
    }
    else if(Mhash3[j,10]>0){
      Hhash3[j,k]=temp[j,k]
    }
    else{}
    
  }
}

Full=matrix(NA, nrow = dim(temp)[1], ncol = dim(temp)[2]) 

for(j in 1:length(temp[,1])){
  
  for(k in 1:length(temp[1,])){
    
    if(((is.na(Hhash1[j,k])==FALSE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==FALSE)&(is.na(Hhash3[j,k])==TRUE))){
      Full[j,k]=temp[j,k]
    }
    else if(((is.na(Hhash1[j,k])==TRUE)&(is.na(Hhash2[j,k])==TRUE)&(is.na(Hhash3[j,k])==FALSE))){
      Full[j,k]=temp[j,k]
    }
    else{
      
    }
    
  }
  
}
rejected=sum(is.na(Full[,10]))
percentaccepted=100-((Total_T19Cells-rejected)/Total_T19Cells)*100

#Subset gene expression data based on GMMdemux of the HTO matrix
colnames(Full) <- colnames(temp)
row.names(Full) <- row.names(temp)
Full1=na.omit(Full)
donormat <- t(as.matrix(donorlabel))
colnames(donormat) <- row.names(temp)

#QC
CAR_T19 <- Seurat::CreateSeuratObject(counts = CAR_T.data$`Gene Expression`,project = "CD19")
CAR_T19 <- Seurat::PercentageFeatureSet(CAR_T19, "^MT-", col.name = "percent_mito")
CAR_T19 <- Seurat::PercentageFeatureSet(CAR_T19, "^RP[SL]", col.name = "percent_ribo")
feats <- c("nFeature_RNA","nCount_RNA","percent_mito","percent_ribo")

selected_c <- Seurat::WhichCells(CAR_T19, expression = nFeature_RNA > 200)

CAR_T19 <- subset(CAR_T19, cells=selected_c)
high.det.v3 <- Seurat::WhichCells(CAR_T19, expression = nFeature_RNA > 5000)
CAR_T19 <- subset(CAR_T19, cells=setdiff(Seurat::WhichCells(CAR_T19),high.det.v3))

selected_mito <- Seurat::WhichCells(CAR_T19, expression = percent_mito < 5)
selected_ribo <- Seurat::WhichCells(CAR_T19, expression = percent_ribo > 5)

# and subset the object to only keep those cells
CAR_T19 <- subset(CAR_T19, cells = selected_mito)
CAR_T19 <- subset(CAR_T19, cells = selected_ribo)




RnaStore=CAR_T19@assays$RNA$counts
joint.bcs <- intersect(colnames(RnaStore), colnames(t(Full1)))
pbmc.umis <- RnaStore[, joint.bcs]
pbmc.htos <- t(Full1)[, joint.bcs]
pbmc.hashtag <- Seurat::CreateSeuratObject(counts = pbmc.umis,project = "CD19")
pbmc.hashtag[["HTO"]] <- Seurat::CreateAssayObject(counts = pbmc.htos)
CD19scs=pbmc.hashtag
donorlabs=donormat[,joint.bcs]
#Add donor metadata here
CD19scells=Seurat::AddMetaData(CD19scs, donorlabs, col.name = 'Donor')

CD19arrayD1=subset(CD19scells,Donor=='donor_1')
CD19arrayD2=subset(CD19scells,Donor=='donor_2')
CD19arrayD3=subset(CD19scells,Donor=='donor_3')

rm(CD19arrayD1)
rm(CD19arrayD2)
rm(CD5arrayD1)
rm(CD5arrayD2)

###Integration###
set.seed(123)
# split the dataset into a list of 2 seurat objects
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
Seurat::DefaultAssay(immune.integrated) <- "RNA"
D3<-subset(immune.integrated,Donor=="donor_3")
D3[['CellName']]<-colnames(D3)

##Sampling step
D2=D3
rm(D3)

set.seed(2897)
sampleCD5cells<-sample(colnames(subset(D2,orig.ident=="CD5")),3600,replace=FALSE)
sampCD5<-split(sampleCD5cells, 1:3)

sampleCD19cells<-sample(colnames(subset(D2,orig.ident=="CD19")),3600,replace=FALSE)
sampCD19<-split(sampleCD19cells, 1:3)

samp1<-subset(D2, CellName%in%sampCD5$'1' | CellName%in%sampCD19$'1')
samp2<-subset(D2, CellName%in%sampCD5$'2' | CellName%in%sampCD19$'2')
samp3<-subset(D2, CellName%in%sampCD5$'3' | CellName%in%sampCD19$'3')

samp1$Sample<-'sample1_19'
samp1$Sample[samp1$orig.ident=='CD5']<-'sample1_5'
samp2$Sample<-'sample2_19'
samp2$Sample[samp2$orig.ident=='CD5']<-'sample2_5'
samp3$Sample<-'sample3_19'
samp3$Sample[samp3$orig.ident=='CD5']<-'sample3_5'

D2sampled<-merge(samp1, c(samp2, samp3))

DefaultAssay(D2sampled) <- "HTO"
obj.multi.hto <- D2sampled
obj.multi.hto[["RNA"]] <- NULL
obj.multi.hto.sce <- as.SingleCellExperiment(obj.multi.hto)
DefaultAssay(D2sampled) <- "integrated"
obj.multi.rna <- D2sampled
obj.multi.rna[["HTO"]] <- NULL
obj.multi.rna[["RNA"]] <- NULL
obj.multi.rna.sae <- as.SingleCellExperiment(obj.multi.rna)


####Copying the code from Figure 3
D2SSEHTO <- obj.multi.hto.sce
D2SSE<-obj.multi.rna.sae

D2SSE <- scater::runPCA(D2SSE)
D2SSE <- scater::runUMAP(D2SSE)
D2SSE_milo <- Milo(D2SSE)
reducedDim(D2SSE_milo, "UMAP") <- reducedDim(D2SSE_milo, "UMAP")
D2SSE_milo <- buildGraph(D2SSE_milo, k = 20, d = 30,transposed=TRUE)
D2SSE_milo <- makeNhoods(D2SSE_milo, prop = 0.2, k = 20, d=30, refined = TRUE)
D2SSE_milo <- countCells(D2SSE_milo, meta.data = data.frame(colData(D2SSE_milo)), samples='Sample')
D2SSE_design <- data.frame(colData(D2SSE_milo))[,c("Sample", "orig.ident")]
D2SSE_design <- distinct(D2SSE_design)

## Reorder rownames to match columns of nhoodCounts(milo)

D2SSE_milo <- calcNhoodDistance(D2SSE_milo, d=30)
rownames(D2SSE_design) <- D2SSE_design$Sample
D2da_results <- testNhoods(D2SSE_milo, design = ~ orig.ident, design.df = D2SSE_design)
D2SSE_milo <- buildNhoodGraph(D2SSE_milo)

pdf("Figures/FigureS8ATopPanel.pdf",width=7,height=3.5)
plotNhoodGraphDA_modify(D2SSE_milo, D2da_results, alpha=0.05)
dev.off()


D2da_results$NhoodGroup <- as.numeric(D2da_results$SpatialFDR < 0.1 & D2da_results$logFC >0 )
da_nhood_markers <- findNhoodGroupMarkers(D2SSE_milo, D2da_results,aggregate.samples = TRUE, sample_col = "Sample")

head(da_nhood_markers)
## Find groups
D2da_results <- groupNhoods(D2SSE_milo, D2da_results, max.lfc.delta = 10)

pdf("Figures/FigureS8BottomPanel.pdf",width=7,height=3.5)
plotNhoodGroups(D2SSE_milo, D2da_results, layout="UMAP")
dev.off()

nhood_markers <- findNhoodGroupMarkers(D2SSE_milo, D2da_results,  
                                       aggregate.samples = TRUE, sample_col = "Sample")
gr1_markers <- nhood_markers[c("logFC_1", "adj.P.Val_1")] 
colnames(gr1_markers) <- c("logFC", "adj.P.Val")
rownames(gr1_markers)<-nhood_markers$GeneID
markers <- nhood_markers$GeneID[nhood_markers$adj.P.Val_5 < 0.01 & nhood_markers$logFC_5 > 0]
markers1<-(gr1_markers[order(gr1_markers$adj.P.Val), ])

genesD3inmarkers<-c('CCR7', 'SELL', 'LEF1', 'TCF7', 'IL7R',
                    'LAG3', 'TIGIT', 'CTLA4',
                    'GNLY', 'GZMA', 'GZMB', 'GZMH', 'GZMK', 'PRF1', 'CST7', 'CTSC', 'CTSH', 'CTSW', 'FCGR3A',
                    'NKG7', 'NCR3', 'CD69', 'KLRB1', 'KLRC1', 'KLRC2', 'KLRC3', 'KLRC4', 'KLRD1', 'KLRF1', 'KLRG1', 'KLRK1', 'KIR2DL1', 'KIR2DL3', 'KIR2DL4', 'KIR3DL1',
                    'IL2RA', 'IL2RB', 'IL4R', 'TNFRSF1B','TNFRSF4','TNFRSF9', 'TNFRSF18','TNFSF8',
                    'IFNG','TNF','TGFBR3','IL32',
                    'CCL3','CCL4','CCL5','CCL3L1','CCL4L2','CCR4','CCR5','CXCL9','CXCL10','CX3CR1','CXCR3','CXCR6',
                    'IRF1', 'IRF4', 'IRF7', 'IRF8',
                    'LAT', 'ICAM1', 'CD63', 'CD82',
                    'TRAF1', 'TRAF4', 'SOCS1', 'SOCS3', 'CD2', 'CD7', 'CD28', 'CD96', 'CD226',
                    'CD52', 'CD55',
                    'BATF', 'BATF3', 'EOMES', 'GATA3', 'JUN', 'JUNB',
                    'CD4', 'CD8A', 'CD8B', 'CD5', 'FOXP3',
                    'CD74', 'CD83',
                    'SLAMF1', 'SLAMF7', 'FAS',
                    'TRAV12-2', 'TRAV17', 'TRAC', 'TRBV5-6', 'TRBV6-1', 'TRBV6-5', 'TRBV7-9', 'TRBV20-1', 'TRBC1', 'TRBC2', 'TRDV1', 'TRDC', 'TRGV2', 'TRGV3', 'TRGV4', 'TRGV5', 'TRGV7', 'TRGV8', 'TRGV9', 'TRGC2')
markers_pared<-nhood_markers[nhood_markers$GeneID%in%genesD3inmarkers,]
markers_pared<-markers_pared[order(factor(markers_pared$GeneID,levels=genesD3inmarkers)),]
rownames(markers_pared)<-markers_pared$GeneID
heatmapdata<-markers_pared[,c('logFC_1', 'logFC_2', 'logFC_3', 'logFC_4', 'logFC_5')]
col_fun = colorRamp2(c(-1, 0, 1), c("magenta", "black", "yellow"))
rowsplitsD3<-c(rep('A', 5), rep('B', 3), rep('C', 11), rep('D', 16), rep('E', 8), rep('F', 4), rep('G', 12), rep('H', 4), rep('I', 4), rep('J', 9), rep('K', 2), rep('L', 6), rep('M', 5), rep('N', 2), rep('O', 3), rep('P', 20))
pdf("Figures/FigureS8.pdf",width=5,height=20)
Heatmap(as.matrix(heatmapdata), col = col_fun, row_names_gp = grid::gpar(fontsize = 8), row_order = genesD3inmarkers, row_split = rowsplitsD3, cluster_columns = FALSE)
dev.off()



