##This code can be used as a template to reproduce Figure 4 from the paper:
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


#####List of functions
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


plotNhoodGraph_redbluecolorscale_tosatisfy_reviewer <- function(x, layout="UMAP", colour_by=NA, subset.nhoods=NULL, size_range=c(0.5,6),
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
    mycolors <- colorRampPalette(c("navy","blue","blue","lightblue","lightblue","white","lavenderblush2","pink","pink","indianred1","red","red4"))(length(unique(V(nh_graph)$colour_by)))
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
  plotNhoodGraph_redbluecolorscale_tosatisfy_reviewer(x, colour_by = res_column, ... )
}


denom_fn <- function(inputmat,nvar,pos) 
{
  matrixStats::product((subset(inputmat,inputmat[,pos]>0)[,pos]))^(1/nvar)
}

#' Expectation Step of the EM Algorithm
#'
#' Calculate the posterior probabilities (soft labels) that each component
#' has to each data point.
#'
#' sd.vector Vector containing the standard deviations of each component
#' sd.vector Vector containing the mean of each component
#' alpha.vector Vector containing the mixing weights  of each component
#' Named list containing the loglik and posterior.df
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
#' x Input data.
#' posterior.df Posterior probability data.frame.
#' Named list containing the mean (mu), variance (var), and mixing
#' weights (alpha) for each component.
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

##This file loads a list of two S4 vectors. One with SCT counts & GEM barcodes,
#and another with HTOs & barcodes
# Load the CAR-T dataset
Cell.data <- Seurat::Read10X(data.dir = "Data/CD5/")
Ncells=length(Cell.data$`Gene Expression`@p)
Cell.htos <- Cell.data$`Antibody Capture`

#Steps to remove doublets from the data and demultiplex
Copy.htos=t(as.matrix(Cell.htos))+1
Copy.htosqp=Copy.htos

Denom_arr=c(Copy.htos[,1],
            Copy.htos[,2],
            Copy.htos[,3],
            Copy.htos[,4],
            Copy.htos[,5],
            Copy.htos[,6],
            Copy.htos[,7],
            denom_fn(Copy.htos,Ncells,8),
            denom_fn(Copy.htos,Ncells,9),
            denom_fn(Copy.htos,Ncells,10))

clrfn <- function(j){log(Copy.htos[,j]/Denom_arr[j])}
Copy.htosqp=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Copy.htosqp=lapply(list(1:10), clrfn)[[1]]
Copy.htosqp[!is.finite(Copy.htosqp)] <- NA

#K means clustering for the multinomial distribution
#Perform this on each normalized hashtag
#Vector of hashtags
h=c(8,9,10)
wait <- Copy.htosqp[,h[1]]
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

wait <- Copy.htosqp[,h[2]]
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

wait <- Copy.htosqp[,h[3]]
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






##compute probabilities and assign cells to samples based on mixture model distribution
Mhash1=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Mhash2=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Mhash3=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
donorlabel=rep("unassigned",length(Copy.htosqp[,1]))

for(j in 1:length(Copy.htosqp[,1])){
  
  for(k in c(8,9,10)){
    if(k==8){
      if(wait.summary.df1$mu[2]>wait.summary.df1$mu[1]){
        x=Copy.htosqp[j,k]
        low=wait.summary.df1$alpha[1]
        high=wait.summary.df1$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step1$mu[2], sd = m.step1$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step1$mu[1], sd = m.step1$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K1Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K1Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=Copy.htosqp[j,k]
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
        x=Copy.htosqp[j,k]
        low=wait.summary.df2$alpha[1]
        high=wait.summary.df2$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=Copy.htosqp[j,k]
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
        x=Copy.htosqp[j,k]
        low=wait.summary.df3$alpha[1]
        high=wait.summary.df3$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=Copy.htosqp[j,k]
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

Copy.Mhash1=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Copy.Mhash2=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Copy.Mhash3=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 

for(j in 1:length(Copy.htos[,1])){
  
  for(k in 1:length(Copy.htos[1,])){
    
    if(Mhash1[j,8]>0){
      Copy.Mhash1[j,k]=Copy.htos[j,k]
    }
    else if(Mhash2[j,9]>0){
      Copy.Mhash2[j,k]=Copy.htos[j,k]
    }
    else if(Mhash3[j,10]>0){
      Copy.Mhash3[j,k]=Copy.htos[j,k]
    }
    else{}
    
  }
}

Demux.Data=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 

for(j in 1:length(Copy.htos[,1])){
  
  for(k in 1:length(Copy.htos[1,])){
    
    if(((is.na(Copy.Mhash1[j,k])==FALSE)&(is.na(Copy.Mhash2[j,k])==TRUE)&(is.na(Copy.Mhash3[j,k])==TRUE))){
      Demux.Data[j,k]=Copy.htos[j,k]
    }
    else if(((is.na(Copy.Mhash1[j,k])==TRUE)&(is.na(Copy.Mhash2[j,k])==FALSE)&(is.na(Copy.Mhash3[j,k])==TRUE))){
      Demux.Data[j,k]=Copy.htos[j,k]
    }
    else if(((is.na(Copy.Mhash1[j,k])==TRUE)&(is.na(Copy.Mhash2[j,k])==TRUE)&(is.na(Copy.Mhash3[j,k])==FALSE))){
      Demux.Data[j,k]=Copy.htos[j,k]
    }
    else{
      
    }
    
  }
  
}

#doublets v singlets
rejected=sum(is.na(Demux.Data[,10]))
percentaccepted=100-((Ncells-rejected)/Ncells)*100
#Subset gene expression data based on GMMdemux of the HTO matrix
colnames(Demux.Data) <- colnames(Copy.htos)
row.names(Demux.Data) <- row.names(Copy.htos)
donormat <- t(as.matrix(donorlabel))
colnames(donormat) <- row.names(Copy.htos)

#Seurat based quality control for CD5 CAR-T treated cells (CAR_T5) 
CAR_T5 <- Seurat::CreateSeuratObject(counts = Cell.data$`Gene Expression`,project = "CD5")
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
library(Seurat)
RNAStore=GetAssayData(CAR_T5, 'RNA')
joint.bcs <- intersect(colnames(RNAStore), colnames(t(na.omit(Demux.Data))))
pbmc.umis <- RNAStore[, joint.bcs]
Cell.htos <- t(na.omit(Demux.Data))[, joint.bcs]
pbmc.hashtag <- Seurat::CreateSeuratObject(counts = pbmc.umis,project = "CD5")
pbmc.hashtag[["HTO"]] <- Seurat::CreateAssayObject(counts = Cell.htos)
CD5scs=pbmc.hashtag
donorlabs=donormat[,joint.bcs]
#Add donor metadata here
CD5scells=Seurat::AddMetaData(CD5scs, donorlabs, col.name = 'Donor')
CD5arrayD2=subset(CD5scells,Donor=='donor_2')
D2CD5HTO<-CreateAssayObject(GetAssayData(CD5arrayD2, 'HTO'))

###CD19 demuxing



##This file loads a list of two S4 vectors. One with RNA counts & GEM barcodes,
#and another with HTOs & barcodes
# Load the CAR-T dataset
Cell.data <- Seurat::Read10X(data.dir = "Data/CD19/")
Total_T19Cells=length(Cell.data$`Gene Expression`@p)
Cell.htos <- Cell.data$`Antibody Capture`

#doublets v singlets
Copy.htos=t(as.matrix(Cell.htos))+1
Copy.htosqp=Copy.htos

Copy.htosqp[,8]=log(Copy.htos[,8]/matrixStats::product((subset(Copy.htos,Copy.htos[,8]>0)[,8])^(1/Total_T19Cells)))
Copy.htosqp[,9]=log(Copy.htos[,9]/matrixStats::product((subset(Copy.htos,Copy.htos[,9]>0)[,9])^(1/Total_T19Cells)))
Copy.htosqp[,10]=log(Copy.htos[,10]/matrixStats::product((subset(Copy.htos,Copy.htos[,10]>0)[,10])^(1/Total_T19Cells)))

Denom_arr=c(denom_fn(Copy.htos,Total_T19Cells,1),
            denom_fn(Copy.htos,Total_T19Cells,2),
            denom_fn(Copy.htos,Total_T19Cells,3),
            denom_fn(Copy.htos,Total_T19Cells,4),
            denom_fn(Copy.htos,Total_T19Cells,5),
            denom_fn(Copy.htos,Total_T19Cells,6),
            denom_fn(Copy.htos,Total_T19Cells,7),
            denom_fn(Copy.htos,Total_T19Cells,8),
            denom_fn(Copy.htos,Total_T19Cells,9),
            denom_fn(Copy.htos,Total_T19Cells,10))

Denom_arr=c(Copy.htos[,1],
            Copy.htos[,2],
            Copy.htos[,3],
            Copy.htos[,4],
            Copy.htos[,5],
            Copy.htos[,6],
            Copy.htos[,7],
            denom_fn(Copy.htos,Total_T19Cells,8),
            denom_fn(Copy.htos,Total_T19Cells,9),
            denom_fn(Copy.htos,Total_T19Cells,10))

Copy.htosqp=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Copy.htosqp=lapply(list(1:10), clrfn)[[1]]
Copy.htosqp[!is.finite(Copy.htosqp)] <- NA

#K means clustering for the multinomal distribution
#Perform this on each normalized hashtag
#Vector of hasthags
h=c(8,9,10)

wait <- Copy.htosqp[,h[1]]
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

wait <- Copy.htosqp[,h[2]]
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

wait <- Copy.htosqp[,h[3]]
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
Mhash1=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Mhash2=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Mhash3=matrix(0, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 

donorlabel=rep("unassigned",length(Copy.htosqp[,1]))

for(j in 1:length(Copy.htosqp[,1])){
  
  for(k in c(8,9,10)){
    
    if(k==8){
      if(wait.summary.df1$mu[2]>wait.summary.df1$mu[1]){
        x=Copy.htosqp[j,k]
        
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
          print("Copy.htosqp[j,k]")
          print(Copy.htosqp[j,k])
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
        x=Copy.htosqp[j,k]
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
          print("Copy.htosqp[j,k]")
          print(Copy.htosqp[j,k])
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
        x=Copy.htosqp[j,k]
        low=wait.summary.df2$alpha[1]
        high=wait.summary.df2$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step2$mu[2], sd = m.step2$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step2$mu[1], sd = m.step2$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K2Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K2Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=Copy.htosqp[j,k]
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
        x=Copy.htosqp[j,k]
        low=wait.summary.df3$alpha[1]
        high=wait.summary.df3$alpha[2]
        xgivenPz_ihigh = dnorm(x, mean = m.step3$mu[2], sd = m.step3$var[2], log = FALSE)
        xgivenPz_ilow = dnorm(x, mean = m.step3$mu[1], sd = m.step3$var[1], log = FALSE)
        Px_i = xgivenPz_ilow*low + xgivenPz_ihigh*high
        K3Pz_ihighgiven_x = (xgivenPz_ihigh*high)/Px_i
        K3Pz_ilowgiven_x = (xgivenPz_ilow*low)/Px_i
      }
      else{
        x=Copy.htosqp[j,k]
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
    print("Copy.htosqp[j,k]")
    print(Copy.htosqp[j,k])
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

Copy.Mhash1=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Copy.Mhash2=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 
Copy.Mhash3=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 

for(j in 1:length(Copy.htos[,1])){
  
  for(k in 1:length(Copy.htos[1,])){
    
    if(Mhash1[j,8]>0){
      Copy.Mhash1[j,k]=Copy.htos[j,k]
    }
    else if(Mhash2[j,9]>0){
      Copy.Mhash2[j,k]=Copy.htos[j,k]
    }
    else if(Mhash3[j,10]>0){
      Copy.Mhash3[j,k]=Copy.htos[j,k]
    }
    else{}
    
  }
}

Demux.Data=matrix(NA, nrow = dim(Copy.htos)[1], ncol = dim(Copy.htos)[2]) 

for(j in 1:length(Copy.htos[,1])){
  
  for(k in 1:length(Copy.htos[1,])){
    
    if(((is.na(Copy.Mhash1[j,k])==FALSE)&(is.na(Copy.Mhash2[j,k])==TRUE)&(is.na(Copy.Mhash3[j,k])==TRUE))){
      Demux.Data[j,k]=Copy.htos[j,k]
    }
    else if(((is.na(Copy.Mhash1[j,k])==TRUE)&(is.na(Copy.Mhash2[j,k])==FALSE)&(is.na(Copy.Mhash3[j,k])==TRUE))){
      Demux.Data[j,k]=Copy.htos[j,k]
    }
    else if(((is.na(Copy.Mhash1[j,k])==TRUE)&(is.na(Copy.Mhash2[j,k])==TRUE)&(is.na(Copy.Mhash3[j,k])==FALSE))){
      Demux.Data[j,k]=Copy.htos[j,k]
    }
    else{
      
    }
    
  }
  
}
rejected=sum(is.na(Demux.Data[,10]))
percentaccepted=100-((Total_T19Cells-rejected)/Total_T19Cells)*100

#Subset gene expression data based on GMMdemux of the HTO matrix
colnames(Demux.Data) <- colnames(Copy.htos)
row.names(Demux.Data) <- row.names(Copy.htos)
Demux.Data1=na.omit(Demux.Data)
donormat <- t(as.matrix(donorlabel))
colnames(donormat) <- row.names(Copy.htos)

#QC
CAR_T19 <- Seurat::CreateSeuratObject(counts = Cell.data$`Gene Expression`,project = "CD19")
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

rm(Mhash1)
rm(Mhash2)
rm(Mhash3)

RNAStore=GetAssayData(CAR_T19, 'RNA')
joint.bcs <- intersect(colnames(RNAStore), colnames(t(Demux.Data1)))
pbmc.umis <- RNAStore[, joint.bcs]
Cell.htos <- t(Demux.Data1)[, joint.bcs]
pbmc.hashtag <- Seurat::CreateSeuratObject(counts = pbmc.umis,project = "CD19")
pbmc.hashtag[["HTO"]] <- Seurat::CreateAssayObject(counts = Cell.htos)
CD19scs=pbmc.hashtag
donorlabs=donormat[,joint.bcs]
#Add donor metadata here
CD19scells=Seurat::AddMetaData(CD19scs, donorlabs, col.name = 'Donor')
CD19arrayD2=subset(CD19scells,Donor=='donor_2')
D2CD19HTO<-CreateAssayObject(GetAssayData(CD19arrayD2, 'HTO'))


CD19arrayD2 = SCTransform(CD19arrayD2, vst.flavor = 'v1')
CD5arrayD2 = SCTransform(CD5arrayD2, vst.flavor = 'v1')

##Save donor 2 data
#saveRDS(CD19arrayD2,file="CD19arrayD2.rds")
#saveRDS(CD5arrayD2,file="CD5arrayD2.rds")
#rm(Cell.data)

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
Seurat::DefaultAssay(immune.integrated) <- "integrated"
D2<-subset(immune.integrated,Donor=="donor_2")


#find gene expression of mask
###Remove TCR genes before clustering
mask=c("TRBV.","TRAV.","TRDV.","TRDC.","TRDJ.","TRDD.","TRGJ.","TRGD.","TRGV.","TRBC.","TRGC.","TRDC")
SCTDataCD5D2<-GetAssayData(CD5arrayD2, assay = 'SCT')
SCTScaleDataCD5D2<-CD5arrayD2@assays$SCT@scale.data
SCTCountsCD5D2<-CD5arrayD2@assays$SCT@counts
SCTDataCD5D2_sub<-SCTDataCD5D2[!(row.names(SCTDataCD5D2)%in%mask),]
SCTScaleDataCD5D2_sub<-SCTScaleDataCD5D2[!(row.names(SCTScaleDataCD5D2)%in%mask),]
SCTCountsCD5D2_sub<-SCTCountsCD5D2[!(row.names(SCTCountsCD5D2)%in%mask),]
metadataCD5D2<-CD5arrayD2[[]]
metadataCD5D2_sub<-metadataCD5D2[!(row.names(SCTDataCD5D2)%in%mask),]
CD5arrayD2new <- CreateSeuratObject(counts = SCTCountsCD5D2_sub, data = SCTDataCD5D2_sub, project = 'CoCulture', assay = "SCT")
CD5arrayD2new <- AddMetaData(CD5arrayD2new,  metadataCD5D2_sub)

SCTDataCD19D2<-GetAssayData(CD19arrayD2, assay = 'SCT')
SCTScaleDataCD19D2<-CD19arrayD2@assays$SCT@scale.data
SCTCountsCD19D2<-CD19arrayD2@assays$SCT@counts
SCTDataCD19D2_sub<-SCTDataCD19D2[!(row.names(SCTDataCD19D2)%in%mask),]
SCTScaleDataCD19D2_sub<-SCTScaleDataCD19D2[!(row.names(SCTScaleDataCD19D2)%in%mask),]
SCTCountsCD19D2_sub<-SCTCountsCD19D2[!(row.names(SCTCountsCD19D2)%in%mask),]
metadataCD19D2<-CD19arrayD2[[]]
metadataCD19D2_sub<-metadataCD19D2[!(row.names(SCTDataCD19D2)%in%mask),]
CD19arrayD2new <- CreateSeuratObject(counts = SCTCountsCD19D2_sub, data = SCTDataCD19D2_sub, project = 'CoCulture', assay = "SCT")
CD19arrayD2new <- AddMetaData(CD19arrayD2new,  metadataCD19D2_sub)
CD5arrayD2new[['HTO']]<-D2CD5HTO
CD19arrayD2new[['HTO']]<-D2CD19HTO


# split the dataset into a list of 2 seurat objects
immune.list <- list(CD19arrayD2new,CD5arrayD2new)
# normalize and identify variable features for each dataset independently
immune.list <- lapply(X = immune.list, FUN = function(x) {
  #x <-NormalizeData(x)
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

D2<-Seurat::FindVariableFeatures(D2)
D2 <- Seurat::ScaleData(D2, verbose = FALSE)
D2 <- Seurat::RunPCA(D2, npcs = 20, verbose = FALSE)
D2 <- Seurat::RunUMAP(D2, reduction = "pca", dims = 1:20, min.dist=.2 ,n.neighbors=30,spread=.1)
D2 <- Seurat::FindNeighbors(D2, reduction = "pca", dims = 1:20)
D2 <- Seurat::FindClusters(D2, resolution = 0.5)

#' Jaccard similarity calculator
#' 

#'
#' Calculate the jaccard similarity metric for each cluster
#' 
#'
#' Jval Vector of zeroes with length NC
#' all_df Dataframe with treatment and cluster columns
#' Returns Jval, now with calculated jaccard similarities for each cluster

Nc=length(D2$orig.ident)
Jval=rep(0,Nc)
all_df=data.frame(allcells=D2$orig.ident,
                  allclusterno=D2$seurat_clusters)
#' Jaccard similarity calculator
for(L in 1:Nc){
  #print(L)
  if(D2$orig.ident[L]=="CD5"){
    numerator=length(subset(all_df,allcells=="CD5" & allclusterno==all_df$allclusterno[L])$allcells)
    denominator=length(subset(all_df,allcells=="CD5")$allcells)-length(subset(all_df,allcells=="CD5" & allclusterno==all_df$allclusterno[L])$allcells)+length(subset(all_df,allclusterno==all_df$allclusterno[L])$allcells)
    Jval[L]=numerator/denominator
  }
  else if(D2$orig.ident[L]=="CD19"){
    numerator=length(subset(all_df,allcells=="CD19" & allclusterno==all_df$allclusterno[L])$allcells)
    denominator=length(subset(all_df,allcells=="CD19")$allcells)-length(subset(all_df,allcells=="CD19" & allclusterno==all_df$allclusterno[L])$allcells)+length(subset(all_df,allclusterno==all_df$allclusterno[L])$allcells)
    Jval[L]=numerator/denominator
  }
  else{
    print("Error")
  }
}
D2$Jval<-round(Jval, 4)

##Plot the UMAP
pdf("Figure4B.pdf",width=5,height=4)
Seurat::DimPlot(D2, group.by = 'seurat_clusters',pt.size=1.5)
dev.off()

#Jval UMAP
colfunc <- colorRampPalette(c("gray","lightblue","deepskyblue",'darkblue',"black"))
jaccol=colfunc(20)

library(ggplot2)
p = Seurat::DimPlot(D2, split.by = 'orig.ident',group.by = 'Jval',cols = adjustcolor( jaccol, alpha.f = 0.35),pt.size=1)
p 

pdf("Figure4C.pdf",width=9,height=4)
p 
dev.off()


D2@meta.data$CD4Ht=log(D2@assays$HTO@counts[1,])
D2@meta.data$CD8Ht=log(D2@assays$HTO@counts[2,])
D2@meta.data$CD5Ht=log(D2@assays$HTO@counts[3,])
D2@meta.data$CD45RAHt=log(D2@assays$HTO@counts[5,])
D2@meta.data$CD62LHt=log(D2@assays$HTO@counts[7,])
q = Seurat::FeaturePlot(D2, features = 'CD4Ht', split.by = 'orig.ident', max.cutoff = 200, cols = c('yellow', 'red'), keep.scale = 'all', pt.size = 1.5) + theme(legend.position = 'right') 
pdf("CD4HashtagFeatureplot2.pdf",width=10,height=4)
q
dev.off()
q = Seurat::FeaturePlot(D2, features = 'CD8Ht', 
                        split.by = 'orig.ident', 
                        max.cutoff = 400, 
                        cols = c('yellow', 'red'), 
                        keep.scale = 'all', pt.size = 1.5) + theme(legend.position = 'right')
pdf("CD8HashtagFeatureplot2.pdf",width=10,height=4)
q
dev.off()
q = Seurat::FeaturePlot(D2, features = 'CD45RAHt', 
                        split.by = 'orig.ident', 
                        max.cutoff = 150, 
                        cols = c('yellow', 'red'), 
                        keep.scale = 'all', pt.size = 1.5) + theme(legend.position = 'right')
pdf("CD45RAHashtag2.pdf",width=10,height=4)
q 
dev.off()
q = Seurat::FeaturePlot(D2, features = 'CD62LHt', 
                        split.by = 'orig.ident', 
                        max.cutoff = 250, 
                        cols = c('yellow', 'red'), 
                        keep.scale = 'all', pt.size = 1.5) + theme(legend.position = 'right')

pdf("CD62LHashtag2.pdf",width=10,height=4)
q 
dev.off()
q = Seurat::FeaturePlot(D2, features = 'CD5Ht', 
                        split.by = 'orig.ident', 
                        max.cutoff = 100, 
                        cols = c('yellow', 'red'), 
                        keep.scale = 'all', pt.size = 1.5) + theme(legend.position = 'right')
pdf("CD5Hashtag2.pdf",width=10,height=4)
q 
dev.off()
q = Seurat::FeaturePlot(D2, features = 'CD5mRNA', 
                        split.by = 'orig.ident', 
                        cols = c('lightgreen', 'black'), 
                        keep.scale = 'all', pt.size = 1.5, alpha = .7, max.cutoff = 3) + theme(legend.position = 'right')
pdf("D2_CD5SCT2.pdf",width=10,height=4)
q 
dev.off()

CoCulture_markerGenes<-c('CCR7', 'SELL', 'LEF1', 'TCF7',
         'IL2RA', 'IL2RB', 'IL2RG', 'IL12RB2', 'IL15RA', 'IL21R', 'IL23R', 'IL27RA',
         'CD2', 'CD5', 'CD28', 'CD52', 'CD53', 'CD55', 'CD58', 'CD69', 'CD70', 'CD96', 'CD99',
         'CD3D', 'CD3E', 'CD3G',
         'IRF1', 'IRF4', 'IRF9',
         'TRAF1', 'TRAF2', 'TRAF3', 'TRAF4', 'TRAF6', 'TRAFD1', 'SOCS1', 'SOCS2', 'SOCS3',
         'CD6', 'CD44', 'CD63', 'CD81', 'CD82', 'LAT', 'ICAM1',
         'NCR3', 'NKG7', 'KLRB1', 'KLRD1', 'KLRF1', 'KLRG1', 'KLRK1', 'KIR3DL1',
         'IFNG', 'IFNGR1', 'TGFBR3', 'TNFRSF4', 'TNFRSF9', 'TNFRSF14', 'TNFRSF18',
         'CTSC', 'CTSD', 'CTSH', 'CTSW', 'CST7', 'GNLY', 'PRF1', 'GZMA', 'GZMB', 'GZMK', 'GZMM', 'FCGR3A',
         'PDCD1', 'LAG3', 'TIGIT', 
         'CD48', 'SLAMF1', 'SLAMF7',
         'CXCR3', 'CXCL9', 'CCL3', 'CCL4', 'CCL5', 'CCL3L1', 'CCL4L2',
         'EOMES', 'HIF1A', 'BATF', 'BATF3'
         )

fc0<-FoldChange(D2, ident.1 = '0' , features = CoCulture_markerGenes, assay = 'SCT')
fc2<-FoldChange(D2, ident.1 = '2' , features = CoCulture_markerGenes, assay = 'SCT')
fc3<-FoldChange(D2, ident.1 = '3' , features = CoCulture_markerGenes, assay = 'SCT')
fc4<-FoldChange(D2, ident.1 = '4' , features = CoCulture_markerGenes, assay = 'SCT')
fc5<-FoldChange(D2, ident.1 = '5' , features = CoCulture_markerGenes, assay = 'SCT')
heatmapdatafc<-data.frame(row.names = CoCulture_markerGenes, 
                          cluster0=fc0$avg_log2FC,
                          cluster2=fc2$avg_log2FC,
                          cluster3=fc3$avg_log2FC,
                          cluster5=fc5$avg_log2FC, 
                          cluster4=fc4$avg_log2FC)

col_fun = colorRamp2(c(-2, 0, 2), c("magenta", "black", "yellow"))
CoCulture_markerGenes_rowsplits<-c(rep('A', 4), rep('B', 8), rep('C', 11), rep('D',3), rep('E', 3), rep('F', 9), rep('G', 7), rep('H', 8), rep('I', 7), rep('J', 12), rep('K',3), rep('L', 3), rep('M',7), rep('N', 4))
pdf("Figures/Figure4F.pdf",width=20,height=5)
Heatmap(as.matrix(heatmapdatafc), col = col_fun, row_names_gp = grid::gpar(fontsize = 8))
dev.off()
##This is for figure S7
Heatmap(as.matrix(heatmapdatafc), col = col_fun, row_names_gp = grid::gpar(fontsize = 8), row_order = CoCulture_markerGenes, row_split = CoCulture_markerGenes_rowsplits)

##Differential abundance testing with Milo


sampleCD5cells<-sample(colnames(subset(D2,orig.ident=="CD5")),1620,replace=FALSE)
sampCD5<-split(sampleCD5cells, 1:3)

sampleCD19cells<-sample(colnames(subset(D2,orig.ident=="CD19")),1620,replace=FALSE)
sampCD19<-split(sampleCD19cells, 1:3)

D2@meta.data$CellName=colnames(D2)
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

##Create a Milo object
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

###Generate plots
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
plotNhoodGroups(D2SSE_milo, D2da_results, layout="UMAP")
dev.off()

## Find HVGs
nhood_markers <- findNhoodGroupMarkers(D2SSE_milo, D2da_results,  
                                       aggregate.samples = TRUE, sample_col = "Sample")

###SelectGenesforDE - This code selects differentially expressed genes per group - not used in manuscript
# gr1_markers <- nhood_markers[c("logFC_4", "adj.P.Val_4")] 
# colnames(gr1_markers) <- c("logFC", "adj.P.Val")
# rownames(gr1_markers)<-nhood_markers$GeneID
# 
# Genelist=read.csv("MarkerGenes.csv")[,]
# 
# markers <- nhood_markers$GeneID
# markers1<-(gr1_markers[order(gr1_markers$adj.P.Val), ])
# 
# library(EnhancedVolcano)
# pdf("Figures/Figure4H.pdf",width=10,height=8)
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
Genelist=read.csv("MarkerGenes.csv")[,]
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
Heatmap(as.matrix(heatmapdata), col = col_fun, row_names_gp = grid::gpar(fontsize = 8), cluster_columns = FALSE)
rowsplits<-c(rep('A', 5), rep('B', 3), rep('C', 13), rep('D', 16), rep('E', 10), rep('F', 5), rep('G', 12), rep('H', 4), rep('I', 4), rep('J', 9), rep('K', 1), rep('L', 7), rep('M',5), rep('N',1), rep('O',2), rep('P',4))
pdf("Figures/FigureS6D.pdf",width=5,height=20)
Heatmap(as.matrix(heatmapdata), col = col_fun, row_names_gp = grid::gpar(fontsize = 8), cluster_rows = TRUE)
dev.off()


