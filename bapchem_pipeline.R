#All the code used for publication 

# Accessing PubChem Database
  # Include github connection for install; this installs rpubchem repository from CDK-R
  isntall.packages("devtools")
  library(devtools)
  install_github("CDK-R/rpubchem", dependencies=TRUE)
  library(rpubchem)
  library(data.table)

# Retrieving pubchem information regarding assays
# Using AID 540256 as example data set
  bioassay.sum <- get.assay.summary(540256)
  bioassay <- get.assay(540256)


# Filter data set based on activity outcome, active, inactive/inconclusive
library(dplyr)
## Filter by only active cids
active <- filter(bioassay, PUBCHEM.ACTIVITY.OUTCOME == "Active")
## Filter out active for inactive data set
inactive <- filter(bioassay, PUBCHEM.ACTIVITY.OUTCOME != "Active")
## Filter based on "inhibitor" phenotype, to include inconclusives with actives
inhibitor <- filter(bioassay, Phenotype == "Inhibitor")   

# Filter for compounds with AC50 value (Potency for this example) cutoff of 2 uM
potent.set <- as.data.frame(filter(active, Potency <= 2))


# Obtain assay activity percentages for active compounds with potency < 2 uM; appends to filtered data frame
## Have to do in batches of 250 or fewer compounds or else connection times out - pubchem programmatic access limits to 1 minute. If no batch size indicated, defaults to full vector length
      bap <- function(x) {
        data <- c()
        n <- min(length(x$PUBCHEM.CID), 100)
        for(i in seq(1, length(x$PUBCHEM.CID), by = n)) {
          start.index <- i
          end.index <- min(i + n - 1, length(x$PUBCHEM.CID))
          d = setNames(data.table(matrix(NA, nrow=0, ncol = 3)), c("Aid.Active", "Aid.Tested", "BAP"))
          for(j in start.index:end.index) {
            active_in <- length(get.aid.by.cid(x$PUBCHEM.CID[j], type = "active"))
            Sys.sleep(1)
            tested_in <- length(get.aid.by.cid(x$PUBCHEM.CID[j], type = "tested"))
            Sys.sleep(1)
            percent <- 100*active_in/tested_in
            dt <- data.table(active_in, tested_in, percent)
            d <- rbind(d, dt, use.names = F)
          }
          data <- rbind(data, d)
        }
        x <- cbind(x, data)
      }
      
      bap.set <- bap(potent.set)

# The previous function is deprecated due to limited programmatic access; modified rpubchem's get.aid.by.cid to iterate in chuncks
## You can query 500 cids for aid based on outcome in one bulk request, rather than attempting one cid at a time. Much faster queries and doesn't time out
## get.aids.by.cid calls functions from import packages RCurl, RJSONIO, and hidden functions in the rpubchem package

get.aids.by.cid<- function (cid, type = "tested", quiet = TRUE) 
    {
      cid<- paste(cid, collapse = ",")
      if (!(type %in% c("tested", "active", "inactive"))) 
        stop("Invalid type specified")
      if (type == "tested") 
        type <- "all"
      url <- sprintf("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/%s/aids/JSON?aids_type=%s", cid, type)
      if (!quiet) {
        cat("Retrieving from:", url, "\n")
      }
      page <- rpubchem:::.read.url(url)
      if (is.null(page)) {
        warning(sprintf("No data found for %d", cid))
        return(NULL)
      }
      full_json <- RJSONIO::fromJSON(content = page)$InformationList$Information
      all_aids_vec <- sapply(full_json, "[[", "AID")
      return(all_aids_vec)
    }

bap <- function(x) {
  data <- c()
  n <- min(length(x$PUBCHEM.CID), 500)
  for(i in seq(1, length(x$PUBCHEM.CID), by = n)) {
    start.index <- i
    end.index <- min(i + n - 1, length(x$PUBCHEM.CID))
    chunk <- x$PUBCHEM.CID[start.index:end.index]
    active <- get.aids.by.cid(chunk, "active")
    Sys.sleep(0.5)
    tested <- get.aids.by.cid(chunk, "tested")
    Sys.sleep(0.5)
    d = setNames(data.table(matrix(NA, nrow=0, ncol = 3)), c("Aid.Active", "Aid.Tested", "BAP"))
    for(j in 1:length(chunk)) {
      active_in <- length(active[[j]])
      tested_in <- length(tested[[j]])
      percent <- 100*active_in/tested_in
      dt <- data.table(active_in, tested_in, percent)
      d <- rbind(d, dt, use.names = F)
    }
    data <- rbind(data, d)
  }
  x <- cbind(x, data)
}

bap.set <- bap(potent.set)


# Filter for assay specificity cutoff percent
priority <- filter(bap.set, BAP <= 1.5)


# Obtain AIDs in which prioritized compounds are active as a list, where your input is a string of CIDs, e.g. priority$PUBCHEM.CID
aid.active <- function(cid) {
  aidlist <- lapply(cid, function(c) {
    Sys.sleep(0.1) # Delay in BAP call
    get.aids.by.cid(c, type='active')
  })
  names(aidlist) <- cid
  return(aidlist)
}

aidlist <- aid.active(priority$PUBCHEM.CID)

# Add the listed aids back into the data table of priority compounds
priority <- cbind(priority, AIDs = sapply(aidlist, function(x) paste(x, collapse = ", ")))

# Obtain assay names of the active AIDs for each compound into a table, where x= list of aids
aid.names <- function(x){
  n = length(x)
  m = max(lengths(x))
  d <- data.frame(matrix(NA, nrow=m, ncol=n))
  i = NULL
  for(i in 1:n) {
    assay <- lapply(x[[i]], get.assay.summary)
    names <- sapply(assay, function(p) p$Name)
    length(names) <- max(lengths(x))
    df <- as.data.frame(as.matrix(names))
    d[ ,i] <- df
  }
  colnames(d) <- names(x)
  return(d)
}

aidnames <- aid.names(aidlist)


# Can also apply the for loop to probe for assay targets that are included (typically biochemical assays), x = aidlist
    # NULL used when no specific target known or listed
aid.targets <- function(x){
  n = length(x)
  m = max(lengths(x))
  d <- data.frame(matrix(NA, nrow=m, ncol=n))
  i = NULL
  for(i in 1:n) {
    assay <- lapply(x[[i]], get.assay.summary)
    names <- sapply(assay, function(p) unlist(p$Target)["Name"])
    length(names) <- max(lengths(x))
    df <- as.data.frame(as.matrix(names))
    d[ ,i] <- df
  } 
  colnames(d) <- names(x)
  return(d)
}

aidargets <- aid.targets(aidlist)


# File conversions into chemical structural identifiers; relies on ChemmineR
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")
BiocManager::install("ChemmineR")
library(BiocManager)
library(ChemmineR)

# Generating sdf files from pubchem CIDs - but first, make function 
## Function cid2sdf - based on rpubchem retrieved CIDs so that CIDs are unique and can take from data frame
cid2sdf <- function(cid) {
  sdf <- pubchemCidToSDF(as.numeric(cid))
  cid(sdf) <- sdfid(sdf)
  return(sdf)
}

# Converting filtered list of CIDs to sdf 
sdfset <- cid2sdf(priority$PUBCHEM.CID)

# Convert sdf to atom pair and fingerprints (both apfp 1024 bit and fp 64-bit pubchem)
apset <- sdf2ap(sdfset)
apfpset <- desc2fp(apset) #fp set from ap 
fpset <- fp2bit(sdfset) #fp set from sdf



# Cheminformatic pairwise comparisons and hierarchical clustering
## Cheminformatics used to cluster priority compounds used fpset from base64 encoded PubChem fingerprints, although also generate atom pair fingerprints which are more stringent
install.packages("dendextend")
library(dendextend)

# Generate comparison matrix from fp sets, using ChemmineR function fpSim; must be fingerprint
sim.matrix <- function(fpset) {
  sapply(cid(fpset), function(x) fpSim(x=fpset[x], fpset, sorted=FALSE))
}

# Generating similarity matrices from ap and fp sets
sim.ap <- sim.matrix(apfpset)
sim.fp <- sim.matrix(fpset)

# Determine best clustering method of methods used by hclust 
## Function that tests each clustering algorithm for its cophenetic distance (intergroup dissimilarity at which first two). Adapted from ape package.
cor.cophenetic <- function(simmatrix) {
  dist <- as.dist(1-simmatrix)
  method <- data.table(method = c("single", "complete", "average", "ward.D", "ward.D2", "median", "centroid", "mcquitty") )
  hc.cor <- as.data.table(sapply(method$method, function(x) cor(dist, cophenetic(hclust(dist, method = x)))))
  methods <- cbind(method, hc.cor)
  return(methods[which.max(methods$V1),]$method)
}

cor.cophenetic(sim.fp)

# Performing hierarchical clustering of compounds using molecular fingerprints
## First perform hclust function with method determined from cor.cophenetic function, auto calculates by including cor.cophenetic function
## hc used to reorder dataset
hc.fp <- hclust(as.dist(1-sim.fp), method = cor.cophenetic(sim.fp))
hc.ap <- hclust(as.dist(1-sim.ap), method = cor.cophenetic(sim.ap))

# Function so that all you have to input is the similarity matrix
hcluster <- function(sim) {
  hclust(as.dist(1-sim), method = cor.cophenetic(sim))
}

##Generate dendrogram and plot with cutoff to determine the number of chemical clusters
###Can generate dendrogram without separate hclust function too
dend.fp <- as.dendrogram(hc.fp)
plot(dend.fp)
dend.ap <- as.dendrogram(hc.ap)
plot(dend.ap)

# sim2dend function goes straight from similarity matrix to dendrogram automatically calculating highest cophenetic value
sim2dend <- function(simmatrix) {
  as.dendrogram(hclust(as.dist(1-simmatrix), method = cor.cophenetic(simmatrix)))
}

dend <- sim2dend(sim.fp)
plot(dend)

#Reorder similarity matrix to match dendrogram order and get clusters in ascending order
sim.fp1 <- sim.fp[hc.fp$order, hc.fp$order]
dend1 <- sim2dend(sim.fp1)
plot(dend1)

# Plot and determine number of clusters based off of dissimilarity coefficient; cutoff 0.3 default
clusters <- function(d, h=0.3) {
  y <- cut(d, h)$upper
  plot(y)
  n <- attributes(y)$members
  return(n)
}

n <- clusters(dend)

# Can obtain the clusters of each compound in dendrogram
## Function to get cluster numbers of leaves of dendrogram in correct order:
get.cluster.order <- function(d, n){
  as.vector(cutree(d, n)[order.dendrogram(as.dendrogram(d))])
}

get.cluster.order(dend, n)
get.cluster.order(dend1, n)


# Reorder data table to reflect dendrogram order
data.order <- function(x, hc, d, h) {
  n <- clusters(d, h)
  order <- x[match(x$PUBCHEM.CID[hc$order], x$PUBCHEM.CID),]
  phylo <- cbind(Cluster = get.cluster.order(d, n), Leaf = c(1:length(x$PUBCHEM.CID)), order)
  return(phylo)
}

final <- data.order(priority, hc.fp, dend1)

# Plotting heatmap for figure 1
library(gplots)
library(heatmaply) #This provides color palette 
heatmap.2(sim.fp, 
          cexRow = 0.3,
          cexCol = 0.3,
          keysize = 1.2,
          key.title = "Tanimoto 
coefficient",
          scale = "none",
          trace = "none",
          density.info = "none",
          col = "YlGnBu",
          Rowv=dend,
          Colv = dend)
heatmap.2(sim.fp1, 
          margins = c(1,1),
          cexRow = 0.1,
          keysize = 0.7,
          key.title = NA,
          key.title = "Tanimoto Coefficient",
          key.par = par(cex = 0.5),
          scale = "none",
          trace = "none",
          density.info = "none",
          col = "YlGnBu",
          Rowv = dend1,
          Colv = dend1)

# Dendrogram used for hierarchical clustering
library(factoextra)
dend %>%
  fviz_dend(
    type = "rectangle",
    cex = 0.4,
    k = n,
    k_colors = "d3",
    color_labels_by_k = F,
    label_cols = leaf_colors,
    labels_track_height = 0.05,
    repel = T,
    rect = T,
    rect_fill = T,
    rect_border = "d3",
    lower_rect = 0,
    ylab = "Dissimilarity Coefficient (1-Tanimoto)",
    dpi = 800) +
  geom_hline(yintercept = 0.3, lty = "dotted")
plot(dend.plot)

#After selection of compounds, final 30 molecules for in vitro testing
final30 <- data.frame(BCID = c('BC028', 'BC029', 'BC030', 'BC032', 'BC033', 'BC034', 'BC035', 'BC036', 'BC037', 'BC038', 'BC039', 'BC040', 'BC041', 'BC042', 'BC043', 'BC044', 'BC048', 'BC049', 'BC050', 'BC051', 'BC052', 'BC053', 'BC054', 'BC071', 'BC072', 'BC073', 'BC074', 'BC075', 'BC076', 'BC077'),
                PUBCHEM.CID = as.integer(c(3727625, 3706839, 3641147, 6875154, 3427774, 1293582, 6301273, 62920, 9551410, 4887555, 6874016, 135645326, 7293325, 4184895, 17576436, 3761385, 9665599, 2209575, 6890358, 6370397, 15988503, 9551712, 1251601, 6904465, 2114184, 4857708, 4805360, 4881702, 6901783, 3877754)))

final30 <- left_join(final30, final, by = "PUBCHEM.CID")
