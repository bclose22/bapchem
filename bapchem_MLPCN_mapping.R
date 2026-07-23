#+ eval=FALSE

## Accessing PubChem Database to retrieve bioassay information from 
  # Building off of rpubchem package, modifying and updating functions
  # rpubchem installation from github repository CDK-R by Rajarshi Guha
    library(devtools)
    install.github("CDK-R/rpubchem", dependencies=TRUE)
    library(rpubchem)
    library(data.table)
    
    # Retrieving pubchem information regarding assays
    # Using AID 540256 "qHTS for Inhibitors of binding or entry into cells for Lassa Virus"
      bioassay.sum <- get.assay.summary(540256)
      bioassay <- get.assay(540256)
      
    # Downloaded bioassay information for AID 540276 "qHTS for Inhibitors of binding or entry into cells for Marburg Virus"
      marv <- get.assay(540276)
    
    # Filter data sets based on activity outcome
      library(dplyr)
      # Filter by only active cids
        active <- filter(bioassay, PUBCHEM.ACTIVITY.OUTCOME == "Active")
        marv.active <- filter(marv, PUBCHEM.ACTIVITY.OUTCOME == "Active")
      # Filter out active for inactive data set
        inactive <- filter(bioassay, PUBCHEM.ACTIVITY.OUTCOME != "Active")
        marv.inactive <- filter(marv, PUBCHEM.ACTIVITY.OUTCOME != "Active")
      # Filter based on "inhibitor" phenotype, to include inconclusives with actives
        inhibitor <- filter(bioassay, Phenotype == "Inhibitor")

## Mapping MLPCN MLSMR small molecule library to visualize chemical landscape and structural diversity of compounds that were screened in LASV bioassay.
  library(BiocManager)
  library(ChemmineR)
  
    # Converting CIDs to SDFs, but have to modify ChemmineR function to increase throughput for set this large. Used google AI to assist in modifying this function.
      cid2sdf.catch <- function(cid) {
        sdf <- tryCatch({
          batch <- pubchemCidToSDF(as.numeric(cid))
          cid(batch) <- sdfid(batch)
          batch 
        }, error = function(e) {
          # If the batch fails and contains only 1 CID, we can't shrink further; skip it.
            if (length(cid) <= 1) {
              message(sprintf("Skipping invalid or problematic CID: %s", paste(cid, collapse=", ")))
              return(SDFset())
            }
          # If batch > 1 failed, split it in half and try again (Recursive Shrink)
            message(sprintf("Batch of %d failed. Shrinking and retrying...", length(cid)))
            mid <- ceiling(length(cid) / 2)
            part1 <- cid[1:mid]
            part2 <- cid[(mid + 1):length(cid)]
          # Combine results from both halves
            return(c(cid2sdf.catch(part1), cid2sdf.catch(part2)))
          })
        return(sdf)
      }
    
    # Full MLPCN sdf calls
      mlpcn.sdf <- cid2sdf.catch(bioassay$PUBCHEM.CID)
      # Convert sdf files to PubChem 881-bit fingerprints. Then transform binary bit fingerprints into matrix 
        mlpcn.fp <- fp2bit(mlpcn.sdf)
        mlpcn.fp.mat <- as.matrix(mlpcn.fp)
      
      # Removal of non-variance fingerprint bits
        mlpcn.fp.mat1 <- mlpcn.fp.mat[, apply(mlpcn.fp.mat, 2, var) > 0]
        mlpcn.cid <- as.numeric(rownames(mlpcn.fp.mat1))

## Running PCA on full library variance matrix
    pca_mlpcn <- prcomp(mlpcn.fp.mat1, scale. = TRUE)
  
  # Calculate variance explained by each component to identify "elbow" and select optimal PCs 
    pca_variance <- pca_mlpcn$sdev^2 / sum(pca_mlpcn$sdev^2)
    
    plot(pca_variance[1:250], type = "b", 
         xlab = "Principal Component", 
         ylab = "Proportion of Variance Explained",
         main = "Scree Plot")
    
    # Find how many PCs are needed for 70% variance
      cumulative_variance <- cumsum(pca_variance)
      num_pcs <- which(cumulative_variance >= 0.70)[1] 
      print(paste("Number of PCs for 70% variance:", num_pcs))
      print(paste("Variance explained by 100 PCs:", cumulative_variance[100]))
  
## UMAP embedding generation from top 100 PCs that account for 68% of variance
  library(uwot)
  
  # Running UMAP on dimensionality reduced PCA. 
    # Using n_neighbors = 156, minimum distance = 0.2, and euclidean linear metric that uses numeric data rather than binary data sets like fingerprints.
      pca.input <- pca_mlpcn$x[, 1:100]
      
      umap_mlpcn_pca <- umap(
        pca_input,
        n_neighbors = 15,
        min_dist = 0.2,
        metric = "euclidean",
        n_threads = 6
      )

    # To overlap LASV and MARV actives of MLPCN
    # Create True/false activity flags
      lasv.active.cid <- active$PUBCHEM.CID
      marv.active.cid <- marv.active$PUBCHEM.CID
      lasv.actives <- mlpcn.cid %in% lasv.active.cid
      marv.actives <- mlpcn.cid %in% marv.active.cid
      
    # Create UMAP data frame
      umap.pca.df <- data.frame(id = row.names(umap_mlpcn_pca),
                                UMAP1 = umap_mlpcn_pca[,1],
                                UMAP2 = umap_mlpcn_pca[,2],
                                LASV = lasv.actives,
                                MARV = marv.actives
      )
      
      # Create combined category for LASV/MARV cross activity
        umap.pca.df$Category <- "Inactive"
        umap.pca.df$Category[umap.pca.df$LASV] <- "LASV"
        umap.pca.df$Category[umap.pca.df$MARV] <- "MARV"
        umap.pca.df$Category[umap.pca.df$LASV & umap.pca.df$MARV] <- "Both"
        umap.pca.df$Category <- factor(umap.pca.df$Category,
                                       levels = c("Inactive", "MARV", "LASV", "Both"))
        
        # Assigning Active/inactive names instead of T/F
          umap.pca.df$LASV[umap.pca.df$LASV == "FALSE"] <- "Inactive"
          umap.pca.df$LASV[umap.pca.df$LASV == "TRUE"] <- "Active"
          umap.pca.df$LASV <- factor(umap.pca.df$LASV,
                                     levels = c("Inactive", "Active"))
          
    # There's a problematic compound in the UMAP embedding. This is to remove it and adjust the data set
      missing_from_umap <- setdiff(as.character(bioassay$PUBCHEM.CID), 
                                 as.character(umap.pca.df$CID))
      print(missing_from_umap)
    # Clean bioassay data frame to remove compound 
      bioassay <- filter(bioassay, PUBCHEM.CID != 3000000)  
    
    # Add bioassay results from LASV screen to table
      umap.pca.df$LASV_Outcome <- bioassay$PUBCHEM.ACTIVITY.OUTCOME
      umap.pca.df$Potency <- bioassay$Potency
      umap.pca.df$Activity_Score <- bioassay$PUBCHEM.ACTIVITY.SCORE
      umap.pca.df$CurveClass <- bioassay$Fit.CurveClass
      umap.pca.df$SMILES <- bioassay$PUBCHEM.EXT.DATASOURCE.SMILES

      
  ## Plotting MLPCN MLSMR UMAP embedding
    library(ggplot2)
    library(dplyr)
    library(ggpointdensity)
  
    # Plotting compound landscape as density heatmap to visualize structural patterns and biases.
      # Method kde2d to calculate density used for large datasets that fits a smooth 2D Gaussian bell-curve over dataset as grid.
      ggplot(arrange(umap.pca.df, Category), aes(UMAP1, UMAP2)) +
        geom_pointdensity(size = 0.1) +
        scale_color_viridis_c(option = "viridis") +
        theme_classic()
  
  ## Adding physicochemical properties to evaluate drug-likeness of library. Extracting properties from SDF
      umap.pca.df$MW = MW(mlpcn.sdf)
      umap.pca.df$AtomCount = as.numeric(rowSums(atomcountMA(mlpcn.sdf)))
      umap.pca.df$LogP = as.numeric(datablocktag(mlpcn.sdf, "PUBCHEM_XLOGP3_AA"))
      umap.pca.df$HBD = as.numeric(datablocktag(mlpcn.sdf, "PUBCHEM_CACTVS_HBOND_DONOR"))
      umap.pca.df$HBA = as.numeric(datablocktag(mlpcn.sdf, "PUBCHEM_CACTVS_HBOND_ACCEPTOR"))
      umap.pca.df$TPSA = as.numeric(datablocktag(mlpcn.sdf, "PUBCHEM_CACTVS_TPSA"))
      umap.pca.df$RotB = as.numeric(datablocktag(mlpcn.sdf, "PUBCHEM_CACTVS_ROTATABLE_BOND"))
      umap.pca.df$Rings = as.numeric(rings(mlpcn.sdf, type = "count", inner = TRUE))
    
    # Lipinski's Rule of 5 compliance:
      # Calculating violations. Some are NA because LogP could not be extracted.
        umap.pca.df$Lipinski_violations <-
          (umap.pca.df$MW > 500) +
          (umap.pca.df$LogP > 5) +
          (umap.pca.df$HBD > 5) +
          (umap.pca.df$HBA > 10)
      # Evaluating compliance
        umap.pca.df$DrugLike_Lipinski <- ifelse(
          umap.pca.df$Lipinski_violations == 0 ,  "Fully compliant",
          ifelse(umap.pca.df$Lipinski_violations <= 1,
                 "Borderline",
                 "Non-compliant")
        )
      # Annotating library UMAP by Lipinski's Rules compliance 
        ggplot(arrange(umap.pca.df, DrugLike_Lipinski), aes(UMAP1, UMAP2, color = DrugLike_Lipinski)) +
          geom_point(size = 0.1, alpha = 0.05) +
          scale_color_manual(values = c(
            "NA" = "grey",
            "Borderline" = "#36AFFF",
            "Fully compliant" = "#A8ED00",
            "Non-compliant" = "#EE00EE"
          ),
          name = NULL) +
          theme_classic() +
          guides(color = "none") +
          facet_wrap(~DrugLike_Lipinski, ncol = 1)
        
    # Veber's Rules compliance:
      # Calculating violations
        umap.pca.df$Veber_violations <-
          (umap.pca.df$TPSA > 140) +
          (umap.pca.df$RotB > 10)
      # Evaluating compliance
        umap.pca.df$DrugLike_Veber <- ifelse(
          umap.pca.df$Veber_violations == 0 ,  "Fully compliant",
          ifelse(umap.pca.df$Veber_violations <= 1,
                 "Borderline",
                 "Non-compliant")
        )
      # Annotating library UMAP by Veber's Rules compliance 
        ggplot(arrange(umap.pca.df, DrugLike_Veber), aes(UMAP1, UMAP2, color = DrugLike_Veber)) +
          geom_point(size = 0.1, alpha = 0.05) +
          scale_color_manual(values = c(
            "NA" = "grey",
            "Borderline" = "#36AFFF",
            "Fully compliant" = "#A8ED00",
            "Non-compliant" = "#EE00EE"
          ),
          name = NULL) +
          theme_classic() +
          guides(color = "none") +
          facet_wrap(~DrugLike_Veber, ncol = 1)
        
    # Ghose Filters compliance:
      # Calculating violations. Some are NA because LogP could not be extracted.
        umap.pca.df$Ghose_violations <- 
          (umap.pca.df$MW < 160 | umap.pca.df$MW > 480) +
          (umap.pca.df$LogP < -0.4 | umap.pca.df$LogP > 5.6) +
          (umap.pca.df$AtomCount < 20 | umap.pca.df$AtomCount > 70)
      # Evaluating compliance
        umap.pca.df$DrugLike_Ghose <- ifelse(
          umap.pca.df$Ghose_violations == 0 ,  "Fully compliant",
          ifelse(umap.pca.df$Ghose_violations <= 1,
                 "Borderline",
                 "Non-compliant")
        )
      # Annotating library UMAP by Ghose Filter compliance 
        ggplot(arrange(umap.pca.df, DrugLike_Ghose), aes(UMAP1, UMAP2, color = DrugLike_Ghose)) +
          geom_point(size = 0.1, alpha = 0.05) +
          scale_color_manual(values = c(
            "NA" = "grey",
            "Borderline" = "#36AFFF",
            "Fully compliant" = "#A8ED00",
            "Non-compliant" = "#EE00EE"
          ),
          name = NULL) +
          theme_classic() +
          guides(color = "none") +
          facet_wrap(~DrugLike_Ghose, ncol = 1)
        
    # Oprea's Lead-like filters compliance:
      # Calculating violations. Some are NA because LogP could not be extracted.
        umap.pca.df$LeadLike_violations <-
          (umap.pca.df$MW > 450) +
          (umap.pca.df$LogP > 4.5) +
          (umap.pca.df$RotB > 8) +
          (umap.pca.df$Rings < 1 | umap.pca.df$Rings > 4)
      # Evaluating compliance
        umap.pca.df$LeadLike_Class <- ifelse(
          umap.pca.df$LeadLike_violations == 0, "Fully compliant",
          ifelse(umap.pca.df$LeadLike_violations <= 1,
                 "Borderline",
                 "Non-compliant")
        )
      # Annotating library UMAP by Oprea Lead-like compliance 
        ggplot(arrange(umap.pca.df, LeadLike_Class), aes(UMAP1, UMAP2, color = LeadLike_Class)) +
          geom_point(size = 0.1, alpha = 0.05) +
          scale_color_manual(values = c(
            "NA" = "grey",
            "Borderline" = "#36AFFF",
            "Fully compliant" = "#A8ED00",
            "Non-compliant" = "#EE00EE"
          ),
          name = NULL) +
          theme_classic() +
          guides(color = "none") +
          facet_wrap(~LeadLike_Class, ncol = 1)
        
    ## Plotting Venn diagram of overlap of drug-like full compliance
        library(VennDiagram)
        
        lipinski.cids <- umap.pca.df %>%
          filter(DrugLike_Lipinski == "Fully compliant") %>%
          select(CID, DrugLike_Lipinski)
        veber.cids <- umap.pca.df %>%
          filter(DrugLike_Veber == "Fully compliant") %>%
          select(CID, DrugLike_Veber)
        ghose.cids <- umap.pca.df %>%
          filter(DrugLike_Ghose == "Fully compliant") %>%
          select(CID, DrugLike_Ghose)
        lead.cids <- umap.pca.df %>%
          filter(LeadLike_Class == "Fully compliant") %>%
          select(CID, LeadLike_Class)
        
        druglike.overlap <- list(
          "Lipinski" = lipinski.cids$CID,
          "Veber" = veber.cids$CID,
          "Ghose" = ghose.cids$CID,
          "Leadlike" = lead.cids$CID
        )
        
      # Function to plot on new pages  
        display_venn <- function(x, ...){
          grid::grid.newpage()
          grid.draw(VennDiagram::venn.diagram(x, filename = NULL, disable.logging =T, ...))
        }
        
        display_venn(druglike.overlap,
                     fill = brewer.pal(4, "Paired"),
                     cat.fontface = "bold")


## Annotating UMAP embedding by qHTS activity outcomes to visualize LASV and MARV overlap in full library landscape.
  # Visualizing actives from both LASV and MARV as well as overlap of the two asssay results
    ggplot(arrange(umap.pca.df, Category), aes(UMAP1, UMAP2, color = Category, alpha = Category)) +
      geom_point(size = 0.1) +
      scale_color_manual(values = c(
        "Inactive" = "grey90",
        "LASV" = "#3041DB",
        "MARV" = "#97DB30",
        "Both" = "#CA30DB"
      )) +
      scale_alpha_manual(values = c(
        "Inactive" = 0.2,
        "LASV" = 0.3,
        "MARV" = 0.3,
        "Both" = 0.4
      ) ) +
      guides(alpha = "none", color = guide_legend(override.aes = list(size = 2))) +
      theme_classic() +
      facet_wrap(~Category, nrow = 1) 
  
  # Venn diagram demonstrate active compound overlap
    # Getting overlap of compounds that have potency <= 2 uM in both LASV and MARV assays
      active.overlap <- list(
        "LASV" = active$PUBCHEM.SID,
        "MARV" = marv.active$PUBCHEM.SID
        )
      display_venn <- function(x, ...){
        grid::grid.newpage()
        grid.draw(VennDiagram::venn.diagram(x, filename = NULL, disable.logging =T, ...))
      }

      
      
## BAP prioritization pipeline. Data mining PubChem to counter screen LASV entry inhibitors by potency, database activity, and structural diversity
  library(rpubchem)
  
  # Filter by potency, excluding compounds with potency AC50 value > 2 uM.
    potent.set <- as.data.frame(filter(active, Potency <= 2))
    
## Extract AIDs for which each compound is termed "active" in PubChem. 
  # This uses an updated version of get.aid.by.cid from PubChem, so that it doesn't use hidden and deprecated functions, and updates the PUG-REST API requests to modern functionality.
  # Incorporates POST requests to PubChem to increase throughput and efficiency.
    aid.by.cid <- function(cid, type = "all", quiet = TRUE) {
      if (!(type %in% c("all", "active", "inactive"))) 
        stop("Invalid type specified")
      # Base url for POST request to PubChem
        url <- sprintf("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/aids/JSON?aids_type=%s", type)
      # Body of reques: CIDs as comma separated string and aid type passed as separate body parameter
        body.params <- list(
          cid = paste(cid, collapse = ",")
        )
      # Perform POST request
        response <- tryCatch({
          httr::POST(url, body = body.params, encode = "form")
        }, error = function(e){
          if (!quiet) message("Connection failed: ", e$message)
          return(NULL)
        })
        if (is.null(response) || httr::status_code(response) !=200) return(NULL)
      # Return full list from parsed JSON content
        raw_text <- httr::content(response, as = "text", encoding = "UTF-8")
        result <- jsonlite::fromJSON(raw_text)
        return(result$InformationList$Information$AID)
    }
  
## BAP function obtains compound's PubChem bioassay activity percentage (BAP). 
  # Uses aid.by.cid to query 1000 cids in one bulk request. Much faster queries than using nested for loops or iterative access to PubChem for every cid. 
  # Also extracts the AIDs in which each compound is active and returns as string in data frame.
    bap <- function(x) {
      data <- c()
      n <- min(length(x$PUBCHEM.CID), 1000)
      for(i in seq(1, length(x$PUBCHEM.CID), by = n)) {
        start.index <- i
        end.index <- min(i + n - 1, length(x$PUBCHEM.CID))
        chunk <- x$PUBCHEM.CID[start.index:end.index]
        active <- aid.by.cid(chunk, "active")
        active.count <- lengths(active)
        Sys.sleep(0.5)
        tested <- aid.by.cid(chunk, "all")
        tested.count <- lengths(tested)
        Sys.sleep(0.5)
        d = data.frame(
          Aid.Active = active.count,
          Aid.Tested = tested.count,
          BAP = 100*active.count/tested.count,
          AIDs = sapply(active, function(x) paste(x, collapse = ","))
        )
        data <- rbind(data, d)
      }
      x <- cbind(x, data)
      return(x)
    }
    
  # Calculation of BAP values for potent LASV actives
    bap.set <- bap(potent.set)
    
  # Filter data frame for BAP assay specificity threshold of 1.5%.
    priority <- filter(bap.set, BAP <= 1.5)
    
## Function to extract AID information for set of CIDs, specified by outcome. 
  # Outputs as matrix with columns including AID, Assay Title, Assay Type, Target information, and Activity outcome
    # Getting all tested assay information in matrix form
      aid.info.by.cid <- function(cid, type = "all") {
        cid<- paste(cid, collapse = ",")
        url <- sprintf("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/%s/assaysummary/JSON", cid)
        result <- tryCatch({
          jsonlite::fromJSON(url, simplifyVector = FALSE)
        }, error = function(e) {
          message("Request failed:", e$message)
          return(NULL)
        })
        if(is.null(result)) return(NULL)
        col_titles <- result$Table$Columns$Column
        row_data <- result$Table$Row  
        row_unlist <- lapply(row_data, function(row) unlist(row$Cell))
        # Stack row data 
          aid_matrix <- do.call(rbind, row_unlist)
          colnames(aid_matrix) <- col_titles
        if(type =="active") {
          aid_matrix <- aid_matrix[aid_matrix[,"Activity Outcome"] == "Active", , drop = F]
        } else if(type == "inactive") {
          aid_matrix <- aid_matrix[aid_matrix[,"Activity Outcome"] == "Inactive", , drop = F]
        } else if(type == "inconclusive") {
          aid_matrix <- aid_matrix[aid_matrix[,"Activity Outcome"] %in% c("Inconclusive", "Unspecified"), , drop = F]
        } else {
          aid_matrix <- aid_matrix
        }
        return(aid_matrix)
      }
      
    priority.BAP.info <- aid.info.by.cid(priority$PUBCHEM.CID, )

      
## Cheminformatics analyses of BAP-prioritized compounds
  # File conversions from CIDs
    library(BiocManager)
    library(ChemmineR)
    
    # Function cid2sdf - based on rpubchem retrieved CIDs so that CIDs are unique.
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
      
      
## Cheminformatic pairwise comparisons and hierarchical clustering
  # Cheminformatics used to cluster priority compounds used fpset from base64 encoded PubChem fingerprints, although also generate atom pair fingerprints which are more stringent.
    install.packages("dendextend")
    library(dendextend)
    
  # Generate comparison matrix from fp sets, using ChemmineR function fpSim; must be fingerprint
    sim.matrix <- function(fpset) {
      sapply(cid(fpset), function(x) fpSim(x=fpset[x], fpset, sorted=FALSE))
    }
    
  # Generating similarity matrices from ap and fp sets
    sim.ap <- sim.matrix(apfpset)
    sim.fp <- sim.matrix(fpset)
    
## Determine best clustering method of methods used by hclust 
  # Function that tests each clustering algorithm for its cophenetic distance (intergroup dissimilarity at which first two). Adapted from ape package.
    cor.cophenetic <- function(simmatrix) {
      dist <- as.dist(1-simmatrix)
      method <- data.table(method = c("single", "complete", "average", "ward.D", "ward.D2", "median", "centroid", "mcquitty") )
      hc.cor <- as.data.table(sapply(method$method, function(x) cor(dist, cophenetic(hclust(dist, method = x)))))
      methods <- cbind(method, hc.cor)
      return(methods[which.max(methods$V1),]$method)
    }
    
    cor.cophenetic(sim.fp)
    
## Performing hierarchical clustering of compounds using molecular fingerprints
  # First perform hclust function with method determined from cor.cophenetic function, auto calculates by including cor.cophenetic function
  # hc used to reorder dataset
    hc.fp <- hclust(as.dist(1-sim.fp), method = cor.cophenetic(sim.fp))
    hc.ap <- hclust(as.dist(1-sim.ap), method = cor.cophenetic(sim.ap))
    
  # Function so that all you have to input is the similarity matrix
    hcluster <- function(sim) {
      hclust(as.dist(1-sim), method = cor.cophenetic(sim))
    }
    
## Generate dendrogram and plot with cutoff to determine the number of chemical clusters
  # Can generate dendrogram without separate hclust function too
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
    
  # Plot and determine number of clusters based off of dissimilarity coefficient; cutoff 0.3 default
    clusters <- function(d, h=0.3) {
      y <- cut(d, h)$upper
      plot(y)
      n <- attributes(y)$members
      return(n)
    }
    
    n <- clusters(dend)
    
  # Can obtain the clusters of each compound in dendrogram
    # Function to get cluster numbers of leaves of dendrogram in correct order:
      get.cluster.order <- function(d, n){
        as.vector(cutree(d, n)[order.dendrogram(as.dendrogram(d))])
      }
    
      get.cluster.order(dend, n)
    
  # Reorder similarity matrix to match dendrogram order and get clusters in ascending order
    sim.fp1 <- sim.fp[hc.fp$order, hc.fp$order]
    dend1 <- sim2dend(sim.fp1)
    plot(dend1)
    get.cluster.order(dend1, n)
    
  # Reorder data table to reflect dendrogram order
    data.order <- function(x, hc, d, h) {
      n <- clusters(d, h)
      order <- x[match(x$PUBCHEM.CID[hc$order], x$PUBCHEM.CID),]
      phylo <- cbind(Cluster = get.cluster.order(d, n), Leaf = c(1:length(x$PUBCHEM.CID)), order)
      return(phylo)
    }
    
    final <- data.order(priority, hc.fp, dend1, 0.3)
    
## Plotting heatmap for figure 1
  library(gplots)
  library(heatmaply) #This provides color palette 
  # Heatmap of original similarity matrix 
    heatmap.2(sim.fp, 
              cexRow = 0.3,
              cexCol = 0.3,
              keysize = 1.2,
              key.title = "Tanimoto 
coefficient",
              scale = "none",
              trace = "none",
              density.info = "none",
              col = "YlGnBu")
  
  # Heatmap of reordered similarity matrix to reflect dendrogram order  
    heatmap.2(sim.fp1, 
              cexRow = 0.3,
              cexCol = 0.3,
              keysize = 1.2,
              key.title = "Tanimoto 
coefficient",
              scale = "none",
              trace = "none",
              density.info = "none",
              col = "YlGnBu",
              Rowv=dend1,
              Colv = dend1)
    
  ## Dendrogram used for hierarchical clustering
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
      
## After selection of compounds, final 30 molecules for in vitro testing
    final30 <- data.frame(BCID = c('BC028', 'BC029', 'BC030', 'BC032', 'BC033', 'BC034', 'BC035', 'BC036', 'BC037', 'BC038', 'BC039', 'BC040', 'BC041', 'BC042', 'BC043', 'BC044', 'BC048', 'BC049', 'BC050', 'BC051', 'BC052', 'BC053', 'BC054', 'BC071', 'BC072', 'BC073', 'BC074', 'BC075', 'BC076', 'BC077'),
                          PUBCHEM.CID = as.integer(c(3727625, 3706839, 3641147, 6875154, 3427774, 1293582, 6301273, 62920, 9551410, 4887555, 6874016, 135645326, 7293325, 4184895, 17576436, 3761385, 9665599, 2209575, 6890358, 6370397, 15988503, 9551712, 1251601, 6904465, 2114184, 4857708, 4805360, 4881702, 6901783, 3877754)))
    
    final30 <- left_join(final30, final, by = "PUBCHEM.CID")


## Annotating MLPCN MLSMR UMAP embedding to visualize screening results and BAP prioritization.
  # Running BAP on entire MLPCN MLSMR library
    bioassay.bap <- bap(bioassay)
  # Create combined category for LASV actives and BAP prioritized 
    umap.pca.df$BAP_Priority <- mlpcn.cid %in% priority.cid
    umap.pca.df$BAP <- "Inactive"
    umap.pca.df$BAP[umap.pca.df$LASV] <-"Active"
    umap.pca.df$BAP[umap.pca.df$BAP_Priority & umap.pca.df$LASV] <- "Priority"
    umap.pca.df$BAP <- factor(umap.pca.df$BAP,
                              levels = c("Inactive", "Active", "Priority"))
    
    # Annotate UMAP by BAP prioritization status
      ggplot(arrange(umap.pca.df, BAP), aes(UMAP1, UMAP2, color = BAP)) +
        geom_point(size = 0.4, shape = 16, alpha = 0.8) +
        scale_color_manual(values = c(
          "Inactive" = "grey85",
          "Active" = "#4856D9",
          "Priority" = "red")) +
        guides(color = "none", x = guide_axis(title = NULL), y = guide_axis(title = NULL)) +
        facet_wrap(~BAP, nrow = 1) +
        theme_classic()
      
## Evaluating physicochemical properties depending on assay outcome and BAP prioritization status.
    # Add BAP data to data frame
      umap.pca.df$BAP_Percent <- bioassay$BAP
      umap.pca.df$BAP_Percent_NA <- umap.pca.df$BAP_Percent
      umap.pca.df$BAP_Percent_NA[umap.pca.df$BAP_Percent_NA == 0] <- NA
      umap.pca.df$BAP_Pass <- ifelse(umap.pca.df$BAP_Percent <= 1.5, "Pass", "Fail")
      umap.pca.df$BAP_Pass_NA <- ifelse(umap.pca.df$BAP_Percent_NA <= 1.5, "Pass", "Fail")
      umap.pca.df$BAP_Pass_NA[is.na(umap.pca.df$BAP_Pass_NA)] <- "N/A"
      umap.pca.df$BAP_Pass_NA <- factor(umap.pca.df$BAP_Pass_NA, 
                                        levels = c("Pass", "Fail", "N/A"))
    
    ## Generating violin plots. Original code was much longer.
      # Variables to plot
        plot_vars <- c("MW", "LogP", "AtomCount", "HBD", "HBA", "TPSA", "RotB", "Rings")
      # Axis labels
        facet_labels <- c(MW = "MW", LogP = "LogP", AtomCount = "Atom Count", HBD = "HBD", HBA = "HBA", TPSA = "TPSA (Å)", RotB = "RotB", Rings = "Rings")
      
      # Convert to long format
        umap.long <- umap.pca.df %>%
          pivot_longer(cols = all_of(plot_vars),
                       names_to = "Property",
                       values_to = "Value")
      # Statistical unpaired t-tests
        stat.test <- umap.long %>%
          filter(BAP_Pass_NA %in% c("Pass", "Fail")) %>%
          group_by(Property, LASV_Outcome) %>%
          t_test(Value ~ BAP_Pass_NA, paired = FALSE) %>%
          add_significance() %>%
          add_xy_position(x = "LASV_Outcome", dodge = 0.8, fun = "max", step.increase = 0.1)
      # Faceted violin plot
        ggplot(umap.long, aes(x=LASV_Outcome, y=Value, fill=BAP_Pass_NA)) +
          geom_violin(scale = "width") +
          facet_wrap(~Property, ncol = 4, scales = "free_y", labeller = labeller(Property = facet_labels)) +
          stat_pvalue_manual(stat.test,
            label = "p.signif",
            hide.ns = TRUE,
            tip.length = 0.01) +
          scale_fill_manual(values = c(
            "Pass" = "#C1A1FF",
            "Fail" = "#000047",
            "N/A"  = "grey90"),
            name = "BAP\nFilter") +
          labs(x=NULL, y=NULL) +
          theme_classic() +
          theme(strip.text = element_text(face = "bold"),
                axis.title = element_text(size = 12, face = "bold"),
                axis.text.x = element_text(face = "bold"),
                legend.title = element_text(face = "bold"))
        