An R-based pipeline for compound prioritization using PubChem bioassay data and cheminformatics analysis. The script combines empirical biological data from existing bioassays in the database to inform promiscuity as well as cheminformatics clustering of structurally similar compound candidates to identify effective molecular scaffolds. Builds on rpubchem package to retrieve PubChem compound and bioassay data through programmatic access, and prioritizes candidates by automated filtering, aggregation, and mining of PubChem high-throughput screening results. Defines the bioassay activity percentage (BAP) metric of a compound's PubChem bioactivity profile. Combines with chemmineR pacakge to perform cheminformatic analyses to generate structurally diverse candidates for downstream experimental validation.
## Description

This script provides functions for retrieving and analyzing PubChem BioAssay
data to support hit prioritization from high-throughput screening datasets.

The workflow combines biological activity profiles with structural similarity
analysis to identify selective and chemically diverse compounds.

## Main Features

- Retrieve PubChem BioAssay data by AID
- Filter compounds by activity and potency
- Retrieve assay associations for PubChem CIDs
- Calculate Bioassay Activity Percentage (BAP)
- Retrieve active assay names and targets
- Retrieve chemical structures from PubChem
- Generate molecular fingerprints
- Calculate pairwise Tanimoto similarity
- Perform hierarchical clustering
- Optimize linkage method using cophenetic correlation
- Assign compounds to structural clusters
- Generate similarity heatmaps and dendrograms

## Bioassay Activity Percentage (BAP)

BAP represents the percentage of PubChem assays in which a compound
was reported active relative to the total number of assays in which
it was tested:

BAP = (Active Assays / Tested Assays) × 100

Lower BAP values indicate compounds with more restricted reported
bioactivity profiles.

## Requirements

The script uses the following R packages:

- rpubchem
- data.table
- dplyr
- jsonlite
- ChemmineR
- dendextend
- gplots
- heatmaply
- factoextra

## Basic Workflow

1. Retrieve a PubChem BioAssay using an AID.
2. Filter compounds by activity and potency.
3. Calculate BAP for selected compounds.
4. Apply a BAP cutoff for compound prioritization.
5. Retrieve structures and generate molecular fingerprints.
6. Calculate pairwise Tanimoto similarities.
7. Perform hierarchical clustering.
8. Identify structural clusters.
9. Visualize compound similarity using heatmaps and dendrograms.

## Example

```r
#Extract bioassay results from PubChem by AID
bioassay <- get.assay(540256)

#Filter for molecules active in the bioassay of interest
active <- dplyr::filter(
  bioassay,
  PUBCHEM.ACTIVITY.OUTCOME == "Active"
)

#Calculate the percentage of active assay results to the total number of assays tested in PubChem for CIDs of interest
bap.set <- bap(active)

#Set BAP threshold to prioritize more selective compounds and filter out promiscuous molecules
priority <- dplyr::filter(bap.set, BAP <= 1.5)

#Obtain the list of AIDs in which prioritized compounds were termed active
aid.list <- aid.active(priority$PUBCHEM.CID)

#Convert CIDs to SDFsets using ChemmineR package that can be converted to atom pair (apset) or PubChem molecular fingerprints (fpset). cid2sdf automatically makes CIDs unique.
sdfset <- cid2sdf(priority$PUBCHEM.CID)

#Automatically determining the best clustering algorithm by calculating cophonetic distances from Tanimoto similarity matrices of fingerprints
sim.fp <- sim.matrix(fpset)
cor.cophenetic(sim.fp)

#Automatically convert the similarity matrix to a dendrogram using the best fit clustering method
dend <- sim2dend(sim.fp)

