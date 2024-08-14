In this page you will find a complete user-guide to apply the most promising methods from our benchmark entitle "_Decoding the Microbiome-Metabolome Nexus: A Systematic Benchmark of Integrative Strategies_" to jointly analyze metagenomics and metabolomics data. Methods were illustrated in the microbiome-metabolome Adenomas dataset used in our paper for generating synthetic data. Data are freely available at: https://github.com/borenstein-lab/microbiome-metabolome-curated-data/tree/main/data/processed_data/KIM_ADENOMAS_2020. As shown in our paper, method application was done in both affected and unaffected individuals.

Briefly we illustrated:
* the Mantel test when considering **Global Associations**
* RDA and PLS-Reg for **Data Summarization**
* MiRKAT and clr-lm for **Individual Associations**
* CODA-LASSO and sPLS-Reg for univariate and multivariate **Feature Selection**

## Data Import and Processing

```r  
library(data.table)
library(dplyr)

metabolites_Adenomas = fread("metabolites_Adenomas.tsv", sep="\t", header = TRUE)
species_Adenomas = fread("genera_counts_Adenomas.tsv", sep="\t", header=TRUE)
metadata_Adenomas = fread("metadata_Adenomas.tsv", sep="\t", header=TRUE)

#Here we are removing Dataset, Publication.Name, Subject, DOI, and Fastq.Sample.ID columns in the metadata object
metadata_Adenomas = metadata_Adenomas %>% select(-c("Dataset", "Publication.Name", "DOI" ,"Subject", "Fastq.Sample.ID"))
#We created a new column grouping both Adenomas and Carcinoma in the same group
metadata_Adenomas = metadata_Adenomas %>% mutate(Phenotype = if_else(Study.Group=="Control", 0, 1))

#We proceed to some joins for facilitating analyses
metabolites_Adenomas_annotated = left_join(x=metabolites_Adenomas, y =metadata_Adenomas, by="Sample")
species_Adenomas_annotated = left_join(x=species_Adenomas, y =metadata_Adenomas, by="Sample")


#We split data based on phenotype
species_Adenomas_affected = species_Adenomas_annotated %>% filter(Phenotype == 1) %>% select(-c("Sample", colnames(metadata_Adenomas)))
species_Adenomas_unaffected  = species_Adenomas_annotated %>% filter(Phenotype == 0) %>% select(-c("Sample", colnames(metadata_Adenomas)))

metabolites_Adenomas_affected = metabolites_Adenomas_annotated %>% filter(Phenotype == 1) %>% select(-c("Sample", colnames(metadata_Adenomas)))
metabolites_Adenomas_unaffected  = metabolites_Adenomas_annotated %>% filter(Phenotype == 0) %>% select(-c("Sample", colnames(metadata_Adenomas)))

```
## Global Associations
In this section we are applying the Mantel test in both affected and unaffected individuals for highlighting different patterns of associations occurring at the global scale. As recommended in the paper, we consider the Euclidena kernel of the ILR transformation for microbiome data while applying the Euclidean distance on metabolites

```r
#We now apply the Mantel
library(vegan)
library(compositions)

ilr_species_Adenomas_affected = species_Adenomas_affected %>%  ilr
ilr_species_Adenomas_unaffected = species_Adenomas_unaffected %>% ilr

Euclidean_ilr_species_Adenomas_affected = dist(ilr_species_Adenomas_affected)
Euclidean_ilr_species_Adenomas_unaffected = dist(ilr_species_Adenomas_unaffected)

Euclidean_metabolites_Adenomas_affected = dist(metabolites_Adenomas_affected)
Euclidean_metabolites_Adenomas_unaffected = dist(metabolites_Adenomas_unaffected)

mantel(Euclidean_ilr_species_Adenomas_affected, Euclidean_metabolites_Adenomas_affected)
#Mantel statistic r: 0.1808 
#      Significance: 0.006 
mantel(Euclidean_ilr_species_Adenomas_unaffected, Euclidean_metabolites_Adenomas_unaffected)
#Mantel statistic r: 0.05852 
#      Significance: 0.2 

```
As found in our paper, there seems to be a distinct pattern of global association between affected and unaffected samples. However, association may be biased by certain factors, such as the smoking status or gender. In this case, MMiRKAT should be considered. We, however, have to filter out species and metabolites keeping only the 120 most variable to ensure the method runs properly.

```r
library(MiRKAT)

covar_affected_Adenomas = metadata_Adenomas %>% filter(Phenotype==1) %>% select(c("Gender", "Chem ID / Smoking history"))
covar_unaffected_Adenomas = metadata_Adenomas %>% filter(Phenotype==0) %>% select(c("Gender", "Chem ID / Smoking history"))

species_Adenomas_affected_top120 = species_Adenomas_affected %>% select(order(apply(species_Adenomas_affected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])
species_Adenomas_unaffected_top120 = species_Adenomas_unaffected %>% select(order(apply(species_Adenomas_unaffected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])

metabolites_Adenomas_affected_top120 = metabolites_Adenomas_affected %>% select(order(apply(metabolites_Adenomas_affected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])
metabolites_Adenomas_unaffected_top120 = metabolites_Adenomas_unaffected %>% select(order(apply(metabolites_Adenomas_unaffected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])

ilr_species_Adenomas_affected_top120 = species_Adenomas_affected_top120 %>%  ilr
ilr_species_Adenomas_unaffected_top120 = species_Adenomas_unaffected_top120 %>% ilr


Euclidean_ilr_species_Adenomas_affected_top120 = dist(ilr_species_Adenomas_affected_top120)
Euclidean_ilr_species_Adenomas_unaffected_top120 = dist(ilr_species_Adenomas_unaffected_top120)

D2K_affected_top120 = D2K(as.matrix(Euclidean_ilr_species_Adenomas_affected_top120))
D2K_unaffected_top120 = D2K(as.matrix(Euclidean_ilr_species_Adenomas_unaffected_top120))

MMiRKAT(Y=as.matrix(metabolites_Adenomas_affected_top120), Ks = D2K_affected_top120, X = covar_affected_Adenomas, returnR2 = T,returnKRV = T)
MMiRKAT(Y=as.matrix(metabolites_Adenomas_unaffected_top120), Ks = D2K_unaffected_top120, X = covar_unaffected_Adenomas,returnKRV = T, returnR2 = T)


MMiRKAT(Y=as.matrix(metabolites_Adenomas_affected_top120), Ks = D2K_affected_top120, returnR2 = T,returnKRV = T)
MMiRKAT(Y=as.matrix(metabolites_Adenomas_unaffected_top120), Ks = D2K_unaffected_top120,returnKRV = T, returnR2 = T)


```

 