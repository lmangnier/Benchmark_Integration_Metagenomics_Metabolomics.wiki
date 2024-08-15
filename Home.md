In this page you will find a complete user-guide to apply the most promising methods found in our benchmark entitled "_Decoding the Microbiome-Metabolome Nexus: A Systematic Benchmark of Integrative Strategies_" to jointly analyze metagenomics and metabolomics data. Methods were illustrated in the microbiome-metabolome Adenomas dataset used in our paper for generating synthetic data. Data are freely available at: https://github.com/borenstein-lab/microbiome-metabolome-curated-data/tree/main/data/processed_data/KIM_ADENOMAS_2020. As shown in our paper, method application was done in both affected and unaffected individuals. We also provide ways for visualizing results depending on the research question.

Briefly we illustrated:
* the Mantel test when considering **Global Associations**. We also illustrated MMiRKAT if confounding is expected.
* RDA and PLS-Reg for **Data Summarization**.
* MiRKAT and clr-lm for **Individual Associations**.
* CODA-LASSO and sPLS-Reg for univariate and multivariate **Feature Selection**.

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
As found in our paper, there seems to be a distinct pattern of global association between affected and unaffected samples. However, association may be biased by certain factors, such as the smoking status, gender, Age, or Race. In this case, MMiRKAT should be considered. We, however, have to filter out species and metabolites keeping only the top-51 most variable (based on the coefficient of variation) to ensure the method runs properly. 51 corresponds to half the number of individuals in the unaffected group. 

```r
library(MiRKAT)

covar_affected_Adenomas = metadata_Adenomas %>% filter(Phenotype==1) %>% select(c("Gender", "Chem ID / Smoking history", "Race","Age"))
covar_unaffected_Adenomas = metadata_Adenomas %>% filter(Phenotype==0) %>% select(c("Gender", "Chem ID / Smoking history", "Race", "Age"))

species_Adenomas_affected_top51 = species_Adenomas_affected %>% select(order(apply(species_Adenomas_affected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])
species_Adenomas_unaffected_top51 = species_Adenomas_unaffected %>% select(order(apply(species_Adenomas_unaffected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])

metabolites_Adenomas_affected_top51 = metabolites_Adenomas_affected %>% select(order(apply(metabolites_Adenomas_affected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])
metabolites_Adenomas_unaffected_top51 = metabolites_Adenomas_unaffected %>% select(order(apply(metabolites_Adenomas_unaffected, 2, function(col) sd(col)/mean(col)), decreasing=T)[1:51])

ilr_species_Adenomas_affected_top51 = species_Adenomas_affected_top51 %>%  ilr
ilr_species_Adenomas_unaffected_top51 = species_Adenomas_unaffected_top51 %>% ilr


Euclidean_ilr_species_Adenomas_affected_top51 = dist(ilr_species_Adenomas_affected_top51)
Euclidean_ilr_species_Adenomas_unaffected_top51 = dist(ilr_species_Adenomas_unaffected_top51)

D2K_affected_top51 = D2K(as.matrix(Euclidean_ilr_species_Adenomas_affected_top51))
D2K_unaffected_top51 = D2K(as.matrix(Euclidean_ilr_species_Adenomas_unaffected_top51))

#With adjustment for gender and smoking status
MMiRKAT(Y=as.matrix(metabolites_Adenomas_affected_top51), Ks = D2K_affected_top51, X = covar_affected_Adenomas, returnR2 = T,returnKRV = T)

#$p_values
#[1] 0.4071254

#$KRV
#[1] 1.848275e-06

#$R2
#[1] 0.00370199

MMiRKAT(Y=as.matrix(metabolites_Adenomas_unaffected_top51), Ks = D2K_unaffected_top51, X = covar_unaffected_Adenomas,returnKRV = T, returnR2 = T)

#$p_values
#[1] 0.09189259

#$KRV
#[1] 1.701972e-06

#$R2
#[1] 0.006287138

#Without adjustment
MMiRKAT(Y=as.matrix(metabolites_Adenomas_affected_top51), Ks = D2K_affected_top51, returnR2 = T,returnKRV = T)

#$p_values
#[1] 0.390498

#$KRV
#[1] 1.848275e-06

#$R2
#[1] 0.00370199

MMiRKAT(Y=as.matrix(metabolites_Adenomas_unaffected_top51), Ks = D2K_unaffected_top51,returnKRV = T, returnR2 = T)

#$p_values
#[1] 0.1188919

#$KRV
#[1] 1.701972e-06

#$R2
#[1] 0.006287138

```
At first glance, the association is not confounded by the variables considered. 


## Individual Associations

For individual associations, we considered a two-stage procedure where we fit MiRKAT between each metabolite and species then we apply a clr-lm to trace-back which species drive the signal where we found a significant signal. 


## Feature Selection

Finally, we applied both CODA-LASSO and sPLS-Reg for identifying core features. 

We first apply the CODA-LASSO filtering out species with a too high proportion of zeros, visualizing associations through a network-based representation.

```r
library(coda4microbiome)

results_CODA_affected = list()

for(col in colnames(metabolites_Adenomas_affected)){
  print(col)
  results_CODA_affected[[col]] = coda_glmnet(species_Adenomas_affected %>% select(-which(colSums(species_Adenomas_affected==0)/240 > 0.5)), metabolites_Adenomas_affected %>% select(all_of(col)) %>% unlist())
}

results_CODA_unaffected = list()

for(col in colnames(metabolites_Adenomas_unaffected)){
  print(col)
  results_CODA_unaffected[[col]] = coda_glmnet(species_Adenomas_unaffected %>% select(-which(colSums(species_Adenomas_unaffected==0)/240 > 0.5)), metabolites_Adenomas_unaffected %>% select(all_of(col)) %>% unlist())
}

#Here we build data frames for creating networks in affected and unaffected samples
#We create a function which takes a list of CODA-LASSO objects, returning a graph 

networks_from_CODA_LASSO = function(l){
  df_metabo_species_CODA = do.call("rbind",lapply(1:length(l), function(x){
  if(length(l[[x]]$taxa.name)>0){
    data.frame("from"=names(l)[x], "to" = l[[x]]$taxa.name, "Weight" = l[[x]]$`log-contrast coefficients` )
    
  }
}))

graph_metabo_species_CODA = igraph::graph_from_data_frame(df_metabo_species_CODA .CODA, vertices = c(unique(df_metabo_species_CODA_affected $from), unique(df_metabo_species_CODA$to)), directed = FALSE)
E(graph_metabo_species_CODA)$width = abs(df.metabo.species.CODA$Weight)
E(graph_metabo_species_CODA)$Color = ifelse(df.metabo.species.CODA$Weight<0, "green", "red")
V(graph_metabo_species_CODA)$Type = ifelse(names(V(graph_metabo_species_CODA))%in%unique(df_metabo_species_CODA $from), "Metabolites", "Species" )
V(graph_metabo_species_CODA)$VColor = ifelse(V(graph_metabo_species_CODA)$Type=="Metabolites", "pink", "brown" )

col = c("Metabolites" = "#BC3C29FF", "Species" = "#0072B5FF") #same colors as in the paper
ggnet::ggnet2(graph_metabo_species_CODA, color= "Type", color.palette =col ,size=4,edge.size="width", edge.color = "Color", color.legend = "Type")

}
networks_from_CODA_LASSO(results_CODA_affected)
networks_from_CODA_LASSO(results_CODA_unaffected)
```

