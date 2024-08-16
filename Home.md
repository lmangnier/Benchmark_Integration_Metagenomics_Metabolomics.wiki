In this page you will find a complete user-guide to apply the most promising methods found in our benchmark entitled "_Decoding the Microbiome-Metabolome Nexus: A Systematic Benchmark of Integrative Strategies_" to jointly analyze metagenomics and metabolomics data. Methods were illustrated in the microbiome-metabolome Adenomas dataset used in our paper for generating synthetic data. Data are freely available at: https://github.com/borenstein-lab/microbiome-metabolome-curated-data/tree/main/data/processed_data/KIM_ADENOMAS_2020. As shown in our paper, method application was done in both affected and unaffected individuals. We also provide ways for combining and visualizing results depending on the research question to generate new biological assumptions. 

Briefly we illustrated:
* the Mantel test when considering **Global Associations**. We also illustrated MMiRKAT if confounding is expected.
* RDA and PLS-Reg for **Data Summarization**. Identification of the most contributing features are highlighted. 
* MiRKAT and clr-lm for **Individual Associations**. We combined the two methods for identifying patterns of associations between species and metabolites.
* CODA-LASSO and sPLS-Reg for univariate and multivariate **Feature Selection**. We identify different sets of features and associations. 

The code provides could be used for reproducibility to other datasets.

## Data Import and Processing

```r  
library(data.table)
library(dplyr)
library(ggplot2)
library(patwork)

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

#Function which removes taxa and metabolites with weak variances, due to a high proportions of zeros in our case. 

apply_nzv_filter = function(x, freqCut = 95/5, uniqueCut = 10){
  nzv <- mixOmics::nearZeroVar(x = x, freqCut = freqCut, uniqueCut = uniqueCut)
  if(length(nzv$Position) > 0) x <- x[, -nzv$Position]
  return(x)}

#Function which keeps the number of features  equals to half the number of individuals
apply_var_coef <- function(x){   
  cv_abs <- lapply(as.data.frame(x), function(i){     
    sd(i)/mean(i)   }) %>% unlist() %>% abs() %>% sort(decreasing = TRUE)   
  most_var <- head(cv_abs, n = nrow(x)/2)   
  return(x[, names(most_var)]) 
}
```
## Global Associations
In this section we are applying the Mantel test in both affected and unaffected individuals for highlighting different patterns of associations occurring at the global scale. As recommended in the paper, we consider the Euclidean kernel of the ILR transformation for microbiome data while applying the Euclidean distance on metabolites. 

### Mantel test
```r
#We now apply the Mantel
library(vegan)
library(compositions)

metabolites_Adenomas_affected = metabolites_Adenomas_affected %>% apply_nzv_filter()
metabolites_Adenomas_unaffected  = metabolites_Adenomas_unaffected %>% apply_nzv_filter()

ilr_species_Adenomas_affected = species_Adenomas_affected %>%  ilr %>% apply_nz_filter()
ilr_species_Adenomas_unaffected = species_Adenomas_unaffected %>% ilr %>% apply_nz_filter()

Euclidean_ilr_species_Adenomas_affected = dist(ilr_species_Adenomas_affected)
Euclidean_ilr_species_Adenomas_unaffected = dist(ilr_species_Adenomas_unaffected)

Euclidean_metabolites_Adenomas_affected = dist(metabolites_Adenomas_affected)
Euclidean_metabolites_Adenomas_unaffected = dist(metabolites_Adenomas_unaffected)

mantel(Euclidean_ilr_species_Adenomas_affected, Euclidean_metabolites_Adenomas_affected, method="spearman")
#Mantel statistic r: 0.1112 
#      Significance: 0.027 
mantel(Euclidean_ilr_species_Adenomas_unaffected, Euclidean_metabolites_Adenomas_unaffected, method = "spearman")
#Mantel statistic r: 0.05022 
#     Significance: 0.233

```
There seems to have a distinct pattern of global association between affected and unaffected samples. However, association may be biased by certain factors, such as the smoking status, gender, Age, or Race. In this case, MMiRKAT should be considered. We, however, have to filter out species and metabolites keeping only the top-n most variable (based on the coefficient of variation) to ensure the method runs properly. n corresponds to half the number of individuals in the unaffected group. 

### MMiRKAT
```r
covar_affected_Adenomas = metadata_Adenomas %>% filter(Phenotype==1) %>% select(c("Gender", "Chem ID / Smoking history", "Race","Age"))
covar_unaffected_Adenomas = metadata_Adenomas %>% filter(Phenotype==0) %>% select(c("Gender", "Chem ID / Smoking history", "Race", "Age"))

ilr_species_Adenomas_affected = as.data.frame(ilr_species_Adenomas_affected)
ilr_species_Adenomas_unaffected = as.data.frame(ilr_species_Adenomas_unaffected)


ilr_species_Adenomas_affected_top = ilr_species_Adenomas_affected %>% apply_var_coef()
ilr_species_Adenomas_unaffected_top = ilr_species_Adenomas_unaffected %>% apply_var_coef()

metabolites_Adenomas_affected_top = as.data.frame(metabolites_Adenomas_affected) %>% apply_var_coef()
metabolites_Adenomas_unaffected_top = as.data.frame(metabolites_Adenomas_unaffected) %>% apply_var_coef()


Euclidean_ilr_species_Adenomas_affected_top = dist(ilr_species_Adenomas_affected_top)
Euclidean_ilr_species_Adenomas_unaffected_top = dist(ilr_species_Adenomas_unaffected_top)

D2K_affected_top = D2K(as.matrix(Euclidean_ilr_species_Adenomas_affected_top))
D2K_unaffected_top = D2K(as.matrix(Euclidean_ilr_species_Adenomas_unaffected_top))

MMiRKAT(Y=as.matrix(metabolites_Adenomas_affected_top), Ks = D2K_affected_top, X = covar_affected_Adenomas, returnR2 = T,returnKRV = T)
#$p_values
#[1] 0.03158883

#$KRV
#[1] 2.403207e-07

#$R2
#[1] 0.05978619

MMiRKAT(Y=as.matrix(metabolites_Adenomas_unaffected_top), Ks = D2K_unaffected_top, X = covar_unaffected_Adenomas,returnKRV = T, returnR2 = T)
#$p_values
#[1] 0.04306453

#$KRV
#[1] 5.867225e-07

#$R2
#[1] 0.04313338


MMiRKAT(Y=as.matrix(metabolites_Adenomas_affected_top), Ks = D2K_affected_top, returnR2 = T,returnKRV = T)
#$p_values
#[1] 0.03551518

#$KRV
#[1] 2.403207e-07

#$R2
#[1] 0.05978619

MMiRKAT(Y=as.matrix(metabolites_Adenomas_unaffected_top), Ks = D2K_unaffected_top,returnKRV = T, returnR2 = T)
#$p_values
#[1] 0.04996127

#$KRV
#[1] 5.867225e-07

#$R2
#[1] 0.04313338

```
At first glance, the association is not confounded by the variables considered. For the sake of simplicity we will omit these variables in other analyses. 

## Data Summarization

One interesting thing is to recapitulate data variability accounting for the between-omics correlation. As concluded in our paper, we illustrate here RDA and PLS-Reg, assuming that microbiome explains the metabolome. 

### RDA
Starting with the RDA:

```r
library(vegan)

clr_species_Adenomas = species_Adenomas %>% clr() %>% apply_nzv_filter() 
clr_species_Adenomas_affected = species_Adenomas_affected %>% clr() %>% apply_nzv_filter()
clr_species_Adenomas_unaffected = species_Adenomas_unaffected %>% clr() %>% apply_nzv_filter()


spe.list = list( "affected" = clr_species_Adenomas_affected %>% apply_var_coef(), "unaffected" = clr_species_Adenomas_unaffected %>%  apply_var_coef())
met.list = list( "affected" = metabolites_Adenomas_affected %>% as.data.frame() %>% apply_var_coef(), "unaffected" = metabolites_Adenomas_unaffected %>% as.data.frame() %>% apply_var_coef())

spe.rda = purrr::map2(spe.list, met.list, ~rda(.x ~ ., data = .y))


var_prop.rda = purrr::map(spe.rda, ~ summary(eigenvals(.x)) %>% t %>% as.data.frame() %>% tibble::rownames_to_column("RDA") %>%
                             dplyr::filter(stringr::str_detect(RDA, "RDA")) %>%
                             dplyr::select("Cumulative Proportion") %>%
                             dplyr::mutate(index = 1:nrow(.)))

var_prop_plot.rda = purrr::imap(var_prop.rda, ~ ggplot(.x, aes(x = index, y = `Cumulative Proportion`)) +
                                   geom_line() +
                                   geom_point() +
                                   theme_minimal() +
                                   xlab("Number of components") + ylab("Cummulative % of explained var.") +
                                   coord_cartesian(ylim = c(0,1)) +
                                   scale_x_continuous(breaks = c(1,seq(10,170, by = 10)), minor_breaks = NULL) +
                                   scale_y_continuous(minor_breaks = NULL) +
                                   ggtitle(.y))

var_prop_plot.rda$affected + var_prop_plot.rda$unaffected

```

Considering half the most variable features in two groups, we observe a similar pattern of explained variances in the two groups. 
![RDA_Explained_Github](https://github.com/user-attachments/assets/e76db5d0-3909-4f72-8a8c-12b0446ffe75)

However, as illustrated in our paper RDA can be used to extract loadings of species. Here we focus only on the top-20 considering the entire population, only affected and unaffected individuals, respectively. We include here the total population for highlighting how results can be modified when pooling both affected and unaffected samples. 


![image (6)](https://github.com/user-attachments/assets/6602e097-ff18-44ed-ad10-24eba09ae013)

Interestingly, there are different species and metabolites contributing the most on the first RDA component in the three groups.

### PLS-Reg
Consistently, with PLS-Reg, we obtain similar results, while a different set of features contributing the most in our two groups of interest.

![PLS_Github](https://github.com/user-attachments/assets/398e7b13-da6b-47a5-8c8c-a8ef7d19f7d1)

```r
library(mixOmics)


plot_loadings = function(spls_res, titre){
  
  loadings_X = spls_res$loadings$X %>% as.data.frame() %>% dplyr::mutate(block = "OTU")
  loadings_Y = spls_res$loadings$Y %>% as.data.frame() %>% dplyr::mutate(block = "Metabolites")
  loadings = dplyr::bind_rows(loadings_X, loadings_Y) %>%
    tibble::rownames_to_column("feature") %>%
    dplyr::select(-comp2) %>%
    dplyr::mutate(abs_comp1 = abs(comp1),
                  sign = sign(comp1)) %>%
    dplyr::mutate(SIGN = ifelse(sign == "-1", "-", "+")) %>%
    dplyr::arrange(desc(abs_comp1)) %>% .[1:20,] %>%
    dplyr::mutate(feature = factor(feature, levels = feature)) %>%
    dplyr::filter(comp1 != 0)
  
  ggplot(loadings, aes(y = abs_comp1, x = feature)) +
    geom_col(aes(fill = block), width = 0.5) +
    geom_label(aes(label = SIGN)) +
    coord_flip() +
    # facet_wrap(score ~ comp, scales = "free") +
    theme_bw() +
    ylab("Comp1") + xlab("Feature") +
    ggtitle(titre)
}
pls.reg.res = purrr::map2(spe.list, met.list, ~{
  mixOmics::pls(X = .x, Y = .y, ncomp = 2, mode = 'regression')
})

po = purrr::imap(pls.reg.res, ~plot_loadings(.x,  titre = .y))
 po$affected / po$unaffected

```
These two approaches can be combined for obtaining consensus features. 

## Individual Associations

For individual associations, we considered a two-stage procedure where we fit MiRKAT between each metabolite and species then we apply a clr-lm to trace-back which species drive the signal where we found a significant association. For example, we found 93 and 98 metabolites significantly associated with species in unaffected and affected samples, respectively. We corrected for multiplicity here, using Bonferroni-corrected p-values in each group. 

We focused on _N-acetyl-cadaverine_ which has been found significantly associated in the two group. A quick overview of the volcano plots shows that only few species drive the global signal with high estimates. 

### MiRKAT + clr-lm
![Volcano_Github](https://github.com/user-attachments/assets/51585ab6-4686-4254-adcb-25844e0f657a)

At the global level, differences in interactions can be observed using network-based approaches. 

![image (4)](https://github.com/user-attachments/assets/8aae351c-b066-4af3-850f-ab477fb6b41e)

Combining different individual association methods can easily be performed with other types of aggregated methods, such as Log-contrast or using ACAT on the p-values provided by the clr-lm. 

## Feature Selection

Finally, we applied both CODA-LASSO and sPLS-Reg for identifying core features. 

We first apply the CODA-LASSO filtering out species with a too high proportion of zeros, visualizing associations through a network-based representation, as shown in the previous section. Focus is done on the significant metabolites provided by MiRKAT. The main advantage of CODA-LASSO over the clr-lm is to automatically remove non-significant associations. 

### CODA-LASSO
```r
library(coda4microbiome)

species_Adenomas_affected_filtered = species_Adenomas_affected %>% as.data.frame() %>% apply_nzv_filter()
species_Adenomas_unaffected_filtered = species_Adenomas_unaffected %>% as.data.frame() %>% apply_nzv_filter()

results_CODA_affected = list()

for(col in signif_metabolites_affected){
  print(col)
  results_CODA_affected[[col]] = coda_glmnet(species_Adenomas_affected_filtered, metabolites_Adenomas_affected, showPlots=FALSE)
}


results_CODA_unaffected = list()

for(col in colnames(metabolites_Adenomas_unaffected)){
  print(col)
  results_CODA_unaffected[[col]] = coda_glmnet(species_Adenomas_unaffected %>% select(-which(colSums(species_Adenomas_unaffected==0)/240 > 0.5)), metabolites_Adenomas_unaffected %>% select(all_of(col)) %>% unlist())
}

#Here we build data frames for creating networks in affected and unaffected samples
#We create a function which takes a list of CODA-LASSO objects, returning a graph 

networks_from_CODA_LASSO = function(l){
  library(igraph)
  df_metabo_species_CODA = do.call("rbind",lapply(1:length(l), function(x){
  if(length(l[[x]]$taxa.name)>0){
    data.frame("from"=names(l)[x], "to" = l[[x]]$taxa.name, "Weight" = l[[x]]$`log-contrast coefficients` )
    
  }
}))

graph_metabo_species_CODA = igraph::graph_from_data_frame(df_metabo_species_CODA, vertices = c(unique(df_metabo_species_CODA$from), unique(df_metabo_species_CODA$to)), directed = FALSE)
E(graph_metabo_species_CODA)$width = abs(df_metabo_species_CODA$Weight)
E(graph_metabo_species_CODA)$Color = ifelse(df_metabo_species_CODA$Weight<0, "green", "red")
V(graph_metabo_species_CODA)$Type = ifelse(names(V(graph_metabo_species_CODA))%in%unique(df_metabo_species_CODA $from), "Metabolites", "Species" )
V(graph_metabo_species_CODA)$VColor = ifelse(V(graph_metabo_species_CODA)$Type=="Metabolites", "pink", "brown" )

col = c("Metabolites" = "#BC3C29FF", "Species" = "#0072B5FF") #same colors as in the paper
ggnet::ggnet2(graph_metabo_species_CODA, color= "Type", color.palette =col ,size=4,edge.size="width", edge.color = "Color", color.legend = "Type")

}

(networks_from_CODA_LASSO(results_CODA_affected) + ggtitle("Affected")) + (networks_from_CODA_LASSO(results_CODA_unaffected) + ggtitle("Affected"))
```
![Figure_CODA_Github](https://github.com/user-attachments/assets/10dca02a-b3bb-4ec7-9943-81384c43f94f)

Networks show high complexity exhibiting various patterns of connections. Applications of methods to extract information from graph can be used here.

### sPLS-Reg
Finally, we used the sPLS-Reg.

```r

spe.list = list( "affected" = clr_species_Adenomas_affected , "unaffected" = clr_species_Adenomas_unaffected )
met.list = list( "affected" = metabolites_Adenomas_affected, "unaffected" = metabolites_Adenomas_unaffected)

spls.tune = purrr::map2(spe.list, met.list, ~{
  
  set.seed(123)
  try(mixOmics::tune.spls(X = .x, Y = .y, ncomp = 2,
                          test.keepX = round(seq(from = ncol(.x)*0.02, to = ncol(.x)*0.2, length.out = 5)),
                          test.keepY = round(seq(from = ncol(.y)*0.02, to = ncol(.y)*0.2, length.out = 5)),
                          nrepeat = 1, folds = 10, # use 10 folds
                          mode = 'regression', measure="cor"))
})


spls.reg.final = purrr::imap(spls.tune, ~mixOmics::spls(X = spe.list[[.y]],
                                                         Y = met.list[[.y]],
                                                         ncomp = 2,
                                                         keepX = spls.tune[[.y]]$choice.keepX,
                                                         keepY = spls.tune[[.y]]$choice.keepY,
                                                         mode = "regression"))

# circle correlation plot
purrr::imap(spls.reg.final, ~mixOmics::plotVar(.x, var.names = F, pch = c(19,19), title = .y))
``` 
![Correlation_Plot_Github_Un](https://github.com/user-attachments/assets/f56691b4-eab9-4bea-bea2-c5d19339a1c6)
![Correlation_Plot_Github_Aff](https://github.com/user-attachments/assets/244c4c06-f013-42e2-bfec-4170ba4dbe89)

Species are represented in blue and metabolites in orange. 

## Conclusion

We have applied the most promising methods found in our paper "_Decoding the Microbiome-Metabolome Nexus: A Systematic Benchmark of Integrative Strategies_" on a dataset for Adenomas. We briefly illustrated how methods can be combined at different levels for identifying various patterns of associations. 