In this page you will find a complete user-guide to apply the most promising methods from our benchmark entitle "_Decoding the Microbiome-Metabolome Nexus: A Systematic Benchmark of Integrative Strategies_" to jointly analyze metagenomics and metabolomics data. Methods were illustrated in the microbiome-metabolome Adenomas dataset used in our paper for generating synthetic data. Data are freely available at: https://github.com/borenstein-lab/microbiome-metabolome-curated-data/tree/main/data/processed_data/KIM_ADENOMAS_2020. As shown in our paper, method application was done in both affected and unaffected individuals.

Briefly we illustrated:
* the Mantel test when considering **Global Associations**
* RDA and PLS-Reg for **Data Summarization**
* MiRKAT and clr-lm for **Individual Associations**
* CODA-LASSO and sPLS-Reg for univariate and multivariate **Feature Selection**

## Data Import 

`r
microbiome = read.table()
`
## Global Associations
