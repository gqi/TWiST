# TWiST

TWiST (**TW**AS **i**n p**S**eudo**T**ime) is an R package for single-cell TWAS analysis of heterogeneous cell types, where gene expression and eQTL effects can vary along a continuous cell state within the cell type. 
Cell state is defined by pseudotime. This package implements two main analyses:

**Stage 1:** Train models to predict gene expression using cis-SNPs using single-cell eQTL data. Gene expression is modeled directly as count data. The function `twist_train_model()` uses fast-TWiST (compressed FLASSO) by default, with TWiST and FPCA available through the `method` argument.

**Stage 2:**: Conduct association analysis between gene expression and trait. 

<img src="/example_data/overview.png" alt="overview" width="800"/>

**We have provided pre-trained models for CD4+ T cells, CD8+ T cells, and B cells. Users who are interested in these cell types may use the pre-trained models and skip Stage 1 (see example below).**

## 1. Installation

Install `TWiST` from GitHUb:
```
devtools::install_github("gqi/TWiST")
```

In addition, install the `plink2R` package to read genotype data (PLINK files) into R:
```
devtools::install_github("gabraham/plink2R/plink2R")
```

## 2. Example: Training prediction models and association analysis

If you have your own single-cell eQTL data and would like to train your own prediction models, below is an example of the complete analysis using simulated data: train prediction models for 20 genes (Stage 1), then conduct association analysis using GWAS summary statistics (Stage 2). Codes are provided in `example_data/example.R`.

To run this example, download the datasets provided in folder `example_data`. They include:
* `example_data_stage1training.rda`: Simulated single-cell data.
* `simulated_sumstats_chr6.txt`: Simulated GWAS summary statistics.
* `1000G.EUR.6.{bed,bim,fam}`: 1000 Genomes European genotype data, chromosome 6.

First, load required packages
```
library(dplyr)
library(plink2R)
library(TWiST)
```

Load example dataset:
```
load("example_data/example_data_stage1training.rda")
```

This dataset includes simulated data of 50,000 cells from the 489 individuals of the European subset of 1000 Genomes:
* `gene_exp`: Expression count data for 20 genes on chromosome 6. A matrix of (number of cells) x (number of genes).
* `donorind`: Individual of each cell (row number in the genotype data).
* `pt`: Pseudotime.
* `libsize`: Library size.
* `covar`: Covariates: age, sex, 10 expression PCs (`PC_{1:10}`), 10 genotype PCs (`genPC_{1:10}`).
* `wgtlist`: Information of the genes, in the format described in Section 3.

Load genotype data. `bim_train` is the information of SNPs in the genotype data used for model training. In this example, the same genotype data are also used as the reference data in Stage 2.
```
genos.chr <- read_plink("example_data/1000G.EUR.6")
bim_train <- genos.chr$bim
colnames(bim_train) <- c("CHR","SNP","cM","BP","A1","A2")
```

### Stage 1: Training prediction models

Train prediction model for one gene, using cis-SNPs within 500kb of the transcription start site. The default method is fast-TWiST. `geno` is the genotype of the individuals and `donor` is the row number in `geno` for each cell:
```
i <- 1
snps <- bim_train$SNP[abs(bim_train$BP-wgtlist$tss[i])<5e5]
geno.gene <- scale(genos.chr$bed[,snps])
set.seed(1)
model <- twist_train_model(y=gene_exp[,i], geno=geno.gene, donor=donorind, pt=pt,
                           libsize=libsize, covar=covar)
```

`model$Wmat` contains the coefficients of the prediction model, a matrix of (number of SNPs) x (number of B-spline bases). See `?twist_train_model` for parameters.
```
dim(model$Wmat)
# [1] 427   7
```

Train prediction models for all the genes (about 8 minutes), and save them together with `wgtlist` and `bim_train`, which are the inputs of Stage 2:
```
weights_pred <- vector("list", length=nrow(wgtlist))
names(weights_pred) <- wgtlist$ID
for (i in 1:nrow(wgtlist)){
    print(i)
    snps <- bim_train$SNP[abs(bim_train$BP-wgtlist$tss[i])<5e5]
    geno.gene <- scale(genos.chr$bed[,snps])
    set.seed(1)
    weights_pred[[i]] <- twist_train_model(y=gene_exp[,i], geno=geno.gene, donor=donorind, pt=pt,
                                           libsize=libsize, covar=covar)
}
save(wgtlist, weights_pred, bim_train, file="example_data/example_weights_fast.rda")
```

To skip training, load the trained models provided in `example_data`:
```
load("example_data/example_weights_fast.rda")
```

### Stage 2: Association analysis

Read GWAS summary statistics into R. The columns are SNP ID (`SNP`), effect allele (`A1`), other allele (`A2`) and z-statistic (`Z`). `ngwas` is the GWAS sample size.
```
sumstats <- data.table::fread("example_data/simulated_sumstats_chr6.txt")
ngwas <- 1e5
```

Run TWiST association analysis
```
res <- twist_association(
    sumstat=sumstats, wgtlist=wgtlist, weights_pred=weights_pred,
    bim_train=bim_train, genos=genos.chr, ngwas=ngwas)
```

View results (type `?twist_association` for definition of the outputs)
```
names(res)
# [1] "out.tbl"   "betal"     "var.betal" "beta"      "var.beta"  "knots"

str(res$out.tbl)
# 'data.frame':	20 obs. of  10 variables:
#  $ ID         : chr  "ENSG00000137265" "ENSG00000124802" "ENSG00000124788" "ENSG00000156711" ...
#  $ CHR        : num  6 6 6 6 6 6 6 6 6 6 ...
#  $ P0         : int  391739 8073593 16299343 36095586 40359325 49398073 55921388 64429876 73331520 80624529 ...
#  $ P1         : int  411447 8102811 16761722 36107842 40555204 49430904 56258892 66417118 73908574 80657297 ...
#  $ tss        : int  391739 8102811 16761722 36095586 40555204 49430904 56258892 66417118 73331520 80657297 ...
#  $ sigma2     : num  2.06e-09 2.06e-09 2.06e-09 4.06 2.06e-09 ...
#  $ p.global   : num  7.99e-01 5.62e-09 3.92e-19 4.87e-02 4.64e-01 ...
#  $ p.dynamic  : num  0.7444 0.3961 0.0802 0.0487 0.2243 ...
#  $ p.nonlinear: num  0.05 0.05 0.05 0.0105 0.05 ...
#  $ degree     : num  3 3 3 3 3 3 3 3 3 3 ...
```

### FPCA and Cauchy combination test

Use `method="fpca"` to train prediction models using FPCA (about 5 minutes):
```
weights_pred.fpca <- vector("list", length=nrow(wgtlist))
names(weights_pred.fpca) <- wgtlist$ID
for (i in 1:nrow(wgtlist)){
    print(i)
    snps <- bim_train$SNP[abs(bim_train$BP-wgtlist$tss[i])<5e5]
    geno.gene <- scale(genos.chr$bed[,snps])
    set.seed(1)
    weights_pred.fpca[[i]] <- twist_train_model(y=gene_exp[,i], geno=geno.gene, donor=donorind, pt=pt,
                                                libsize=libsize, covar=covar, method="fpca")
}
save(weights_pred.fpca, file="example_data/example_weights_fpca.rda")
```

FPCA uses 50 pseudotime bins and retains components explaining 99% of trajectory variation by default. These settings can be changed through `nbins` and `pve`. For FPCA, `Wmat` contains SNP-by-component coefficients; keep the eigenfunctions and other model entries with the weights. The trained models are provided in `example_data/example_weights_fpca.rda`.

Run association analysis using the FPCA models:
```
res.fpca <- twist_association(
    sumstat=sumstats, wgtlist=wgtlist, weights_pred=weights_pred.fpca,
    bim_train=bim_train, genos=genos.chr, ngwas=ngwas)
```

Global and dynamic P values from fast-TWiST and FPCA can be combined separately using `cauchy_combine()` (Cauchy combination test, CCT). See `?cauchy_combine` for its arguments.
```
# Match genes between the two sets of results
ind <- match(res$out.tbl$ID, res.fpca$out.tbl$ID)
out.tbl <- res$out.tbl %>% dplyr::select(ID, p.global, p.dynamic) %>%
    mutate(p.global.fpca=res.fpca$out.tbl$p.global[ind],
           p.dynamic.fpca=res.fpca$out.tbl$p.dynamic[ind])
out.tbl$p.global.cct <- cauchy_combine(out.tbl$p.global, out.tbl$p.global.fpca)
out.tbl$p.dynamic.cct <- cauchy_combine(out.tbl$p.dynamic, out.tbl$p.dynamic.fpca)

str(out.tbl)
# 'data.frame':	20 obs. of  7 variables:
#  $ ID            : chr  "ENSG00000137265" "ENSG00000124802" "ENSG00000124788" "ENSG00000156711" ...
#  $ p.global      : num  7.99e-01 5.62e-09 3.92e-19 4.87e-02 4.64e-01 ...
#  $ p.dynamic     : num  0.7444 0.3961 0.0802 0.0487 0.2243 ...
#  $ p.global.fpca : num  8.51e-01 2.61e-09 1.05e-18 7.06e-02 4.61e-01 ...
#  $ p.dynamic.fpca: num  0.854 0.171 0.042 0.2 0.227 ...
#  $ p.global.cct  : num  8.28e-01 3.57e-09 5.71e-19 5.77e-02 4.63e-01 ...
#  $ p.dynamic.cct : num  0.8128 0.2487 0.0552 0.0793 0.2255 ...
```

### Original TWiST

Use `method="twist"` for the original TWiST implementation. It fits the model at the cell level and takes longer to run:
```
set.seed(1)
model.twist <- twist_train_model(y=gene_exp[,i], geno=geno.gene, donor=donorind, pt=pt,
                                 libsize=libsize, covar=covar, method="twist")
```

Codes for simulating this example dataset are provided [here](/example_data/simulate_example_training.R).

## 3. Pre-trained models

Download pre-trained models for three immune cell types from folder `pretrained_models`: `fast_weights_T_CD4.rda` (CD4+ T cells), `fast_weights_T_CD8.rda` (CD8+ T cells), `fast_weights_B.rda` (B cells). These models were trained on OneK1K data using fast-TWiST. Models trained using the original TWiST method are also provided: `twist_weights_T_CD4.rda`, `twist_weights_T_CD8.rda`, `twist_weights_B.rda`.

Each `.rda` file includes three objects:
* `wgtlist`: Information of genes for which the model has been trained. A data frame of five columns:
    * `ID`: Gene ID
    * `CHR`: Chromosome
    * `P0`: Gene start
    * `P1`: Gene end
    * `tss`: Transcription start site
* `weights_pred`: Pre-trained prediction models. A list of which each entry is a gene, in the same order as `wgtlist$ID`. For each genes, the following four entries are available:
    * `Wmat`: Coefficients of pre-trained prediction models. A matrix of (number of SNPs) x (number of B-spline bases).
    * `knots`: Internal knots for B-spline basis functions that are used to model model SNP effects on gene expression. (boundary knots 0 and 1 are not included).
    * `degree`: Degree of B-spline basis functions. 
    * `n`: Number of cells in the eQTL data for model training.
* `bim_train`: Information of model SNPs in `weights_pred` in the format of PLINK bim file. A data frame of the following columns:
    * `CHR`: Chromosome
    * `SNP`: SNP ID
    * `cM`: SNP position in centimorgan
    * `BP`: SNP position in base pair
    * `A1`: Effect allele. Coefficients in `weights_pred` are with respect to `A1`. <!-- PLINK bed file counts the number of A1 allele --> 
    * `A2`: Other allele

## 4. Example: Association analysis using pre-trained models
To run this example, download additional datasets provided in folder `example_data`. They include:
* `RA_sumstats_chr6.txt`: GWAS summary statistics for rheumatoid arthritis, chromosome 6 (Ishigaki et al, Nature Genetics 2022).
* `1000G.EUR.6.{bed,bim,fam}`: 1000 Genomes European genotype data, chromosome 6. Download all the chromosomes from [here](https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2).

First, load required packages
```
library(dplyr)
library(plink2R)
library(TWiST)
```

Read GWAS summary statistics into R. Compute the effective sample size defined as ncases*ncontrols/(ncases+ncontrols).
```
sumstats <- data.table::fread("example_data/RA_sumstats_chr6.txt")
ngwas <- 22350*74823/(22350+74823)
```

Load pre-trained models and subset to chromosome 6 (using CD8+ T cells as an example) 
```
# Load weights
ctype <- "T_CD8"
load(paste0("pretrained_models/fast_weights_",ctype,".rda"))
wgtlist.chr <- wgtlist %>% filter(CHR==6)
weights_pred.chr <- weights_pred[wgtlist.chr$ID]
```

Load reference genotype data - 1000 Genomes European sample
```
genos.chr <- read_plink("example_data/1000G.EUR.6")
```

Run TWiST association analysis
```
res <- twist_association(
    sumstat=sumstats, wgtlist=wgtlist.chr, weights_pred=weights_pred.chr,
    bim_train=bim_train, genos=genos.chr, ngwas=ngwas)
```

View results (type `?twist_association` for definition of the outputs)
```
names(res)
# [1] "out.tbl"   "betal"     "var.betal" "beta"      "var.beta"  "knots"  

str(res$out.tbl)
# 'data.frame':	190 obs. of  10 variables:
#  $ ID         : chr  "ENSG00000112306" "ENSG00000156508" "ENSG00000231500" "ENSG00000198755" ...
#  $ CHR        : int  6 6 6 6 6 6 6 6 6 6 ...
#  $ P0         : int  133135580 74225473 33239825 35436185 34385231 31321649 31548302 31236526 86370710 29909037 ...
#  $ P1         : int  133138703 74233340 33244287 35438562 34393902 31324219 31550299 31239882 86388451 29913661 ...
#  $ tss        : int  133135580 74233340 33239825 35436185 34393902 31324219 31550299 31239882 86388451 29909037 ...
#  $ sigma2     : num  2.06e-09 2.06e-09 2.98e+03 2.06e-09 2.21e+02 ...
#  $ p.global   : num  6.01e-01 6.31e-01 4.57e-22 7.68e-01 1.67e-01 ...
#  $ p.dynamic  : num  4.40e-01 6.41e-01 9.49e-14 9.69e-01 1.12e-01 ...
#  $ p.nonlinear: num  5.00e-02 5.00e-02 1.29e-11 5.00e-02 2.08e-02 ...
#  $ degree     : num  3 3 3 3 3 3 3 3 3 3 ...
```

Create QQ plots for global, dynamic and nonlinear tests:
```
library(qqman)
par(mfrow=c(1,3))
qq(res$out.tbl$p.global, main="Global test", ylim=c(0,260))
qq(res$out.tbl$p.dynamic, main="Dynamic test", ylim=c(0,260))
qq(res$out.tbl$p.nonlinear, main="Nonlinear test", ylim=c(0,260))
```

<img src="/example_data/QQ_T_CD8_chr6.png" alt="QQ" width="800"/>

## 5. References

Qi G, Lila E, Ji Z, Shojaie A, Battle A, Sun W. Transcriptome-wide association studies at cell state level using single-cell eQTL data. *Cell Genomics* (2026). https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00316-7.

Yu S, Chen J, Sakaue S, Sun W, Lila E, Qi G. Scalable cell-state-resolved TWAS identified dynamic autoimmune disease genes along functional programs. *medRxiv* (2026). https://www.medrxiv.org/content/10.64898/2026.11.20.26368605v1.
