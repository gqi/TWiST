# Simulate example data: single-cell expression data and GWAS summary statistics of 20 genes
# Request multi-core job: salloc --mem=30G -t  60:00 -p gqi-32c256g --ntasks 1 --cpus-per-task 16 --mem-per-cpu 4G
# setwd("../../simulations/s05_simulate_pt_unknown")
rm(list=ls())
library(tidyverse)
library(plink2R)
library(splines)
library(fda)
library(MASS)
set.seed(2026)
ncausalsnpsval <- 10 # Number of causal SNPs
nknotssimval <- 5 # Number of B-spline knots for the simulated SNP effects
degree <- 3 # Degree of B-spline basis (cubic)

chrnum <- 6 # Chromosome number
# 20 genes with non-overlapping cis-regions, at least 300 cis-SNPs each
genevec <- c("IRF4","EEF1E1","ATXN1","MAPK13","LRFN2","MUT","COL21A1","EYS","KCNQ5","ELOVL4",
             "SLC35A1","FUT9","LIN28B","FYN","GJA1","THEMIS","MAP3K5","PLAGL1","VIP","SOD2")
# Gene-trait effect of each gene, same scenarios as in the simulation studies
simmodvec <- rep(c("null","constant","unimodal","reverse"), times=5)

# Load list of genes. Subset to ncausalsnps, nknotssim
load("example_data/exon_annotation_gencode_v19.rda")
exon <- exon %>% filter(feature=="gene" & seqname==chrnum) %>%
    mutate(gene_id_sh=gsub("\\.[[0-9]+$","",gene_id),
           tss=ifelse(strand=="+",start,end))
exon <- exon[match(genevec,exon$gene_name),]
# Load genotype data
geno <- read_plink("example_data/1000G.EUR.6")
colnames(geno$bim) <- c("CHR","SNP","cM","BP","A1","A2")
rownames(geno$bed) <- gsub("^0:","",rownames(geno$bed))

# Simulation parameters
sigma2.snp <- 0.01
sigma2.w <- 0.01
ncells <- 50000
pt <- runif(ncells, 0, 1) # Pseudotime
pt.eff <- 1
bpthr <- 5e5 # Range of cis-region
ngwas <- 1e5 # GWAS sample size

# Create individual-cell correspondence
donorind <- sample(nrow(geno$fam), ncells, replace=TRUE)

knotssim <- seq(0,1,length.out=nknotssimval+2)[-c(1,nknotssimval+2)]
ptbs <- bs(pt, knots=knotssim, degree=3, Boundary.knots=c(0,1), intercept=TRUE)
# Inner products of B-spline bases, used to simulate GWAS summary stats
bspl <- create.bspline.basis(norder=degree+1, breaks=c(0,knotssim,1))
fd.bspl <- fd(diag(rep(1,bspl$nbasis)), basisobj=bspl)
omega.sim <- inprod(fd.bspl, fd.bspl)

gene_exp <- matrix(NA, nrow=ncells, ncol=nrow(exon), dimnames=list(NULL,exon$gene_id_sh))
sumstats <- data.frame()
for (i in 1:nrow(exon)){
    # Extract cis-SNPs of the gene
    gene.info <- exon[i,]
    bim.gene <- geno$bim %>% filter(BP<gene.info$tss+bpthr & BP>gene.info$tss-bpthr)
    geno.gene <- geno$bed[,bim.gene$SNP,drop=F]
    geno.gene <- scale(geno.gene)

    ##  Simulate gene expression
    # Simulate SNP effect size on gene expression
    W <- matrix(0, nrow=ncol(geno.gene), ncol=ncol(ptbs))
    indcausal <- sample(nrow(W), ncausalsnpsval)
    W[indcausal,] <- matrix(rep(rnorm(length(indcausal),mean=0,sd=sqrt(sigma2.snp)),ncol(ptbs)),nrow=length(indcausal)) +
        rnorm(length(indcausal)*ncol(W), mean=0, sd=sqrt(sigma2.w))

    linpred <- geno.gene %*% W
    linpred <- linpred[donorind,]
    gene_exp_i <- rowSums(linpred*ptbs) + pt.eff*pt
    gene_exp[,i] <- rpois(length(gene_exp_i),lambda=exp(gene_exp_i))

    ## Simulate GWAS summary stats
    # Generate effect size
    beta <- rep(0, ncol(omega.sim))
    midind <- ceiling(length(beta)/2)
    if (simmodvec[i]=="unimodal"){
        beta[midind] <- 0.2
        beta[c(midind-1,midind+1)] <- 0.1
    } else if (simmodvec[i]=="reverse"){
        beta[midind-1] <- 0.3
        beta[midind+1] <- -0.3
    } else if (simmodvec[i]=="constant"){
        beta[1:length(beta)] <- 0.05
    }

    R <- cor(geno.gene)
    b <- R %*% W %*% omega.sim %*% beta
    bhat <- mvrnorm(n=1, mu=b, Sigma=R/ngwas)
    sumstats <- rbind(sumstats, data.frame(SNP=bim.gene$SNP, A1=bim.gene$A1, A2=bim.gene$A2, Z=bhat*sqrt(ngwas)))
}

## Load and simulate covariates
# Use plink to compute genotype PCs: ../../../software/plink1_9/plink --bfile 1000G.EUR.6 --pca --out 1000G_EUR_Chr6_PC
geno.pc <- data.table::fread("example_data/1000G_EUR_Chr6_PC.eigenvec")
colnames(geno.pc) <- c("FID","IID",paste0("genPC_",1:20))
covar <- data.frame(age=sample(20:70,size=nrow(geno.pc),replace=TRUE),
                    sex=rbinom(nrow(geno.pc),size=1,prob=0.5), geno.pc%>%dplyr::select(genPC_1:genPC_10))
expression.pc <- matrix(rnorm(ncells*10,mean=0,sd=1), nrow=ncells,
                        dimnames=list(NULL,paste0("PC_",1:10)))
covar <- as.matrix(cbind(covar[donorind,], expression.pc))

# Simulate library size
libsize=sample(10000:100000, size=nrow(covar), replace=TRUE)

# Gene information
wgtlist <- data.frame(ID=exon$gene_id_sh, CHR=chrnum, P0=exon$start, P1=exon$end, tss=exon$tss)

# Save simulated data
save(gene_exp, donorind, pt, libsize, covar, wgtlist, file="example_data/example_data_stage1training.rda")
write.table(sumstats, file="example_data/simulated_sumstats_chr6.txt", quote=FALSE, row.names=FALSE, sep=",")
