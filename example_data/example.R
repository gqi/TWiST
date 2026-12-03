rm(list=ls())
library(dplyr)
library(plink2R)
library(TWiST)

## Example: training prediction models and association analysis using simulated data
# Load simulated single-cell data
load("example_data/example_data_stage1training.rda")
# Load genotype data
genos.chr <- read_plink("example_data/1000G.EUR.6")
bim_train <- genos.chr$bim
colnames(bim_train) <- c("CHR","SNP","cM","BP","A1","A2")

# Stage 1: train prediction model for one gene, using cis-SNPs within 500kb of TSS
i <- 1
snps <- bim_train$SNP[abs(bim_train$BP-wgtlist$tss[i])<5e5]
geno.gene <- scale(genos.chr$bed[,snps])
set.seed(1)
model <- twist_train_model(y=gene_exp[,i], geno=geno.gene, donor=donorind, pt=pt,
                           libsize=libsize, covar=covar)
dim(model$Wmat)

# Train prediction models for all genes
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

# Stage 2: association analysis
sumstats <- data.table::fread("example_data/simulated_sumstats_chr6.txt")
ngwas <- 1e5
res <- twist_association(
    sumstat=sumstats, wgtlist=wgtlist, weights_pred=weights_pred,
    bim_train=bim_train, genos=genos.chr, ngwas=ngwas)

names(res)
str(res$out.tbl)

# FPCA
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

res.fpca <- twist_association(
    sumstat=sumstats, wgtlist=wgtlist, weights_pred=weights_pred.fpca,
    bim_train=bim_train, genos=genos.chr, ngwas=ngwas)

# Combine fast-TWiST and FPCA using Cauchy combination test
# Match genes between the two sets of results
ind <- match(res$out.tbl$ID, res.fpca$out.tbl$ID)
out.tbl <- res$out.tbl %>% dplyr::select(ID, p.global, p.dynamic) %>%
    mutate(p.global.fpca=res.fpca$out.tbl$p.global[ind],
           p.dynamic.fpca=res.fpca$out.tbl$p.dynamic[ind])
out.tbl$p.global.cct <- cauchy_combine(out.tbl$p.global, out.tbl$p.global.fpca)
out.tbl$p.dynamic.cct <- cauchy_combine(out.tbl$p.dynamic, out.tbl$p.dynamic.fpca)
str(out.tbl)

## Example: association analysis using pre-trained models
sumstats <- data.table::fread("example_data/RA_sumstats_chr6.txt")
ngwas <- 22350*74823/(22350+74823)

# Load weights
ctype <- "T_CD8"
load(paste0("pretrained_models/twist_weights_",ctype,".rda"))
wgtlist.chr <- wgtlist %>% filter(CHR==6)
weights_pred.chr <- weights_pred[wgtlist.chr$ID]
genos.chr <- read_plink("example_data/1000G.EUR.6")

res <- twist_association(
    sumstat=sumstats, wgtlist=wgtlist.chr, weights_pred=weights_pred.chr,
    bim_train=bim_train, genos=genos.chr, ngwas=ngwas)

names(res)
str(res$out.tbl)

library(qqman)
png(filename=paste0("example_data/QQ_",ctype,"_chr6.png"), width=2500, height = 900, res=300)
par(mfrow=c(1,3))
qq(res$out.tbl$p.global, main="Global test", ylim=c(0,220))
qq(res$out.tbl$p.dynamic, main="Dynamic test", ylim=c(0,220))
qq(res$out.tbl$p.nonlinear, main="Nonlinear test", ylim=c(0,220))
dev.off()
