library(TCGAbiolinks)
library(tidyverse)
library(maftools)
library(pheatmap)
library(SummarizedExperiment)
library(DESeq2)
library(umap)
library(magrittr)
library(slingshot)
library(RColorBrewer)
library(biomaRt)
library(org.Hs.eg.db)
library(tidyverse)
library(tradeSeq)
library(scran)
library(EnhancedVolcano)
library(ggplot2)

#### Load in Data From TCGA using GDC Query and create Expression and Metadata ####
query_TCGA = GDCquery(project = "TCGA-BRCA",
                      data.category = 'Transcriptome Profiling',
                      experimental.strategy = "RNA-Seq",
                      workflow.type = "STAR - Counts",
                      access = "open")
GDCdownload(query_TCGA)

dat <- GDCprepare(query = query_TCGA, save = TRUE, save.filename = "exp.rda")
rna <- as.data.frame(SummarizedExperiment::assay(dat))
clinical = data.frame(dat@colData)

#### Remove normal samples and clean up metadata and expression dataframes ####

clinical = clinical[which(clinical$paper_BRCA_Subtype_PAM50 != "Normal"),]
clinical$PAM50 <- as.factor(clinical$paper_BRCA_Subtype_PAM50)

rna = rna[,colnames(rna) %in% rownames(clinical)[which(clinical$paper_BRCA_Subtype_PAM50 != "Normal")]]


rna = rna[!duplicated(str_extract(rownames(rna), "[^.]+")),]
rownames(rna) = str_extract(rownames(rna), "[^.]+")

#### Create DESeq2 object to get fpm values ####

clinical$BasalLuminal = rep(times = nrow(clinical), "non-Luminal")
for(i in 1:nrow(clinical)){
  if(grepl(pattern = "Lum",clinical$PAM50[i])){
    clinical$BasalLuminal[i] = "Luminal"
  }
}


dds <- DESeqDataSetFromMatrix(countData = rna,
                              colData = clinical,
                              design = ~ BasalLuminal)
dds = DESeq(dds)

TCGAfpm = fpm(dds, robust = TRUE)

#### Get variation data of fpm values and create dataframe for plotting values ####
TCGAVar = rowVars(log2(TCGAfpm),useNames = F)
TCGAfpm = as.data.frame(TCGAfpm)
TCGAfpm$Variation <- TCGAVar

mapped_ids <- mapIds(org.Hs.eg.db,
                     keys = rownames(TCGAfpm),
                     column = "SYMBOL",
                     keytype = "ENSEMBL",
                     multiVals = "first")


TCGAvarDF = data.frame(ENSEMBL = rownames(TCGAfpm), gene = mapped_ids, Variation = TCGAVar, baseMean = mcols(dds)$baseMean)


TCGAvarDF$baseMEan = mcols(dds)$baseMean
TCGAvarDF$baseVar = log2(mcols(dds)$baseVar)

#### Label highly variable genes (those in 1% variation) and transcription factors ####
TCGAvarDF = TCGAvarDF[order(TCGAvarDF$Variation, decreasing = TRUE),]
TCGAvarDF$order = 1:nrow(TCGAvarDF)
TCGAvarDF$VariableFeature = TCGAvarDF$order < 180
TCGAvarDF$VariableFeature = as.character(TCGAvarDF$VariableFeature)

TranscriptionFactors = read.csv("geneSets/TranscriptionFactors.csv")
TranscriptionFactors = TranscriptionFactors$Gene

for( i in 1: nrow(TCGAvarDF)){
  if(TCGAvarDF$gene[i] %in% TranscriptionFactors & TCGAvarDF$VariableFeature[i] == "TRUE"){
    TCGAvarDF$VariableFeature[i] = "Transcription Factor"
  }
  else if(TCGAvarDF$VariableFeature[i] =="TRUE"){
    TCGAvarDF$VariableFeature[i] = "Variable Gene"
  }
  else if(TCGAvarDF$VariableFeature[i] == "FALSE"){
    TCGAvarDF$VariableFeature[i] = "Non-Variable Gene"
  }
}
#### Make Plot for Figure 2a ####

ggplot(TCGAvarDF, aes(x = baseMean, y = Variation, color = VariableFeature))+
  geom_point()+
  scale_x_log10(limits = c(1,1000000))+
  theme_classic()+
  labs("1 Percent")
