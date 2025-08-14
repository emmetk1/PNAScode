#### Cleaned up PNAS script ####
#### Read in filtered 10x matrices (filter for quality control through cellranger) ####
DMSO10x = Read10X("DMSOmatrix/filtered_feature_bc_matrix/")
IKE3hr10x = Read10X("3hrMatrix/filtered_feature_bc_matrix/")
IKE12hr10x = Read10X("12hrMatrix/filtered_feature_bc_matrix/")

DMSO10x = DMSO10x[rowSums(DMSO10x)>=10,]
IKE3hr10x = IKE3hr10x[rowSums(IKE3hr10x)>=10,]
IKE12hr10x = IKE12hr10x[rowSums(IKE12hr10x)>=10,]

#### Create Seurat Objects ####
DMSOseurat = CreateSeuratObject(DMSO10x)
IKE3hrSeurat = CreateSeuratObject(IKE3hr10x)
IKE12hrSeurat = CreateSeuratObject(IKE12hr10x)

remove(DMSO10x, IKE12hr10x, IKE3hr10x)

####Filter Seurat objects by percent.mt/log10GenesPerUmi/nCount_RNA ####
DMSOseurat[["percent.mt"]] = PercentageFeatureSet(DMSOseurat, pattern = "^MT-")
IKE3hrSeurat[["percent.mt"]] = PercentageFeatureSet(IKE3hrSeurat, pattern = "^MT-")
IKE12hrSeurat[["percent.mt"]] = PercentageFeatureSet(IKE12hrSeurat, pattern = "^MT-")

DMSOseurat@meta.data$log10GenesPerUmi = log10(DMSOseurat@meta.data$nFeature_RNA)/log10(DMSOseurat@meta.data$nCount_RNA)
IKE3hrSeurat@meta.data$log10GenesPerUmi = log10(IKE3hrSeurat@meta.data$nFeature_RNA)/log10(IKE3hrSeurat@meta.data$nCount_RNA)
IKE12hrSeurat@meta.data$log10GenesPerUmi = log10(IKE12hrSeurat@meta.data$nFeature_RNA)/log10(IKE12hrSeurat@meta.data$nCount_RNA)

DMSOseurat = subset(DMSOseurat, subset = nCount_RNA < 28000 & percent.mt < 0.25 & log10GenesPerUmi > 0.73)
IKE3hrSeurat = subset(IKE3hrSeurat, subset = nCount_RNA < 28000 & percent.mt < 0.25 & log10GenesPerUmi > 0.73)
IKE12hrSeurat = subset(IKE12hrSeurat, subset = nCount_RNA < 28000 & percent.mt < 0.25 & log10GenesPerUmi > 0.73)

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

DMSOseurat <- CellCycleScoring(DMSOseurat, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
IKE3hrSeurat <- CellCycleScoring(IKE3hrSeurat, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
IKE12hrSeurat <- CellCycleScoring(IKE12hrSeurat, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

#### Perform data normalization, variable selection, data scaling, PCA and UMAP dimensionality reduction and ALRA gene imputation####
DMSOseurat = NormalizeData(DMSOseurat, normalization.method = "LogNormalize", scale.factor = 10000) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2500) %>%
  ScaleData(vars.to.regress = c("nCount_RNA")) %>%
  RunPCA()%>%
  RunUMAP(reduction = "pca", dims = 1:30) %>%
  RunALRA()

IKE3hrSeurat = NormalizeData(IKE3hrSeurat, normalization.method = "LogNormalize", scale.factor = 10000) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2500) %>%
  ScaleData(vars.to.regress = c("nCount_RNA")) %>%
  RunPCA()%>%
  RunUMAP(reduction = "pca", dims = 1:30) %>%
  RunALRA()

IKE12hrSeurat = NormalizeData(IKE12hrSeurat, normalization.method = "LogNormalize", scale.factor = 10000) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2500) %>%
  ScaleData(vars.to.regress = c("nCount_RNA")) %>%
  RunPCA()%>%
  RunUMAP(reduction = "pca", dims = 1:30) %>%
  RunALRA()

####Integrate the differet seurat objects to for cell type labeling and future ssGSEA ####
Integrated = merge(x = DMSOseurat, y = list(IKE3hrSeurat, IKE12hrSeurat))
Integrated@meta.data$batch = substr(rownames(Integrated@meta.data), 1,5)

DefaultAssay(Integrated) = "RNA"
Integrated = NormalizeData(Integrated, normalization.method = "LogNormalize", scale.factor = 10000) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2500) %>%
  ScaleData(vars.to.regress = c("nCount_RNA")) %>%
  RunPCA()%>%
  RunUMAP(reduction = "pca", dims = 1:30) %>%
  RunALRA()

#### Use SCINA Define cell types based on cell markers established in wu et al 2021###
DefaultAssay(Integrated) = "alra"
scaledData = GetAssayData(Integrated, slot = "data")
WuEtAlSignatures = read.csv("geneSets/scSubtypeWuEtAl2021.csv")
WuEtAlSignatures[WuEtAlSignatures == ""] = NA
WuEtAlSignatures = as.list(WuEtAlSignatures)
WuEtAlSignatures = lapply(WuEtAlSignatures, unique)
scaleDataWu = scaledData[which(rownames(scaledData) %in% unlist(as.vector(WuEtAlSignatures))),]

SCINAlabelsWu = SCINA(scaleDataWu, WuEtAlSignatures, max_iter = 100, convergence_n = 10, 
                      convergence_rate = 0.999, sensitivity_cutoff = 0.9, rm_overlap=FALSE, allow_unknown=F)
Integrated = AddMetaData(Integrated, metadata = SCINAlabelsWu$cell_labels , col.name = "SCINA.Cell.Labels.Wu")

#### Label Cells as either responder or nonresponder dependent on their luminal cell type ####
Integrated$Luminal = grepl("Lum", Integrated$SCINA.Cell.Labels.Wu,)

Integrated$Luminal = str_replace_all(Integrated$Luminal, pattern = "TRUE", replacement = "Non-Responder")
Integrated$Luminal = str_replace_all(Integrated$Luminal, pattern = "FALSE", replacement = "Responder")

#### Use enrichIT ssGSEA program to make erastin response and assign this score to each cell ####
ESintegratedErastin = enrichIt(obj = Integrated,
                               gene.sets = erastinResponse,
                               groups = 1000, cores = 10,
                               min.size = 5)
Integrated = AddMetaData(Integrated, metadata = ESintegratedErastin$Response.to.xCT.inhibition, col.name = "Response.to.xCT.inhibition")


