Integrated@meta.data$sample = sample(1:3, size = nrow(Integrated@meta.data), replace= T)
counts = AggregateExpression(Integrated, 
                             group.by = c("batch","sample"),
                             assays= "RNA",
                             slot = "counts",
                             return.seurat = F)

counts = counts[[1]]
countsDF = as.data.frame(t(counts))


rownames(countsDF) = c("DMSO_1","DMSO_2","DMSO_3"
                       ,"IKE3hr_1","IKE3hr_2","IKE3hr_3"
                       ,"IKE12hr_1","IKE12hr_2","IKE12hr_3")
counts = as.matrix(t(countsDF))

metaData = data.frame("Sample" = c(1,2,3,1,2,3,1,2,3), "Treatment" = c("DMSO","DMSO","DMSO"
                                                                       ,"IKE3hr","IKE3hr","IKE3hr"
                                                                       ,"IKE12hr","IKE12hr","IKE12hr"))
rownames(metaData) = rownames(countsDF)

DESeqObj =DESeqDataSetFromMatrix(countData = counts,
                                 colData = metaData,
                                 design =~ Treatment)
dds = DESeq(DESeqObj)

resLFC3hr <- lfcShrink(dds, coef="Treatment_IKE3hr_vs_DMSO", type="apeglm")
resLFC12hr <- lfcShrink(dds, coef="Treatment_IKE12hr_vs_DMSO", type="apeglm")

resLFC3hr$score = sign(resLFC3hr$log2FoldChange)*log10(resLFC3hr$padj)
resLFC12hr$score = sign(resLFC12hr$log2FoldChange)*log10(resLFC12hr$padj)

resLFC3hr$score[resLFC3hr$score == Inf] = 310
resLFC3hr$score[resLFC3hr$score == -Inf] = -310
resLFC12hr$score[resLFC12hr$score == Inf] = 310
resLFC12hr$score[resLFC12hr$score == -Inf] = -310
resLFC3hr = as.data.frame(resLFC3hr)
resLFC12hr = as.data.frame(resLFC12hr)

resLFC3hr = resLFC3hr[,c(7,6)]
resLFC12hr = resLFC12hr[,c(7,6)]

write.csv(resLFC3hr, "pseudo3hr.csv")
write.csv(resLFC12hr, "pseudo12hr.csv")





