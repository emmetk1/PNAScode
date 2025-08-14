#### Visualization Script ####

#Figure 1B
DimPlot(Integrated, reduction = "umap" , group.by = "SCINA.Cell.Labels.Wu")+
  labs(title = "Cell Type Labeling")

####Figure 1C####
for(i in 1:4){
  assign(x = paste("plot", i-1, sep = ""),
         value = RidgePlot(object = subset(subset(Integrated, subset = SCINA.Cell.Labels.Wu == labelVect[i])),
                         group.by = "batch", features = "Response.to.xCT.inhibition",
                         cols = paletteer_d("MetBrewer::Egypt", n = 4))+
           labs(title = ""))
}
figure <- ggarrange(plot0, plot1, plot2, plot3,
                    labels = c(labelVect[1], labelVect[2], labelVect[3], labelVect[4]),
                    ncol = 2, nrow = 2)+
  labs(title = "Response.to.xCT.inhibition")

####Figure 1D####
for(i in 1:4){
  assign(x = paste("plot", i-1, sep = ""), 
         value = VlnPlot(object = subset(subset(Integrated, subset = SCINA.Cell.Labels.Wu == labelVect[i])),
                         group.by = "batch", features = "CHAC1",
                         cols = paletteer_d("MetBrewer::Egypt", n = 3))+
           labs(title = "")+
           geom_boxplot(position=position_dodge(1))+
           ylab("CHAC1"))
}

figure <- ggarrange(plot0, plot1, plot2, plot3,
                    labels = c(labelVect[1], labelVect[2], labelVect[3], labelVect[4]),
                    ncol = 2, nrow = 2)+
  labs(title = "CHAC1")

####Supplemental Figure 1C####
for(i in 1:4){
  assign(x = paste("plot", i-1, sep = ""), 
         value = VlnPlot(object = subset(subset(Integrated, subset = SCINA.Cell.Labels.Wu == labelVect[i])),
                         group.by = "batch", features = "SLC7A11",
                         cols = paletteer_d("MetBrewer::Egypt", n = 3))+
           labs(title = "")+
           geom_boxplot(position=position_dodge(1))+
           ylab("SLC7A11"))
}

figure <- ggarrange(plot0, plot1, plot2, plot3,
                    labels = c(labelVect[1], labelVect[2], labelVect[3], labelVect[4]),
                    ncol = 2, nrow = 2)+
  labs(title = "SLC7A11")

####Figure 2B####


####Figure 2C####
ggplot(plotdf, aes(x = GATA3, y = CIL56, color = lineage_molecular_subtype))+
  geom_point()

ggscatter(plotdf, x = "GPX4", y = "erastin",
          add = "reg.line", conf.int = TRUE, 
          cor.coef = TRUE, cor.method = "pearson",
          xlab = "GPX4 Expression", ylab = "erastin AUC")

####Figure 2D####
VlnPlot(object = Integrated, group.by = 'Luminal', features = 'GATA3', pt.size=0)+
  geom_boxplot(position=position_dodge(1))

####Figure 3A####
VlnPlot(object = Integrated, group.by = 'Luminal', features = 'ITGB1', pt.size=0)+
  geom_boxplot(position=position_dodge(1))

####Supplemental Figure 3D####
AlphaIntegrins = c("ITGA1","ITGA2","ITGA3","ITGA4","ITGA5","ITGA6","ITGA7","ITGA8","ITGA9","ITGA10","ITGA11","ITGA12","ITGAV")
for(i in AlphaIntegrins){
  VlnPlot(object = Integrated, group.by = 'Luminal', features = i, pt.size=0)+
    geom_boxplot(position=position_dodge(1))
}


####Figure 5M####
VlnPlot(object = Integrated, group.by = 'Luminal', features = 'ITGB1', pt.size=0)+
  geom_boxplot(position=position_dodge(1))

