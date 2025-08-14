####Read in expression and metadata files from CCLE and clean up####
metadata = read.csv("Data/sample_info.csv")
expressionData = read.csv("Data/OmicsExpressionProteinCodingGenesTPMLogp1.csv")
rownames(expressionData) = expressionData$X
expressionData$X = NULL
rownames(metadata) = metadata$DepMap_ID
metadata$DepMap_ID = NULL

#### Read in drug sensitivity data from CTRP ####
CTRPdata = read.csv("Data/Erastin Sensitivity.csv")
rownames(CTRPdata) = CTRPdata$na
CTRPdata$na = NULL

## Include only cell lines that are breast cancer with 2D adherent growth patterns and that have CTRP and CCLE data associated with it####
metadata = metadata[metadata$primary_disease == "Breast Cancer" & metadata$default_growth_pattern == "2D: adherent",]
metadata = metadata[metadata$stripped_cell_line_name %in% colnames(CTRPdata),]
metadata = metadata[rownames(metadata) %in% rownames(expressionData),]

## Filter expression dataset and CTRP dataset for cell lines in metadata##
expressionDataSelect = expressionData[which(rownames(expressionData) %in% rownames(metadata)),]
CTRPdata = CTRPdata[,colnames(CTRPdata) %in% metadata$stripped_cell_line_name]
colnames(expressionDataSelect) = gsub("\\..*", "", colnames(expressionDataSelect))

##Get all of the data in the same order##
metadata = metadata[order(rownames(metadata)),]
expressionDataSelect = expressionDataSelect[which(rownames(expressionDataSelect) %in% rownames(metadata)),]
expressionDataSelect = expressionDataSelect[order(rownames(expressionDataSelect)),]


### Clean up Data and properly label dataframes###
rownames(metadata) = metadata$stripped_cell_line_name
rownames(expressionDataSelect) = metadata$stripped_cell_line_name

CTRPdata = as.data.frame(t(CTRPdata))
CTRPdata = CTRPdata[order(rownames(CTRPdata)),]
metadata$ID = rownames(metadata)

#Add in CTRP data for ferroptosis inducers to metadata #
metadata$erastin = CTRPdata$erastin
metadata$RSL3 = CTRPdata$`1S,3R-RSL-3`
metadata$CIL56 = CTRPdata$CIL56


### Correlate expression with CTRP data for ferroptosis inducers ###
ErastinCorrelation = vector( "numeric" , ncol(expressionDataSelect))
ErastinCorrelationPvalue = vector( "numeric" , ncol(expressionDataSelect))
RSL3Correlation = vector( "numeric" , ncol(expressionDataSelect))
RSL3CorrelationPvalue = vector( "numeric" , ncol(expressionDataSelect))
CIL56Correlation = vector( "numeric" , ncol(expressionDataSelect))
CIL56CorrelationPvalue = vector( "numeric" , ncol(expressionDataSelect))
FerroptosisResistancePearson = vector( "numeric" , ncol(expressionDataSelect))
FerroptosisResistancePvalue = vector( "numeric" , ncol(expressionDataSelect))

for( i in 1:ncol(expressionDataSelect)){
  correlation = cor.test(expressionDataSelect[which(!is.na(metadata$erastin)),i], metadata$erastin[which(!is.na(metadata$erastin))], method = "pearson")
  ErastinCorrelation[i] = correlation$estimate
  ErastinCorrelationPvalue[i] = correlation$p.value
  correlation = cor.test(expressionDataSelect[which(!is.na(metadata$RSL3)),i], metadata$RSL3[which(!is.na(metadata$RSL3))],method = "pearson")
  RSL3Correlation[i] = correlation$estimate
  RSL3CorrelationPvalue[i] = correlation$p.value
  correlation = cor.test(expressionDataSelect[which(!is.na(metadata$CIL56)),i], metadata$CIL56[which(!is.na(metadata$CIL56))],method = "pearson")
  CIL56Correlation[i] = correlation$estimate
  CIL56CorrelationPvalue[i] = correlation$p.value

  print(i)
}

#plotdf = merge(metadata, expressionDataSelect, by = "ID")
#### Create correlation dataframe with all correlations and pVals along with a "total correlation" which is the culmination of all three ferroptosis inducers ####
CorrelationDataframe = data.frame(RSL3 = RSL3Correlation,
                                  Erastin = ErastinCorrelation,
                                  CIL56 = CIL56Correlation,
                                  RSL3Pval = RSL3CorrelationPvalue,
                                  ErastinPval = ErastinCorrelationPvalue,
                                  CIL56Pval = CIL56CorrelationPvalue,
                                  Gene = colnames(expressionDataSelect))
CorrelationDataframe$TotalCorrelation = (CorrelationDataframe$RSL3 + CorrelationDataframe$Erastin + CorrelationDataframe$CIL56)/3

####Read in Variable Features and Transcription Factors to find correlations to take note of####
TCGAvariable = read.csv("geneSets/TCGAvariablefeatures.csv")
TCGAvariable = TCGAvariable$x
TranscriptionFactors = read.csv("geneSets/TranscriptionFactors.csv")
TranscriptionFactors = TranscriptionFactors$Gene
CorrelationDataframeSelect = CorrelationDataframe[!is.na(CorrelationDataframe$TotalCorrelation),]

CorrelationDataframeTF = CorrelationDataframeSelect[CorrelationDataframeSelect$Gene %in% TranscriptionFactors,]
VariableTFcorrelation = CorrelationDataframeTF[CorrelationDataframeTF$Gene %in% TCGAvariable,]

#### Include in Luminal Breast Cancer Transcription Factors Defined in Literature ####
LuminalBreastGenes = c("GATA3","TRPS1","AR","ESR1","XBP1","PGR","FOXA1","ZNF217","ZNF652","SPDEF","ZNF703")

#### Filter graph based on correlation with all of the ferroptosis inducers and create a "luminal related" label ####
VariableTFcorrelationGRAPH = VariableTFcorrelation[VariableTFcorrelation$TotalCorrelation>0,]

VariableTFcorrelationGRAPH = VariableTFcorrelationGRAPH[order(VariableTFcorrelationGRAPH$TotalCorrelation, decreasing = T),]
VariableTFcorrelationGRAPH$LuminalRelated = VariableTFcorrelationGRAPH$Gene %in% LuminalBreastGenes

####Make bargraph of correlation values of transcriptionfactors ####
ggplot(VariableTFcorrelationGRAPH, aes(reorder(Gene, Erastin), Erastin, fill = LuminalRelated)) +
  geom_col() +
  coord_flip() +
  theme_classic()+
  labs(x="Proliferation genes in Breast Cancer", y=" Pearson Correlation With Average Erastin Resistance",
       title="Correlation with Erastin Resistance")

#### make correlation plots ####
plotdf = merge(metadata, expressionDataSelect, by = "ID")
VariableTFs = c("FOSB","GATA3","AR","HOXB5","SIX1","FOXA1","ESR1","PGR","EN1","SIX2","TFCP2L1","ZBTB18")
for(i in VariableTFs){
  ggscatter(plotdf, x = "GPX4", y = "erastin",
          add = "reg.line", conf.int = TRUE, 
          cor.coef = TRUE, cor.method = "pearson",
          xlab = "GPX4 Expression", ylab = "erastin AUC")
}





