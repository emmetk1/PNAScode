# Analysis of Single Cell RNA seq data for GATA3 Promotes Ferroptosis Resistance by Repressing Integrin β1 Signaling

## Directions for properly executing code

This code requires downloads of single cell data processed through cell ranger and filtered for outlier cells. This data can be accessed through GEO using the accession number GSE301773. For this code to work you must download the DMSO, 3hr, and 12hr matrices and place them in the Data folder.

This directory has a total of 4 different scripts which serve the following functions

*Libraries.R : Load in all required packages for project
*SingleCellDataLoadingandAnalysis.R : Load in all data, clean, and process for it to be visualized in the future
*PseudobulkingScript.R : Follow a pseudobulking technique to create list of differentially expressed genes between DMSO and 3hr, and DMSO and 12 hour samples in order to get differentially expressed genes for supplementary figure 1B
*Create all graphs that are published in the paper

This code can be used to make the following graphs from "GATA3 Promotes Ferroptosis Resistance by Repressing Integrin β1 Signaling"
* Figure 1B:

<img src="https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/Figure1B.pdf" alt="isolated" width="200"/>

* Figure 1C:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/Figure1C.pdf)

* Figure 1D:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/Figure1D.pdf)

* Figure 2D:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/Figure2D.pdf)

* Figure 3A:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/Figure3A.pdf)

* Figure 5M:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/Figure5M.pdf)

* Supplementary Figgure 1A:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/SupplementaryFigure1A.pdf)

* Supplementary Figure 3D:

![image alt](https://github.com/emmetk1/PNAScode/blob/master/SingleCell/Plots/SupplementFigure3d.pdf)
