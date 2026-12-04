Step4_Enrich_function<-function(pathinput,name,pathout)
{
library(AUCell)
library(ggtree)
library(GSEABase)
library(GSVA)
library(UCell)
library(singscore)
for(j in 1:length(name))
{
geneSets<-read.csv(paste0(pathinput,name[j]),header=F)
cells_rankings<-AUCell_buildRankings(file2)
cells_AUC <- AUCell_calcAUC(geneSets,cells_rankings)
cells_AUC_result<-cbind(matrix(colnames(cells_AUC@assays@data$AUC),ncol=1),matrix(cells_AUC@assays@data$AUC,ncol=1))
cells_gsva<-gsva(file2,geneSets)
cells_gsva_result<-cbind(matrix(colnames(cells_gsva),ncol=1),matrix(cells_gsva,ncol=1))
cells_UCell <- ScoreSignatures_UCell(file2, features=geneSets)
cells_UCell_result<-cbind(matrix(row.names(cells_UCell),ncol=1),matrix(cells_UCell,ncol=1))
write.csv(cells_AUC_result,paste0(pathout,"AUCell_",name[j]))
write.csv(cells_gsva_result,paste0(pathout,"GSVA_",name[j]))
write.csv(cells_UCell_result,paste0(pathout,"UCell_",name[j]))
print(j)
}
}