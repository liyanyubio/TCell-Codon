Diff_function_part1<-function(file2,metadata,path)
{
name<-unique(metadata[,2])
library(edgeR)
for(i in 1:length(name))
{
group<-metadata[,2]
group[which(group%in%name[i])]<-name[i]
group[-which(group%in%name[i])]<-"other"
dge <- DGEList(counts=file2, group=factor(group))
group_edgeR <- factor(group)
design <- model.matrix(~group_edgeR)
dge1 <- estimateDisp(dge, design = design)
fit <- glmFit(dge1, design)
res <- glmLRT(fit)
pVals <- res$table[,4]
names(pVals) <- rownames(res$table)
pVals <- p.adjust(pVals, method = "fdr")
sigDE <- names(pVals)[pVals < 0.05]
sigDE2 <- names(pVals)[pVals < 0.01]
result<-cbind(matrix(names(pVals),ncol=1),matrix(pVals,ncol=1))
write.csv(result[which(result[,2]<0.05),],paste0(path,"Diff005pvalue_",name[i],".csv"),row.names=F,col.names=F)
write.csv(unique(sigDE),paste0(path,"/Diff005_",name[i],".csv"),row.names=F,col.names=F)
write.csv(result[which(result[,2]<0.01),],paste0(path,"Diff001pvalue_",name[i],".csv"),row.names=F,col.names=F)
write.csv(unique(sigDE2),paste0(path,"/Diff001_",name[i],".csv"),row.names=F,col.names=F)
print(i)
}
}
