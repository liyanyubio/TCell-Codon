Network_function005<-function(Subset,pathout,Candidateset)
{
for(i in 1:length(Subset))
{
random2bulkpvalue<-as.matrix(read.table(paste0(pathout,"Network_",Subset[i],"_scorepvalue.txt"),header=F));
random2bulkpvalue2<-random2bulkpvalue[which(random2bulkpvalue[,3]<0.05),]
random2bulkpvalue3<-random2bulkpvalue2[which(random2bulkpvalue2[,1]%in%Candidateset),]
if(length(unique(random2bulkpvalue3[which(random2bulkpvalue3[,3]<0.05),1]))<=50)
{
print(length(unique(random2bulkpvalue3[which(random2bulkpvalue3[,3]<0.05),1])))
pvalueSet<-unique(random2bulkpvalue3[which(random2bulkpvalue3[,3]<0.05),1])
write.csv(pvalueSet,paste0(pathout,"Network_",Subset[i],"_pvalue005.csv"),row.names=F,col.names=F)
}else{
print(length(unique(random2bulkpvalue3[which(random2bulkpvalue3[,3]<0.05),1])))
pvalueSet2<-unique(random2bulkpvalue3[which(rank(random2bulkpvalue3[,2])>= length(random2bulkpvalue3[,1])-49),1])####按数值排名最高的50
write.csv(pvalueSet2,paste0(pathout,"Network_",Subset[i],"_pvalue005_top50.csv"),row.names=F,col.names=F)
}
print(i)
}
}