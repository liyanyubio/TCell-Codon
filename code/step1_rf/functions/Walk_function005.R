Walk_function005<-function(Subset,pathout,Candidateset)
{
for(i in 1:length(Subset))
{
DEscore2<-as.matrix(read.table(paste0(pathout,"DEscore_",Subset[i],"_realscore.txt"),header=F));
colnames(DEscore2)<-c("Gene","Rowscore","Descore","RowDescore")
node_score<-as.matrix(read.table(paste0(pathout,"DEscore_",Subset[i],"_Permutationscore.txt"),header=T));
node_score3<-merge(DEscore2,node_score,by.x="Gene",by.y="Gene")
node_score4<-cbind(node_score3[,1:4],matrix(unlist(lapply(1:length(node_score3[,1]),function(x) length(which(as.numeric(node_score3[x,4])<as.numeric(node_score3[x,6:105])))/100)),ncol=1))
write.table(node_score4,paste0(pathout,"DEscore_",Subset[i],"_Permutationscore_pvalue.txt"),quote=F,row.names=F,sep="\t");
write.table(node_score4[which(node_score4[,5]<0.05),],paste0(pathout,"DEscore_",Subset[i],"_Permutationscore_pvalue005.txt"),quote=F,row.names=F,sep="\t");
node_score6<-node_score4[which(node_score4[,5]<0.05),]
node_score5<-node_score6[which(node_score6[,1]%in%Candidateset),]
if(length(unique(node_score5[which(node_score5[,5]<0.05),1]))<=50)
{
print(length(unique(node_score5[which(node_score5[,5]<0.05),1])))
pvalueSet<-unique(node_score5[which(node_score5[,5]<0.05),1])
write.csv(pvalueSet,paste0(pathout,"Walk_",Subset[i],"_pvalue005.csv"),row.names=F,col.names=F)
}else{
print(length(unique(node_score5[which(node_score5[,5]<0.05),1])))
pvalueSet2<-unique(node_score5[which(rank(node_score5[,4])>= length(node_score5[,1])-49),1])####按数值排名最高的50
write.csv(pvalueSet2,paste0(pathout,"Walk_",Subset[i],"_pvalue005_top50.csv"),row.names=F,col.names=F)
}
print(i)
}
}