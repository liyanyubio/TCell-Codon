Diff_function_part2<-function(metadata,pathinput,pathout,Candidateset)
{
name<-unique(metadata[,2])
for(i in 1:length(name))
{
DiffSet<-as.matrix(read.csv(paste0(pathinput,"/Diff001pvalue_",name[i],".csv"),header=T))
DiffSet2<-DiffSet[which(DiffSet[,1]%in%Candidateset),]
Other<-unique(matrix(unlist(lapply(c(1:length(name))[-which(c(1:length(name))%in%i)],function(x) read.csv(paste0(pathinput,"Diff001_",name[x],".csv"),header=F))),ncol=1))
DiffSet3<-DiffSet2[-which(DiffSet2[,1]%in%Other),]
print(name[i])
if(length(unique(DiffSet3[,1]))<=50)
{
print(length(unique(DiffSet3[,1])))
DiffSet4<-unique(DiffSet3[,1])
write.csv(DiffSet4,paste0(pathout,"/uniqueDiff001_",name[i],".csv"),row.names=F,col.names=F)}else{
print(length(unique(DiffSet3[,1])))
DiffSet4<-unique(DiffSet3[which(rank(DiffSet3[,2])<= 50),1])####按数值排名最小的50
write.csv(DiffSet4,paste0(pathout,"/uniqueDiff001_",name[i],"_top50.csv"),row.names=F,col.names=F)
}
DiffSet<-as.matrix(read.csv(paste0(pathinput,"/Diff005pvalue_",name[i],".csv"),header=T))
DiffSet2<-DiffSet[which(DiffSet[,1]%in%Candidateset),]
Other<-unique(matrix(unlist(lapply(c(1:length(name))[-which(c(1:length(name))%in%i)],function(x) read.csv(paste0(pathinput,"Diff005_",name[x],".csv"),header=F))),ncol=1))
DiffSet3<-DiffSet2[-which(DiffSet2[,1]%in%Other),]
print(name[i])
if(length(unique(DiffSet3[,1]))<=50)
{
print(length(unique(DiffSet3[,1])))
DiffSet4<-unique(DiffSet3[,1])
write.csv(DiffSet4,paste0(pathout,"/uniqueDiff005_",name[i],".csv"),row.names=F,col.names=F)}else{
print(length(unique(DiffSet3[,1])))
DiffSet4<-unique(DiffSet3[which(rank(DiffSet3[,2])<= 50),1])####按数值排名最小的50
write.csv(DiffSet4,paste0(pathout,"/uniqueDiff005_",name[i],"_top50.csv"),row.names=F,col.names=F)
}
}
}
