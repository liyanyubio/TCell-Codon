BulkSet_functionCD8<-function(name1,name2,pathinput2,pathout,Candidateset)
{
for(i in 1:length(name1))
{
file<-read.csv(paste0(pathinput2,name1[i],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
TOPSet2<-unique(file2[which(rank(file2[,1])>= length(file2[,1])-49),2])####按数值排名最高的50
write.csv(TOPSet2,paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name1[i],"_top50.csv"),row.names=F)
}

file<-read.csv(paste0(pathinput2,name2[1],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
print(paste0("ChromHMM_",length(unique(file2[which(file2[,1]>14),2]))))
write.csv(sample(unique(file2[which(file2[,1]>14),2]),50),paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name2[1],"_over14_top50.csv"),row.names=F)

file<-read.csv(paste0(pathinput2,name2[2],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
print(paste0("TF_",length(unique(file2[which(file2[,1]>1),2]))))
write.csv(sample(unique(file2[which(file2[,1]>1),2]),50),paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name2[2],"_over2_top50.csv"),row.names=F)
}