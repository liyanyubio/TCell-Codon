BulkSet_function<-function(pathinput2,pathout,Candidateset)
{
name1<-c("ATAC_num","Common_SNP_num","DHS_num","H3K4me3_logp","POLR2A_logp")
for(i in 1:length(name1))
{
file<-read.csv(paste0(pathinput2,name1[i],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
TOPSet2<-unique(file2[which(rank(file2[,1])>= length(file2[,1])-49),2])####按数值排名最高的50
write.csv(TOPSet2,paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name1[i],"_top50.csv"),row.names=F)
}

name2<-c("SE_num","ChromHMM_num","TE_num","TF4_num")
file<-read.csv(paste0(pathinput2,name2[1],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
print(paste0("SE_",length(unique(file2[which(file2[,1]>2),2]))))
write.csv(unique(file2[which(file2[,1]>2),2]),paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name2[1],"_over2.csv"),row.names=F)

file<-read.csv(paste0(pathinput2,name2[2],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
print(paste0("ChromHMM_",length(unique(file2[which(file2[,1]>14),2]))))
write.csv(sample(unique(file2[which(file2[,1]>14),2]),50),paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name2[2],"_over14_top50.csv"),row.names=F)

file<-read.csv(paste0(pathinput2,name2[3],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
print(paste0("TE_",length(unique(file2[which(file2[,1]>4),2]))))
write.csv(unique(file2[which(file2[,1]>4),2]),paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name2[3],"_over4.csv"),row.names=F)

file<-read.csv(paste0(pathinput2,name2[4],".csv"))
file2<-file[which(file[,2]%in%Candidateset),]
print(paste0("TF_",length(unique(file2[which(file2[,1]>7),2]))))
write.csv(unique(file2[which(file2[,1]>7),2]),paste0(pathout,"G_Bulk_T_Bulk_YESset_CD4T_featurematrix3_",name2[4],"_over7.csv"),row.names=F)
}