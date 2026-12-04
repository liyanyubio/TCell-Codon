######Step1:G_bulk_model#######阳性集gene1：Tcellmarker;阴性集noexp：Tcell_no_exp随机控制数量;all：提前构建的特征矩阵（具有一致性，矩阵非细胞特异，不需要更换）;path：设定输出结果保存的路径
#######Step2输出结果：G_bulk_allunknow_result.csv（所有基因的概率值）；G_bulk_allunknow_result_YESset.csv（所有预测为YES基因的概率值）；AUROC_AUPRC_value.csv（预测模型的准确率）；VarImp.csv（随机森林的重要性得分）
gene1<-as.matrix(read.csv("../T_bulk_feature/GeneListCellmarker.csv",header=F))
noexp<-as.matrix(read.csv("../T_bulk_feature/Tcell_no_exp2.csv",header=F))
all<-as.matrix(read.csv("../T_bulk_feature/G_bulk_feature_matrix.csv",header=T))[,-1]
path<-"../T_bulk_feature/"
source("../T_bulk_feature/G_bulk_function.R")
G_bulk_function(gene1,noexp,all,path)
######Step2:T_bulk_model#######阳性集gene：Tcellmarker;阴性集noexp：Tcell_no_exp随机控制数量;all：提前构建的Tcell具有细胞特异性的特征矩阵（Tcell特异性）
#######Step2输出结果：Foldmean_max_rfpls_unknow_preresult.csv（所有基因的概率值）；Foldmean_max_rfpls_unknow_preresult_YESset.csv（所有预测为YES基因的概率值）；10foldmean_rf_pls_AUROC_AUPRC_value.csv（预测模型的准确率）；VarImp.csv（随机森林的重要性得分）

gene<-as.matrix(read.csv("../T_bulk_feature/GeneListCellmarker.csv",header=F))
noexp<-as.matrix(read.csv("../T_bulk_feature/Tcell_no_exp2.csv",header=F))
all<-as.matrix(read.csv("../T_bulk_feature/2022.07.10_65_feature_matrix.csv"))[,c(1,6:70)]
path<-"../Test/"
source("../T_bulk_function.R")
T_bulk_function(gene,noexp,all,path)
######Step3:将Step1和Step2得到的候选基因进行细化，数量控制在50左右:一、亚类差异基因（unique and top），二、BulkSet（top），三、随机游走亚类拓展Set（top），四、网络邻居节点打分Set(top)
###Set1、亚类差异基因
file<-read.csv("../C1-C3_GeneSets/CD8T/CD8T_counts.csv",header=T)
metadata<-read.csv("../C1-C3_GeneSets/CD8T/CD8T_counts_meta.csv",header=T)[,2:3]
file[is.na(file)]<-"0"
file2<-apply(file[,-c(1,2)],2,as.numeric)
row.names(file2)<-file[,1]
path<-"../C1-C3_GeneSets/CD8T/"
source("../C1-C3_GeneSets/CD8T/Diff_function_part1.R")
Diff_function_part1(file2,metadata,path)
Candidateset<-unique(read.csv("../C1-C3_GeneSets/Candidateset.csv",header=T)[,2])
pathinput<-"../C1-C3_GeneSets/CD8T/"
pathout<-"../C1-C3_GeneSets/CD8T/"
source("../C1-C3_GeneSets/CD8T/Diff_function_part2.R")
Diff_function_part2(metadata,pathinput,pathout,Candidateset)

###Set2、BulkSet(先利用linux shell 计算num，详见参考Bulk_CD4T_Set生成代码，再用R提取Candidateset，具有较多的调控元件或者排名前多少,这个抽取过程可以灵活一点，需要检查集合的数量，过多过少都不好)
R
Candidateset<-unique(read.csv("../C1-C3_GeneSets/Candidateset.csv",header=T)[,2])
pathinput2<-"../C1-C3_GeneSets/CD8Tcell/"
pathout<-"../C1-C3_GeneSets/BulkSet/"
source("../BulkSet_functionCD8.R")
name1<-c("ATAC_num","Common_SNP_num","DHS_num","H3K4me1_num","FAIRE_num","SE_num","TE_num")
name2<-c("ChromHMM_num","TF_num")
BulkSet_functionCD8(name1,name2,pathinput2,pathout,Candidateset)
###Set3、网络挖掘拓展Set
GGnet<-as.matrix(read.csv("../C1-C3_GeneSets/CD8T/Network/CD8_Pearson05_Pair.csv",header=T)[,c(1,2,4)]);
GAnet<-as.matrix(read.table("../C1-C3_GeneSets/CD8T/Network/GSE129785_cicero_CD8T_gene_peak_pair.txt",header=T));
ATFnet<-as.matrix(read.table("../C1-C3_GeneSets/CD8T/Network/GSE129785_cicero_CD8T_TF_peak_pair.txt",header=T));
Subset<-c("Subset1_NaiveCD8T","Subset2_EffectorCD8T","Subset3_Effector_memoryCD8T","Subset4_Central_memoryCD8T")
marker<-as.matrix(unique(read.csv("../C1-C3_GeneSets/Cellmarker/CD8T_markergene.csv",header=F)))
Submarker<-c("CD8T_markergene_Subset1_NaiveCD8T.csv","CD8T_markergene_Subset2_EffectorCD8T.csv","CD8T_markergene_Subset3_Effector_memoryCD8T.csv","CD8T_markergene_Subset4_Central_memoryCD8T.csv")
pathinput<-"../C1-C3_GeneSets/Cellmarker/"
pathout<-"../C1-C3_GeneSets/CD8T/WalkSet2/"
Candidateset<-as.matrix(unique(read.csv("../C1-C3_GeneSets/Candidateset.csv",header=T)[,2]))
source("../Walk_function005.R")
Walk_function005(Subset,pathout,Candidateset)
pathout<-"../C1-C3_GeneSets/CD8T/NetworkSet2/"
source("../Network_function005.R")
Network_function005(Subset,pathout,Candidateset)

######Step4:富集分析，包括三种富集分析方法，集合包括：一、收集的cellmarker；二、收集的GO Term 基因集合；三、亚类差异基因（unique and top），四、BulkSet（top），五、随机游走亚类拓展Set（top），；六、网络邻居节点打分Set(top)
file<-read.csv("../C1-C3_GeneSets/CD8T/CD8T_counts.csv",header=T)
file[is.na(file)]<-"0"
file1<-apply(file[,-c(1,2)],2,as.numeric)
row.names(file1)<-file[,1]
file2<-file1
***************************************************************收集的cellmarker
pathout<-"../C1-C3_GeneSets/CD8T/Enrichment"
pathinput<-"../C1-C3_GeneSets/Cellmarker/"
setwd("../C1-C3_GeneSets/Cellmarker/")
name<-c("CD8T_markergene.csv","CD8T_markergene_Subset1_NaiveCD8T.csv","CD8T_markergene_Subset2_EffectorCD8T.csv","CD8T_markergene_Subset3_Effector_memoryCD8T.csv","CD8T_markergene_Subset4_Central_memoryCD8T.csv","GeneListGOAnnotation2_CD8Tcell_assoctated_Set1.csv")
source("../C1-C3_GeneSets/CD8T/Step4_Enrich_function.R")
Step4_Enrich_function(pathinput,name,pathout)

***************************************************************亚类差异基因（unique and top）
pathout<-"../C1-C3_GeneSets/CD8T/Enrichment"
pathinput<-"../C1-C3_GeneSets/CD8T/DidffSet_batchAll/"
setwd("../C1-C3_GeneSets/CD8T/DidffSet_batchAll/")
name<-dir()
source("../Step4_Enrich_function.R")
Step4_Enrich_function(pathinput,name,pathout)

***************************************************************网络邻居节点打分Set(top)
pathout<-"../C1-C3_GeneSets/CD8T/Enrichment"
pathinput<-"../C1-C3_GeneSets/NetworkSet2/"
setwd("../C1-C3_GeneSets/NetworkSet2/")
name<-dir()
source("../Step4_Enrich_function.R")
Step4_Enrich_function(pathinput,name,pathout)

***************************************************************随机游走亚类拓展Set
pathout<-"../C1-C3_GeneSets/CD8T/Enrichment"
pathinput<-"../C1-C3_GeneSets/WalkSet2/"
setwd("../C1-C3_GeneSets/WalkSet2/")
name<-dir()
source("../Step4_Enrich_function.R")
Step4_Enrich_function(pathinput,name,pathout)

***************************************************************BulkSet
pathout<-"../C1-C3_GeneSets/CD8T/Enrichment"
pathinput<-"../C1-C3_GeneSets/BulkSet/"
setwd("../C1-C3_GeneSets/BulkSet/")
name<-dir()
source("../Step4_Enrich_function.R")
Step4_Enrich_function(pathinput,name,pathout)

***************************************************************合并富集矩阵
mate<-read.csv("../C1-C3_GeneSets/CD8T/CD8T_counts_meta.csv",header=T)
info<-read.csv("../C1-C3_GeneSets/CD8T/Enrichresult_info1.csv",header=F)
i=1
part<-read.csv(paste0("../C1-C3_GeneSets/CD8T/Enrichment/",info[i,3],".csv"),header=T)[,2:3]
colnames(part)<-c("Barcode","value")
result<-as.matrix(merge(mate,part,by.x="Barcode",by.y="Barcode",all.y=T))
for(i in 2:length(info[,1]))
{
part<-read.csv(paste0("../C1-C3_GeneSets/CD8T/Enrichment/",info[i,3],".csv"),header=T)[,2:3]
colnames(part)<-c("Barcode","value")
result<-as.matrix(merge(result,part,by.x="Barcode",by.y="Barcode",all.x=T))
print(i)
}
result2<-cbind(result[,1],abs(apply(result[,5:85],2,as.numeric)),result[,4])
colnames(result2)<-c("Barcode",paste0(info[,1],"_",info[,2]),"Label")
write.csv(result2,"../C1-C3_GeneSets/CD8T/Enrichmatrix_result.csv",row.names=F)

######Step5:Caret训练模型
library(caret)
library(e1071)
library(randomForest)
library(ROCR)
library(PRROC)
library(naivebayes)
library(pls)
library(pROC)
library(precrec)
Xiaorong_result<-matrix("NA",ncol=3,nrow=12)
Trainname2<-as.matrix(read.csv("../Step1_RF/CD8T/Caret_Train_BatchAll.csv",header=F))[,2]
Testname<-as.matrix(read.csv("../Step1_RF/CD8T/Caret_Test_BatchAll.csv",header=F))[,2]
Trainname<-matrix(Trainname2[-which(Trainname2%in%Testname)],ncol=1)
Enrichresult3_mate<-as.matrix(read.csv("../Step1_RF/CD8T/Enrichresult_mate.csv",header=F))
Set<-list()
Set[[13]]<-Enrichresult3_mate[which(Enrichresult3_mate[,1]%in%"AUCell"),4]
Set[[14]]<-Enrichresult3_mate[which(Enrichresult3_mate[,1]%in%"GSVA"),4]
Set[[15]]<-Enrichresult3_mate[which(Enrichresult3_mate[,1]%in%"UCell"),4]

Enrichmatrixall<-as.matrix(read.csv("../Step1_RF/CD8T/Enrichmatrix_result_batchAll.csv",header=T))
for(z in 13:15)
{
Enrichmatrixchai<-Enrichmatrixall[which(Enrichmatrixall[,1]%in%Testname),c(1,which(colnames(Enrichmatrixall)%in%Set[[z]]),length(Enrichmatrixall[1,]))]
L<-length(Enrichmatrixchai[1,])
L2<-length(Enrichmatrixchai[1,])-1
trainData<-apply(Enrichmatrixall[which(Enrichmatrixall[,1]%in%Trainname),which(colnames(Enrichmatrixall)%in%Set[[z]])],2,as.numeric)
trainmdrrClass<-Enrichmatrixall[which(Enrichmatrixall[,1]%in%Trainname),length(Enrichmatrixall[1,])]
testData<-apply(Enrichmatrixchai[,2:L2],2,as.numeric)
testmdrrClass<-Enrichmatrixchai[,L]
Train_list<-createFolds(trainmdrrClass,k = 10,list = TRUE,returnTrain = TRUE)
models<-list()
Pred_Testlist_rfFit1<-list()
Var<-list()
for(j in 1:10)
{
newdata2_Train<-trainData[Train_list[[j]],]
newdata2_Validation<-trainData[-Train_list[[j]],]
mdrrClass_Train<-trainmdrrClass[Train_list[[j]]]
mdrrClass_Validation<-trainmdrrClass[-Train_list[[j]]]
subsets=c(10,20,30,40,50,60,70,81)
ctrl= rfeControl(functions = rfFuncs, method = "cv")
Profile = rfe(as.data.frame(newdata2_Train),factor(mdrrClass_Train),metric ="Accuracy", sizes = subsets, rfeControl = ctrl)
print(Profile)
Profile$optVariables
newdata3_Train<-newdata2_Train[,Profile$optVariables]
newdata3_Validation<-newdata2_Validation[,Profile$optVariables]
Var[j]= list(Var=Profile$optVariables)
fitControl = trainControl(method ="repeatedcv", number = 10, repeats = 3,returnResamp = "all")
rfFit1= train(as.data.frame(newdata3_Train),factor(mdrrClass_Train),method = "rf",trControl = fitControl,tuneLength = 10,verbose = F)
models[[j]]= list(rfFit1=rfFit1)
Pred_Test_rfFit1 = predict(models[[j]]$rfFit1, as.data.frame(testData), type = 'prob')
Pred_Testlist_rfFit1[[j]]<-list(rfFit1=Pred_Test_rfFit1)
}
print(z)
save.image(paste0("../Step1_RF/CD8T/BatchAll_Enrichmatrix_result2_XiaorongTest_Set",z,".RData"))
}

for(z in 13:15)
{
meth3list<-list()
load(paste0("../Step1_RF/CD8T/BatchAll_Enrichmatrix_result2_XiaorongTest_Set",z,".RData"))
Enrichmatrixall<-as.matrix(read.csv("../Step1_RF/CD8T/Enrichmatrix_result_batchAll.csv",header=T))
L<-length(Enrichmatrixall[1,])
L2<-length(Enrichmatrixall[1,])-1
testData<-apply(Enrichmatrixall[,2:L2],2,as.numeric)
testmdrrClass<-Enrichmatrixall[,L]
for(j in 1:10)
{
Pred_Test_rfFit1 = predict(models[[j]]$rfFit1, as.data.frame(testData[,Var[[j]]]), type = 'prob')
Pred_Testlist_rfFit1[[j]]<-list(rfFit1=Pred_Test_rfFit1)
}

meanrfFit1<-c()
for(i in 1:4)
{
meanrfFit1<-cbind(meanrfFit1,unlist(lapply(1:length(Pred_Testlist_rfFit1[[1]]$rfFit1[,1]),function(x) sum(Pred_Testlist_rfFit1[[1]]$rfFit1[x,i],Pred_Testlist_rfFit1[[2]]$rfFit1[x,i],Pred_Testlist_rfFit1[[3]]$rfFit1[x,i],Pred_Testlist_rfFit1[[4]]$rfFit1[x,i],Pred_Testlist_rfFit1[[5]]$rfFit1[x,i],Pred_Testlist_rfFit1[[6]]$rfFit1[x,i],Pred_Testlist_rfFit1[[7]]$rfFit1[x,i],Pred_Testlist_rfFit1[[8]]$rfFit1[x,i],Pred_Testlist_rfFit1[[9]]$rfFit1[x,i],Pred_Testlist_rfFit1[[10]]$rfFit1[x,i])/10)))
}
meth3list[[z]]<-meanrfFit1
}
source("../Step1_RF/CD8T/Accuracy.R")
result<-c()
for(j in 1:4)
{
a<-unlist(lapply(1:length(meth3list[[15]][,1]),function(x) max(meth3list[[13]][x,j],meth3list[[14]][x,j],meth3list[[15]][x,j])))
result<-cbind(result,matrix(a,ncol=1))
}
locarfFit1<-unlist(lapply(1:length(result[,1]),function(x) if(max(result[x,])/max(result[x,-unique(which.max(result[x,]))])<1.5) {print("Unknow")} else{print(x)}))
preV<-unlist(lapply(1:length(result[,1]),function(x) which.max(result[x,])))
preV2<-preV[-which(locarfFit1%in%"Unknow")]
y<-testmdrrClass[-which(locarfFit1%in%"Unknow")]
y2<-as.numeric(unlist(lapply(1:length(y),function(x)strsplit(y[x],split="\\.")[[1]][1])))
ACC1<-Accuracy_fun4(as.numeric(preV2),as.numeric(y2))
preV[which(locarfFit1%in%"Unknow")]<-"Unknow"
write.csv(cbind(testData[,c(1,L)],preV),paste0("../Step1_RF/CD8T/EnrichmatrixTest_Label_pre_Result.csv"),row.names=T)


