G_bulk_function<-function(gene1,noexp,all,path)
{
library(caret)
library(e1071)
library(randomForest)
library(ROCR)
library(PRROC)
library(pROC)
library(precrec)
models<-list()
Var<-list()
VarImp<-list()
Validation_ROC_ESC<-list()
all2<-apply(all[,-1],2,as.numeric)
rownames(all2)<-all[,1]
YES<-as.matrix(all[which(all[,1]%in%gene1),])
NO1<-as.matrix(all[which(all[,1]%in%noexp),])
NO<-NO1[sample(1:length(NO1[,1]),length(YES[,1])),]
Test_yes<-YES[sample(1:length(YES[,1]),round(length(YES[,1])/5,0)),]
Test_no<-NO[sample(1:length(NO[,1]),round(length(YES[,1])/5,0)),]
Train_yes<-YES[-which(YES[,1]%in%Test_yes[,1]),]
Train_no<-NO[-which(NO[,1]%in%Test_no[,1]),]
Test_set<-as.matrix(rbind(cbind(Test_yes,"YES"),cbind(Test_no,"NO")))
Train_set<-as.matrix(rbind(cbind(Train_yes,"YES"),cbind(Train_no,"NO")))
l<-length(Train_set[1,])-1
l2<-length(Train_set[1,])
Train_newdata<-apply(Train_set[,2:l],2,as.numeric)
rownames(Train_newdata)<-Train_set[,1]
Train_mdrrClass<-matrix(Train_set[,l2],ncol=1)
Test_newdata<-apply(Test_set[,2:l],2,as.numeric)
rownames(Test_newdata)<-Test_set[,1]
Test_mdrrClass<-matrix(Test_set[,l2],ncol=1)
k=1
j=1
subsets=c(2000,4000,6000,8000,10000,12000,14000,16000,17151)
ctrl= rfeControl(functions = rfFuncs, method = "cv")
Profile = rfe(as.data.frame(Train_newdata),factor(Train_mdrrClass),metric ="Accuracy", sizes = subsets, rfeControl = ctrl)
newdata3_Train<-Train_newdata[,Profile$optVariables]
newdata3_Test<-Test_newdata[,Profile$optVariables]
Var[[k*j]]= list(Var=Profile$optVariables)
fitControl = trainControl(method ="repeatedcv", number = 10, repeats = 3,returnResamp = "all")
rfFit1= train(as.data.frame(newdata3_Train),factor(Train_mdrrClass),method = "rf",trControl = fitControl,tuneLength = 10,verbose = F)
models[[k*j]]= list(rfFit1=rfFit1)
VarrfFit1=varImp(models[[k*j]]$rfFit1,scale=FALSE)
VarImp[[k*j]]=list(VarrfFit1)
probValues= extractProb(models[[k*j]],testX = as.data.frame(newdata3_Test),testY = factor(Test_mdrrClass))
test_probValues = subset(as.data.frame(probValues), dataType == "Test")
Pred1_rf= subset(test_probValues, model =="rf")
Pred1_rf$lable=ifelse(Pred1_rf$obs=='YES',yes=1,0)
Pred2_rf<-prediction(Pred1_rf$YES,Pred1_rf$lable)
Pred3_rf<-performance(Pred2_rf, measure="tpr", x.measure="fpr")
precrec_Pred1_rf <- evalmod(scores=Pred1_rf$YES,labels=Pred1_rf$lable)
Validation_ROC_ESC[[k*j]]<-list(Valid1_rf=Pred1_rf)
write.csv(VarImp[[k*j]][[1]][1]$importance,paste0(path,"VarImp.csv"))
write.csv(rbind(as.numeric(performance(Pred2_rf,'auc')@y.values),as.numeric(auc(precrec_Pred1_rf)$aucs[2])),paste0(path,"AUROC_AUPRC_value.csv"))
pdf(paste0(path,"G_bulk_RF_PRC.pdf"))
autoplot(precrec_Pred1_rf,curvetype = "PRC")
dev.off()
pdf(paste0(path,"G_bulk_RF_ROC.pdf"))
plot(Pred3_rf,col="#94c38e",lwd=2)
dev.off()
unknowValues= extractProb(models[[k*j]],testX = as.data.frame(all2[,Profile$optVariables]),testY = factor(rep("unknow",length(all2[,1]))))
unknow_probValues = subset(as.data.frame(unknowValues), dataType == "Test")
unknow_rf= subset(unknow_probValues, model =="rf")
write.csv(unknow_rf,paste0(path,"G_bulk_allunknow_result.csv"))
write.csv(unknow_rf[which(unknow_rf[,4]%in%"YES"),],paste0(path,"G_bulk_allunknow_result_YESset.csv"))
save.image(file = paste0(path,"G_bulk_result.RData"))
}
