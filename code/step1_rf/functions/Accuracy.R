MicroF1_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  precision<-sum(tp)/(sum(tp)+sum(fp))
  recall<-sum(tp)/(sum(tp)+sum(fn))
  f1 = 2*precision*recall/(precision+recall)
  print(f1)
}

Weightedf1_fun2 = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  precision=NA
  recall=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
    precision[i]<-(tp[i]/(tp[i]+fp[i]))*(length(which(y==class[i]))/length(y))
    recall[i]<-(tp[i]/(tp[i]+fn[i]))*(length(which(y==class[i]))/length(y))
  }
  precision[which(is.nan(precision))]<-0
  recall[which(is.nan(recall))]<-0
  f1 = 2*sum(precision)*sum(recall)/(sum(precision)+sum(recall))
  print(f1)
}

Macrof1_fun3 = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  precision<-tp/(tp+fp)
  recall<-tp/(tp+fn)
  precision[which(is.nan(precision))]<-0
  recall[which(is.nan(recall))]<-0
  f1 = 2*mean(precision)*mean(recall)/(mean(precision)+mean(recall))
  print(f1)
}

Accuracy_fun4 = function(pre,y){
  class = sort(unique(y))
  tp=NA
  for(i in 1:length(class)){
    tp[i] = length(which(pre==class[i] & y==class[i]))
  }
  Accuracy<-sum(na.omit(tp))/length(y)
  print(Accuracy)
}

WeightedAccuracy_fun5 = function(pre,y){
  class = sort(unique(y))
  tp=NA
  WeightedAccuracy=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    WeightedAccuracy[i] =tp[i]/length(y)*(length(which(y==class[i]))/length(y))
  }
  WeightedAccuracy2<-sum(WeightedAccuracy)
  print(WeightedAccuracy2)
}

MicroPrecision_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  Micro_precision<-sum(tp)/(sum(tp)+sum(fp))
  return(Micro_precision)
}

WPrecision_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  Wprecision=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
    Wprecision[i]<-(tp[i]/(tp[i]+fp[i]))*(length(which(y==class[i]))/length(y))
  }
  Wprecision[which(is.nan(Wprecision))]<-0
  Wprecision2<-sum(Wprecision)
  return(Wprecision2)
}

MacroPrecision_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  Macro_precision<-tp/(tp+fp)
  Macro_precision[which(is.nan(Macro_precision))]<-0
  Macro_precision2<-mean(Macro_precision)
  return(Macro_precision2)
}


MicroRecall_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  Micro_recall<-sum(tp)/(sum(tp)+sum(fn))
  print(Micro_recall)
}
WRecall_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  Wrecall=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
    Wrecall[i]<-(tp[i]/(tp[i]+fn[i]))*(length(which(y==class[i]))/length(y))
  }
  Wrecall[which(is.nan(Wrecall))]<-0
  Wrecall2<-sum(Wrecall)
  print(Wrecall2)
}
MacroRecall_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  Macro_recall<-tp/(tp+fn)
  Macro_recall[which(is.nan(Macro_recall))]<-0
  Macro_recall2<-mean(Macro_recall)
  print(Macro_recall2)
}

MCC_fun = function(pre,y){
  class = sort(unique(y))
  tp=NA
  fp=NA
  fn=NA
  for(i in 1:length(class)){
    tp[i] = sum(pre==class[i] & y==class[i])
    fp[i] = sum(pre==class[i] & y!=class[i])
    fn[i] = sum(pre!=class[i] & y==class[i])
  }
  MCC<-sum(tp)/(sum(tp)+sum(fp))
  print(MCC)
}