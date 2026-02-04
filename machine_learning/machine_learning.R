#加载需要的R包
library(tidyverse)
library(glmnet)
source('D:/doublediease/LASSO/msvmRFE.R')  
library(VennDiagram)
library(e1071)
library(caret)
library(randomForest)
library(vip)
library(ggplot2)
library(xlsx)
rm(list=ls())  #清空环境内变量
setwd('D:') #设置工作路径
#转置数据
GSE <- read.csv("GSE.csv",row.names = 1,
                    as.is = F)
transposed_GSE <- t(GSE)
write.csv(transposed_GSE,"transposed_GSE.csv")

#install.packages("glmnet")

#这个包一般应用于linear regression, lasso,logistic regression, and Poisson regression

library(glmnet)
library(foreign)#阅读文件
#读取数据
train <- read.csv("LASSO.csv",row.names = 1,
                 as.is = F)
#查找缺失值
#install.packages("psych")
library(psych)
describe(train)
#构建模型
# 转为lasso需要的格式
x <- as.matrix(train[,-1])
(y <- ifelse(train$group == "NR", 0,1)) #把分组信息换成01

fit = glmnet(x, y, family = "binomial", alpha = 1, lambda = NULL)
# 绘制LASSO回归曲线图
pdf("1dev_lasso.pdf", width = 30, height = 15)
plot(fit, xvar = "dev", label = TRUE)
dev.off()
#绘制LASSO回归10折交叉验证图
cvfit = cv.glmnet(x, y,
                  nfold=10, 
                  family = "binomial", type.measure = "class")
pdf("2cvfit.pdf")
plot(cvfit)
dev.off()
#查看最佳lambda
cvfit$lambda.min
# 获取LASSO选出来的特征
myCoefs <- coef(cvfit, s="lambda.min")
lasso_fea <- myCoefs@Dimnames[[1]][which(myCoefs != 0 )]
(lasso_fea <- lasso_fea[-1])
write.csv(lasso_fea,"3feature_lasso.csv")



#SVM-REF算法输入数据
input <- train
#采用五折交叉验证 (k-fold crossValidation）
svmRFE(input, k = 5, halve.above = 100) #分割数据，分配随机数
nfold = 10
nrows = nrow(input)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))
results = lapply(folds, svmRFE.wrap, input, k=5, halve.above=100) #特征选择
top.features = WriteFeatures(results, input, save=F) #查看主要变量
head(top.features)
#把SVM-REF找到的特征保存到文件
write.csv(top.features,"4feature_svm.csv")
# 选前300个变量进行SVM模型构建，选取的变量越多，运行速度越慢！
featsweep = lapply(1:14, FeatSweep.wrap, results, input) #300个变量
# 画图
no.info = min(prop.table(table(input[,1])))
errors = sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))
#绘制基于SVM-REF算法的错误率曲线图
pdf("5B_svm-error.pdf",width = 5,height = 5)
PlotErrors(errors, no.info=no.info) #查看错误率
dev.off()
#绘制基于SVM-REF算法的正确率曲线图
#dev.new(width=4, height=4, bg='white')
pdf("6B_svm-accuracy.pdf",width = 5,height = 5)
Plotaccuracy(1-errors,no.info=no.info) #查看准确率
dev.off()
# 图中红色圆圈所在的位置，即错误率最低点
which.min(errors)
#比较lasso和SVM-REF方法一找出的特征变量，画Venn图
(myoverlap <- intersect(lasso_fea, top.features[1:which.min(errors), "FeatureName"])) #交集
#统计交叉基因有多少个
summary(lasso_fea%in%top.features[1:which.min(errors), "FeatureName"])
#绘制venn图
pdf("7C_lasso_SVM_venn.pdf", width = 15, height = 8)
grid.newpage()
venn.plot<-venn.diagram(list(LASSO=lasso_fea,                         SVM_RFE=as.character(top.features[1:which.min(errors),"FeatureName"])), NULL,
                        fill = c("#E31A1C","#E7B800"),
                        alpha = c(0.5,0.5), cex = 4, cat.fontface=3,
                        category.names = c("LASSO", "SVM_RFE"),
                        main = "Overlap")
grid.draw(venn.plot)
dev.off()


#随机森林
rf<-randomForest(x, y,data=train,importance=TRUE,mtry=3, proximity=TRUE)
head(importance(rf), type=2)
varImpPlot(rf, main = "variable importance")
varImpPlot(rf, sort=TRUE,n.var=nrow(head(rf$importance,10)),
           main = "variable importance")
#随机森林复杂版
rf <- randomForest(x, y, data = train,
             ntree = 500, nodesize = 14, 
             importance = T,
             proximity = T,
             forest = T)
#绘制OBB图和VIP图
pdf("forest.pdf")
plot(rf)
dev.off()
#重要性画图
library(vip)
vip(rf)




#xgboost
library(xgboost) 
traindata2 <- Matrix(x, sparse = T)
traindata <- list(data = traindata2, label = y)
dtrain <- xgb.DMatrix(data = traindata$data, label = traindata$label)
res.xgb <- xgboost(data = dtrain, max_depth = 5, eta=0.2, objective='binary:logistic', nround = 25)
xgb_importance <- xgb.importance(traindata2@Dimnames[[2]], model = res.xgb)  
write.csv(xgb_importance,"5xgboost.csv")
## 结果
hub_gene <- xgb_importance[c(1 : 5), ]
hub_gene$Feature <- gsub('.','-',hub_gene$Feature,fixed = T )
write.csv(hub_gene, '6xgb_hub_gene.csv')
# xgboost结果简单可视化（ggplot2函数）
ggplot(xgb_importance, aes(x= reorder( Feature,Gain), y=Gain,fill=Feature)) +
  geom_bar(stat="identity") +
  theme_classic() +
  guides(fill=FALSE)+
  #theme(legend.position = )+
  scale_fill_manual(values=c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3","#FDB462","#B3DE69","#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F","#377EB8","#100EB2","#FDB999"))+
  coord_flip()+
  theme_bw()+
  ggtitle('XGBoost')+
  theme(plot.title = element_text(size=24,color='black', face = "bold",family='Times'),
        axis.title.x =element_text(size=18,color='black', face = "bold",family='Times'),
        axis.text.x =element_text(size=16, color='black', face = "bold",family='Times'),
        axis.title.y =element_blank(),
        axis.text.y=element_text(size=16,   color='black',face = "bold",family='Times'),
        legend.title=element_text(size=20, color='black', face = "bold",family='Times'),
        legend.text=element_text(size=18, color='black', face = "bold",family='Times'),
        title=element_text(size=20, color='black', face = "bold",family='Times'),
        strip.text = element_text(size = 14,family = "Times", face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  labs(x="gene",y="Frequency",fill="")


#构建boruta模型
library(tidyverse)
library(Boruta)
library(caret)
set.seed(123)
boruta.train <- Boruta(group~., data = train, doTrace = 2, maxRuns = 500)
final.boruta <- TentativeRoughFix(boruta.train)
## 结果
boruta_gene <- data.frame(symbol = getSelectedAttributes(final.boruta, withTentative = T))
write.csv(boruta_gene, file = 'boruta_gene.csv')
# boruta结果简单可视化（内置函数）
{
  plot(final.boruta, xlab = "", xaxt = "n")
  lz<-lapply(1:ncol(final.boruta$ImpHistory),function(i)
    
    final.boruta$ImpHistory[is.finite(final.boruta$ImpHistory[,i]),i])
  
  names(lz) <- colnames(final.boruta$ImpHistory)
  
  Labels <- sort(sapply(lz,median))
  
  axis(side = 1,las=2,labels = names(Labels),
       
       at = 1:ncol(final.boruta$ImpHistory), cex.axis = 0.8)
}
