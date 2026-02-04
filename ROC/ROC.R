rm(list = ls()) # 删除工作空间中所有的对象
setwd('D:/') # 设置工作路径
library(pROC)
library(tidyverse)
library(tibble)
library(dplyr)
#导入基因数据
TrainRawData <- read.csv("./GSE.NORMALIZE.CSV", row.names = 1, check.names = F)  # 行名为全部基因名，每列为样本名
#colnames(TrainRawData) <- gsub('.', '-', colnames(TrainRawData), fixed = T)#把.转换为-
#导入队列数据
TrainGroup <- read.csv("./data_group.csv", row.names = 1) # 为每个样本的分组信息（tumor和control）
colnames(TrainGroup) <- c('sample', 'group')
#导入需要分析的hubgene
HubGene <- data.frame(symbol = ' ')
#从TrainRawData中取出这1个基因对应的表达矩阵，并且与之前准备的分组信息表TrainGroup进行合并
TrainData <- TrainRawData[HubGene$symbol, ] %>% t() %>% as.data.frame()
TrainData <- merge(TrainData, TrainGroup, by.x = "row.names", by.y = 'sample')
TrainData <- column_to_rownames(TrainData, var = 'Row.names')
#单基因ROC分析
roc1 <- roc(response = TrainData$group, 
           predictor = TrainData[, 1],
           levels = c('control', 'disease'))
roc1$auc

#导入需要分析的hubgene
HubGene <- data.frame(symbol = '')
#从TrainRawData中取出这1个基因对应的表达矩阵，并且与之前准备的分组信息表TrainGroup进行合并
TrainData <- TrainRawData[HubGene$symbol, ] %>% t() %>% as.data.frame()
TrainData <- merge(TrainData, TrainGroup, by.x = "row.names", by.y = 'sample')
TrainData <- column_to_rownames(TrainData, var = 'Row.names')
#单基因ROC分析
roc2 <- roc(response = TrainData$group, 
            predictor = TrainData[, 1],
            levels = c('control', 'disease'))
roc2$auc

#导入需要分析的hubgene
HubGene <- data.frame(symbol = '')
#从TrainRawData中取出这1个基因对应的表达矩阵，并且与之前准备的分组信息表TrainGroup进行合并
TrainData <- TrainRawData[HubGene$symbol, ] %>% t() %>% as.data.frame()
TrainData <- merge(TrainData, TrainGroup, by.x = "row.names", by.y = 'sample')
TrainData <- column_to_rownames(TrainData, var = 'Row.names')
#单基因ROC分析
roc3 <- roc(response = TrainData$group, 
            predictor = TrainData[, 1],
            levels = c('control', 'disease'))
roc3$auc

#ROC曲线可视化
plot(roc1, 
     #main = paste0("ROC Curve for Disease Prediction of ", colnames(TrainData)[1]), # 设置主标题
     main = paste0("ROC Curve for Disease Prediction of hubgenes"), # 设置主标题
     col = "#DD7123", # 设置曲线颜色
     lwd = 2,  # 线条宽度
     print.auc = T, # 打印AUC的值
     print.auc.x = 0.4, # AUC值得位置（x轴）
     print.auc.y = 0.5, # AUC值得位置（y轴）
     print.auc.pattern = 'AUC=%.3f', # AUC值得格式，表明保留三位小数
     print.auc.cex = 1.2,  # AUC值字体大小
     grid = c(0.5,0.2), # 网格线设置
     grid.col = "gray", # 网格线颜色
     xlab = "False Positive Rate (1 - Specificity)",  # x轴标签  
     ylab = "True Positive Rate (Sensitivity)",  # y轴标签 
     font.lab = 2,  # 轴标签字体样式  
     cex.axis = 1.2,  # 轴标签字体大小  
     cex.main = 1.5  # 主标题字体大小  
)
plot(roc2, add=TRUE, col="#4e79a7")
plot(roc3, add=TRUE, col="#59a14f")
#添加图例
legend("bottomright", 
       legend = c(
         paste("-auc:", round(roc1$auc, 3)),  # 合并文本和AUC值
         paste("-auc:", round(roc2$auc, 3)), 
         paste("-auc:", round(roc3$auc, 3))
       ),
       col = c("#DD7123", "#4e79a7", "#59a14f"),  # 每个标签对应一个颜色
       lty = 1)
