####cibersort####
setwd('D:/')   
install.packages('e1071')
install.packages('parallel')
#install.packages("BiocManager")
BiocManager::install("preprocessCore", version = "3.13")
library(e1071)
library(parallel)
library(psych)
library(ggplot2)
library(linkET)
library(ggsci)
library(tidyr)
library(corrplot)
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(preprocessCore)
source("CIBERSORT.R")   
sig_matrix <- "LM22.txt"   
mixture_file = 'GSE.NORMALIZE.txt'   #肿瘤患者表达谱
res_cibersort <- CIBERSORT(sig_matrix, mixture_file, perm=100, QN=TRUE)
save(res_cibersort,file = "res_cibersort.Rdata")   #保存中间文件

load("res_cibersort.Rdata")
res_cibersort <- res_cibersort[,1:22]   
ciber.res <- res_cibersort[,colSums(res_cibersort) > 0]   #去除丰度全为0的细胞
#可视化（阿琛老师）
mycol <- ggplot2::alpha(rainbow(ncol(ciber.res)), 0.7) #创建彩虹色板（带70%透明度）
par(bty="o", mgp = c(2.5,0.3,0), mar = c(2.1,4.1,2.1,10.1),tcl=-.25,las = 1,xpd = F)
barplot(as.matrix(t(ciber.res)),
        border = NA, # 柱子无边框写
        names.arg = rep("",nrow(ciber.res)), # 无横坐标样本名
        yaxt = "n", # 先不绘制y轴
        ylab = "Relative percentage", # 修改y轴名称
        col = mycol) # 采用彩虹色板
axis(side = 2, at = c(0,0.2,0.4,0.6,0.8,1), # 补齐y轴添加百分号
     labels = c("0%","20%","40%","60%","80%","100%"))
legend(par("usr")[2]-1, # 这里-20要根据实际出图的图例位置情况调整
       par("usr")[4], 
       legend = colnames(ciber.res), 
       xpd = T,
       fill = mycol,
       cex = 0.6, 
       border = NA, 
       y.intersp = 1,
       x.intersp = 0.2,
       bty = "n")
dev.off()   #关闭画板


####cluster分组CIBERSORT画小提琴图####
setwd("cibersort_AY")
a <- read.table("CIBERSORT-Results.txt", sep = "\t",row.names = 1,check.names = F,header = T)
a <- a[,1:22]
identical(rownames(a),rownames(Group))
b <- read.table("clinical.txt",sep = "\t",row.names = 1,check.names = F,header = T)
class(b$Group)
a$Group <- b$Group
a <- a %>% rownames_to_column("sample")

#install.packages("ggsci")
#install.packages("tidyr")
#install.packages("ggpubr")

b <- gather(a,key=CIBERSORT,value = Proportion,-c(Group,sample))

ggboxplot(b, x = "CIBERSORT", y = "Proportion",
          fill = "Group", palette = "lancet")+
  stat_compare_means(aes(group = Group),
                     method = "wilcox.test",
                     label = "p.signif",
                     symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                      symbols = c("***", "**", "*", "ns")))+
  theme(text = element_text(size=10),
        axis.text.x = element_text(angle=45, hjust=1)) 
dev.off()
####基因表达与ciber的相关性####
###单个基因###
#install.packages("corrplot")

expr <- read.table("GSE94752.NORMALIZE.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
gene <- c("CSF1R")
exp <- expr[gene,]
exp <- exp %>% t() %>% as.data.frame()
ciber <- read.table("CIBERSORT-Results.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
ciber <- ciber[,1:22]
ciberclean <- as.data.frame(ciber.res)
identical(rownames(ciberclean),rownames(exp))
class(exp$CSF1R)
class(ciber$`B cells naive`)
exp <- as.numeric(as.matrix(exp))
cor_res <- corr.test(ciberclean, exp, 
                     method = "spearman",
                     adjust = "none") # or "BH" for FDR correction
cor_matrix <- cor_res$r
p_values <- cor_res$p
corrplot(cor_matrix,
         method = "color",#相关性矩阵展示的图形
         col=colorRampPalette(c("#01468b","white","#ee0000"))(100),
         addCoef.col = "black",#为相关系数添加颜色
         tl.col="black",#设置文本标签的颜色
         number.cex = 0.5,
         tl.cex = 0.7,
         cl.align = "l")
dev.off()
###多个基因
genes <- c("CSF1R","ALDH1A3","PHGDH")#定义感兴趣的基因

genes_expr <- as.data.frame(t(expr[rownames(expr) %in% genes,]))
genes_expr <- genes_expr[match(a$sample,rownames(genes_expr)),]
identical(a$sample,rownames(genes_expr))
## [1] TRUE

## 
## Attaching package: 'linkET'
## The following object is masked from 'package:purrr':
## 
##     simplify
## The following object is masked from 'package:ComplexHeatmap':
## 
##     anno_link
genes_expr <- as.matrix(genes_expr)
storage.mode(genes_expr) <- "numeric"
cor_res <- correlate(genes_expr, ciber.res,method = "spearman")

qcorrplot(cor_res) +
  geom_square() +
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(11, "RdBu"))
#添加P值
# 先整理下数据
df_r <- cor_res$r %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "cell_type",values_to = "correlation")

df_p <- cor_res$p %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "gene") %>% 
  pivot_longer(-1,names_to = "cell_type",values_to = "pvalue")

df_cor <- df_r %>% 
  left_join(df_p) %>% 
  mutate(stars = cut(pvalue,breaks = c(-Inf,0.05,0.01,0.001,Inf),right = F,labels = c("***","**","*"," ")))
## Joining with `by = join_by(gene, cell_type)`

head(df_cor)
## # A tibble: 6 × 5
##   gene  cell_type                      correlation   pvalue stars
##   <chr> <chr>                                <dbl>    <dbl> <fct>
## 1 VEGFB Activated B cell                    0.0837 5.55e- 2 " "  
## 2 VEGFB Activated CD4 T cell               -0.338  2.35e-15 "***"
## 3 VEGFB Activated CD8 T cell                0.0417 3.41e- 1 " "  
## 4 VEGFB Activated dendritic cell           -0.0181 6.79e- 1 " "  
## 5 VEGFB CD56bright natural killer cell      0.287  2.48e-11 "***"
## 6 VEGFB CD56dim natural killer cell         0.289  1.82e-11 "***"



p <- ggplot(df_cor, aes(cell_type,gene))+
  geom_tile(aes(fill=correlation))+
  geom_text(aes(label=stars), color="black", size=4)+
  scale_fill_gradient2(low='#01468b', high='#ee0000',mid = 'white',
                       limit=c(-1,1),name=paste0("*    p < 0.05","\n\n","**  p < 0.01","\n\n","*** p < 0.001","\n\n","Correlation"))+
  labs(x=NULL,y=NULL)+
  theme(axis.text.x = element_text(size=8,angle = 45,hjust = 1,color = "black"),
        axis.text.y = element_text(size=8,color = "black"),
        axis.ticks.y = element_blank(),
        panel.background=element_blank())
p
ggsave("correlation_heatmap.tif", p, 
       width = 10,  # 宽度
       height = 3,  # 高度（根据基因数量调整）
       units = "in", dpi = 600)

#可视化1个基因和1个细胞之间的关系
# 还是以EGFR为例
a <- a[, -24]
df_egfr_scatter <- a %>% 
  mutate(ALDH1A3 = genes_expr[,"ALDH1A3"],.before = 1) %>% 
  pivot_longer(-c(1,2),names_to = "cell_type",values_to = "score")

# 首先定义sarcopenia组的样本ID列表
control_samples <- c("GSM23735", "GSM23742", "GSM23743", "GSM23744", "GSM23747", 
                        "GSM23748", "GSM23751", "GSM23754", "GSM23756", "GSM23757")
control_samples <- c("GSM2482106", "GSM2482107", "GSM2482108", "GSM2482109", "GSM2482110", 
                     "GSM2482111", "GSM2482112", "GSM2482113", "GSM2482114")

# 然后创建sample_type列
df_egfr_scatter$sample_type <- ifelse(df_egfr_scatter$sample %in% control_samples, 
                                      "control", "obesity")

p2<-ggplot(df_egfr_scatter, aes(ALDH1A3,score,color=sample_type))+
  geom_point()+
  geom_smooth(method = "lm")+
  stat_cor(method = "spearman")+
  scale_color_manual(values = c('#ee0000','#01468b'))+
  facet_wrap(~cell_type,scales = "free_y",ncol = 5)
p2
## `geom_smooth()` using formula = 'y ~ x'
ggsave("ALDH1A3散点图.tif", p2, 
       width = 15,  # 宽度
       height = 10,  # 高度（根据基因数量调整）
       units = "in", dpi = 600)