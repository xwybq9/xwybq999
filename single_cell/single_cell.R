# install.packages('Seurat')#直接下载最新版SeuratV5.0.3
library(Seurat)
library(harmony)
library(tidyverse)
library(dplyr)
library(patchwork)
library(tidydr)
library(ggplot2)
library(cowplot)
setwd("D:/")
getwd()


####1、批量读取单细胞数据数据####
# 使用list.files函数列出给定目录下所有的文件和文件夹名
dir_name <- list.files('./GSE/') 
dir_name
# [1] "P32N" "P32T" "P33N" "P33T"

# 初始化一个空列表来存储Seurat对象
scRNAlist <- list()
# 开始遍历目录名列表
for(i in 1:length(dir_name)){
  counts <- Read10X(data.dir = 
                      paste("D:/", dir_name[i], sep = ""))
# 开始遍历目录名列表
for(i in 1:length(dir_name)){
  counts <- Read10X_h5(filename = 
                      paste("D:/", dir_name[i], sep = ""))
  # 使用CreateSeuratObject函数创建Seurat对象，使用counts矩阵，设置项目名为目录名
  # min.cells参数设置最小细胞数目为3，min.features设置最小基因数目为300
  scRNAlist[[i]] <- CreateSeuratObject(counts, project = dir_name[i],min.cells = 3, min.features = 300)
}

scRNAlist#查看样本信息



####2、批量计算每个样本的线粒体和红细胞比例####
#注意如果为小鼠"^MT-"得改成小写""^mt-""
# 再把45-49行替换为：sc[["HB_percent"]] <- PercentageFeatureSet(sc, pattern = "^Hb[^(p)]")

for(i in 1:length(scRNAlist)){
  sc <- scRNAlist[[i]]#获取scRNAlist中的第i个Seurat对象
  # 计算线粒体比例
  sc[["MT_percent"]] <- PercentageFeatureSet(sc, pattern = "^MT-")#计算以"MT-"开头的基因比例
  # 计算红细胞比例
  sc[["HB_percent"]] <- PercentageFeatureSet(sc, pattern = "^HB[^(p)]")
  #HB_genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ") #定义红细胞基因列表
  #HB_m <- match(HB_genes, rownames(sc@assays$RNA))#在Seurat对象的RNA数据中查找红细胞基因的索引位置
  #HB_genes <- rownames(sc@assays$RNA)[HB_m]  # 获取匹配到的红细胞基因的行名
  #HB_genes <- HB_genes[!is.na(HB_genes)]  # 删除NA值（未匹配到的基因）
  #sc[["HB_percent"]] <- PercentageFeatureSet(sc, features=HB_genes)   #计算红细胞基因比例，将结果存储在名为"HB_percent"的新列中
  # 将sc赋值给scRNAlist[[i]]
  scRNAlist[[i]] <- sc
  # 删除sc
  rm(sc)
}



####3、批量绘制质控前小提琴图####
violin_before <- list()
for(i in 1:length(scRNAlist)){
  violin_before[[i]] <- VlnPlot(scRNAlist[[i]],
                                layer = "counts",
                                features = c("nFeature_RNA", "nCount_RNA", "MT_percent","HB_percent"), 
                                pt.size = 0.01, 
                                ncol = 4) 
}
violin_before## 输出质控前的小提琴图，有多少样本就会输出多少张图片
violin_before[[2]]#改数字查看某一样本的数据情况



####4、批量过滤细胞、MT、HB基因####
scRNAlist <- lapply(X = scRNAlist, FUN = function(x){
  x <- subset(x, #怀疑有双细胞的nFeature_RNA可以设置第一点，最低5K吧
              subset = nFeature_RNA > 300 & nFeature_RNA < 7000 & 
                MT_percent < 3 & 
                HB_percent < 3 & 
                nCount_RNA < quantile(nCount_RNA,0.97) & 
                nCount_RNA > 1000)})
# 一般默认线粒体含量至少要小于20%，红细胞的数目要至少小于5%；
# 在这里我们将过滤严格一点，调整为：
# nFeature_RNA：每个细胞检测表达的基因数目大于300，小于7000；
# nCount_RNA:每个细胞测序的UMI count含量大于1000，且剔除最大的前3%的细胞；
# mt_percent:每个细胞的线粒体基因表达量占总体基因的比例小于10%；
# HB_percent：每个细胞红细胞基因表达量占总体基因的比例小于3%。

# ps:没有固定的阈值标准，要根据自己的数据调整参数不断尝试，才能找到最佳结果。
View(scRNAlist[[1]]@meta.data)




####5、merge合并样本####
scRNAlist_merge <- merge(x=scRNAlist[[1]],y=scRNAlist[-1],add.cell.ids = dir_name)
#质控后的数据（小提琴提）
VlnPlot(scRNAlist_merge,
        features = c("nFeature_RNA", "nCount_RNA", "MT_percent","HB_percent"), 
        split.by = "orig.ident",
        layer = "counts",
        pt.size = 0.01, 
        ncol = 4)
## 统计细胞数
table(scRNAlist_merge[[]]$orig.ident)
# P32N P32T P33N P33T 
# 2513 6024 2029 2055

#简单查看下层级结构，SeuratV4比起SeuratV4在RNA下多了个layers。
# 去年就做了视频讲解:https://www.bilibili.com/video/BV1KC4y197gd/?spm_id_from=333.999.0.0
# 并且layers下每个样本counts是分开的
# 主要目的是优化内存
scRNAlist_merge@assays$RNA@layers$counts.P32N



####6、metadata增加分组####
# （方法很多，也可以不加分组，因为orig.ident就是一个样本分组了）
#这里根据细胞名称分成tumor和normal组
group=str_split(colnames(scRNAlist_merge@assays$RNA),'_',simplify = T)[,1]
group=ifelse(str_detect(group,"N$"),"normal","tumor")
table(group)
# normal  tumor 
# 4542   8079
scRNAlist_merge$group = group
scRNAlist_merge$group[1:5]





####7、标准化&高变基因&归一化&PCA####
scRNAlist_merge <- NormalizeData(scRNAlist_merge)
scRNAlist_merge <- FindVariableFeatures(scRNAlist_merge)
scRNAlist_merge <- ScaleData(scRNAlist_merge, vars.to.regress = c("MT_percent"))#消除线粒体影响
scRNAlist_merge <- RunPCA(scRNAlist_merge, verbose=F)

# #需要用SCT可以替换此步骤（初学不建议用）
# scRNAlist_merge <- SCTransform(scRNAlist_merge, vars.to.regress = "mt_percent", verbose = FALSE)




####8、选择Harmony、CCA、scVI、RPCA、FastMNN等整合去批次####

#以下为官网推荐的5种去批次方法，运算速率相比SeuratV4快了非常多，特别是CCA
# Anchor-based CCA integration (method=CCAIntegration)
# Anchor-based RPCA integration (method=RPCAIntegration)
# Harmony (method=HarmonyIntegration)
# FastMNN (method= FastMNNIntegration)
# scVI (method=scVIIntegration) ##cVI得创建python环境，新手不建议用


###Integrated with CCA
scRNA_cca <- IntegrateLayers(object = scRNAlist_merge, 
                             method = CCAIntegration, #需要那种方法去批次直接改这里
                             orig.reduction = "pca", #这里降维必须选择pca
                             new.reduction = "integrated.cca",verbose = FALSE)


###Integrated with harmony
scRNA_harmony <- IntegrateLayers(object = scRNAlist_merge, 
                                 method = HarmonyIntegration, 
                                 orig.reduction = "pca", 
                                 new.reduction = "harmony",
                                 verbose = FALSE)


####9、JoinLayers合并样本counts和data####
scRNA_harmony[["RNA"]] <- JoinLayers(scRNA_harmony[["RNA"]])




####10、降维聚类Umap图####
#注意reduction 得选择"integrated.Harmony",如果是CCA就得reduction = "integrated.cca"
ElbowPlot(scRNA_harmony, ndims = 50)
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:20)
#这里分辨率resolution选择0.1-1直接，待会根据样本选择一个就行
scRNA_harmony <- FindClusters(scRNA_harmony, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
scRNA_harmony <- RunUMAP(scRNA_harmony, dims = 1:20, reduction = "harmony")
scRNA_harmony <- RunTSNE(scRNA_harmony, dims = 1:20, reduction = "harmony")

#保存降维聚类后的数据
save(scRNA_harmony,file = "scRNA_harmony.Rdata")
#加载数据
# load("scRNA_harmony.Rdata")

#聚类树看下
# install.packages("clustree")
# install.packages("igraph")
library(clustree)
clustree(scRNA_harmony)


#Umap图看下Harmony整合情况
DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")+
  ggtitle("Harmony")

scRNA_harmony$RNA_snn_res.0.2#resolution 0.2分成16个cluster
Idents(scRNA_harmony) <- "RNA_snn_res.0.2"#设置默认分辨率为0.2，这步千万别忘了

DimPlot(scRNA_harmony, reduction = "tsne")


# 绘图
umap_integrated1 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")
umap_integrated2 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")
tsne_integrated3 <- DimPlot(scRNA_harmony, reduction = "tsne", label = TRUE)
umap_integrated4 <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE)

# 合并图片
umap_tsne_integrated <- CombinePlots(list(umap_integrated1,umap_integrated2,tsne_integrated3,umap_integrated4),ncol=2)
# 将图片输出到画板
umap_tsne_integrated
# 保存图片
ggsave("umap_tsne_integrated.pdf",umap_tsne_integrated,wi=25,he=15)

#tumor和normal对比图
DimPlot(scRNA_harmony, reduction = "umap",split.by = "group")
#保存未注释的数据
save(scRNA_harmony,file = "scRNA_harmony2.Rdata")
load("scRNA_harmony2.Rdata")



###（个性化：根据样本情况可不做） 最后关于双细胞是否去除：####
# 关于质控方法中，去除双细胞有没有必要：
# 这个操作难度有点大，因为你不清楚那些细胞是双细胞，
# 双细胞和测序和样本组织有关，特别是癌组织很容易去除掉正常细胞
# 所以谨慎处理，或者暂时不处理，等后续分析发现有问题再考虑是否是双细胞的问题
# DoubletFinder目前支持Seurat V5了，代码见：https://github.com/chris-mcginnis-ucsf/DoubletFinder


####（个性化：根据样本情况可不做）另外是否去除细胞周期的影响：####
# 某些样本，有的细胞类型处于休眠期，有的细胞类型处于增殖期，
# 如果把所有细胞周期的影响都去除掉，会影响这两类细胞的鉴定。
# 我的建议是通过pca看下周期影响聚类没，影响不大不用回归掉

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
scRNA_harmony <- CellCycleScoring(scRNA_harmony, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
# plot 
DimPlot(scRNA_harmony, group.by = 'Phase')
#这里图像是正常的，不用回归细胞周期
DimPlot(scRNA_harmony, group.by = 'Phase', reduction = 'pca')

# scRNA_harmony <- ScaleData(scRNA_harmony, vars.to.regress = c("S.Score", "G2M.Score"),
#                        features = rownames(sce_Scale))


####如何提取counts、data数据####
#提取counts
#1
scRNA_counts=LayerData(scRNA_harmony, assay="RNA", layer='counts')
scRNA_counts=as.data.frame(scRNA_counts)
#2
scRNA_counts=GetAssayData(scRNA_harmony, assay="RNA", layer='counts')
scRNA_counts=as.data.frame(scRNA_counts)

#提取data
scRNA_data=LayerData(scRNA_harmony, assay="RNA", layer='data')
scRNA_data=as.data.frame(scRNA_counts)
#保存就用write.table()函数

####求每个cluster的平均表达量AverageExpression####
av_seurat=AverageExpression(scRNA_harmony,assays = "RNA",group.by = "RNA_snn_res.0.2")
av_seurat=as.data.frame(av_seurat$RNA)
av_seurat
write.csv(av_seurat,"av_seurat.CSV")

####伪bulk数据AggregateExpression####
# Returns summed counts ("pseudobulk") for each identity class.
av_seurat <- AggregateExpression(scRNA_harmony, assay = "RNA",group.by = "RNA_snn_res.0.2")
av_seurat <- AggregateExpression(scRNA_harmony, assay = "RNA",group.by = "group",)
av_seurat <- AggregateExpression(scRNA_harmony, assay = "RNA",group.by = c("group","orig.ident"))

av_seurat=as.data.frame(av_seurat$RNA)
rfiik




####11、细胞注释（简单注释，需要详细注释之前的视频）####
# 详细注释教程：https://www.bilibili.com/video/BV16N411g7wA/?spm_id_from=333.788&vd_source=de223d3904503f0afb0ceb831bc2e650
Idents(scRNA_harmony)#之前选的这个分辨率RNA_snn_res.0.2,总计14cluster
scRNA_harmony$seurat_clusters
#修改seurat_clusters为Idents
scRNA_harmony$seurat_clusters = Idents(scRNA_harmony)



#气泡图DotPlot
markers <- c('MSLN', 'ITLN1')
DotPlot(scRNA_harmony, features = markers)
#简单修饰的气泡热图,修改ggplot参数即可
DotPlot(scRNA_harmony, features = markers) + coord_flip() +  # 使用DotPlot函数生成气泡图，使用coord_flip函数使坐标轴翻转
  theme_bw() +  # 应用黑白主题
  theme(panel.grid = element_blank(), axis.text.x = element_text(hjust = 1, vjust = 0.5)) +  # 移除面板网格，调整x轴文本的水平和垂直对齐方式
  labs(x = NULL, y = NULL) + guides(size = guide_legend(order = 3)) +  # 移除x和y轴标签，调整图例的顺序
  theme(axis.text.x = element_text(angle = 90)) +  # 将x轴文本旋转90度
  scale_color_gradientn(values = seq(0, 1, 0.2), colours = c('#330066', '#336699', '#66CC66', '#FFCC33'))  # 应用自定义的颜色渐变


##注释不出来就用更多的marker反复验证，最后是啥细胞就注释成啥细胞，如果感觉不对，就在标准流程修改参数重新注释
#注释
celltype=data.frame(ClusterID=0:3,
                    celltype='unkown')
celltype[celltype$ClusterID %in% c(0),2]='adipocytes'
celltype[celltype$ClusterID %in% c(1),2]='pericytes'
celltype[celltype$ClusterID %in% c(2),2]='Smooth muscle cells'
celltype[celltype$ClusterID %in% c(3),2]='RBC'
#celltype[celltype$ClusterID %in% c(4),2]='Endothelial cells'
#celltype[celltype$ClusterID %in% c(5),2]='B cells'
#celltype[celltype$ClusterID %in% c(6),2]='Stromal cells'
#celltype[celltype$ClusterID %in% c(7),2]='Stromal cells'
#celltype[celltype$ClusterID %in% c(8),2]='Neutrophils'
#celltype[celltype$ClusterID %in% c(9),2]='Endothelial cells'
# celltype[celltype$ClusterID %in% c(6),2]='Mixed cells'

table(celltype$celltype)
sce.in=scRNA_harmony
sce.in@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  sce.in@meta.data[which(sce.in@meta.data$seurat_clusters == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(sce.in@meta.data$celltype)
sce=sce.in
p.dim.cell=DimPlot(sce, reduction = "tsne", group.by = "celltype",label = T,repel = T,pt.size = 0.5) 
p.dim.cell
#别忘了默认分组为celltype
Idents(sce) = "celltype"
# 保存注释好的数据
save(sce,file = "sce_dim20_reso0.2_zhushi.Rdata")
load("sce_dim20_reso0.2_zhushi.Rdata")
dev.off()




####统计一下各种分组的celltype的细胞数####
#这一步可有可无，做的细致的单细胞分析需要统计观察一下
library(gplots)
# cluster分组统计
tab.1=table(sce@meta.data$seurat_clusters,sce@meta.data$celltype) 
balloonplot(tab.1)
# group分组统计
tab.2=table(sce@meta.data$group,sce@meta.data$celltype) 
balloonplot(tab.2)
# 样本分组统计
tab.1=table(sce@meta.data$orig.ident,sce@meta.data$celltype) 
balloonplot(tab.1)




####12、提取上皮细胞亚聚类####
# 加载第一次聚类的数据
load("sce_dim20_reso0.2_zhushi.Rdata")
#别忘了默认分组为celltype
Idents(sce) = "celltype"
Idents(sce)

#提取上皮细胞
Epi=subset(sce,idents=c("Epithelial cells"))
table(Epi@meta.data$celltype)
#亚群聚类常规方法是提取counts来走作标准流程，这样做肯定没问题；
#其他方法也有很多，但具有争议这里不讲。

# seuratV5要这样提取counts
GetAssayData(Epi, assay="RNA", layer='counts')
# V5这样提取count是没有行名的
Epi@assays$RNA@layers$counts#这样没有行名和列名，V5的锅

# 创建SeuratObject对象
Epi_sce = CreateSeuratObject(counts = GetAssayData(Epi, assay="RNA", layer='counts'),  # 使用提取的细胞构建新的Seurat对象
                             meta.data = Epi@meta.data)  # 保留meta.data所有信息


#标注化、归一化、高变基因、pca
Epi_sce <- NormalizeData(Epi_sce) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)#对数据进行归一化、找高变基因、均一化、进行PCA降维


#重点！！！！！！！！！
#这里要注意是否选择去批次，可选可不选都能解释通（建议都跑一遍）
# 比如我这里是上皮细胞里边有癌细胞，本身存在很强的样本异质性，去了批次反而去掉了样本间差异.
# 免疫细胞也可以不去批次，也存在较强异质性
# 我这里就不运行
# Epi_sce <- RunHarmony(Epi_sce, group.by.var = "orig.ident")

#降维聚类
Epi_sce
ElbowPlot(Epi_sce, ndims=50, reduction="pca")
Epi_sce <- FindNeighbors(Epi_sce, reduction = "pca", dims = 1:20)#reduction="harmony"
Epi_sce = FindClusters(Epi_sce,resolution = 0.2)
table(Epi_sce@meta.data$seurat_clusters)
# 0    1    2    3    4    5    6    7    8 
# 1134  705  150  133  106   94   75   21   18
Epi_sce <- RunUMAP(Epi_sce, reduction = "pca", dims = 1:20)##reduction="harmony"


#EPI_umap图_未注释
Epi_sce$group
plot1 =DimPlot(Epi_sce, reduction = "umap",label = T,raster=FALSE) 
plot1
plot2 = DimPlot(Epi_sce, reduction = "umap", group.by='orig.ident',raster=FALSE) 
plot2
plot3 = DimPlot(Epi_sce, reduction = "umap",split.by = "group",label = T,raster=FALSE) 
plot3
plot4 = DimPlot(Epi_sce, reduction = "umap",group.by = "group",shuffle = T,raster=FALSE) 
#自己手动保存图片吧
dev.off()



#保存未注释的上皮细胞数据#
save(Epi_sce,file = "Epi_sce_9clu.Rdata")
load("Epi_sce_9clu.Rdata")









####13、DoubletFinder祛除双细胞（个性化：根据样本情况可不做）####
# BiocManager::install('devtools')
#Seurat直接V5安装DoubletFinder最新版
devtools::install_github('chris-mcginnis-ucsf/DoubletFinder')
library('DoubletFinder')

# V4安装githup上别人debug的包，最新的DoubletFinder2.0.4在V4上运行会报错，老版本安装包作者隐藏了
remotes::install_github('lzmcboy/DoubletFinder_204_fix',force = TRUE)
library('DoubletFinder')

# 官网https://github.com/chris-mcginnis-ucsf/DoubletFinder



#找pk值
# 使用log标准化，sct参数设置为 sct = F（默认 ）,如使用SCT标准化方法，设置为T
sweep.res.list <- DoubletFinder::paramSweep(Epi_sce, PCs = 1:30, sct = FALSE)#PCs 表示要使用的主成分数量范围
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
sweep.stats
bcmvn <- find.pK(sweep.stats)##可以看到最佳参数的点
mpK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
mpK#0.005

#计算双细胞比例
dim(Epi_sce) #2436
nExp_poi <- round(0.075*ncol(Epi_sce))  #查表或者自己选择，10000细胞对应的doublets rate是～7.5%
nExp_poi#183


#估计同源双细胞比例，根据modelHomotypic()中的参数人为混合双细胞。
homotypic.prop <- modelHomotypic(Epi_sce$seurat_clusters) #最好是注释之后的结果，当然cluster也可以
# 使用同源双细胞比例对计算的双细胞比例进行校正
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))#126


#鉴定doublets
Epi_sce <- doubletFinder(Epi_sce, PCs = 1:30, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = FALSE)
Epi_sce

paste("DF.classifications_", "0.25_", mpK, "_", nExp_poi.adj, sep="")#找出双细胞这一列
# "DF.classifications_0.25_0.005_126"
Epi_sce$DF.classifications_0.25_0.005_126
DimPlot(Epi_sce, pt.size = 1, label = TRUE, label.size = 5, reduction = "umap", group.by = "DF.classifications_0.25_0.005_126",shuffle = T)
# split.by = "DF.classifications_0.25_0.28_3765"
DimPlot(Epi_sce, pt.size = 1, label = TRUE, label.size = 5, reduction = "umap", split.by = "DF.classifications_0.25_0.005_126",shuffle = T)

#小提琴查看双细胞特征
VlnPlot(Epi_sce,group.by = "DF.classifications_0.25_0.005_126",
        features = c("nFeature_RNA", "nCount_RNA", "mt_percent","hb_percent","ribo_percent"), 
        pt.size = 0, 
        ncol = 4)
dev.off()

#气泡图查看是否表达双细胞特征
mainmarkers <- c("EPCAM","PECAM1","PTPRC","CLDN5","COL1A2")
DotPlot(Epi_sce, features = mainmarkers,group.by = "DF.classifications_0.25_0.005_126") + 
  coord_flip()





#查看双细胞特征,这里2cluster有可能含有双细胞，检测一下是否表达两个marker
Idents(Epi_sce)
Epi_2 =subset(Epi_sce,idents=c("2"))
dim(Epi_2)#150个双细胞
# [1] 24096    150
DimPlot(Epi_2, pt.size = 1, label = TRUE, label.size = 5, reduction = "umap", group.by = "DF.classifications_0.25_0.005_126",shuffle = T)
Idents(Epi_2) <- "DF.classifications_0.25_0.005_126"#改变默认分组为双细胞结果列
Epi_2 =subset(Epi_2,idents=c("Doublet"))

#气泡图查看是否表达双细胞特征
mainmarkers <- c("EPCAM","PECAM1","PTPRC","CLDN5","COL1A2")
DotPlot(Epi_2, features = mainmarkers) + 
  coord_flip()



#只祛除2cluster的双细胞
meta_data <- Epi_sce@meta.data# 将 Epi_sce 对象的元数据提取出来
# 创建新的列 seurat_clusters_doublt，值为 seurat_clusters 和 双细胞结果 列的组合
meta_data <- meta_data %>% 
  mutate(seurat_clusters_doublt = paste(seurat_clusters, DF.classifications_0.25_0.005_126, sep = "_"))
# 将更新后的元数据重新赋值给 Epi_sce 对象
Epi_sce@meta.data <- meta_data
# 查看更新后的元数据
head(Epi_sce@meta.data)


#改变默认分组
Idents(Epi_sce) <- "seurat_clusters_doublt"
# 提取 seurat_clusters_doublt 不等于 2_Doublt 的所有细胞
Epi_all_filter <- subset(Epi_sce, seurat_clusters_doublt != "2_Doublet")


Epi_all_filter
dim(Epi_all_filter)
# [1] 24096  2410
Idents(Epi_all_filter) <- "seurat_clusters"#改回默认分组
DimPlot(Epi_all_filter, pt.size = 1, label = TRUE, label.size = 5, reduction = "umap",shuffle = T)
DimPlot(Epi_all_filter, pt.size = 1, label = TRUE, label.size = 5, reduction = "umap", split.by = "DF.classifications_0.25_0.005_126",shuffle = T)



#祛所有的计算出的双细胞
# Epi_all_filter <- subset(Epi_sce, DF.classifications_0.25_0.005_126 == "Singlet" )#
# Epi_all_filter
# dim(Epi_all_filter)
# Idents(Epi_all_filter) <- "seurat_clusters"#改回默认分组
# DimPlot(Epi_all_filter, pt.size = 1, label = TRUE, label.size = 5, reduction = "umap",shuffle = T)
# #祛除双细胞之后重跑数据(目前不用)


#保存未注释的上皮细胞数据+过滤2群的双细胞#
save(Epi_all_filter,file = "Epi_sce_9clu_filter_2_Doublet.Rdata")
load("Epi_sce_9clu_filter_2_Doublet.Rdata")






####14、inferCNV、cnvscore鉴定癌组织样本的恶性细胞（肿瘤细胞）####

# Windows需要先下载安装JAGS才能安装inferCNV：
# https://sourceforge.net/projects/mcmc-jags/files/JAGS/4.x/Windows/

# inferCNV软件地址
# https://github.com/broadinstitute/inferCNV/wiki

#正常的软件安装步骤即可，安装成功后，在R语言中安装相关的包即可
install.packages("rjags")#报错之后显示缺啥包，就安装啥包
library(rjags)
BiocManager::install("infercnv")#Windows安装好JAGS就能正常安装了
library(infercnv)
library(Seurat)
library(harmony)
library(tidyverse)
library(dplyr)
library(patchwork)
library(tidydr)
library(ggplot2)
library(cowplot)
getwd()


#加载上一步去除双细胞的的Epi数据
load("Epi_sce_9clu_filter_2_Doublet.Rdata")
#查看umap图
DimPlot(Epi_all_filter, reduction = "umap",label = T,raster=FALSE,label.size = 8)
DimPlot(Epi_all_filter, reduction = "umap",label = T,split.by = "group",raster=FALSE)
DimPlot(Epi_all_filter, reduction = "umap",label = T,raster=FALSE,group.by = "orig.ident")


table(Epi_all_filter$seurat_clusters)
table(Epi_all_filter$group)
# normal  tumor 
# 130   2280 

#抽样测试
# Epi_all_filter <- Epi_all_filter[, sample(1:ncol(Epi_all_filter),round(ncol(Epi_all_filter)/10))]


#这里需要解释的一个问题，也是很多人关注的问题，就是ref_group的选择
#1、最好的情况是有正常的样本做对照，那么正常组的细胞做参考最好
#2、很遗憾您只有肿瘤样本，那么免疫细胞也是一个选择，但不是绝对的，因为你要确定在你的情况下，免疫细胞没有恶性
#3、最次的办法，就是不设置ref_group_names，inferCNV会计算使用所有细胞的平均作为参考，既 ref_group_names=NULL


####准备文件####
matrix_counts <- as.matrix(GetAssayData(Epi_all_filter, assay="RNA", layer='counts'))
#我们在metadata添加一列，将样本分组与celltype结合，区分正常细胞与肿瘤细胞
Epi_all_filter$newcelltype <- paste0(Epi_all_filter$group,"_",Epi_all_filter$seurat_clusters)
unique(Epi_all_filter$newcelltype)
#保存分组
write.table(Epi_all_filter$newcelltype, "celltype.label.txt", sep = "\t", quote = F, col.names = F)
# Anno=read.table("celltype.label.txt",row.names = 1)

#gencode和单细胞基因取交集
library(readr)
# 下载基因组注释文件
# https://data.broadinstitute.org/Trinity/CTAT/cnv/hg38_gencode_v27.txt
gencode <- read_tsv("hg38_gencode_v27.txt", col_names = c("gene", "chr", "start", "end"))
#gencode和单细胞基因取交集
gencode <- gencode[!duplicated(gencode$gene),]
common_genes <- intersect(gencode$gene, rownames(matrix_counts))#基因取交集


sort(unique(Epi_all_filter$newcelltype))
#创建inferfercnvObject
infercnv_obj = CreateInfercnvObject(raw_counts_matrix = matrix_counts[common_genes,],#counts矩阵
                                    annotations_file="./celltype.label.txt",#celltype信息
                                    delim="\t",
                                    gene_order_file="./hg38_gencode_v27.txt",#基因组注释文件
                                    ref_group_names=c("normal_0",  "normal_1" , "normal_2", "normal_3", "normal_5" , "normal_6", "normal_8" ),#组正常组织的上皮的细胞作为reference
                                    chr_exclude=c("chrY", "chrM"))#选择不需要的染色体，查看帮助函数去除



# infercnv分析，这一步很慢，比较消耗cpu和内存
#具体参数可参照帮助函数，一般使用默认或者看看参考文献
infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
                             out_dir="infercnv/",  #分析结果out文件夹名，会自动创建到当前路径
                             no_prelim_plot = T,
                             cluster_by_groups=T,##是否根据患者类型
                             denoise=TRUE,# 去噪音
                             HMM=F,#是否要去背景噪音，选择F节省时间且不影响结果
                             min_cells_per_gene = 10,
                             num_threads=10,#线程数
                             # num_threads = parallel::detectCores(),  # 使用的线程数，这里设置为使用所有可用的CPU核心
                             write_expr_matrix = T
                             #这里的默认参数是F
                             #这里要选择T，分析后将结果exp矩阵导出，出现infercnv.observations.txt结果文件
)
#保存infercnv_obj
save(infercnv_obj,file = "infercnv_obj.Rdata")
load("infercnv_obj.Rdata")

#分析完成后在infercnv文件夹中会有很多的文件，包括文献中一直见到的热图
#大都数文件是没有用的，不用保存，需要看或者之后用的文件有：
#infercnv.png
#infercnv.observations.txt
#infercnv.references.txt
#run.final.infercnv_obj



#infercnv.png是默认的出图，infercnv也提供了作图函数，我们可以对热图颜色进行修改
#然后将文件保存为pdf
library(RColorBrewer)
infercnv::plot_cnv(infercnv_obj, 
                   output_filename = "inferCNV_heatmap",
                   output_format = "pdf",
                   custom_color_pal =  color.palette(c("#2067AE","white","#B11F2B"))) #改颜色


####cnvscore方法一（其实就是对cnv进行定量，方法很多，但往往比较局限）####

#加载infercnv.observation_groupings.txt 文件：包含细胞群体的信息，即每个细胞被分配到的组。
# infercnv.observations.txt 文件：包含实验组的每个细胞的cnv值，用于CNV分析。
grp=read.table("./infercnv/infercnv.observation_groupings.txt",sep = "",header = T)
obs = data.table::fread("./infercnv/infercnv.observations.txt",
                        data.table = F) %>%
  column_to_rownames(var = 'V1')

#查看拷贝数最大值和最小值
max(obs)
# [1] 1.111734
min(obs)
# [1] 0.8882661


library(scales)  # 加载scales包，用于数据缩放
# 定义cnvScore函数，用于计算CNV评分
cnvScore <- function(data) {
  data <- data %>% 
    as.matrix() %>%           # 将数据转换为矩阵
    t() %>%                   # 转置矩阵
    scale() %>%               # 标准化数据，使其均值为0，标准差为1
    rescale(to = c(-1, 1)) %>%  # 重新缩放数据，使其范围在-1到1之间
    t()                       # 再次转置矩阵，使其恢复原始形状
  
  cnv_score <- as.data.frame(colSums(data * data))  # 计算每列的平方和，并转换为数据框
  return(cnv_score)  # 返回CNV评分数据框
}
# 使用cnvScore函数计算CNV评分
cnv_score <- cnvScore(obs)


# 提取Dendrogram.Group列中第二个下划线前的字符并创建新列cluster
grp$cluster <- sapply(strsplit(grp$Dendrogram.Group, "_"), function(x) paste(x[1], x[2], sep = "_"))
sort(unique(grp$cluster))
grp$cluster <- factor(grp$cluster, levels = c( "tumor_0" ,"tumor_1" ,"tumor_2", "tumor_3", "tumor_4" ,"tumor_5" ,"tumor_6" ,"tumor_7" ,"tumor_8"))
# 检查细胞名称顺序能否对得上
identical(row.names(cnv_score),row.names(grp))
# grp=grp[row.names(cnv_score)
cnv_score$cluster=grp$cluster
colnames(cnv_score)=c("score","cluster")
# cnvscore作图
library(ggpubr)
ggboxplot(cnv_score,"cluster","score",fill = "cluster")+ coord_cartesian(ylim = c(0, 1000))
table(cnv_score$cluster)
library(ggplot2)

# 使用 ggplot2 绘制小提琴图
ggplot(cnv_score, aes(x = cluster, y = score, fill = cluster)) +
  geom_violin() +  # 添加小提琴图层
  coord_cartesian(ylim = c(0, 2000)) +  # 设置 y 轴限制
  theme_minimal() +  # 使用简洁主题
  labs(x = "Cluster", y = "CNV Score") +  # 添加标签
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # 调整 x 轴标签角度

# 绘制箱线图
color <- ggsci::pal_aaas()(20)
ggplot(cnv_score, aes(reorder(cluster, score), score, color = cluster)) +
  geom_boxplot() +
  # scale_color_manual(values = color) +
  theme(panel.background = element_blank()) +
  theme(axis.line = element_line(colour = "black")) +
  theme(axis.title.x = element_blank()) +
  theme(legend.position = "NA") +
  labs(x = '', y = 'CNV Scores', title = '') +
  theme(axis.title.y = element_text(size = 15)) +
  theme(axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1)) +
  stat_compare_means()

####cnvscore方法二####
Anno=read.table("celltype.label.txt",row.names = 1) #读取之前保存的注释信息
data = read.table("inferCNV/infercnv.observations.txt", header=T)    # 读取CNV观测数据文件，带有标题
expr = data %>% as.matrix()                                          # 将数据框转换为矩阵
expr.scale = scale(t(expr))                                          # 对矩阵转置后进行标准化（均值为0，标准差为1）
tmp1 = sweep(expr.scale, 2, apply(expr.scale, 2, min), '-')          # 每列减去该列的最小值
tmp2 = apply(expr.scale, 2, max) - apply(expr.scale, 2, min)         # 计算每列的范围（最大值-最小值）
expr_1 = t(2 * sweep(tmp1, 2, tmp2, "/") - 1)                        # 将数据缩放到[-1, 1]区间，并转置回来
cnv_score = as.data.frame(colSums(expr_1 * expr_1))                  # 计算每个细胞的CNV得分（平方和），并转换为数据框
colnames(cnv_score) = "cnv_score"                                    # 为CNV得分数据框的列命名为"cnv_score"
cnv_score = rownames_to_column(cnv_score, var='cell')                # 将行名（细胞名）添加为数据框的一列，并命名为"cell"
Anno$cell = rownames(Anno)                                           # 将注释数据框的行名（细胞名）添加为一列
colnames(Anno)[1] = "cluster"                                        # 重命名注释数据框的第一列为"cluster"
# 替换cell列中的"."为"-"
cnv_score$cell <- gsub("\\.", "-", cnv_score$cell)
# 检查替换后的结果
head(cnv_score)
test = merge(cnv_score, Anno, by="cell", all=F)                      # 合并CNV得分数据框和注释数据框，按"cell"列对齐
ggplot2::ggplot(test, aes(x=cluster, y=cnv_score)) +                 # 创建ggplot对象，指定x轴为"cluster"，y轴为"cnv_score"
  geom_violin(aes(fill=cluster), cex=1.2) +                          # 添加小提琴图，根据"cluster"填充颜色，设置线条大小为1.2
  geom_boxplot(width=0.1, cex=1.2) +                                 # 添加箱线图，宽度为0.1，线条大小为1.2
  theme_classic(base_size = 20) +                                    # 使用经典主题，基础字体大小为20
  theme(axis.text = element_text(color = 'black'),                   # 设置坐标轴文本颜色为黑色
        legend.position = 'none')                                    # 移除图例









####15、上皮癌细胞注释####

#加载未注释的上皮细胞数据+过滤2群的双细胞#
load("Epi_sce_9clu_filter_2_Doublet.Rdata")
#umap
DimPlot(Epi_all_filter)



#1.FindAllMarkers差异分析#
markers <- FindAllMarkers(object = Epi_all_filter, test.use="wilcox" ,
                          only.pos = TRUE,# 是否只保留表达相对上调的基因，设置FALSE则会保留下调的
                          logfc.threshold = 0.25,
                          min.pct = 0.25)
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val<0.05)

top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC) #将每个cluster lgFC排在前10的marker基因挑选出来
top20 = all.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
#pct1：该基因在自己的亚群中百分之多少的细胞中表达
#pct2：在其他亚群中百分之多少的细胞中表达
#View(top10)
#保存top10基因
write.csv(top10,"Epi_all_markers_TOP10.csv",row.names = T)
# write.csv(top20,"Epi_all_markers_TOP20.csv",row.names = T)



#2.气泡图查看marker
markers <- c("SFTPC", "SFTPA1", "SFTPD","NAPSA",#AT2
             "AGER", "RTKN2", #AT1
             "FOXJ1","C9orf24", "CAPS", "TPPP3",#Ciliated
             "KRT15", "KRT17", "S100A2", #Basal
             "SCGB1A1","SCGB3A1")#Club
#气泡图
DotPlot(Epi_all_filter, features = markers)+ coord_flip()

#3.统计每个cluster数量
table(Epi_all_filter$seurat_clusters)
# 0    1    2    3    4    5    6    7    8 
# 1134  705  124  133  106   94   75   21   18

#查看cluster7的在大类细胞marker的表达情况
mainmarkers <- c("EPCAM","PECAM1","PTPRC","CLDN5","COL1A2")
DotPlot(Epi_all_filter, features = mainmarkers) + 
  coord_flip()

#4.上皮细胞注释
celltype_epi=data.frame(ClusterID=0:8,
                        celltype_epi='unkown')
celltype_epi[celltype_epi$ClusterID %in% c(0),2]='Cancer1'
celltype_epi[celltype_epi$ClusterID %in% c(1),2]='Cancer2'
celltype_epi[celltype_epi$ClusterID %in% c(2),2]='Cancer3'
celltype_epi[celltype_epi$ClusterID %in% c(3),2]='Cancer4'
celltype_epi[celltype_epi$ClusterID %in% c(4),2]='Basal'
celltype_epi[celltype_epi$ClusterID %in% c(5),2]='Club'
celltype_epi[celltype_epi$ClusterID %in% c(6),2]='Ciliated'
celltype_epi[celltype_epi$ClusterID %in% c(8),2]='AT2'

celltype_epi[celltype_epi$ClusterID %in% c(7),2]='sceune/Eip mix'
# celltype_epi[celltype_epi$ClusterID %in% c(7),2]='Mixed cells'

table(celltype_epi$celltype_epi)
sce.in=Epi_all_filter
sce.in@meta.data$celltype_epi = "NA"
for(i in 1:nrow(celltype_epi)){
  sce.in@meta.data[which(sce.in@meta.data$seurat_clusters == celltype_epi$ClusterID[i]),'celltype_epi'] <- celltype_epi$celltype_epi[i]}
table(sce.in@meta.data$celltype_epi)
sce=sce.in
p.dim.cell=DimPlot(sce, reduction = "umap", group.by = "celltype_epi",label = T) 
p.dim.cell
#别忘了默认分组为celltype_epi
Idents(sce) = "celltype_epi"
# 保存注释好的数据
save(sce,file = "Epi_已注释.Rdata")
load("Epi_已注释.Rdata")
# dev.off()





####16.CytoTRACE推断细胞分化程度、细胞干性####
# 安装CytoTRACE
# 包下载地址：https://cytotrace.stanford.edu/CytoTRACE_0.3.3.tar.gz

#本地安装CytoTRACE
install.packages("CytoTRACE_0.3.3.tar.gz", repos = NULL, type="source")
# ERROR: dependencies 'HiClimR', 'ccaPP', 'nnls', 'egg' are not available for package 'CytoTRACE'
# * removing 'D:/R Language/R-4.2.1/library/CytoTRACE'
# Warning in install.packages :
#   安装程序包‘D:/桌面/CytoTRACE_0.3.3.tar.gz’时退出狀態的值不是0

# 报错说缺依赖包，缺啥包咱就就安装啥包，如果依赖包还报错就查看报错一般会出现包的链接，下载下了继续本地安装
install.packages("HiClimR")
install.packages("ccaPP")
install.packages("nnls")
install.packages("egg")
BiocManager::install("sva")

# 安装好了咱再来安装这个CytoTRACE
install.packages("CytoTRACE_0.3.3.tar.gz", repos = NULL, type="source")
#依赖包
library(CytoTRACE)
# 第一次library CytoTRACE 需要 Python 环境来运行一些依赖的功能。你可以选择安装 Miniconda
# 咱选择N就行，没必要安装python环境

# 加载上皮细胞数据
load("Epi_已注释.Rdata")
getwd()


# 将 RNA count 数据转换为矩阵
exp1 <- as.matrix(GetAssayData(sce, assay = "RNA", layer = "counts"))
# 过滤掉在少于 5 个细胞中表达的基因
exp1 <- exp1[apply(exp1 > 0, 1, sum) >= 5,]
# 使用 CytoTRACE 进行分析，设置 ncores = 1 表示使用一个 CPU 核心进行计算
results <- CytoTRACE(exp1, ncores = 1)
# 提取细胞类型注释信息，并将其转换为字符向量
phenot <- sce$group
phenot <- as.character(phenot)
# 将细胞类型注释的名字设置为元数据中的行名
names(phenot) <- rownames(sce@meta.data)
# 提取 UMAP 降维后的细胞嵌入信息
emb <- sce@reductions[["umap"]]@cell.embeddings
# 使用 CytoTRACE 结果、细胞类型注释和 UMAP 嵌入信息绘制 CytoTRACE 图，并将结果保存到指定目录
plotCytoTRACE(results, phenotype = phenot, emb = emb, outputDir = './CytoTRACE结果/')
# 绘制 CytoTRACE 基因表达图，显示前 30 个基因，并将结果保存到指定目录
plotCytoGenes(results, numOfGenes = 30, outputDir = './CytoTRACE结果/')


#####单细胞各种评分GSVA/AUCcell/AddModuleScore/ssGSEA等等####
####17、单细胞评分一：GSVA/ssGSEA####
library(Seurat)
library(gplots)
library(ggplot2) 
library(clusterProfiler)
library(org.Hs.eg.db)
library(GSVA) 
library(GSEABase)
load("Epi_已注释.Rdata")
setwd("单细胞打分/")
DimPlot(sce)#umap图

#1、准备单细胞平均表达值矩阵
colnames(sce@meta.data)#查看meta.data信息
#获取celltype_epi的平均表达值
expr <-AverageExpression(sce ,
                         group.by = "celltype_epi",#这里还可以是group/分组等等
                         assays = "RNA",
                         slot = "data")
expr=expr[[1]]
expr <- expr[rowSums(expr)>0,]  #选取非零基因
expr <- as.matrix(expr)#转换成matrix，GSVA分析需要用
head(expr)
write.csv(expr,file = 'AverageExpression.csv')
# 单细胞的GSVA还有一种方法就是直接取单细胞的data数据作GSVA，不过样本量大不推荐使用，其他打分可以代替
# expr <- as.data.frame(GetAssayData(sce, assay="RNA", layer ='data'))



cg = names(tail(sort(apply(expr, 1, sd)), 1000))  # 找到基因表达矩阵 `expr` 中标准差最高的 1000 个基因的名称
# `apply(expr, 1, sd)` 计算 `expr` 矩阵中每个基因（行）的标准差
pheatmap::pheatmap(cor(expr[cg, ]))  # 绘制热图显示这些基因表达的相关性
# `cor(...)` 计算这些基因表达数据之间的相关性矩阵
pheatmap::pheatmap(cor(expr[cg,]),
                   file = 'AverageExpression.pdf')
dev.off()



# 2、准备通路基因集；利用GSVA进行分析
# 可以直接下载gmt文件：
# https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H
library(msigdbr)
# install.packages("msigdbr")
all_gene_sets = msigdbr(species = "Homo sapiens",#Mus musculus
                        category='H') #从Msigdb中获取信号通路(C1-C7;H)，'H' 类别 (Hallmark gene sets)

# 将 all_gene_sets 数据框中的基因符号按基因集名称分组
gs = split(all_gene_sets$gene_symbol, all_gene_sets$gs_name)  
# 对每个基因集中的基因符号去重
gs = lapply(gs, unique)  # 对基因符号去重
head(gs)  
# 将基因集转换为 GeneSetCollection 对象
genesets  <- GeneSetCollection(mapply(function(geneIds, keggId) {  # 将基因集转换为 GeneSetCollection 对象
  GeneSet(geneIds, geneIdType = EntrezIdentifier(),         # 创建 GeneSet 对象，使用 EntrezIdentifier 作为基因 ID 类型
          collectionType = KEGGCollection(keggId),          # 使用 KEGGCollection 作为基因集类型
          setName = keggId)                                  # 设置基因集名称为 keggId
}, gs, names(gs)))                                          # gs 为基因 ID 列表，names(gs) 为基因集名称
genesets  # geneset


# 3、GSVA分析
gsva_result <- gsva(as.matrix(expr), genesets,  # expr 为表达矩阵，geneset 为基因集集合
                    mx.diff = FALSE,  # 使用标准化富集分数（NES），而不是最大差异
                    parallel.sz = 5)  # 设置并行计算的线程数为 8
#method参数可以选取其他方法，默认是gsva：
# method = c("gsva", "ssgsea", "zscore", "plage")

# 标准化后的数据用Gaussian，原始的count用“Poisson”

# 目前下载GSVA都是更新之后版本，最新是V1.52，运行方式不同会报错，
# 推荐还是使用老版本：（下载包到本地安装）：
# https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org%2Fpackages%2F3.17%2Fbioc%2Fsrc%2Fcontrib%2FArchive%2FGSVA%2FGSVA_1.48.0.tar.gz



# 保存gsva分析所需要的结果
write.csv(gsva_result,file='gsva_result.csv')
head(gsva_result)
#gsva_result=read.csv("gsva_result.csv")

# 热图可视化1
library(pheatmap)
pheatmap(gsva_result)
pheatmap(gsva_result,show_rownames = F)#可视化
ggsave('pheatmap_by_GSVA_all.pdf',width = 7,height = 5)
# 可视化2
pheatmap(gsva_result, show_colnames = T, 
         scale = "row",angle_col = "45",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
dev.off()
# 气泡图
library( reshape2)
gsva_long <- melt(gsva_result, id.vars = "Genesets")
ggplot(gsva_long, aes(x = Var2, y = Var1, size = value, color = value)) +
  geom_point(alpha = 0.7) +  # 使用散点图层绘制气泡，alpha设置点的透明度
  scale_size_continuous(range = c(1, 6)) +  # 设置气泡大小的范围
  theme_minimal() + 
  scale_color_gradient(low='#008020',high='#08519C') +
  labs(x = "Gene Set", y = "Sample", size = "GSVA Score")+
  theme(axis.text.x = element_text(angle = 45,vjust = 0.5,hjust = 0.5))



# 4.挑选最显著的top5条通路作图
cg = names(tail(sort(apply(gsva_result, 1, sd) ),5)) # 计算每个通路（行）的标准差，排序后选择标准差最大的10个通路名称
pheatmap(gsva_result[cg,]) # 绘制选中通路的热图
ggsave('pheatmap_by_GSVA_sd5.pdf', width = 7, height = 5) # 保存热图为PDF文件，设置宽度为7，高度为5



####后续可以用GSVA的结果做预后分析（score高低分组做生存分析），
# 或者差异分析(通路表达矩阵做差异分析)


####可以看到GSVA由于算法的局限性常规还是用每个celltype的平均表达值做评分，
# 并没有每一个细胞作评分，接着我们用AddModuleScore作每个细胞的评分


####如何自定义基因集gmt文件进行打分?####
比较简单，我们用excel在电脑上随便打开一个gmt文件
然后我们在修改里边的内容，按照gmt的内容修改，第二列设置为NA就行，保存
最后读取我们自定义的基因集：
GeneSet_1 <- getGmt("./gmt文件/h.all.v6.2.symbols.gmt")

最后参照上边代码正常GSVA分析即可





####18、单细胞评分二：AddModuleScore####
load("../Epi_已注释.Rdata")
# setwd("单细胞打分/")
DimPlot(sce)#umap图


#加载h.all.v6.2.symbols的gmt基因集
library(clusterProfiler)  
Hallmarker <- read.gmt("gmt文件/h.all.v6.2.symbols.gmt")  # 读取 GMT 文件，包含基因集和基因信息
GeneSets <- split(Hallmarker$gene, Hallmarker$term)  # 将 Hallmarker 数据框中的基因按照基因集名称进行分组
names(GeneSets) <- unique(Hallmarker$term)  # 将 GeneSets 列表的名称设置为每个基因集的名称

# AddModuleScore评分
# 计算每个基因集中的基因在每个细胞中的平均表达值
sce <- AddModuleScore(object = sce, features = GeneSets, name = names(GeneSets))

# 可视化
FeaturePlot(sce,features = 'HALLMARK_TNFA_SIGNALING_VIA_NFKB1')
FeaturePlot(sce,features = 'HALLMARK_TNFA_SIGNALING_VIA_NFKB1',split.by = 'group' )
DotPlot(sce, features = c('HALLMARK_TNFA_SIGNALING_VIA_NFKB1'))

names(sce@meta.data)#
#后两个通路为 顶端连接和 顶端表面，根据自己研究选择通路(也可以自定义，根据其他文献的基因集来打分等)
DotPlot(sce, features = c('HALLMARK_TNFA_SIGNALING_VIA_NFKB1','HALLMARK_P53_PATHWAY37',
                          'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION30','HALLMARK_APICAL_SURFACE21'))


#通过gsea数据库选择C2的GOBP_CELL_CYCLE打分试试
cell_cycling <- msigdbr(species = "Homo sapiens", category = "C5") %>% 
  dplyr::filter(gs_name=="GOBP_CELL_CYCLE")

cycling_l <- list(cell_cycling=unique(cell_cycling$gene_symbol)) 
sce_T <- AddModuleScore(sce,features = cycling_l,name = "GOBP_CELL_CYCLE")
names(sce_T@meta.data)
VlnPlot(sce_T,features = 'GOBP_CELL_CYCLE1', pt.size = 0, adjust = 2)
DotPlot(sce_T, features = c('GOBP_CELL_CYCLE1'))



####自定义基因集打分####
proliferation = list(c('MKI67','IGF1','ITGB2','PDGFC','JAG1','PHGDH'))#增殖
migration = list(c('VIM','SNAI1','MMP9','AREG','ARID5B' ,'FAT1'))#转移
#增殖打分
proliferation_sce <- AddModuleScore(sce,
                                    features = proliferation,
                                    ctrl = 100,
                                    name = "proliferation1")
names(proliferation_sce@meta.data)
VlnPlot(proliferation_sce,features = 'proliferation11', pt.size = 0, adjust = 2)
DotPlot(proliferation_sce, features = c('proliferation11'))

#转移打分
migration_sce <- AddModuleScore(sce,
                                features = migration,
                                ctrl = 100,
                                name = "migration")
names(migration_sce@meta.data)
VlnPlot(migration_sce,features = 'migration1', pt.size = 0, adjust = 2)
DotPlot(migration_sce, features = c('migration1'))


#画UMAP图，将score映射到细胞
library(ggplot2)
mydata<- FetchData(migration_sce,vars = c("umap_1","umap_2","migration1","group"))

a <- ggplot(mydata,aes(x = umap_1,y =umap_2,colour = migration1))+
  geom_point(size = 1)+scale_color_gradientn(values = seq(0,1,0.2),
                                             colours = c('#333366',"#6666FF",'#CC3333','#FFCC33'))
a+ theme_bw() + theme(panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                      panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid")) 
# facet_wrap(~group)

VlnPlot(sce,features = 'AUC', pt.size = 0, adjust = 2)





####19、单细胞评分三：AUcell####
# https://bioconductor.org/packages/release/bioc/vignettes/AUCell/inst/doc/AUCell.html
# BiocManager::install("AUCell")
library(AUCell)
library(clusterProfiler)
library(ggplot2)
setwd("单细胞打分/")
load("../Epi_已注释.Rdata")
DimPlot(sce)#umap图


#选择基因集(这里只列举了3种选取GeneSets的方法)
# 1、(下载gmt文件或自定义)
Hallmarker <- read.gmt("gmt文件/h.all.v6.2.symbols.gmt")  # 读取 GMT 文件，包含基因集和基因信息
GeneSets <- split(Hallmarker$gene, Hallmarker$term)  # 将 Hallmarker 数据框中的基因按照基因集名称进行分组
#选取任意基因集进行打分
geneSets = GeneSets[c(2,4,6,8,10,12,14,16,18)]
geneSets = GeneSets[c(36:50)]
geneSets = GeneSets[c("HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                      "HALLMARK_HYPOXIA",
                      "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
                      "HALLMARK_TGF_BETA_SIGNALING",
                      "HALLMARK_IL6_JAK_STAT3_SIGNALING",
                      "HALLMARK_DNA_REPAIR",
                      "HALLMARK_G2M_CHECKPOINT",
                      "HALLMARK_APOPTOSIS",
                      "HALLMARK_NOTCH_SIGNALING",
                      "HALLMARK_P53_PATHWAY",
                      "HALLMARK_MYC_TARGETS_V1",
                      "HALLMARK_MYC_TARGETS_V2")]

#2、选取C7通路(包含了GO term)
library("msigdbr")
C7 = msigdbr(species = "Homo sapiens",#Mus musculus
             category='C7') #从Msigdb中获取信号通路(C1-C7;H)，'H' 类别 (Hallmark gene sets)
# 将 C7 数据框中的基因符号按基因集名称分组
geneSets = split(C7$gene_symbol, C7$gs_name) 
# geneSets = geneSets[c(1,3,5,7,9,11,13,15,17)]
geneSets = geneSets[c(10,15,20,25,80,120,500,600,701,855)]



# 3、选取上皮细胞signature进行打分
# 制作基因集文件
# devtools::install_github('immunogenomics/presto')
library(presto)#加快运行
celltype.markers <- FindAllMarkers(sce, assay = "RNA", only.pos = T)#差异分析
celltype.markers = celltype.markers %>% dplyr::select(gene, everything()) %>% subset(p_val_adj<0.05)
write.csv(celltype.markers,"Epi_all_allmarkers.csv",row.names = T)#保存
celltype.markers=read.csv("Epi_all_allmarkers.csv",header = T,row.names = 1)
top1000 = celltype.markers %>% group_by(cluster) %>% top_n(n = 1000, wt = avg_log2FC)
#拆分成基因集list
signatures <- split(top1000$gene, top1000$cluster)  




#获取data数据
exprMatrix =  GetAssayData(sce, assay = "RNA", layer = "data")
# 调用自定义函数plotGeneCount来绘制基因计数图，参数exprMatrix是表达矩阵
plotGeneCount(exprMatrix) # exprMatrix: 基因表达矩阵
dev.off()


# AUCell_buildRankings函数来构建细胞排名
cells_rankings <- AUCell_buildRankings(exprMatrix, splitByBlocks = TRUE)
#splitByBlocks=TRUE将数据分块以减少内存消耗
cells_rankings
# 显示细胞的排名结果
# 这样看更清楚
View(cells_rankings@assays@data@listData$ranking)



#AUCell分析
#为了应对大数据的计算以及去噪，只有每个细胞表达量最高的前5%或10%的基因参与计算
#这一比例可以通过'aucMaxRank'参数调整
cells_AUC <- AUCell_calcAUC(geneSets, #geneSets OR signatures
                            cells_rankings, 
                            aucMaxRank=nrow(cells_rankings)*0.1)
# geneSets: 基因集列表，包含要分析的基因集合
# cells_rankings: 细胞排名矩阵，之前使用AUCell_buildRankings函数生成
# aucMaxRank: 用于计算AUC的最大排名阈值，默认设置为细胞总数的5%，可以增加


par(mfrow=c(3,3)) #3X3绘图
# 给每个基因集分配活性阈值
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)
# plotHist: 是否绘制直方图; assign: 是否自动分配细胞群
dev.off()

#热图
library(pheatmap)
aucMat <- getAUC(cells_AUC)
pheatmap(aucMat, show_colnames = F, scale = "row",color = colorRampPalette(c("navy", "white", "firebrick3"))(50))




#返回的数据结构包含软件选择的最佳阈值，其他阈值的返回结果(阈值参数与当前阈值下"on"的细胞数量)，软件返回的comment
cells_assignment$CAO_BLOOD_FLUZONE_AGE_05_14YO_7DY_DN$aucThr


warningMsg <- sapply(cells_assignment, function(x) x$aucThr$comment)#把comment循环取出
warningMsg[which(warningMsg!="")]#查看非空的comment
#看看是否判定为正态分布？
### "The AUC might follow a normal distribution (random gene-set?).  
###  The global distribution overlaps the partial distributions. "

# 展示每个geneset的最佳阈值
sapply(cells_assignment, function(x) x$aucThr$selected)



#画出对应geneset直方图
geneSetName <- rownames(cells_AUC)[grep("CAO_BLOOD_FLUZONE_AGE_05_14YO_7DY_DN", rownames(cells_AUC))]
par(mfrow=c(1,1)) 
AUCell_plotHist(cells_AUC[geneSetName,], aucThr=cells_assignment$BUCASAS_PBMC_FLUARIX_FLUVIRIN_CAUCASIAN_MALE_AGE_18_40YO_HIGH_RESPONDERS_1DY_3DY_POSITIVE_PREDICTIVE_OF_TITER$aucThr$selected)
abline(v=cells_assignment$`BUCASAS_PBMC_FLUARIX_FLUVIRIN_CAUCASIAN_MALE_AGE_18_40YO_HIGH_RESPONDERS_1DY_3DY_POSITIVE_PREDICTIVE_OF_TITER`$aucThr$selected)


#画出所有直方图
par(mfrow=c(3,3))
for(i in 1:length(cells_assignment)){  
  temp.name <- gsub(' (.*)','',names(cells_assignment)[i])  
  temp.cellname <- rownames(cells_AUC)[grep(temp.name, rownames(cells_AUC))]  
  AUCell_plotHist(cells_AUC[temp.cellname,], aucThr=cells_assignment[[i]]$aucThr$selected)  
  abline(v=cells_assignment[[i]]$aucThr$selected)
}




####AUcell##
#得到每个通路划分的阈值
selectedThresholds <- getThresholdSelected(cells_assignment)

# （表格和热图）
# 提取所有基因集的这些细胞，并将其转化为表格
cellsAssigned <- lapply(cells_assignment, function(x) x$assignment)
assignmentTable <- reshape2::melt(cellsAssigned, value.name="cell")
colnames(assignmentTable)[2] <- "geneSet"
head(assignmentTable)
# 转换为入射矩阵并绘制为直方图：
assignmentMat <- table(assignmentTable[,"geneSet"], assignmentTable[,"cell"])
assignmentMat[,1:2]



##进行on/off
selectedThresholds <- getThresholdSelected(cells_assignment)

dat = data.frame(sce@meta.data, sce@reductions$umap@cell.embeddings)
umap = data.frame(sce@reductions$umap@cell.embeddings)
umap = as.matrix(umap)
par(mfrow=c(1,1))
plot(umap, cex=.3)

assignmentTable[1:4,]

par(mfrow=c(3,3))
for(geneSetName in names(selectedThresholds)){
  colorPal_Neg <- grDevices::colorRampPalette(c("black","blue", "skyblue"))(5)#处于off状态下的物种颜色
  colorPal_Pos <- grDevices::colorRampPalette(c("pink", "magenta", "red"))(5)#处于on状态下的物种颜色
  # 将细胞按照on和off拆开
  passThreshold <- getAUC(cells_AUC)[geneSetName,] >  selectedThresholds[geneSetName]
  if(sum(passThreshold) >0 )  {
    aucSplit <- split(getAUC(cells_AUC)[geneSetName,], passThreshold)
    cellColor <- c(setNames(colorPal_Neg[cut(aucSplit[[1]], breaks=5)], names(aucSplit[[1]])),
                   setNames(colorPal_Pos[cut(aucSplit[[2]], breaks=5)], names(aucSplit[[2]])))
    plot(umap, main=geneSetName,
         sub="Pink/red cells pass the threshold",
         col=cellColor[rownames(umap)], pch=16)
  }
}





##挑选通路可视化on/off
par(mfrow=c(2,3))
###这里的tSNE是广义上的降维结果
AUCell_plotTSNE(tSNE=umap, exprMat=exprMatrix, 
                cellsAUC=cells_AUC[c(1,9),], thresholds=selectedThresholds[c(1,9)])

##挑选通路可视化其他方法ggplot
geneSet <- "ANDERSON_BLOOD_CN54GP140_ADJUVANTED_WITH_GLA_AF_AGE_18_45YO_LOW_IGM_RESPONDERS_6HY_1DY_UP"
aucs <- as.numeric(getAUC(cells_AUC)[geneSet, ])
sce$AUC  <- aucs
#library(ggplot2)
#library(viridis)
par(mfrow=c(1,1))
library(ggraph)
ggplot(data.frame(sce@meta.data, sce@reductions$umap@cell.embeddings), aes(umap_1, umap_2, color=AUC)
) + geom_point( size=1.5
) + scale_color_viridis(option="A")  + theme_light(base_size = 15)+labs(title = "ANDERSON_BLOOD_CN54GP140_ADJUVANTED_WITH_GLA_AF_AGE_18_45YO_LOW_IGM_RESPONDERS_6HY_1DY_UP")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
  theme(plot.title = element_text(hjust = 0.2))


VlnPlot(sce,features = 'AUC', pt.size = 0, adjust = 2)


####20.singleR自动注释####
# SingleR安装包下载地址：https://www.bioconductor.org/packages/release/bioc/html/SingleR.html
# 安装并加载 SingleR 和 celldex 包
BiocManager::install("SingleR")        
BiocManager::install("celldex")        

# 加载 celldex 和 SingleR 库
library(celldex)
library(SingleR)

# 列出 celldex 包中的所有数据集
ls("package:celldex")
# [1] "BlueprintEncodeData" 人类的免疫细胞             "DatabaseImmuneCellExpressionData"人类免疫细胞
# [3] "HumanPrimaryCellAtlasData"人广泛的细胞类型注释        "ImmGenData" 小鼠免疫细胞                     
# [5] "MonacoImmuneData" 人类免疫细胞                "MouseRNAseqData"  小鼠单细胞数据的广泛细胞类型注释               
# [7] "NovershternHematopoieticData" 人类血液 

# 加载 HumanPrimaryCellAtlasData 作为参考数据集
HumanPrimaryCellAtlas <- HumanPrimaryCellAtlasData()


# 加载之前降维聚类后未注释的数据
load("scRNA_harmony2.Rdata")
p1=DimPlot(scRNA_harmony,label = T)#umap图
p1
scRNA <- scRNA_harmony   # 将 scRNA_harmony 数据赋值给 scRNA

# 提取data数据
test <- GetAssayData(scRNA, layer="data")  # 从 scRNA 对象中提取data数据

# 显示当前 scRNA 对象中各 cluster 的细胞数
table(scRNA@active.ident)
# 0    1    2    3    4    5    6    7    8    9   10   11   12   13 
# 4837 2217 1356 1163  937  762  454  251  231  102  101   92   79   39


# 使用 SingleR 进行细胞类型注释
Rename_scRNA <- SingleR(
  test = test,                                # 目标数据
  ref = HumanPrimaryCellAtlas,                # 参考数据集
  labels = HumanPrimaryCellAtlas$label.main,  # 使用粗粒度的标注信息（label.fine 可用于更细粒度的标注）
  clusters = scRNA@active.ident               # 根据 scRNA 中的 cluster 注释
)

# 查看注释后的细胞类型标签
Rename_scRNA$labels          # 输出每个 cluster 的标注结果
Rename_scRNA$delta.next      # 输出 delta.next 值，表示每个 cluster 的第二高匹配度
# 较大的 delta.next 值表示分类的置信度较高，因为第一和第二标签之间的分数差异大；较小的 delta.next 值则表示置信度较低，分类结果可能不太确定。
Rename_scRNA$pruned.labels   # 输出去除低置信度的标注标签
# 当 delta.next 的值过小时，意味着该细胞的分类不够可靠，SingleR 会将这些分类结果设置为 NA，即未分类


# 更新 scRNA 对象中的 cluster 名称
new.cluster.ids <- Rename_scRNA$pruned.labels  # 获取最终的注释结果
names(new.cluster.ids) <- levels(scRNA)        # 将 cluster 名称赋予 new.cluster.ids
scRNA <- RenameIdents(scRNA, new.cluster.ids)  # 重命名 scRNA 对象中的 cluster
Idents(scRNA)
#新增一列celltype保存注释结果
scRNA$celltype_singleR=Idents(scRNA)

# 绘制 UMAP 图，显示注释结果
p2 <- DimPlot(scRNA, reduction="umap", label=T, pt.size=0.5,group.by = "celltype_singleR") + NoLegend()
p2  # 显示 UMAP 图
p1+p2
# 查看注释结果的热图
plotScoreHeatmap(Rename_scRNA)   # 绘制细胞类型匹配得分的热图，以便可视化注释的置信度




#21.monocle3拟时序分析---------------------------------------------------------
#官网指导手册
# https://cole-trapnell-lab.github.io/monocle3/

#安装monocle3
# BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats',
#                        'limma', 'lme4', 'S4Vectors', 'SingleCellExperiment',
#                        'SummarizedExperiment', 'batchelor',
#                        'HDF5Array', 'terra', 'ggrastr'))
# BiocManager::install('terra')
# install.packages("devtools")
# devtools::install_github('cole-trapnell-lab/monocle3')
library(Seurat)
library(monocle3)
library(tidyverse)
library(patchwork)
library(ggpubr)
library(ggplot2)

# 加载注释好的上皮细胞数据
load("Epi_已注释.Rdata")
DimPlot(sce,label = T)
#根据生物学细胞演进规律，提取Cancer cell做monocle3
seu_obj = subset(sce,idents=c("Cancer1","Cancer2","Cancer4"))


####一.monocle3流程####
data <- GetAssayData(seu_obj, assay = 'RNA', slot = 'counts')  # 提取seu_obj对象中RNA数据的原始计数矩阵
cell_metadata <- seu_obj@meta.data  # 提取seu_obj对象中的细胞元数据
gene_annotation <- data.frame(gene_short_name = rownames(data))  # 创建基因注释数据框，基因名为data行名
rownames(gene_annotation) <- rownames(data)  # 设置gene_annotation的行名为基因名

# 和monocle2一样，构建CellDataSet (cds) 对象，输入包括表达矩阵、细胞元数据、基因注释
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)  
cds <- preprocess_cds(cds, num_dim = 50)  # 对cds进行预处理，默认使用PCA降维，保留50个主成分
# cds<-align_cds(cds,alignment_group="orig.ident")#祛批次(可选)
cds <- reduce_dimension(cds, preprocess_method = "PCA")  # 使用PCA方法进行降维

# 展示monocle3聚类的细胞类型
p1=plot_cells(cds, color_cells_by="celltype_epi",cell_size=0.5,group_label_size=5)
p1
#展示monocle降维后的基因表达
plot_cells(cds, genes=c("TOP2A", "SFTPC", "EPCAM"),cell_size=0.5,group_label_size=5)


# 细胞进行聚类分组(聚类成1簇即可)
cds<-cluster_cells(cds,resolution=1e-5)
plot_cells(cds)
plot_cells(cds,color_cells_by="partition",
           group_cells_by="partition")


#将monocle3对象与我们的seurat的UMAP降维相结合
cds.embed <- cds@int_colData$reducedDims$UMAP  # 提取Monocle3中已计算的UMAP降维坐标
int.embed <- Embeddings(seu_obj, reduction = "umap")  # 提取Seurat对象中计算的UMAP坐标
int.embed <- int.embed[rownames(cds.embed),]  # 将Seurat和Monocle3的细胞顺序对齐
cds@int_colData$reducedDims$UMAP <- int.embed  # 将Seurat的UMAP坐标赋值给Monocle3的UMAP坐标


# cluster聚类
cds <- cluster_cells(cds, reduction_method = "UMAP", cluster_method = 'louvain')  # 使用Louvain算法在UMAP空间进行细胞聚类
cds <- learn_graph(cds)  # 构建Monocle3的细胞轨迹图
#函数中的learn_graph_control参数需按照实际情况自行调整，调越大分支越少,有几个参数都能调整分支，可以研究下
cds <- learn_graph(cds,
                     verbose=T,
                     learn_graph_control=list(minimal_branch_len=80#在图修剪过程中要保留的分支直径路径的最小长度。默认值是10。
                     ))


# saveRDS(cds, "monocle3.rds")  # 保存处理后的Monocle3对象为RDS文件

# 绘制Monocle3的轨迹图，根据细胞类型进行着色，不标注聚类组、不标注分支点和叶子节点
p = plot_cells(cds, color_cells_by = "celltype_epi", label_groups_by_cluster=FALSE,
               label_leaves=FALSE, label_branch_points=FALSE)  
p
ggsave("Monocle3_Epi_Cancer.pdf", p, width = 5, height = 4)  # 保存轨迹图为PDF文件

#轨迹树
plot_cells(cds, 
           color_cells_by = 'celltype_epi',
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           cell_size=0.5,group_label_size=4)

#自动生成起点
plot_cells(cds, 
           color_cells_by = "celltype_epi", 
           label_groups_by_cluster=FALSE,
           label_leaves=TRUE, 
           label_branch_points=TRUE,
           graph_label_size=4)


####二.order_cells选择起始点####
#我们直接运行order_cells， 手动选择起点，可以选择多个
cds <- order_cells(cds)#在交互界面中选择
#pseudotime拟时间图
plot_cells(cds, label_cell_groups = F, 
           color_cells_by = "pseudotime", 
           label_leaves = F, 
           label_branch_points = F, 
           graph_label_size = 4, 
           cell_size=0.5, 
           trajectory_graph_segment_size = 2)

#或者函数推断
get_earliest_principal_node <- function(cds, my_select="Cancer1"){
  cell_ids <- which(colData(cds)[, "celltype_epi"] == my_select)
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                              (which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}
#重新排序细胞
cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))
#生成新的pseudotime拟时间图
plot_cells(cds, label_cell_groups = F, 
           color_cells_by = "pseudotime", 
           label_leaves = F, 
           label_branch_points = F, 
           graph_label_size = 4, 
           cell_size=0.5, 
           trajectory_graph_segment_size = 2)

####三.下游基因分析####


#现在我们可以对细胞提取子集，并进行分支表达/伪时间分析
#首先识别在轨迹中不同路径上差异表达的基因---和monocle2差不多

#计算基因按照轨迹的变化
cds_gene <- graph_test(cds, 
                         neighbor_graph="principal_graph", cores=4)
#保存
write.csv(cds_gene, file = "cds_gene.csv")
#读取
cds_gene=read.csv("cds_gene.csv",header = T,row.names = 1)


# gene moducle分析
res_ids <- row.names(subset(cds_gene, q_value < 0.01))#显著性基因
gene_module_df <- find_gene_modules(cds[res_ids,], 
                                    resolution=c(10^seq(-6,-1)))#find_gene_modules函数是将这些显著基因聚类成细胞中共表达的moducle
write.csv(gene_module_df, file = "gene_module_df.csv")#保存moducle文件，可以查看具体的moducle中的基因

cell_group_df <- tibble::tibble(cell=row.names(colData(cds)), 
                                cell_group=colData(cds)$celltype_epi)#细胞信息

agg_mat <- aggregate_gene_expression(cds, 
                                     gene_module_df, 
                                     cell_group_df)#计算基因平均表达量
row.names(agg_mat) <- stringr::str_c("Module", row.names(agg_mat))
#moducle热图
pheatmap::pheatmap(agg_mat,
                   scale="column", clustering_method="ward.D2")


#gene随拟时变化(和monocle2类似)
genes_sig <- cds_gene %>% top_n(n=4, morans_I) %>%
  pull(gene_short_name) %>% as.character()
#显示celltype
plot_genes_in_pseudotime(cds[genes_sig,], color_cells_by="celltype_epi", 
                         min_expr=0.5, ncol = 2)
#显示拟时
plot_genes_in_pseudotime(cds[genes_sig,], color_cells_by="pseudotime", 
                         min_expr=0.5, ncol = 2)
#直接将基因表达用UMAP显示
plot_cells(cds, genes=genes_sig, show_trajectory_graph=FALSE,
           label_cell_groups=FALSE,  label_leaves=FALSE)

# 显示基因轨迹
library(viridis)
plot_cells(cds,
           genes=c("ATF3"),           
           label_cell_groups=F,
           show_trajectory_graph=T, 
           cell_size=1, trajectory_graph_color = "black", 
           label_branch_points = F, 
           label_roots = F, label_leaves = F)+
  scale_color_viridis(option="inferno")


# ####21.pseudobulks/伪bulk差异分析####
# setwd("pseudobulks/")
# load("../sce_dim20_reso0.2_zhushi.Rdata")#注意这里加载的是大类细胞
# Idents(sce) = "celltype"
# DimPlot(sce)#umap图
# sce_copy = sce #备份数据
# 
# table(sce$celltype)#细胞数量
# #把细胞名拆分list格式
# cell_list = split(colnames(sce),sce$celltype)
# 
# # 1.每个sce_cell_type不同分组之间差异分析
# pro = c("Immune cells")#提取celltype，这里改成自己想分析的细胞就行
# #提取Basal所有细胞
# cell_names <- unlist(lapply(pro, function(x) cell_list[[x]]))
# sce_Immune <- sce[, colnames(sce) %in% cell_names]
# 
# #重新走一遍标准流程
# sce_Immune<- CreateSeuratObject(counts = GetAssayData(sce_Immune, assay="RNA", layer ='counts'), 
#                                 meta.data = sce_Immune@meta.data, 
#                                 min.cells = 3, 
#                                 min.features = 200)  
# sce_Immune <- NormalizeData(sce_Immune)  
# sce_Immune = FindVariableFeatures(sce_Immune)
# sce_Immune = ScaleData(sce_Immune, 
#                        vars.to.regress = c("nFeature_RNA",
#                                            "pMT"))
# table(Idents(sce_Immune))
# # P32N P32T P33N P33T 
# # 2364 3632 1891 1844
# Idents(sce_Immune)=sce_Immune$celltype
# table(sce_Immune$celltype)
# 
# 
# 
# 
# ###pseudobulks
# bs = split(colnames(sce_Immune),sce_Immune$orig.ident)
# names(bs)
# ct = do.cal_list = phe[match(names(bs),phe$orig.ident),'group']
# exprSet = ct
# colnames(exprSet) = phe$orig.ident
# exprSet=exprSet[apply(exprSet,1, function(x) sum(x>1) > 1),]
# save(exprSet,group_list,file = paste0(pro,'input_for_deg.Rdata'))
# load(file = paste0(pro,'input_for_deg.Rdata'))
# 
# group_list = factor(group_list,levels = c("normal","tumor"))
# 
# dat=as.data.frame(t(exprSet))
# library(FactoMineR)
# library(factoextra) 
# dat.pca <- PCA(dat, graph = FALSE)
# pca_plot <- fviz_pca_ind(dat.pca,
#                          geom.ind = "point", # show points only (nbut not "text")
#                          col.ind = group_list, # color by groups
#                          addEllipses = F, # Concentration ellipses
#                          legend.title = "Groups"
# )
# pca_plot
# ggsave(paste0(pro,'pca.pdf'),height = 5,width = 7)




