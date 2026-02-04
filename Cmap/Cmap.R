
rm(list=ls())  #清空环境内变量
setwd('D:/') # 设置工作路径
options(stringsAsFactors = F)
degs <- read.csv("degs.csv",row.names = 1,header = T)
head(degs)[1:4,1:4]
#           logFC   AveExpr        t      P.Value
# CTSL   1.328398 10.114151 14.95486 1.120455e-25
# ARNTL2 1.126544  6.885511 12.53450 3.969902e-21
# NOP16  1.199536  7.485119 12.29963 1.137443e-20
# SRXN1  1.074733  8.582499 12.24155 1.476961e-20

up_150 <- rownames(tail(degs[order(degs$logFC),],150))
down_150 <- rownames(head(degs[order(degs$logFC),],150))
write.table(up_150,file = "up_150.txt",append = F,quote = T,sep = "",row.names = T,col.names = T)
write.table(down_150,file = "up_150.txt",append = F,quote = T,sep = "",row.names = T,col.names = T)


# 记住 要选择负值！！负值！！
library(data.table)
res <- fread("export.txt",,data.table = F)
head(res)
#   Rank Score Type            ID                            Name         Description
# 1   21 99.93   cp BRD-K91145395                      prostratin       PKC activator
# 2   22 99.93   cp BRD-K10098805                       rhapontin Apoptosis stimulant
# 3   23 99.93   cp BRD-K47983010                          BX-795       IKK inhibitor
# 4   45 99.89   cp BRD-K53972329                     ruxolitinib       JAK inhibitor
# 5   46 99.89   cp BRD-A15079084 phorbol-12-myristate-13-acetate       PKC activator
# 6   47 99.89   cp BRD-A52650764                         ingenol       PKC activator

# 首先对 res 按照 Score 列进行排序
res_sorted <- res[order(res$Score, decreasing = TRUE), ]
# 然后选择第2列、第5列和第6列，并取前50行
res_tail50 <- tail(res_sorted[, c(2, 5, 6)], 50)
write.csv(res_tail50,"res_tail50.scv")

# 也可以按照药物名称
matches <- grep("Endothelin|Phosphodiesterase|Prostacyclin|guanosine|calcium", res$Description)
M <- res[matches,]
write.csv(M,"matches.scv")


M <- M[,c("Name","Score","Description")]
# 移除现有的行名（如果有）
library(dplyr)
library(tibble)
rownames(M) <- NULL
mydata <- M[,-3]%>%
  column_to_rownames('Name')

library(circlize)
library(ComplexHeatmap)
library(pheatmap)
col_fun = colorRamp2(c(-0.67, -0.75, -0.83), c("#2978AB", "white", "#FF410DCC"))

Heatmap(as.matrix(t(mydata)), 
        col = col_fun, 
        rect_gp = gpar(col = "white", lwd = 2),
        name = "Score",
        show_row_dend = FALSE, 
        show_column_dend = FALSE,
        show_column_names = TRUE, 
        column_names_side  = 'top',
        column_names_rot= 75,
        row_names_gp = gpar(fontsize = 12, fontface="italic"),
        show_row_names = TRUE,
        row_names_side = 'left',
        na_col = "white", 
        cluster_rows =  F, 
        cluster_columns = T,border = 'black',
        heatmap_legend_param = list(grid_width = unit(0.5, "cm"),
                                    grid_height = unit(1.5, "cm")))
library(export)
graph2pdf(file=paste0('heatmap.pdf'),width = 12,height = 3.5)
dev.off()


input_raw <- res[res$Name%in%rownames(mydata),c(6,5)]  
input <- reshape2::dcast(input_raw, Description ~ Name)
# Description ~ Name：
# 这是一个公式，用于指定“宽格式”中的行和列：
# Description：指定将作为“宽格式”数据的行标识符的变量。
# Name：指定将作为“宽格式”数据的列名的变量。
# 这意味着dcast会将input数据框中具有相同Description的行聚合在一起，并为每个Name创建单独的列。
rownames(input) <- input$Description 
input <- input[, -1] 
input <- as.matrix(input)

input[!is.na(input)] <- "inhibitor"
input[is.na(input)] <- ""
input <- input[, order(colnames(input))]

pp <- as.data.frame(input)
pp <- data.frame(Name=colnames(pp),Type=1:50) #这里的Type数量要跟着colnames数量走
dd <- merge(input_raw,pp,by.x = 2,by.y=1)
# 这些参数指定了用于合并的键列。
# by.x = 2：表示使用 input 数据框的第2列作为合并的键。
# by.y = 1：表示使用 pp 数据框的第1列作为合并的键。
dd$Type[dd$Description%like%'inhibitor'] <- "Inhibitor"
dd$Type[dd$Description%like%'agonist'] <- "Agonist"
dd$Type[dd$Description%like%'channel blocker'] <- "Channel blocker"
dd$Type[dd$Description%like%'antagonist'] <- "Antagonist"
dd$Type[dd$Description%like%'Vitamin B'] <- "Vitamin B"
dd<- dd[order(dd$Type,decreasing = F),]
alter_fun = list(
  background = function(x, y, w, h) 
    grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = "skyblue", col = "grey")),
  # dots
  inhibitor = function(x, y, w, h) 
    grid.points(x, y, pch = 16, size = unit(0.8, "char"))
  
)
#ha_coldata <- colSums(apply(oncoprintinput, 2, function(x) x=="inhibitor") + 0) %>% as.numeric()
# 这里输入的事input，input中文字信息都改成了inhibitor，因此可以做计算
ha_rowdata <- rowSums(apply(input, 2, function(x) x=="inhibitor") + 0) %>% as.numeric() 
table(dd$Type)
# dd$Type <- factor(dd$Type,levels = c("Agonist","Analog","Channel blocker",
#                                 "Exchange inhibitor","Inhibitor"))
top_ha <- HeatmapAnnotation(Type = dd[,3], 
                            col = list(Type = c("Agonist" = "#FDBF6F",#1666A5
                                                "Antagonist" = "#33A02C",
                                                "Channel blocker" = "#1F78B4",#B5CEE0
                                                "Vitamin B" = "#6A3D9A",
                                                'Inhibitor'='#E31A1C')),#F7E897FF
                            show_legend = T,#是否要显示annotation legend
                            annotation_height = unit(30, "mm"),#临床annotation的高度
                            #annotation_legend_param = list(Type = list(title = "Type")),
                            annotation_name_side = "left",
                            annotation_name_rot = 90)
right_ha <- rowAnnotation(count = anno_barplot(ha_rowdata, axis = F, border = F, 
                                               gp = gpar(fill = "skyblue"),
                                               bar_width = 1, width = unit(2, "cm")),
                          annotation_name_side = "top",
                          annotation_name_rot = 0)

# 调整 input 中的列顺序与 dd 中的顺序一致
column_order <- intersect(dd$Name,colnames(input))
input <- input[,column_order]
#oncoprint 是一种通过热图的方式来可视化多个基因组变异事件。ComplexHeatmap 包提供了 oncoPrint() 函数来绘制这种类型的图。
oncoPrint(input, alter_fun = alter_fun, 
          show_column_names = TRUE, 
          column_names_side = "top",
          column_order = column_order, 
          top_annotation = top_ha,
          right_annotation = right_ha,
          show_pct = F, 
          show_heatmap_legend = F)
decorate_annotation("Type", {
  grid.text("Mechanism of Action", unit(1, "npc") + unit(3, "mm"), just = "left")})

graph2pdf(file=paste0('oncoPrint.pdf'),width = 12,height = 6)
dev.off()