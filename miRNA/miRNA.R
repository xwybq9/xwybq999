rm(list=ls())  #清空环境内变量
setwd("D:/")     #设置工作目录
library(RcisTarget)
library(RcisTarget.hg19.motifDBs.cisbpOnly.500bp)
# Select motif database to use (i.e. organism and distance around TSS)
data(hg19_500bpUpstream_motifRanking_cispbOnly)
motifRankings <- hg19_500bpUpstream_motifRanking_cispbOnly

motifRankings
## Rankings for RcisTarget.
##   Organism: human (hg19)
##   Number of genes: 22284 (22285 available in the full DB)
##   Number of MOTIF: 4687
## ** This database includes rankings up to 5050
## 
## Subset (4.6k cisbp motifs) of the Human database scoring motifs 500bp upstream the TSS (hg19-500bp-upstream-7species.mc9nr)
### Load your gene sets As example, the package includes an Hypoxia gene set:




#数据读取。gene.txt需要提前准备，为之前计算出的差异基因，不更改hypoxia。

txtFile <- paste(file.path(system.file("examples", package = "RcisTarget")), "hypoxiaGeneSet.txt",
                 sep = "/")
geneLists <- list(hypoxia = read.table("gene.txt", stringsAsFactors = FALSE)[, 1])

### Load databases Motif rankings: Select according to organism and distance
### around TSS (See the vignette for URLs to download) motifRankings <-
### importRankings('./cisTarget_databases/hg19-tss-centered-10kb-7species.mc9nr.feather')

# Motif - TF annotation:
data(motifAnnotations_hgnc_v9)  # human TFs (for motif collection 9)
motifAnnotation <- motifAnnotations_hgnc_v9
motifAnnotation
##                          motif     TF directAnnotation inferred_Orthology
##      1:         bergman__Abd-B  HOXA9            FALSE               TRUE
##      2:          bergman__Aef1   ZNF8            FALSE               TRUE
##      3:           bergman__Cf2 ZNF853            FALSE               TRUE
##      4:       bergman__EcR_usp  NR1H2            FALSE               TRUE
##      5:       bergman__EcR_usp  NR1H3            FALSE               TRUE
##     ---                                                                  
## 163188: yetfasco__YPR104C_2203  FOXN4            FALSE               TRUE
## 163189: yetfasco__YPR104C_2203  FOXR1            FALSE               TRUE
## 163190: yetfasco__YPR104C_2203  FOXR2            FALSE               TRUE
## 163191: yetfasco__YPR186C_1321 ZNF366            FALSE               TRUE
## 163192: yetfasco__YPR186C_1321 ZNF710            FALSE               TRUE
##         inferred_MotifSimil                       annotationSource
##      1:                TRUE inferredBy_MotifSimilarity_n_Orthology
##      2:               FALSE                   inferredBy_Orthology
##      3:               FALSE                   inferredBy_Orthology
##      4:               FALSE                   inferredBy_Orthology
##      5:               FALSE                   inferredBy_Orthology
##     ---                                                           
## 163188:               FALSE                   inferredBy_Orthology
## 163189:               FALSE                   inferredBy_Orthology
## 163190:               FALSE                   inferredBy_Orthology
## 163191:               FALSE                   inferredBy_Orthology
## 163192:               FALSE                   inferredBy_Orthology
##                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      description
##      1: gene is orthologous to ENSMUSG00000038227 in M. musculus (identity = 98%) which is annotated for similar motif cisbp__M1008 ('HOXA6[gene ID: "ENSG00000106006" species: "Homo sapiens" TF status: "inferred" TF family: "Homeodomain" DBDs: "Homeobox"]; HOXB9[gene ID: "ENSG00000170689" species: "Homo sapiens" TF status: "inferred" TF family: "Homeodomain" DBDs: "Homeobox"]; HOXC9[gene ID: "ENSG00000180806" species: "Homo sapiens" TF status: "inferred" TF family: "Homeodomain" DBDs: "Homeobox"]; Hoxa9[gene ID: "ENSMUSG00000038227" species: "Mus musculus" TF status: "direct" TF family: "Homeodomain" DBDs: "Homeobox"]; Hoxb9[gene ID: "ENSMUSG00000020875" species: "Mus musculus" TF status: "inferred" TF family: "Homeodomain" DBDs: "Homeobox"]; NP_032296.2[gene ID: "NP_032296.2" species: "Mus musculus" TF status: "inferred" TF family: "Homeodomain" DBDs: "Homeobox"]'; q-value = 0.0006)
##      2:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  motif is annotated for orthologous gene FBgn0005694 in D. melanogaster (identity = 21%)
##      3:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  motif is annotated for orthologous gene FBgn0000286 in D. melanogaster (identity = 15%)
##      4:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             gene is orthologous to FBgn0000546 in D. melanogaster (identity = 37%) which is directly annotated for motif
##      5:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             gene is orthologous to FBgn0000546 in D. melanogaster (identity = 40%) which is directly annotated for motif
##     ---                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         
## 163188:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   gene is orthologous to YPR104C in S. cerevisiae (identity = 20%) which is directly annotated for motif
## 163189:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   gene is orthologous to YPR104C in S. cerevisiae (identity = 20%) which is directly annotated for motif
## 163190:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   gene is orthologous to YPR104C in S. cerevisiae (identity = 20%) which is directly annotated for motif
## 163191:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        motif is annotated for orthologous gene YPR186C in S. cerevisiae (identity = 25%)
## 163192:                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        motif is annotated for orthologous gene YPR186C in S. cerevisiae (identity = 24%)


#优化工作流#
motifEnrichmentTable_wGenes <- cisTarget(geneLists, motifRankings, nesThreshold = 3.5,
                                         geneErnMethod = "aprox", nCores = 2)
## [1] 5050



#计算富集程度#
motifs_AUC <- calcAUC(geneLists, motifRankings, nCores = 1)
auc <- getAUC(motifs_AUC)["hypoxia", ]
hist(auc, main = "hypoxia", xlab = "AUC histogram", breaks = 100, col = "#ff000050",
     border = "darkred")
nes3 <- (3 * sd(auc)) + mean(auc)
abline(v = nes3, col = "red")




#重要motif的选择是基于标准化富集评分(NES)。根据基因集所有基序的AUC分布[(x-mean)/sd]计算每个基序的网元。通过给定阈值(默认为3.0)的 motif 被认为是重要的。
#此外，这一步还允许添加注释到 motif 的TF。
motifEnrichmentTable <- addMotifAnnotation(motifs_AUC, nesThreshold = 3, motifAnnot = motifAnnotations_hgnc_v9,
                                           highlightTFs = list(hypoxia = "CSF1R/ALDH1A3/PHGDH"))
class(motifEnrichmentTable)
## [1] "data.table" "data.frame"
dim(motifEnrichmentTable)
## [1] 17  8
head(motifEnrichmentTable[, -"TF_lowConf", with = FALSE])
##    geneSet        motif  NES    AUC highlightedTFs TFinDB
## 1: hypoxia cisbp__M6275 4.41 0.0966          HIF1A     **
## 2: hypoxia cisbp__M0062 3.57 0.0841          HIF1A       
## 3: hypoxia cisbp__M6279 3.56 0.0840          HIF1A       
## 4: hypoxia cisbp__M6212 3.49 0.0829          HIF1A       
## 5: hypoxia cisbp__M2332 3.48 0.0828          HIF1A       
## 6: hypoxia cisbp__M0387 3.41 0.0817          HIF1A       
##                   TF_highConf
## 1: HIF1A (directAnnotation). 
## 2:                           
## 3: HMGA1 (directAnnotation). 
## 4: EPAS1 (directAnnotation). 
## 5:                           
## 6:



#确定(基因集中的)哪些基因对每个重要基序的排序较高。rank图部分
motifEnrichmentTable_wGenes <- addSignificantGenes(motifEnrichmentTable, rankings = motifRankings,
                                                   geneSets = geneLists)
## [1] 5050
dim(motifEnrichmentTable_wGenes)
## [1] 17 11
geneSetName <- "hypoxia"
selectedMotifs <- c("cisbp__M4923", sample(motifEnrichmentTable$motif, 2))
par(mfrow = c(2, 2))
getSignificantGenes(geneLists[[geneSetName]], motifRankings, signifRankingNames = selectedMotifs,
                    plotCurve = TRUE, maxRank = 5000, genesFormat = "none", method = "aprox")
## [1] 5050




#结果输出。基序表格部分
motifEnrichmentTable_wGenes_wLogo <- addLogo(motifEnrichmentTable)

resultsSubset <- motifEnrichmentTable_wGenes_wLogo[1:10,]

library(DT)
datatable(resultsSubset[,-c("enrichedGenes", "TF_lowConf"), with=FALSE], 
          escape = FALSE, # To show the logo
          filter="top", options=list(pageLength=5))


#TF注释到已经富集的motif
anotatedTfs <- lapply(split(motifEnrichmentTable_wGenes$TF_highConf, motifEnrichmentTable$geneSet),
                      function(x) {
                        genes <- gsub(" \\(.*\\). ", "; ", x, fixed = FALSE)
                        genesSplit <- unique(unlist(strsplit(genes, "; ")))
                        return(genesSplit)
                      })

anotatedTfs$hypoxia
## [1] "HIF1A" "HMGA1" "EPAS1" "HES6"  "FOXP1" "FOXP2" "FOXP3" "FOXP4" "FOXG1"

#构建网络图
signifMotifNames <- motifEnrichmentTable$motif[1:3]

incidenceMatrix <- getSignificantGenes(geneLists$hypoxia, motifRankings, signifRankingNames = signifMotifNames,
                                       plotCurve = TRUE, maxRank = 5000, genesFormat = "incidMatrix", method = "aprox")$incidMatrix
## [1] 5050

library(reshape2)
edges <- melt(incidenceMatrix)
edges <- edges[which(edges[, 3] == 1), 1:2]
colnames(edges) <- c("from", "to")
library(igraph)
## The following objects are masked from 'package:stats':
## 
##     decompose, spectrum

## The following object is masked from 'package:base':
## 
##     union


mugh<- graph_from_incidence_matrix(incidenceMatrix, directed = F)
mugh


## IGRAPH c8e0192 UN-B 174 56 -- 
## + attr: type (v/l), name (v/c)
## + edges from c8e0192 (vertex names):
##  [1] cisbp__M6275--AK4      cisbp__M6275--BHLHE40  cisbp__M6275--BNIP3L  
##  [4] cisbp__M6275--C7orf68  cisbp__M6275--CADM1    cisbp__M6275--CAV1    
##  [7] cisbp__M6275--CITED2   cisbp__M6275--DDIT4    cisbp__M6275--DTNA    
## [10] cisbp__M6275--GADD45B  cisbp__M6275--INSIG2   cisbp__M6275--KDM3A   
## [13] cisbp__M6275--KDM4B    cisbp__M6275--MAFF     cisbp__M6275--MET     
## [16] cisbp__M6275--MXI1     cisbp__M6275--P4HA2    cisbp__M6275--PGK1    
## [19] cisbp__M6275--RBPJ     cisbp__M6275--RRAGD    cisbp__M6275--SERPINE1
## [22] cisbp__M6275--STC2     cisbp__M6275--VLDLR    cisbp__M6275--WSB1    
## + ... omitted several edges


V(mugh)[c(1:3)]$color  = 'red'
V(mugh)[c(3:6)]$color ='#228B22'

E(mugh)[grep("cisbp__M4923",as_ids(E(mugh)))]$color <- "red"
E(mugh)[grep("cisbp__M2231",as_ids(E(mugh)))]$color <- "blue"
E(mugh)[grep("cisbp__M1997",as_ids(E(mugh)))]$color <- "#228B22"
E(mugh)[grep("cisbp__M0543",as_ids(E(mugh)))]$color <- "yellow"
E(mugh)[grep("cisbp__M1889",as_ids(E(mugh)))]$color <- "pink"
layouts <- grep("^layout_", ls("package:igraph"), value=TRUE)[-1] 
# Remove layouts that do not apply to our graph.
layouts <- layouts[!grepl("bipartite|merge|norm|sugiyama|tree", layouts)]

length(layouts)


## [1] 15


par(mfrow=c(3,5), mar=c(1,1,1,1))
for (layout in layouts) {
  print(layout)
  l <- do.call(layout, list(mugh)) 
  plot(mugh, edge.arrow.mode=1, layout=l, main=layout) }



library(visNetwork)
motifs <- unique(as.character(edges[,1]))
genes <- unique(as.character(edges[,2]))
nodes <- data.frame(id=c(motifs, genes),   
                    label=c(motifs, genes),    
                    title=c(motifs, genes), # tooltip 
                    shape=c(rep("diamond", length(motifs)), rep("elypse", length(genes))),
                    color=c(rep("purple", length(motifs)), rep("skyblue", length(genes))))
visNetwork(nodes, edges) %>% visOptions(highlightNearest = TRUE, 
                                        nodesIdSelection = TRUE)



