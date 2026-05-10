packageVersion("CellChat")
library(CellChat)
library(Seurat)
library(SeuratObject)
setwd("")
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor
sceV5<-readRDS("")
HD <- subset(sceV5,Sample2=='P')
DefaultAssay(HD) <- 'RNA'
HD_input <- GetAssayData(HD, layer = 'data')
HD_meta <- HD@meta.data[,c("Sample2","CellMin3")]
colnames(HD_meta) <-  c("group","labels")
#保证meta的行名和input matrix的列名是一致的
identical(colnames(HD_input),rownames(HD_meta)) 
# [1] TRUE

#creat cellchat obj
HD.cellchat <- createCellChat(object = HD_input, meta = HD_meta, group.by = "labels")
# cellchat = createCellChat(HD, assay = 'SCT',group.by = 'cell_type')

#Add cell information
# A = createCellChat(object = HD_input)
# cellchat <- addMeta(A, meta = HD_meta)
# cellchat <- setIdent(cellchat, ident.use = "labels") # set "labels" as default cell identity
levels(HD.cellchat@idents) # show factor levels of the cell labels
groupSize <- as.numeric(table(HD.cellchat@idents)) # number of cells in each cell group

#===============================================================================
#设置 ligand-receptor interaction 数据库
#在使用CellChat推断细胞之间的通讯之前，需要设置配体-受体相互作用数据库，并识别过表达的配体或受体。
#CellChatDB数据库整理有人和鼠的数据
#CellChatDB v2包含约3300个经过验证的分子相互作用，包括约40%的分泌自分泌/旁分泌信号相互作用，约17%的细胞外基质(ECM)受体相互作用，约13%的细胞-细胞接触相互作用和约30%的非蛋白信号。
#相比于·之前的版本，CellChatDB v2包含有更多的受配体数据
#cellchat的CellChatDB数据库也支持用户自行修改

#我们示例数据是人的，这里我们选择人的数据库
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
# showDatabaseCategory(CellChatDB)

# use a subset of CellChatDB for cell-cell communication analysis
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling

# cellchat obj中设置使用的数据库
HD.cellchat@DB <- CellChatDB

#===============================================================================
#预处理细胞-细胞通讯分析的表达数据
#为了推断细胞状态特异性的通信，CellChat在一个细胞组中识别过表达的配体或受体，然后在配体或受体过表达时识别过表达的配体-受体相互作用。
#subsetData可以选择expression data of signaling genes in CellChatDB.use，
#比如选择"Cell-Cell Contact"等。但是需要注意的是，即使你使用全部的数据库，这一步也是需要跑的
HD.cellchat <- subsetData(HD.cellchat) 
future::plan("multisession", workers = 10) # 并行计算
options(future.globals.maxSize = 100000 * 1024^7)

HD.cellchat <- identifyOverExpressedGenes(HD.cellchat)
HD.cellchat <- identifyOverExpressedInteractions(HD.cellchat)
#默认情况下，cellchat使用object@data.signaling进行网络推断
#但是他也提供了projectData函数，将基因投射到PPI，两者各有优势，原作者说PPI并不会带来假通讯
#或者说很低。具体选取哪种方式，可以做个对比，我们这里使用默认的
# cellchat <- projectData(cellchat, PPI.human)

#===============================================================================
#推断细胞通讯网络
#推断的配体-受体对的数量显然取决于计算每个细胞组平均基因表达的方法。默认情况下，CellChat使用一种称为“trimean”的统计稳健均值方法，该方法产生的交互比其他方法少。然而，我们发现CellChat在预测更强的相互作用方面表现良好，这对于缩小相互作用范围以进行进一步的实验验证非常有帮助。
#上面翻译的这段话什么意思呢，就是说要推断网络，首先要计算celltype的平均基因能表达，而且computeCommunProb推断的时候会设置平均值cut，那么每种方法的cut是不一样的
#cellchat提供了多个方法，默认是一种叫做triMean的方法。这种方法呢产生的interaction会少一点，但是都是interaction较强的
#那么，假设你的推断中没有出现你生物学意义观测的interaction，可以选择换一种方法。例如truncatedMean，选择较低的cut值
HD.cellchat <- computeCommunProb(HD.cellchat, type = "triMean")
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2023-12-29 16:33:46]"
# |==========================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2023-12-29 16:36:20]"


#如果在某些细胞组中只有少数细胞，用户可以过滤掉细胞间通信。默认情况下，每个细胞组中进行细胞间通信所需的最小细胞数为10
#这个过滤是有意义的，毕竟如果只有少出几颗细胞，那么结果太具有偶然性了
HD.cellchat <- filterCommunication(HD.cellchat, min.cells = 10)
# table(HD$cell_type)

#在信号通路水平推断细胞间的通讯
#CellChat通过汇总与每个信号通路相关的所有配体-受体相互作用的通信概率来计算信号通路水平上的通信概率。
#NB: The inferred intercellular communication network of each ligand-receptor pair and each signaling pathway is stored in the slot ‘net’ and ‘netP’, respectively.
HD.cellchat <- computeCommunProbPathway(HD.cellchat)

#互作网络整合,可以设置soure和target，我们这里默认了，就是全部的
HD.cellchat <- aggregateNet(HD.cellchat)

#至此，整个推断就结束了，过程很简单，比比较快

#===============================================================================
#数据提取，subsetCommunication函数
df.net <- subsetCommunication(HD.cellchat) #这里返回的是所有细胞类型受配体数据，基本上所有的信息
#那么也可以设置soure/target来获取特定的互作，但是没啥必要，只要有全部的，subset数据就可以了
saveRDS(HD.cellchat,"P_CellMin3.cellchat.rds")

stim.object<-readRDS("P_CellMin3.cellchat.rds")

#===============================================================================
#                             三、基本可视化
#===============================================================================
#===============================================================================
#可视化1---所有celltype互作数目-------------------------------------------------
#figure1
#circle展示互作数目
groupSize <- as.numeric(table(HD.cellchat@idents)) 
pdf("1.P_cellchat_互作数目.pdf", width = 5, height = 5)
netVisual_circle(HD.cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()

pdf("1.P_cellchat_互作强度.pdf", width = 5, height = 5)
netVisual_circle(HD.cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()

#figure3
#贝克图，展示每一个celltype作为source与其他celltype的互作
#指定顺序和指定颜色

celltype_order <- c("B","CD4T","CD8T","Macrophage","Monocyte","cDC","Neutrophil","NK","Plasma",
"Endothelial","Neoplastic","Epithelial","CAF","PVL")
length(celltype_order)
color.use <- c("#A6D176","#B29BC9","#2D78AB","#D5A9CD","#AAC5CF","#A75A36","#7071A6",
"#C5539F","#b72230","#f47c42","#febe6f","#ECA2B3","#957E9F","#608CC8")
names(color.use)<-celltype_order
length(color.use)
mat <- as.data.frame(HD.cellchat@net$weight)
mat <- mat[celltype_order,]#行排序
mat <- mat[,celltype_order] %>% as.matrix()

pdf("2.P_cellchat_互作强度_分细胞.pdf", width = 28, height = 8.5)
par(mfrow = c(2,7), xpd=TRUE,mar = c(1, 1, 1, 1))
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, 
                   weight.scale = T, arrow.size=0.05,
                   arrow.width=1, edge.weight.max = max(mat), 
                   title.name = rownames(mat)[i],
                   color.use = color.use)
}
dev.off()

#使用散点图在二维空间中可视化占优势的发送者(sourece)和接收器(target)。
#figure13
HD.cellchat <- netAnalysis_computeCentrality(HD.cellchat, slot.name = "netP")
gg1 <- netAnalysis_signalingRole_scatter(HD.cellchat)#所有通路
ggsave("3.P_cellchat_每个细胞的配受体强度.pdf", width = 4.6, height = 4)

######################################################################
library(CellChat)
packageVersion("CellChat")
library(Seurat)
library(SeuratObject)
setwd("")
stim.object<-readRDS("P_CellMin3.cellchat.rds")
stim.object <- netAnalysis_computeCentrality(stim.object, slot.name = "netP")
#pathways_to_show <- c("APP", "CCL", "CXCL", "CD96", "CD99",
#"CLEC","COLLAGEN","GALECTIN","TIGIT","ICAM","IL16","ITGB2","JAM","LAMININ",
#"MIF","MK","NOTCH","TGFb","TNF","FN1","VEGF","EGF","PDGF")  # 替换为你想展示的通路名称
pathways_to_show<-object.list[[i]]@netP$pathways
ht1 <- netAnalysis_signalingRole_heatmap(stim.object, signaling = pathways_to_show, pattern = "outgoing",width=8,height = 10)
ht2 <- netAnalysis_signalingRole_heatmap(stim.object, signaling = pathways_to_show, pattern = "incoming",width=8,height = 10)
#ht1 + ht2

pdf("4.P_cellchat_信号通路的互作强度_outgoing.pdf", width = 5, height = 6)
ht1
dev.off()

pdf("4.P_cellchat_信号通路的互作强度_incoming.pdf", width = 5, height = 6)
ht2
dev.off()


pathways.show <- c('CXCL')

pdf("5.P_cellchat_CXCL_弦图.pdf", width = 5, height = 4)
par(mfrow=c(1,1))
netVisual_heatmap(stim.object,
signaling=pathways.show,
color.heatmap=c("white", "#b2182b"))
dev.off()

pdf("6.P_cellchat_CXCL_热图.pdf", width = 5, height = 6)
netAnalysis_contribution(stim.object,signaling=pathways.show) #配受体对贡献条形图
dev.off()

pdf("7.P_cellchat_CXCL_配受体的贡献度.pdf", width = 5, height = 3)
plotGeneExpression(stim.object,signaling=pathways.show,type='violin')#小提琴图
dev.off()

object.list <- list(HD = HD.cellchat, MDA = MDA.cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

gg1 <- compareInteractions(stim.object, show.legend = F)
gg2 <- compareInteractions(stim.object, show.legend = F, measure = "weight")
pdf("5.P_cellchat_细胞通讯数量.pdf", width = 10, height = 5)
gg1 + gg2
dev.off()
