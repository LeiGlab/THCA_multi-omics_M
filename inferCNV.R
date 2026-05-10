rm(list = ls())
options("repos"= c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(BioC_mirror="http://mirrors.tuna.tsinghua.edu.cn/bioconductor/")
library(Seurat)##version 4.0.5
library(dplyr)
library(future)
library(future.apply)
library(DoubletFinder)
library(future)
plan("multiprocess", workers = 8)
options(future.globals.maxSize = 100000 * 1024^7)
#BiocManager::install("infercnv")
setwd("")
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor
scRNA_harmony<-readRDS("THCA_BM_Harmony.rds")
library(infercnv)###如果安装存在问题请参考https://www.jianshu.com/p/cf15feeb4870

scRNA_harmony@meta.data[1:5,]
table(scRNA_harmony@meta.data$CellMin1)
table(scRNA_harmony@meta.data$Sample2)

scRNA_harmony<-subset(scRNA_harmony,subset=CellMin1 %in% c("B","Epithelial"))

table(scRNA_harmony@meta.data$CellMin3)
table(scRNA_harmony@meta.data$Sample2)
table(scRNA_harmony@meta.data$CellMin1)
scRNA_harmony@meta.data$ID<-rownames(scRNA_harmony@meta.data)

scRNA_harmony<-subset(scRNA_harmony,ID %in% setdiff(scRNA_harmony@meta.data$ID, rownames(subset(scRNA_harmony@meta.data,CellMin1 %in% c("Epithelial") & Sample2 %in% c("BoneM","BrainM","LM")))))
table(scRNA_harmony@meta.data$CellMin1,scRNA_harmony@meta.data$Sample2)
table(scRNA_harmony@meta.data$CellMin1)

matrix<-as.matrix(scRNA_harmony@assays$RNA@counts)
table(scRNA_harmony@meta.data$CellMin1)

ann<-as.data.frame(ifelse(scRNA_harmony@meta.data[,"CellMin1"]=="Epithelial","maglignant_Epithelial",
                          ifelse(scRNA_harmony@meta.data[,"CellMin1"]=="B","B","")),
                   row.names=rownames(scRNA_harmony@meta.data))

ann<-as.matrix(ann)
colnames(ann)<-"cell_type"
saveRDS(ann,file="ann.rds")
gene.order<-read.table(file="gene_position_updated_hg19.txt",header = F,sep = "\t")
rownames(gene.order)<-gene.order$V1
gene.order<-gene.order[,-1]

inferobj<-CreateInfercnvObject(raw_counts_matrix=matrix,
                               annotations_file=ann,
                               gene_order_file=gene.order,
							   #scipen = 100,
                               ref_group_names=c("B"))
						  
infercnv_obj = infercnv::run(inferobj,
							 cutoff=0.1,
							 out_dir="",
							 cluster_by_groups=FALSE,
							 denoise=T,
							 HMM=TRUE,
							 HMM_type='i6',
							 tumor_subcluster_partition_method="random_trees",
							 analysis_mode='subclusters')					  

######################################################################################################
# #命令行运行
cd 
sed -n '/all_observations/p' <  ./17_HMM_predHMMi6.rand_trees.hmm_mode-subclusters.cell_groupings > ../uphyloplot2/Inputs/P.cell_groupings

cd ../uphyloplot2
python uphyloplot2.py

