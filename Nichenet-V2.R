setwd("")

devtools::install_github("saeyslab/nichenetr")
packageVersion('nichenetr')
# [1] ‘2.2.0’

library(nichenetr) 
library(Seurat)
library(SeuratObject)
library(tidyverse)

#human
# wget https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds
# wget https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds
# wget https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final.rds
#read
lr_network <- readRDS('./nichent-human-network/lr_network_human_21122021.rds')
ligand_target_matrix <- readRDS('./nichent-human-network/ligand_target_matrix_nsga2r_final.rds')# target genes in rows, ligands in columns
weighted_networks <- readRDS('./nichent-human-network/weighted_networks_nsga2r_final.rds')

lr_network <- lr_network %>% distinct(from, to)

#=========================================================================================
#3-加载单细胞数据
load("sce_niche.RData")
table(sce$orig.ident, sce$celltype)

sce = subset(sce, celltype=="", invert=T)
table(sce$orig.ident)

table(sce$group)
table(sce$group, sce$celltype)

receiver = ""
expressed_genes_receiver <- get_expressed_genes(receiver, sce, pct = 0.1)

#获取定义的receiver cell中表达基因中receprter基因
all_receptors <- unique(lr_network$to)  
expressed_receptors <- intersect(all_receptors, expressed_genes_receiver)
#将潜在配体定义为所有同源受体表达的配体。
potential_ligands <- lr_network %>% filter(to %in% expressed_receptors) %>% pull(from) %>% unique()
sender_celltypes <- c()
list_expressed_genes_sender <- sender_celltypes %>% unique() %>% lapply(get_expressed_genes, sce, 0.1)
expressed_genes_sender <- list_expressed_genes_sender %>% unlist() %>% unique()
#sender cell表达的配体
potential_ligands_focused <- intersect(potential_ligands, expressed_genes_sender) 

seurat_obj_receiver <- subset(sce, idents = receiver)
DE_table_receiver <-  FindMarkers(object = seurat_obj_receiver,
                                  ident.1 = "", 
                                  ident.2 = "",
                                  group.by = "group",
                                  min.pct = 0.1) %>% rownames_to_column("gene")

geneset_oi <- DE_table_receiver %>% filter(p_val_adj <= 0.05 & abs(avg_log2FC) >= 0.25) %>% pull(gene)
geneset_oi <- geneset_oi %>% .[. %in% rownames(ligand_target_matrix)]

background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)]

ligand_activities <- predict_ligand_activities(geneset = geneset_oi,
                                               background_expressed_genes = background_expressed_genes,
                                               ligand_target_matrix = ligand_target_matrix,
                                               potential_ligands = potential_ligands)
ligand_activities <- ligand_activities %>% arrange(-aupr_corrected) %>% mutate(rank = rank(desc(aupr_corrected)))

best_upstream_ligands <- ligand_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_ligand)

active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 200) %>%
  bind_rows() %>% drop_na()

ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 

ligand_activities_all <- ligand_activities 
best_upstream_ligands_all <- best_upstream_ligands

ligand_activities <- ligand_activities %>% filter(test_ligand %in% potential_ligands_focused)
best_upstream_ligands <- ligand_activities %>% top_n(30, aupr_corrected) %>% arrange(-aupr_corrected) %>%
  pull(test_ligand) %>% unique()

active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 200) %>%
  bind_rows() %>% drop_na()

ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 

DotPlot(subset(sce, celltype %in% sender_celltypes),
        features = rev(best_upstream_ligands), cols = "RdYlBu") + 
  coord_flip() +
  scale_y_discrete(position = "right")

celltype_order <- levels(Idents(sce)) 
DE_table_top_ligands <- lapply(
  celltype_order[celltype_order %in% sender_celltypes],
  get_lfc_celltype, 
  seurat_obj = sce,
  condition_colname = "",
  condition_oi = "",
  condition_reference = "",
  celltype_col = "",
  min.pct = 0, logfc.threshold = 0,
  features = best_upstream_ligands 
) 

DE_table_top_ligands <- DE_table_top_ligands %>%  reduce(., full_join) %>% column_to_rownames("gene") 
vis_ligand_lfc <- as.matrix(DE_table_top_ligands[rev(best_upstream_ligands), , drop = FALSE])

p_lfc <- make_threecolor_heatmap_ggplot(vis_ligand_lfc,
                                        "Prioritized ligands", "LFC in Sender",
                                        low_color = "midnightblue", mid_color = "white",
                                        mid = median(vis_ligand_lfc), high_color = "red",
                                        legend_title = "")

p_lfc
