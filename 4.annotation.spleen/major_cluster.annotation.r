setwd("./4.annotation.spleen/")
library(dplyr)
library(Seurat)
library(stringr)
library(cowplot)
library(viridis)
library(scater)
library(ExperimentHub)
library(AnnotationHub)
library(AnnotationDbi)
library(celldex)
library(reshape2)
library(ggsci)
library(ggplot2)
library(ggpubr)
library(openxlsx)
library(tidyr)
library(RColorBrewer)
library(pheatmap)
source('../Rscript/stat.r')

dtVar <- Sys.Date() 
dtVar <- as.Date(dtVar, tz="UTC")

dir.create(str_c('Results_',dtVar))
dir.create(str_c('Results_',dtVar,'/enrichment/'))
dir.create(str_c('Results_',dtVar,'/heatmap/'))
workpath <- "../3.combination/OriginalComb.mm10_HER2_CAR_only.spleen/"
file_name = 'OriginalComb.mm10_HER2_CAR_only.spleen'
rdsfile <- str_c(workpath,"/",file_name,"_t-SNE_30PCA_0.6Resolution/",file_name,"_t-SNE_30PCA_0.6Resolution.rds")
print(file.exists(rdsfile))

immune.combined <- readRDS(rdsfile)
DefaultAssay(immune.combined) <- "RNA"
sample_list <- c('Spleen_E_LNP_mEry','Spleen_CAR_LNP','Spleen_CAR_LNP_mEry')
immune.combined$sample_label <- factor(immune.combined$sample_label, levels=sample_list)
p1 <- DimPlot(immune.combined, reduction = "tsne", label = TRUE, label.size = 4) + NoLegend()
Idents(immune.combined) = 'sample_label'
Idents(immune.combined) = factor(Idents(immune.combined), levels = c('Spleen_E_LNP_mEry','Spleen_CAR_LNP','Spleen_CAR_LNP_mEry'))
p1 <- DimPlot(immune.combined, reduction = "tsne", label = FALSE, pt.size = 0.01) + 
      ggplot2::scale_color_manual(values = c("#999999","#FFBE7A","#8ECFC9","#FE7C6D")) + 
      theme_bw() + ggplot2::theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())
ggsave(str_c('Results_',dtVar, '/Total.DimPlot_samples.',dtVar,'.pdf'), p1, width=5, height=3)

p1_car = VlnPlot(immune.combined, features = c("HER2-CAR"), split.by='sample_label')
p2_car = FeaturePlot(immune.combined, features = c("HER2-CAR"), split.by='sample_label')
p2_ptprc = FeaturePlot(immune.combined, features = c("Ptprc"), split.by='sample_label')
ggsave(str_c('Results_',dtVar, '/HER2_CAR.vlnplot.',dtVar,'.pdf'), p1_car, width=5, height=4)
ggsave(str_c('Results_',dtVar, '/HER2_CAR.featureplot.',dtVar,'.pdf'), p2_car, width=10, height=3)
ggsave(str_c('Results_',dtVar, '/Ptprc.featureplot.',dtVar,'.pdf'), p2_ptprc, width=10, height=3)
p2_car = FeaturePlot(immune.combined, features = c("HER2-CAR"))
p2_ptprc = FeaturePlot(immune.combined, features = c("Ptprc"))
ggsave(str_c('Results_',dtVar, '/Ptprc.featureplot.',dtVar,'.pdf'), plot_grid(p2_car, p2_ptprc), width=7, height=3)

Idents(immune.combined) <- "seurat_clusters"
p1 <- DimPlot(immune.combined, reduction = "tsne", label = TRUE, pt.size = 0.01) + 
      theme_bw() + ggplot2::theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())
ggsave(str_c('Results_',dtVar, '/Total.DimPlot_clusters.',dtVar,'.pdf'), p1, width=5.3, height=4.3)

# ## conserved markers
# cluster_i.markers_all = c()
# for (i in names(table(immune.combined$seurat_clusters))) {
#       cluster_i.markers <- FindConservedMarkers(immune.combined, ident.1 = i, grouping.var = "sample_label", verbose = FALSE)
#       cols = colnames(cluster_i.markers)[grep('pct.1', colnames(cluster_i.markers))][1]
#       cols_2 = colnames(cluster_i.markers)[grep('avg_log2FC', colnames(cluster_i.markers))][1]
#       cluster_i.markers <- cluster_i.markers[order(cluster_i.markers[, cols], cluster_i.markers [, cols_2], decreasing=TRUE), ] # 
#       write.xlsx(cluster_i.markers, str_c('total_c',i,'.xlsx'),rowNames=TRUE)
#       cluster_i.markers$cluster = i
#       cluster_i.markers_all <- c(cluster_i.markers_all, rownames(head(cluster_i.markers, 10)))
# }
# p1 <- DotPlot(immune.combined, features = unique((cluster_i.markers_all)), dot.scale = 3, col.min=-1, cols=c('white','red','red4')) + RotatedAxis() +theme_bw()+theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5))
# ggsave(str_c('Results_',dtVar, '/immune.combined.DotPlot_clusters.',dtVar,'.topmarkers.pdf'), p1, width=20, height=4)

## cell types annotation
my.cols <- colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(100)
marker <- c('Ptprc','Cd19','Cd79a','Cd3e','Cd4','Cd8a','Ncr1','Nkg7','Klrb1c','Ccr2','Ly6g','Ccl2','Fcgr3','Cxcr2','Arg2','Il1b','Cd14','Lyz2','Csf1r','Siglec1','Cd209b','Cd209a','Marco','Adgre1','Spic','Mrc1','Sirpa','Cd86',
            'Itgax','Siglech',
            'Cx3cr1', 'C1qb', 'Fcer1g','Clec4a', 'Sirpa', 'Siglech', 'Bst2', 'Ly6d', 'Cd274', 'Fscn1', 'Cacnb3', 'Cd40', 'Tmem123','Ccr2', 'Csf1r', 'S100a4','Cd68, Mrc1',
            'Cst3', 'Bst2', 'Runx2', 'Irf8',
            'Klk1','Bst2','Clec9a','Xcr1','Fscn1','Cst3','Sdc1','Prdm1','Xbp1','Tnfrsf17','Mki67','Top2a','Kit','Gata1','Klf1','Epor','Tfrc','Hba-a1','Hbb-bt','HER2-CAR')
p1 <- DotPlot(immune.combined, features = unique(c(marker)), dot.scale = 3, cols=c('white','red','red4')) + RotatedAxis() + # col.min=-0.5, 
      theme_bw() + theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5))
Idents(immune.combined) <- factor(Idents(immune.combined), 
                              levels=c("0","4","13","18","3","8","2","5","10","1","6","11","16","19","15","14","21","22","7","9","23","17","20","12"))
p1 <- DotPlot(immune.combined, features = unique(c(marker)), dot.scale = 3, cols=c('white','red','red4')) + RotatedAxis() + # col.min=-0.5, 
      theme_bw() + theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5))
ggsave(str_c('Results_',dtVar, '/Total.DotPlot_clusters.',dtVar,'.pdf'), p1, width=10, height=4.5)
p1 <- DotPlot(immune.combined, features = unique(c(marker)), dot.scale = 3, col.min=0, cols=c('white','red','red4')) + RotatedAxis() +
      theme_bw() + theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5))+
      scale_color_gradientn(colors = my.cols )
ggsave(str_c('Results_',dtVar, '/Total.DotPlot_clusters.',dtVar,'.2.pdf'), p1, width=10, height=4.5)

# table(immune.combined$seurat_clusters)
table(immune.combined$seurat_clusters)
immune.combined$celltype = dplyr::case_when(
  immune.combined$seurat_clusters %in% c("0","4","13","18","3","8") ~ "B cell",
  immune.combined$seurat_clusters %in% c("2","5","10") ~ "CD4 T cell",
  immune.combined$seurat_clusters %in% c("1","6","11") ~ "CD8 T cell",
  immune.combined$seurat_clusters %in% c("16") ~ "NK cell",
  immune.combined$seurat_clusters %in% c("19","15") ~ "Neutrophil",
  immune.combined$seurat_clusters %in% c("21","14") ~ "MacroMono",
  immune.combined$seurat_clusters %in% c("22","7","9") ~ "DC",
  immune.combined$seurat_clusters %in% c("17") ~ "Proliferation cell",
  immune.combined$seurat_clusters %in% c("23") ~ "Plasma cell",
  immune.combined$seurat_clusters %in% c("20") ~ "Progenitor cell",
  immune.combined$seurat_clusters %in% c("12") ~ "Erythroid progenitor cell")
table(immune.combined$celltype)

marjor_cluster <- c('B cell','CD4 T cell','CD8 T cell','NK cell', 'Neutrophil','MacroMono','DC','Plasma cell','Proliferation cell','Progenitor cell', 'Erythroid progenitor cell')
immune.combined$celltype <- factor(immune.combined$celltype, levels = marjor_cluster)

Idents(immune.combined) = 'celltype'
celltype_colors <- c('#7E6148E5', '#B09C85E5', pal_nejm(alpha = 0.2)(8)[2:8], 'grey', pal_npg(alpha=0.2)(1))
p1 <- DimPlot(immune.combined, reduction = "tsne", label = TRUE, label.size = 4, repel=TRUE, cols=celltype_colors)+
            theme_bw() + theme(legend.position="bottom")+ 
            ggplot2::theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())
ggsave(str_c('Results_',dtVar, '/Total.Anno1_SeuratClusters.',dtVar,'.pdf'), p1, width=4.5, height=5.5)
p1 <- DimPlot(immune.combined, reduction = "tsne", label = FALSE, label.size = 4, repel=FALSE, cols=celltype_colors)+
            theme_bw() + theme(legend.position="none", axis.text=element_blank())+ NoLegend()+ylab('')+xlab('')+ 
            ggplot2::theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())
ggsave(str_c('Results_',dtVar, '/Total.Anno1_SeuratClusters.',dtVar,'.no.pdf'), p1, width=3, height=3)
p1 <- DotPlot(immune.combined, features = unique(c(marker)), dot.scale = 3, col.min=-0.5, cols=c('white','red','red4')) + RotatedAxis() +
      theme_bw()+theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5)) + ylab('Cell type')
ggsave(str_c('Results_',dtVar, '/Total.DotPlot_celltype.',dtVar,'.pdf'), p1, width=10, height=4)

### Calculating Cell numbers and ratio
Idents(immune.combined) = 'celltype'
rds = immune.combined
rds2 = immune.combined
rds$celltype = factor(as.character(rds$celltype))
rds2$celltype = factor(as.character(rds2$celltype))
colors = celltype_colors
sample_labels = c('Spleen_E_LNP_mEry','Spleen_CAR_LNP','Spleen_CAR_LNP_mEry')
sample_groups = sample_labels
celltypes = c('B cell','CD4 T cell','CD8 T cell','NK cell', 'Neutrophil','MacroMono','DC','Plasma cell','Proliferation cell','Progenitor cell', 'Erythroid progenitor cell')
group_colors = c('#989898', '#2C56A7', '#C82627')
name = str_c('Results_',dtVar, '/Total.', dtVar)
cellnumber_summary(rds, rds2, sample_labels, sample_labels, celltypes, colors, group_colors, name)
df2 = read.table(str_c(name, 'cells_statistics.log'), sep='\t', head=TRUE)
df2$cl = rownames(df2)
df2_melt = melt(df2[, c('cl', colnames(df2)[grep('CellRatio_in_Samples', colnames(df2))])])
df2_melt$variable = factor(gsub('CellRatio_in_SamplesSpleen_', '', df2_melt$variable), levels=c('E_LNP_mEry','CAR_LNP','CAR_LNP_mEry'))
df2_melt$cl = factor(df2_melt$cl, levels=c('B cell','CD4 T cell','CD8 T cell','NK cell', 'Neutrophil','MacroMono','DC','Plasma cell','Proliferation cell','Progenitor cell', 'Erythroid progenitor cell'))
p1 <- ggplot(data=df2_melt, aes(x=variable, y=value*100, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#989898', '#2C56A7', '#C82627')) + 
      theme_classic()+
      theme(axis.text.x=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Proportion in total cells (%)') + facet_grid(.~cl) 
ggsave(str_c('Results_',dtVar, '/Total.proportion.',dtVar,'.pdf'), p1, width=9, height=3)

### Roe and Proportion
df = as.data.frame(table(immune.combined@meta.data[, c("celltype","sample_label")]))
df$sample_label = factor(gsub("Spleen_","", as.character(df$sample_label)))
df_wide_total <- df %>%
      pivot_wider(
      names_from = sample_label,
      values_from = Freq
      ) %>%
      arrange(celltype)
total_cell = as.data.frame(df_wide_total); rownames(total_cell) = total_cell$celltype
total_cell = total_cell[, 2:4]
total_cells = apply(total_cell, 2, sum); total = sum(total_cells)
total_clusters = apply(total_cell, 1, sum)
sample_groups_new = colnames(total_cell)
chisq_total_result2 = calculate_roe(total_clusters, total_cell, total_cells, total, sample_groups_new)
labels = c('g1_g2','g1_g3','g2_g3')

chisq_total_result2_sym = add_symnum_label(chisq_total_result2, labels)
colnames(chisq_total_result2_sym) = gsub('CellNum','real_vs_expected',colnames(chisq_total_result2_sym))

total_cells = apply(total_cell,2,sum)
chisq_total_result2_melt = melt(chisq_total_result2[,c('cl', colnames(chisq_total_result2)[2:4])])
chisq_total_result2_melt$variable = factor(chisq_total_result2_melt$variable, levels=c('E_LNP_mEry','CAR_LNP','CAR_LNP_mEry'))
chisq_total_result2_melt$cl = factor(chisq_total_result2_melt$cl, levels=c("B cell","CD4 T cell", "CD8 T cell", "NK cell","MacroMono","Neutrophil","DC","Proliferation cell","Plasma cell","Progenitor cell","Erythroid progenitor cell"))
p1 <- ggplot(data=chisq_total_result2_melt, aes(x=variable, y=value, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#A9B8C6', '#0E5F98FF', 'red4')) + 
      theme_classic()+geom_hline(yintercept=1, linetype='dashed', col = 'red')+
      theme(axis.text.x=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Roe (in total splenic cells)') + facet_grid(.~cl)
ggsave(str_c('Results_',dtVar, '/Total.Roe.',dtVar,'.pdf'), p1, width=11, height=3)
write.xlsx(list('Proportion in total'=total_cell, 
                'Roe in total'=chisq_total_result2_sym), str_c('Results_',dtVar, '/Total.Roe_intotal.',dtVar,'.xlsx'), rowNames=TRUE)
saveRDS(immune.combined, file = str_c(workpath,"/",file_name,"_t-SNE_30PCA_0.6Resolution/",file_name,"_t-SNE_30PCA_0.6Resolution.AnnoManual.rds"))



#### enrichment
library(dplyr)
library(Seurat)
library(stringr)
library(cowplot)
library(viridis)
library(ggpubr)
library(scater)
library(celldex)
library(reshape2)
library(ggsci)
library(clusterProfiler)
library(GOplot)
library (Hmisc) 
library(org.Mm.eg.db)
library(rlist)
immune.combined = readRDS(str_c(workpath,"/",file_name,"_t-SNE_30PCA_0.6Resolution/",file_name,"_t-SNE_30PCA_0.6Resolution.AnnoManual.rds"))
DefaultAssay(immune.combined) <- "RNA"
Idents(immune.combined) = 'celltype'

for(cl in c('CD4 T cell','CD8 T cell','NK cell','Neutrophil','MacroMono','DC')){
      pbmc_tmp <- subset(immune.combined, idents=c(cl))#))
      DefaultAssay(pbmc_tmp) <- "RNA"
      Idents(pbmc_tmp) = 'sample_label'
   
      markers_all <- FindMarkers(pbmc_tmp, ident.1 = str_c('Spleen_CAR_LNP_mEry'), ident.2 = NULL, verbose = FALSE, only.pos = FALSE)#
      markers_all$sig = ''; markers_all[which(markers_all$p_val<0.05), 'sig'] = 'Spleen_CAR_LNP_mEry vs others'
      write.xlsx(list(markers_all), str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.vs.others.genes.xlsx'), rowNames=TRUE)
      
      pos_markers <- markers_all[(markers_all$avg_log2FC>0.25)&(markers_all$p_val<0.05),]
      trans.markers <- bitr(rownames(pos_markers), fromType="SYMBOL",toType="ENTREZID", OrgDb='org.Mm.eg.db')
      ego <- enrichGO(gene= trans.markers$ENTREZID,OrgDb = org.Mm.eg.db,ont= "ALL",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 1,readable= TRUE)
      tmp = ego@result
      colnames(tmp) <- c('category','ID','term','GeneRatio','BgRatio','pvalue','adj_pval','qvalue','genes','count')
      tmp$genes <- gsub('/', ',', tmp$genes)
      write.xlsx(tmp, str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.positive_genes.xlsx'))
      
      pos_markers$ID <- rownames(pos_markers)
      colnames(pos_markers)[2] <- 'logFC'
      pos_circ = circle_dat(tmp, pos_markers)
      pos_circ$genes = capitalize (tolower (pos_circ$genes)) 
      pos_p1 <- dotplot(ego, x = "GeneRatio", color = "p.adjust", size = "Count", showCategory = 10, label_format = 70)
      ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.positive_genes.pdf'), pos_p1, width=10, height=10)
      pos_p2 <- mutate(ego, qscore = -log(p.adjust, base=10)) %>% barplot(x="qscore", showCategory=10, label_format = 70)
      ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.positive_genes.bar.pdf'), pos_p2, width=7, height=5)

      # markers_all <- FindMarkers(pbmc_tmp, ident.1 = str_c('Spleen_CAR_LNP'), ident.2 = 'Spleen_E_LNP_mEry', verbose = FALSE, only.pos = FALSE)#
      # pos_markers <- markers_all[(markers_all$avg_log2FC>0.25)&(markers_all$p_val<0.05),]
      # trans.markers <- bitr(rownames(pos_markers), fromType="SYMBOL",toType="ENTREZID", OrgDb='org.Mm.eg.db')
      # ego <- enrichGO(gene= trans.markers$ENTREZID,OrgDb = org.Mm.eg.db,ont= "ALL",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 1,readable= TRUE)
      # pos_p2 <- mutate(ego, qscore = -log(p.adjust, base=10)) %>% barplot(x="qscore", showCategory=10, label_format = 70)
      # ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP__vs__E_LNP_mEry.positive_genes.bar.pdf'), pos_p2, width=7, height=5)
      
      # markers_all <- FindMarkers(pbmc_tmp, ident.1 = str_c('Spleen_CAR_LNP_mEry'), ident.2 = 'Spleen_CAR_LNP', verbose = FALSE, only.pos = FALSE)#
      # pos_markers <- markers_all[(markers_all$avg_log2FC>0.25)&(markers_all$p_val<0.05),]
      # trans.markers <- bitr(rownames(pos_markers), fromType="SYMBOL",toType="ENTREZID", OrgDb='org.Mm.eg.db')
      # ego <- enrichGO(gene= trans.markers$ENTREZID,OrgDb = org.Mm.eg.db,ont= "ALL",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 1,readable= TRUE)
      # pos_p2 <- mutate(ego, qscore = -log(p.adjust, base=10)) %>% barplot(x="qscore", showCategory=10, label_format = 70)
      # ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry__vs__CAR_LNP.positive_genes.bar.pdf'), pos_p2, width=7, height=5)
}



#### heatmap
immune.combined = readRDS(str_c(workpath,"/",file_name,"_t-SNE_30PCA_0.6Resolution/",file_name,"_t-SNE_30PCA_0.6Resolution.AnnoManual.rds"))
DefaultAssay(immune.combined) <- "RNA"
Idents(immune.combined) = 'celltype'

celltype_i = 'MacroMono'
data.use <- GetAssayData(immune.combined, assay = "RNA", slot = "data")
metadata = immune.combined@meta.data
metadata_macromono = metadata[which(metadata$celltype==celltype_i), ]
cells.1 <- rownames(metadata_macromono[metadata_macromono$sample_label=='Spleen_E_LNP_mEry', ])
cells.2 <- rownames(metadata_macromono[metadata_macromono$sample_label=='Spleen_CAR_LNP', ])
cells.3 <- rownames(metadata_macromono[metadata_macromono$sample_label=='Spleen_CAR_LNP_mEry', ])
data.1 <- (data.use[, cells.1])
data.2 <- (data.use[, cells.2])
data.3 <- (data.use[, cells.3])
# 计算均值
mean1 <- rowMeans(data.1)
mean2 <- rowMeans(data.2)
mean3 <- rowMeans(data.3)
df = cbind(mean1, mean2, mean3)
colnames(df) = c('Spleen_E_LNP_mEry', 'Spleen_CAR_LNP', 'Spleen_CAR_LNP_mEry')
df = as.data.frame(df)
markers = read.xlsx(str_c('Results_',dtVar, '/enrichment/',celltype_i, '.CAR_LNP_mEry.vs.others.genes.xlsx'))

M1_Proinflammatory_Activation_Genes="Cd40,Cd86,Cd83,Cxcl10,Tnfrsf9,Il7r,Il4i1,Card11,Ninj1,Slamf8,Vav1,Ikbke,Tnip2,Zbtb7a,Mafb,Nr1h3,Mmp14,Adam17,Plek,Cfb,Csf1,IL23,TNF,CXCL9,CXCL10,CXCL11,CD86,IL1A,IL1B,IL6,CCL5,IRF5,IRF1,CD40,IDO1,KYNU,CCR7,Tgm2,Cd38,Cxcl9,Fpr2,Gpr18,Il1b,Il18,Irf5,Nfkbiz,Nos2,iNOS,Ptgs2,COX2,Socs3,Tlr4,Tnf,Mrc1,CD206,Myc,SocS2,Tap1,Tap2,Psmb9,Tapbp,B2m,Cd74,Ciita,Ccl3,Ccl4,Ccl5,Ccl7,Cxcl2,Cxcl3,Pf4,Osm,Thbs1,Il1r2,Trem1,Ccrl2,Socs2,Ccr7,Fpr3,Fpr-rs4,Fpr-rs7,Fpr-rs3,Ido1,Fpr-rs6,Il6,Kynu,Irf1,Bmyc,Il1a,Il23,Cxcl11,Inos,Cox2,Cd206"
ISG_Genes="Isg15,Rsad2,Ddx60,Ifi204,Ifi208,Ifit1,Ifit2,Ifit3,Ifit1bl1,Oas1,Oas2,Oas3,,Oasl1,Znfx1,Apobec3,Isg20,Trim30c,Trim56,Zbp1,Ikbke,Ticam1,Gbp2,Gbp4,Gbp5,Gbp7,Cxcl10,Bst2,Ifitm1,Resf1,Setdb1,Lrrfip2,Nr1h3,Rab7b,Adar,Cd74,Ddit4,Ddx58,Eif2ak2,Hpse,Ifi44,Ifi44l,Ifitm2,Ifitm3,Irf1,Irf7,Map3k14,Mov10,Ms4a4a,Mx1,Nampt,Nfkbiz,Nt5c3,Oas3,P2ry6,Pml,Rtp4,Slc15a3,Slc25a28,Ssbp3,Trim25,Sun2,Zc3hav1,Ifitm7,Ifit3b,Ms4a4c,Ms4a4b,Ms4a4d,Mx2,Gbp3,Gbp2b,Oas1f,Oas1h,Oas1g,Oas1a,Oas1d,Ifitm6,Oas1e,Oas1c,Oas1b"
Antigen_Presenting_and_Costimulatory_Molecules="H2-Ab1,H2-Eb1,H2-Q6,H2-Q7,Cd40,Cd86,Cd83,Cd274,Pdcd1lg2,Tnfrsf9,Ccr7,Axl,Lamp1,Ticam1,Kat5,Hsp90aa1,Tcirg1,Il7r,Cd74,Cd44,Alcam,Clec4d,Csf1,Ifitm1,Il1b,Rsad2,Dusp1,Pim1,Cd53,Cd14,Ets2,Cebpb,Tiparp,Srgn,Abtb2,Plek,Ifitm7,Ifitm2,Ifitm3,Ifitm6,H2-ab1,H2-eb1,H2-q6,H2-q7"
Phagocytosis_Lysosomal_Innate_Immune_Machinery="Clec4n,Lamp1,Rab7b,Scimp,Cd300lf,Slamf8,Slc15a3,Hsp90aa1,Lgals9,Pld2,Ptafr,Crkl,Lpxn,Rc3h2,Ipo5,Dclre1c,Fnip1,Skap2,Tcirg1,Cd300ld,Cd300ld2,Cd300ld4,Cd300ld5,Cd300ld3"
M2_Suppressive_genes="S100a8,S100a9,Wfdc17,Slfn4,Hdc,Slpi,Stfa2l1,Samsn1,S100a11,Plac8,Antxr2,IL4R,CCL4,CCL13,CCL20,CCL17,CCL18,CCL22,CCL24,LYVE1,VEGFA,VEGFB,VEGFC,VEGFD,EGF,CTSA,CTSB,CTSC,CTSD,TGFB1,TGFB2,TGFB3,MMP14,MMP19,MMP9,CLEC7A,WNT7B,FASL,TNFSF12,TNFSF8,CD276,VTCN1,MSR1,FN1,IRF4,Arg1,Alox15,Chil3,Clec7a,Egr2,Il10,Irf4,Klf4,Csf1,Il4,Csf1r,Mmp14,Ccl3,Ccl6,Ccl9,Ccr1,Ccr2,Alox5,Clec4n,Itgam,Itgb2,Adora2b,Cd200r1,Tnfaip3,Anxa1,Hmgb1,Coro1a,Jak2,Stat5b,Akt1,Ncor1,Klf2,Nr4a1,Cxcr2,Clec2d,Clec4e,Scarb1,Runx1,Jun,Junb,Gata2,Ucp2,Lpcat3,Selenok,Gpi1,Ddit4,Ctsl,Adam8,Pld4,S100a10,Tgfb3,Cd200r4,Cd200r2,Cd200r3,Ctsb,Tgfb1,Tnfsf8,Vegfc,Itgb2l,Ctsc,Ccl20,Egf,Vegfd,Vtcn1,Clec2g,Clec2e,Cd276,Lyve1,Vegfa,Vegfb,Ccl22,Ccl17,Tgfb2,Mmp19,Msr1,Ctsa,Wnt7b,Fn1,Mmp9,Ccr1l1,Clec2h,Clec2i,Ccl24,Ctsd,,Gm5849,Ccl4,Tnfsf12,Il4ra,Il4r,Ccl13,Ccl18,Fasl"
ISG2="Isg15,Bst2,Cxcl10,Ifitm3,Ifit1,Ifit2,Ifit3,Ifit3b,Isg20,Oasl1,Oasl2,Oas1a,Oas2,Oas3,Rsad2,Zbp1,Apobec3,Trim30a,Trim30c,Trim30d,Irf1,Irf7,Stat1,Stat2,Eif2ak2,Unc93b1,Dtx3l,Mov10,Znfx1,Ifih1,Nmi,Ifi27l2a,Ifi35,Ifi47,Ifi203,Ifi204,Ifi206,Ifi207,Ifi208,Ifi209,Ifi213,Ifi214,Igtp,Irgm1,Mndal,Xaf1,Calm1"
Antigen_Presentation_MHCrelated_Pathways="Cd74,H2-Q7,H2-Q6,H2-Q4,H2-K1,H2-T22,H2-M3,Tap1,Tapbp,Psmb8,Psmb9,Psme1,Psme2,Ctss,Ctsl,Fcgr1,Fcgr4,Cd68,Icam1,Pycard,Cd86,Psme2b,H2-q7,H2-q6,H2-q4,H2-k1,H2-t22,H2-m3"
M1like_Proinflammatory_Innate_Immune_Activation="Trafd1,Irf1,Irf7,Nlrc5,Acod1,Ccl5,Ccl2,Ccl7,Ccl12,Cxcl9,Ccl16,Il18,Tnf,Nfkbiz,Bcl3,Ly86,Scimp,Nr1h3,Lamp1"
Phagocytosis_Lysosomal_Antimicrobial_Response="Clec4n,Clec4d,Mpeg1,Psap,Wfdc17,Ctsb,Acp5,Lgals9,Grn,Hspa8,Hspd1,Hspe1,Hsp90aa1,Hspa1a,Hsph1,Pfpl,Hspa1b"
M2Suppressive_genes="Il4,Csf1,Adora2b,Cd200r1,Vsir,Ccr2,Cxcr2,Ccl3,Ccl6,Ccl9,Itgam,Itgb2,Fcgr3,Fcer1g,Tyrobp,Treml4,Pld4,S100a10,Ncf1,C3ar1,Anxa1,Adam8,Alox15,Alox5,Ucp2,Lpcat3,Cd200r4,Cd200r2,Cd200r3,Itgb2l"

# markers$marker_genes = ''
# for(gene_marker in c("M1_Proinflammatory_Activation_Genes", "ISG_Genes", "Antigen_Presenting_and_Costimulatory_Molecules", 
#                         "Phagocytosis_Lysosomal_Innate_Immune_Machinery", "M2_Suppressive_genes", "ISG2", "Antigen_Presentation_MHCrelated_Pathways", 
#                         "M1like_Proinflammatory_Innate_Immune_Activation", "Phagocytosis_Lysosomal_Antimicrobial_Response", "M2Suppressive_genes")){
#       tmp_gene = intersect(markers[,1], unlist(strsplit(get(gene_marker),",")))
#       if(length(tmp_gene)>0){
#             markers[which(markers[,1] %in% tmp_gene), 'marker_genes'] = str_c(markers[which(markers[,1] %in% tmp_gene), 'marker_genes'], ',', gene_marker)
#       }
# }
# genes_of_interest = unique(markers [markers$marker_genes!="", 1])
genes_of_interest = c('Ifitm2',"Fcer1g","Isg15","Bst2","Hspa8","Ccl4","Ccl3","Ifitm1","Ifit3","H2-Q7","H2-Eb1","H2-Ab1","Psme2","Psme1","Ifi35","Ifi47","Lgals9","Irf1","Oas3","Ifi209","Ifi204","Tap1","Znfx1","Ifi203","Oas1a","H2-Q6","H2-T22","Irf5","Cebpb","Cd200r3","Cd44","Fcgr3","Itgam","S100a9","Csf1","S100a8","Ccl12","Ccl2","Cxcl10","Isg20","Ccl5","Klf4","Tgfb1","Il1b","Cd300ld","Cd300lf","Ifi44","Il18","Cd86","Ifit1bl1","Cd40","Ifit1","Oasl1","Ifit2","Ifit3b")

library(pheatmap)
pdf(str_c('Results_',dtVar, '/heatmap/',celltype_i, '.pheatmap.pdf'), width=5, height=7)
pheatmap(log2(na.omit(df[intersect(markers[,1], genes_of_interest), ])+1), show_colnames =T, show_rownames = T,  cluster_rows = T, cluster_cols = FALSE, angle_col="45")
dev.off()


celltype_i = 'CD8 T cell'
data.use <- GetAssayData(immune.combined, assay = "RNA", slot = "data")
metadata = immune.combined@meta.data
metadata_CD8T = metadata[which(metadata$celltype==celltype_i), ]
cells.1 <- rownames(metadata_CD8T[metadata_CD8T$sample_label=='Spleen_E_LNP_mEry', ])
cells.2 <- rownames(metadata_CD8T[metadata_CD8T$sample_label=='Spleen_CAR_LNP', ])
cells.3 <- rownames(metadata_CD8T[metadata_CD8T$sample_label=='Spleen_CAR_LNP_mEry', ])
data.1 <- (data.use[, cells.1])
data.2 <- (data.use[, cells.2])
data.3 <- (data.use[, cells.3])
data.1 <- (data.use[, cells.1])
data.2 <- (data.use[, cells.2])
data.3 <- (data.use[, cells.3])
# 计算均值
mean1 <- rowMeans(data.1)
mean2 <- rowMeans(data.2)
mean3 <- rowMeans(data.3)

df = cbind(mean1, mean2, mean3)
colnames(df) = c('Spleen_E_LNP_mEry', 'Spleen_CAR_LNP', 'Spleen_CAR_LNP_mEry')
df = as.data.frame(df)
markers = read.xlsx(str_c('Results_',dtVar, '/enrichment/',celltype_i, '.CAR_LNP_mEry.vs.others.genes.xlsx'))

Tcell_inhibitory_checkpoints="Cd47,Lgals9,Cd160,Tnfrsf1b,TNFR2,Stat3,Peli1,Cflar,Hif1a,Nfkb1,Psen2,Arf6,Zc3hav1,Tap1,Tap2,Pdcd1,Ctla4,Lag3,Havcr2,Tim3,Tigit,Cd244,CD96,Klrc1,Btla,Icos,Ptms,Cd96,Klre1,Klrc3,Klrc2,Klri1,Klri2,Clec2m,Klrh1,Cd244a,Tnfr2"
Activation="Irf7,Isg15,Ifit3,Ifi213,Ifi206,Ifi209,Ifi208,Ifi203,Ifi35,Stat1,Ifngr1,Ifngr2,Ikzf1,Cd28,Icos,Cd69,Tnfrsf4,Tnfrsf9,Tnfrsf18,Gzmk,Gzmb,Gzma,Ifng,Tnfa,Ki67,Klrg1,Prf1,Nkg7,Xcl1,Ctla2a,Ccr5,Ifit3b,Gzmc"
Exhaustion_metabolic_ectoenzymes="Cd39,Nt5e"
Transcriptional_regulators_linked_to_exhaustionstate="Jun,Ikzf1,Nfkb1,Stat1,Stat3,Tox,Tbx21,Tox2,Nr4a1,Nr4a2,Eomes,Batf,Irf4,Prdm1,Myb"
Memory="Klf2,Hif1a,Bcl11b,Satb1,Il7,Il7r,Sell,Tcf7,Lef1,Bcl2"
NKactivation="Ncam1,Klrg1"
NFkB_genes="Nr4a1,Ccl3,Ccl4,Icam1"

markers$marker_genes = ''
gene_marker_all = c()
for(gene_marker in c("Tcell_inhibitory_checkpoints", "Activation",
                        "Exhaustion_metabolic_ectoenzymes","Transcriptional_regulators_linked_to_exhaustionstate",
                        "Memory","NKactivation","NFkB_genes")){
      tmp_gene = intersect(markers[,1], unlist(strsplit(get(gene_marker),",")))
      tmp_gene = setdiff(tmp_gene, c('Lef1', 'Il7r', 'Bcl2', 'Cd28'))
      if(length(tmp_gene)>0){
            markers[which(markers[,1] %in% tmp_gene), 'marker_genes'] = str_c(markers[which(markers[,1] %in% tmp_gene), 'marker_genes'], ',', gene_marker)
      }
      gene_marker_all = c(gene_marker_all,  unlist(strsplit(get(gene_marker),",")))
}
genes_of_interest = unique(markers [markers$marker_genes!="", 1])
pdf(str_c('Results_',dtVar, '/heatmap/',celltype_i, '.pheatmap.pdf'), width=4, height=5)
pheatmap(log2(df[intersect(genes_of_interest, markers[,1]), ]+1), show_colnames =T, show_rownames = T,  cluster_rows = T, cluster_cols = FALSE, angle_col="45")#, #fontsize=5, fontsize_row=5, 
dev.off()


sessionInfo()