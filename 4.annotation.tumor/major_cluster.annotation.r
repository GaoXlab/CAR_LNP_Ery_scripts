setwd("./4.annotation.tumor/")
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
workpath <- "../3.combination/OriginalComb.mm10_HER2_CAR_only.tumor/"
file_name = 'OriginalComb.mm10_HER2_CAR_only.tumor'
rdsfile <- str_c(workpath,"/",file_name,"_t-SNE_30PCA_0.6Resolution/",file_name,"_t-SNE_30PCA_0.6Resolution.rds")
print(file.exists(rdsfile))

immune.combined <- readRDS(rdsfile)
DefaultAssay(immune.combined) <- "RNA"
sample_list <- c('Tumor_E_LNP_mEry','Tumor_CAR_LNP','Tumor_CAR_LNP_mEry')
immune.combined$sample_label <- factor(immune.combined$sample_label, levels=sample_list)
p1 <- DimPlot(immune.combined, reduction = "tsne", label = TRUE, label.size = 4) + NoLegend()
Idents(immune.combined) = 'sample_label'
Idents(immune.combined) = factor(Idents(immune.combined), levels = c('Tumor_E_LNP_mEry','Tumor_CAR_LNP','Tumor_CAR_LNP_mEry'))
p1 <- DimPlot(immune.combined, reduction = "tsne", label = FALSE, pt.size = 0.01) + 
      ggplot2::scale_color_manual(values = c('#989898', '#2C56A7', '#C82627')) + 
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
Endothelial <- c("Col4a1", "Col4a2", "Col15a1", "Sparcl1", "A2m", "Hspg2")
Fibroblast <- c("Col1a1", "Col3a1", "Wt1", "Acta2", "Cav1", "Col1a2", "Dcn", "Sparc", 
                "Col6a1", "Ccdc80", "Lum", "Col6a2", "Col6a3", "Cald1", "Rarres2", 
                "Mgp", "Cthrc1", "Aebp1", "Postn", "Col5a2", "Fbln1", "Tagln", "C1s", 
                "C1r", "Nnmt", "Mmp2", "Igfbp5", "Timp1", "Fn1", "Igfbp7", "C3", 
                "Col5a1", "Lgals1")
Mast <- c("Ptprc", "Kit", "Cpa3", "Ctsg", "Ms4a2", "Tpsab1", "Tpsb2", "Hpgd", 
          "Hpgds", "Gata2")
cycle <- c("Rrm2", "Mki67", "Birc5", "Ube2c", "Top2a", "Aurkb")
marker <- c('Ptprc','Cd19','Cd79a','Iglc2','Igkc','Ly6d','Ighd','Cd3e','Cd4','Cd8a',
            'Ncr1','Nkg7','Klrb1c','Prf1',
            'Ly6a','Fcgr3','Sirpb1c','Clec4d','Ccr2','Cd14','Nr4a1','Cx3cr1','Itgal','Smox','Ccl2','Ly6g','Cxcr2','Arg2','Mgst1','Hp','Gsr','Lyl1','Ace','Il1b','Lyz2','Csf1r','Fcer1a',
            'Adgre1','Cd68','Itgam','Spic','Mrc1','Ear2','Apoe','C1qa','Apoc1','C1qc','Cd163','Egr2','Myc','Spp1',
            'Cd86', 'Cd40', 'Fpr2', 'Tap1', 'Tap2', 'Psmb9', 'Tapbp', 'B2m', 'Cd74', 'Ciita',
            'Cd274','Pf4','Arg1',
            'Cd44','Ly6c2','Slpi','Chil3','Isg20','Vcan',
            'Timp2','Sirpa','Cd86','Mertk', # cDC
            'Cd300c','H2-DMb2','H2-DMa','Nr4a3','Ccr7','Tnip3','Wdty4','Bst2','Clec9a','Xcr1','Zbtb46','Cd86','Cd83','Cd80','Fscn1','Ccl22', # pDC
            'S100a8','S100a9','G0s2','Hcar2','Cd24a','Ms4a7','Slamf7','Ms4a6d','C3ar1','Adam8','Lst1',
            'Itgax','Siglech','Klk1','Cst3','Fcer1g',
            'Sdc1','Prdm1','Xbp1','Tnfrsf17','Mki67','Top2a','Kit','Cd34','Mpo','Gata1','Klf1','Epor','Tfrc','Hba-a1','Hbb-bt','Adamts2','Gpx7','Col5a2','Pecam1','Eng','Cdh5',
            Mast, cycle, Endothelial, Fibroblast)

Idents(immune.combined) <- factor(Idents(immune.combined), 
                              levels=c("16","10","4","14","9","7","20","13","2","11","15","22","18","21", "12","17","8","3","0","6","1","5","19"))
p1 <- DotPlot(immune.combined, features = unique(c(marker)), dot.scale = 3, col.min=0, cols=c('white','red','red4')) + RotatedAxis() +
      theme_bw() + theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5))+
      scale_color_gradientn(colors = my.cols )
ggsave(str_c('Results_',dtVar, '/Total.DotPlot_clusters.',dtVar,'.pdf'), p1, width=20, height=4)

# table(immune.combined$seurat_clusters)
table(immune.combined$seurat_clusters)
immune.combined$celltype = dplyr::case_when(
  immune.combined$seurat_clusters %in% c("16") ~ "B cell",
  immune.combined$seurat_clusters %in% c("10") ~ "CD4 T cell",
  immune.combined$seurat_clusters %in% c("4","14") ~ "CD8 T cell",
  immune.combined$seurat_clusters %in% c("9") ~ "NK cell",
  immune.combined$seurat_clusters %in% c("2","11","13","20","7") ~ "MacroMono",
  immune.combined$seurat_clusters %in% c("15","18") ~ "DC",
  immune.combined$seurat_clusters %in% c("21") ~ "Erythroid progenitor cell",
  immune.combined$seurat_clusters %in% c("0","1","3","5","6","8","12","17","19") ~ "CD45- cells")
table(immune.combined$celltype)

marjor_cluster <- c('B cell','CD4 T cell','CD8 T cell','NK cell', 'MacroMono','DC','CD45- cells', 'Erythroid progenitor cell')
immune.combined$celltype <- factor(immune.combined$celltype, levels = marjor_cluster)

Idents(immune.combined) = 'celltype'
celltype_colors <- c('#7E6148E5', '#B09C85E5', pal_nejm(alpha = 0.2)(8)[2:8], 'grey', pal_npg(alpha=0.2)(1))
p1 <- DimPlot(immune.combined, reduction = "tsne", label = TRUE, label.size = 4, repel=TRUE, cols=celltype_colors)+
            theme_bw() + theme(legend.position="bottom")+ 
            ggplot2::theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),legend.position='none')
ggsave(str_c('Results_',dtVar, '/Total.Anno1_SeuratClusters.',dtVar,'.pdf'), p1, width=4.5, height=5.5)
p1 <- DimPlot(immune.combined, reduction = "tsne", label = FALSE, label.size = 4, repel=FALSE, cols=celltype_colors)+
            theme_bw() + theme(legend.position="none", axis.text=element_blank())+ NoLegend()+ylab('')+xlab('')+ 
            ggplot2::theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())
ggsave(str_c('Results_',dtVar, '/Total.Anno1_SeuratClusters.',dtVar,'.no.pdf'), p1, width=3, height=3)


## Filter out redundant markers 
Endothelial <- c("Col4a1", "Col4a2","A2m", "Hspg2")
Fibroblast <- c("Col1a1", "Col3a1", "Cav1", "Col1a2", "Col5a1", "Lgals1")
cycle <- c("Mki67", "Top2a", "Rrm2", "Birc5", "Ube2c")
marker <- c('Ptprc','Cd19','Cd79a','Iglc2','Igkc','Ly6d','Ighd','Cd3e','Cd4','Cd8a',
            'Ncr1','Nkg7','Klrb1c','Prf1',
            'Ly6a','Fcgr3','Sirpb1c','Clec4d','Ccr2','Cd14','Nr4a1','Cx3cr1','Itgal','Smox','Ccl2','Ly6g','Arg2','Mgst1','Il1b','Lyz2','Csf1r','Fcer1a',
            'Adgre1','Cd68','Itgam','Spic','Mrc1','Ear2','Apoe','C1qa','Apoc1','C1qc','Spp1',
            'Tap1', 'Tap2', 'Psmb9', 'Tapbp', 'B2m', 'Cd74', 
            'Cd274','Pf4','Arg1',
            'Cd44','Ly6c2','Slpi','Chil3','Isg20','Vcan',
            'Timp2','Sirpa','Cd86','Mertk', # cDC
            'H2-DMb2','H2-DMa','Nr4a3','Ccr7','Tnip3','Wdty4','Bst2','Clec9a','Xcr1','Zbtb46','Cd86','Cd83','Cd80','Fscn1','Ccl22', # pDC
            'S100a8','S100a9','Ms4a7','Slamf7','Ms4a6d','C3ar1','Adam8','Lst1',
            'Itgax','Cst3','Fcer1g',
            'Tnfrsf17','Kit','Cd34','Gata1','Epor','Tfrc','Hba-a1','Hbb-bt',
            cycle, Endothelial, Fibroblast)

marjor_cluster <- c('B cell','CD4 T cell','CD8 T cell','NK cell', 'MacroMono','DC', 'Erythroid progenitor cell','CD45- cells')
immune.combined$celltype <- factor(immune.combined$celltype, levels = marjor_cluster)
Idents(immune.combined) = "celltype"
p1 <- DotPlot(immune.combined, features = unique(marker), dot.scale = 3, col.min=0, cols=c('white','red','red4')) + RotatedAxis() +
      theme_bw()+theme(axis.text.x=element_text(angle = 90,  hjust = 1, vjust = .5)) + 
      scale_color_gradientn(colors = my.cols )
ggsave(str_c('Results_',dtVar, '/Total.DotPlot_celltype.',dtVar,'.pdf'), p1, width=14, height=4)

### Calculating Cell numbers and ratio
Idents(immune.combined) = 'celltype'
rds = subset(immune.combined, idents=c('B cell','CD4 T cell','CD8 T cell','NK cell', 'MacroMono','DC','Erythroid progenitor cell'))
rds2 = subset(immune.combined, idents=c('B cell','CD4 T cell','CD8 T cell','NK cell', 'MacroMono','DC','Erythroid progenitor cell'))
rds$celltype = factor(as.character(rds$celltype))
rds2$celltype = factor(as.character(rds2$celltype))
colors = celltype_colors
sample_labels = c('Tumor_E_LNP_mEry','Tumor_CAR_LNP','Tumor_CAR_LNP_mEry')
sample_groups = sample_labels
celltypes = c('B cell','CD4 T cell','CD8 T cell','NK cell', 'MacroMono','DC','Erythroid progenitor cell')
group_colors = c('#989898', '#2C56A7', '#C82627')
name = str_c('Results_',dtVar, '/Total_in_CD45positive.', dtVar)
cellnumber_summary(rds, rds2, sample_labels, sample_labels, celltypes, colors, group_colors, name)
df2 = read.table(str_c(name, 'cells_statistics.log'), sep='\t', head=TRUE)
df2$cl = rownames(df2)
df2_melt = melt(df2[, c('cl', colnames(df2)[grep('CellRatio_in_Samples', colnames(df2))])])
df2_melt$variable = factor(gsub('CellRatio_in_SamplesTumor_', '', df2_melt$variable), levels=c('E_LNP_mEry','CAR_LNP','CAR_LNP_mEry'))
df2_melt$cl = factor(df2_melt$cl, levels=c("CD4 T cell", "CD8 T cell", "NK cell","MacroMono","DC","Erythroid progenitor cell","B cell" ))
p1 <- ggplot(data=df2_melt, aes(x=variable, y=value*100, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#989898', '#2C56A7', '#C82627')) + 
      theme_classic()+
      theme(axis.text.x=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Proportion in CD45+ cells (%)') + facet_grid(.~cl) 
ggsave(str_c('Results_',dtVar, '/Total_in_CD45positive.proportion.',dtVar,'.pdf'), p1, width=9, height=3)

### Roe and Proportion
CD45cells = subset(immune.combined, idents=c('B cell','CD4 T cell','CD8 T cell','NK cell', 'MacroMono','DC','Erythroid progenitor cell'))
CD45cells$celltype = factor(as.character(CD45cells$celltype))
CD45cells$sample_label = factor(gsub("Tumor_","", as.character(CD45cells$sample_label)))
df = as.data.frame(table(CD45cells@meta.data[, c("celltype","sample_label")]))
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
chisq_total_result2_melt$cl = factor(chisq_total_result2_melt$cl, levels=c("CD4 T cell", "CD8 T cell", "NK cell","MacroMono","DC","Erythroid progenitor cell","B cell" ))
p1 <- ggplot(data=chisq_total_result2_melt, aes(x=variable, y= value, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#989898', '#2C56A7', '#C82627')) + 
      theme_classic()+geom_hline(yintercept=1, linetype='dashed', col = 'red')+
      theme(axis.text.x=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Roe (in CD45+ cells)') + facet_grid(.~cl)
ggsave(str_c('Results_',dtVar, '/Total_in_CD45positive.Roe.',dtVar,'.0.pdf'), p1, width=9, height=3)
p1 <- ggplot(data=chisq_total_result2_melt, aes(x=value, y= variable, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#989898', '#2C56A7', '#C82627')) + 
      theme_classic()+geom_vline(xintercept=1, linetype='dashed', col = 'red')+
      theme(axis.text.x=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Roe (in CD45+ cells)') + facet_grid(cl~.)
chisq_total_result2_melt$variable = factor(chisq_total_result2_melt$variable, levels=rev(c('E_LNP_mEry','CAR_LNP','CAR_LNP_mEry')))
p1 <- ggplot(data=chisq_total_result2_melt, aes(x=value, y= variable, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= rev(c('#989898', '#2C56A7', '#C82627'))) + 
      theme_classic()+geom_vline(xintercept=1, linetype='dashed', col = 'red')+
      theme(axis.text.y=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Roe (in CD45+ cells)') + facet_grid(cl~.)
ggsave(str_c('Results_',dtVar, '/Total_in_CD45positive.Roe.',dtVar,'.1.pdf'), p1, width=5, height=7)
p1 <- ggplot(data=chisq_total_result2_melt[-which(chisq_total_result2_melt$cl %in% c("Erythroid progenitor cell", "B cell")),], aes(x=value, y= variable, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= rev(c('#989898', '#2C56A7', '#C82627'))) + 
      theme_classic()+geom_vline(xintercept=1, linetype='dashed', col = 'red')+
      theme(axis.text.y=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + ylab('Roe (in CD45+ cells)') + facet_grid(cl~.)
ggsave(str_c('Results_',dtVar, '/Total_in_CD45positive.Roe.',dtVar,'.without_B_Ery.1.pdf'), p1, width=5, height=6)

for(s in names(total_cells)){
    total_cell[, str_c(gsub('CellNum','',s), ' in Total')] = total_cell[,s]/total_cells[s]
}
total_cell_in_Total = total_cell[, grep('Total', colnames(total_cell))]
total_cell_in_Total$cl = rownames(total_cell_in_Total)
prob_Total_result3_melt = melt(total_cell_in_Total, id.vars='cl')
prob_Total_result3_melt$variable = gsub(" in Total","",prob_Total_result3_melt$variable)
prob_Total_result3_melt$variable = factor(prob_Total_result3_melt$variable, levels=c('E_LNP_mEry','CAR_LNP','CAR_LNP_mEry'))
p1_1 <- ggplot(data=prob_Total_result3_melt[prob_Total_result3_melt$cl == 'B cell', ], aes(x=variable, y=value * 100, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#989898', '#2C56A7', '#C82627')) + 
      theme_classic()+theme(axis.text.x=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7), legend.position='none')+
      xlab('') + ylab('Proportion in Total (%)') + facet_grid(.~cl)
p1_2 <- ggplot(data=prob_Total_result3_melt[prob_Total_result3_melt$cl != 'B cell', ], aes(x=variable, y=value * 100, color=variable)) +
      geom_point() + geom_bar(stat="identity", fill='white', linewidth=0.7, width=0.7)+ scale_color_manual(values= c('#989898', '#2C56A7', '#C82627')) + 
      theme_classic()+theme(axis.text.x=element_blank(), axis.title.y=element_blank(), strip.background=element_blank(), strip.text.x=element_text(size=7))+
      xlab('') + facet_grid(.~cl)
g = plot_grid(p1_1, p1_2, nrow=1, rel_widths = c(0.25,1.8))
ggsave(str_c('Results_',dtVar, '/Total.Proportion.',dtVar,'.pdf'), g, width=9, height=3)

write.xlsx(list('Proportion in CD45+'=total_cell, 
                'Roe in CD45+'=chisq_total_result2_sym), str_c('Results_',dtVar, '/Total.Roe_intotal.',dtVar,'.xlsx'), rowNames=TRUE)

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
Idents(immune.combined) = "celltype"
for(cl in c('CD4 T cell','CD8 T cell','NK cell','MacroMono','DC')){
      pbmc_tmp <- subset(immune.combined, idents=c(cl))#))
      DefaultAssay(pbmc_tmp) <- "RNA"
      Idents(pbmc_tmp) = 'sample_label'
   
      markers_all <- FindMarkers(pbmc_tmp, ident.1 = str_c('Tumor_CAR_LNP_mEry'), ident.2 = NULL, verbose = FALSE, only.pos = FALSE)#
      markers_all$sig = ''; markers_all[which(markers_all$p_val<0.05), 'sig'] = 'Tumor_CAR_LNP_mEry vs others'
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

      # markers_all <- FindMarkers(pbmc_tmp, ident.1 = 'Tumor_CAR_LNP', ident.2 = 'Tumor_E_LNP_mEry', verbose = FALSE, only.pos = FALSE)#
      # pos_markers1 <- markers_all[(markers_all$avg_log2FC>0.25)&(markers_all$p_val<0.05),]
      # trans.markers <- bitr(rownames(pos_markers1), fromType="SYMBOL",toType="ENTREZID", OrgDb='org.Mm.eg.db')
      # ego <- enrichGO(gene= trans.markers$ENTREZID,OrgDb = org.Mm.eg.db,ont= "ALL",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 1,readable= TRUE)
      # pos_p2 <- mutate(ego, qscore = -log(p.adjust, base=10)) %>% barplot(x="qscore", showCategory=10, label_format = 70)
      # ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP__vs__E_LNP_mEry.positive_genes.bar.pdf'), pos_p2, width=7, height=5)
      
      # markers_all <- FindMarkers(pbmc_tmp, ident.1 = 'Tumor_CAR_LNP_mEry', ident.2 = 'Tumor_CAR_LNP', verbose = FALSE, only.pos = FALSE)#
      # pos_markers2 <- markers_all[(markers_all$avg_log2FC>0.25)&(markers_all$p_val<0.05),]
      # trans.markers <- bitr(rownames(pos_markers2), fromType="SYMBOL",toType="ENTREZID", OrgDb='org.Mm.eg.db')
      # ego <- enrichGO(gene= trans.markers$ENTREZID,OrgDb = org.Mm.eg.db,ont= "ALL",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 1,readable= TRUE)
      # pos_p2 <- mutate(ego, qscore = -log(p.adjust, base=10)) %>% barplot(x="qscore", showCategory=10, label_format = 70)
      # ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry__vs__CAR_LNP.positive_genes.bar.pdf'), pos_p2, width=7, height=5)
      # tmp = ego@result
      # colnames(tmp) <- c('category','ID','term','GeneRatio','BgRatio','pvalue','adj_pval','qvalue','genes','count')
      # tmp$genes <- gsub('/', ',', tmp$genes)
      # write.xlsx(tmp, str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry__vs__CAR_LNP.positive_genes.xlsx'))

      neg_markers <- markers_all[(markers_all$avg_log2FC<(-0.25))&(markers_all$p_val<0.05),]
      trans.markers <- bitr(rownames(neg_markers), fromType="SYMBOL",toType="ENTREZID", OrgDb='org.Mm.eg.db')
      ego <- enrichGO(gene= trans.markers$ENTREZID,OrgDb = org.Mm.eg.db,ont= "ALL",pAdjustMethod = "BH",pvalueCutoff = 0.05,qvalueCutoff = 1,readable= TRUE)
      tmp = ego@result
      colnames(tmp) <- c('category','ID','term','GeneRatio','BgRatio','pvalue','adj_pval','qvalue','genes','count')
      tmp$genes <- gsub('/', ',', tmp$genes)
      write.xlsx(tmp, str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.negative_genes.xlsx'))
      neg_markers$ID <- rownames(neg_markers)
      colnames(neg_markers)[2] <- 'logFC'
      neg_circ = circle_dat(tmp, neg_markers)
      neg_circ$genes = capitalize (tolower (neg_circ$genes)) 
      neg_p1 <- dotplot(ego, x = "GeneRatio", color = "p.adjust", size = "Count", showCategory = 10, label_format = 70)
      ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.negative_genes.pdf'), neg_p1, width=10, height=10)

      pos_markers_1 = pos_markers[pos_markers$pct.1>0.5,]
      pos_markers_1 = pos_markers_1[order(pos_markers_1$logFC, decreasing=TRUE), ]
      neg_markers_1 = neg_markers[neg_markers$pct.1>0.5,]
      neg_markers_1 = neg_markers_1[order(neg_markers_1$logFC), ]
      topn = c(rownames(head(pos_markers_1, 10)), rownames(head(neg_markers_1), 10))

      p1 = VlnPlot(pbmc_tmp, features = rownames(head(pos_markers_1, 10)), stack=TRUE, flip=TRUE) + theme(axis.text.x = element_text(size = 7))
      p2 = VlnPlot(pbmc_tmp, features = rownames(head(neg_markers_1), 10), stack=TRUE, flip=TRUE) + theme(axis.text.x = element_text(size = 7))
      g = plot_grid(p1,p2,ncol=2)
      ggsave(str_c('Results_',dtVar, '/enrichment/', cl, '.CAR_LNP_mEry.top10pos_top10neg.Violin.pdf'), g, width=8, height=6)
}



#### heatmap
immune.combined = readRDS(str_c(workpath,"/",file_name,"_t-SNE_30PCA_0.6Resolution/",file_name,"_t-SNE_30PCA_0.6Resolution.AnnoManual.rds"))

celltype_i = 'MacroMono'
data.use <- GetAssayData(immune.combined, assay = "RNA", slot = "data")
metadata = immune.combined@meta.data
metadata_macromono = metadata[which(metadata$celltype==celltype_i), ]
cells.1 <- rownames(metadata_macromono[metadata_macromono$sample_label=='Tumor_E_LNP_mEry', ])
cells.2 <- rownames(metadata_macromono[metadata_macromono$sample_label=='Tumor_CAR_LNP', ])
cells.3 <- rownames(metadata_macromono[metadata_macromono$sample_label=='Tumor_CAR_LNP_mEry', ])
data.1 <- (data.use[, cells.1])
data.2 <- (data.use[, cells.2])
data.3 <- (data.use[, cells.3])
# 计算均值
mean1 <- rowMeans(data.1)
mean2 <- rowMeans(data.2)
mean3 <- rowMeans(data.3)

df = cbind(mean1, mean2, mean3)
colnames(df) = c('Tumor_E_LNP_mEry', 'Tumor_CAR_LNP', 'Tumor_CAR_LNP_mEry')
df = as.data.frame(df)
markers = read.xlsx(str_c('Results_',dtVar, '/enrichment/',celltype_i, '.CAR_LNP_mEry.vs.others.genes.xlsx'))

Interferon_inflammatory="Isg15,Irf7,Ifi208,Ifit1,Ifit3b,Ifi206,Oas2,Oas3,Oasl1,Ifih1,Il18,Il1f9,Il1r2,Dusp1,Jun,Junb,Irf5,Kynu"
Chemokine_ytokine_m1="Cxcl4,Cxcl10,Cd86,Cd40"
Antigenpresentation="H2-K1,H2-T22,H2-M3,B2m,Cd44,Ifitm1,Ifitm3"
Phagocytosis_lysosomal="Rab7b,Fcer1g,Fcer1a,Bst2,Lgals9"
Immune_regulatory="Il4ra"
immunosuppressive_m2="Arg1,Cstc,Mrc1,Chil3,Cd200r1,Ccl17,S100a9"

markers$marker_genes = ''
gene_marker_all = c()
gene_marker_all_df = c()
for(gene_marker in c("Interferon_inflammatory", "Chemokine_ytokine_m1", "Antigenpresentation", 
                        "Phagocytosis_lysosomal", "Immune_regulatory", "immunosuppressive_m2")){
      tmp_gene = intersect(markers[,1], unlist(strsplit(get(gene_marker),",")))
      if(length(tmp_gene)>0){
            markers[which(markers[,1] %in% tmp_gene), 'marker_genes'] = str_c(markers[which(markers[,1] %in% tmp_gene), 'marker_genes'], ',', gene_marker)
      }
      gene_marker_all = c(gene_marker_all,  unlist(strsplit(get(gene_marker),",")))
      gene_marker_all_df = rbind(gene_marker_all_df, cbind(unlist(strsplit(get(gene_marker),",")), gene_marker))
}
genes_of_interest = unique(markers [markers$marker_genes!="", 1])
pdf(str_c('Results_',dtVar, '/heatmap/',celltype_i, '.pheatmap.pdf'), width=4, height=5)
pheatmap(log2(df[genes_of_interest, ]+1), show_colnames =T, show_rownames = T,  cluster_rows = T, cluster_cols = FALSE, angle_col="45")
dev.off()

celltype_i = 'CD8 T cell'
data.use <- GetAssayData(immune.combined, assay = "RNA", slot = "data")
metadata = immune.combined@meta.data
metadata_CD8T = metadata[which(metadata$celltype==celltype_i), ]
cells.1 <- rownames(metadata_CD8T[metadata_CD8T$sample_label=='Tumor_E_LNP_mEry', ])
cells.2 <- rownames(metadata_CD8T[metadata_CD8T$sample_label=='Tumor_CAR_LNP', ])
cells.3 <- rownames(metadata_CD8T[metadata_CD8T$sample_label=='Tumor_CAR_LNP_mEry', ])
data.1 <- (data.use[, cells.1])
data.2 <- (data.use[, cells.2])
data.3 <- (data.use[, cells.3])
# 计算均值
mean1 <- rowMeans(data.1)
mean2 <- rowMeans(data.2)
mean3 <- rowMeans(data.3)

df = cbind(mean1, mean2, mean3)
colnames(df) = c('Tumor_E_LNP_mEry', 'Tumor_CAR_LNP', 'Tumor_CAR_LNP_mEry')
df = as.data.frame(df)
markers = read.xlsx(str_c('Results_',dtVar, '/enrichment/',celltype_i, '.CAR_LNP_mEry.vs.others.genes.xlsx'))

Tcell_inhibitory_checkpoints="Cd47,Lgals9,Cd160,Tnfrsf1b,TNFR2,Stat3,Peli1,Cflar,Hif1a,Nfkb1,Psen2,Arf6,Zc3hav1,Tap1,Tap2,Pdcd1,Ctla4,Lag3,Havcr2,Tim3,Tigit,Cd244,CD96,Klrc1,Btla,Icos,Ptms,Cd96,Klre1,Klrc3,Klrc2,Klri1,Klri2,Clec2m,Klrh1,Cd244a,Tnfr2"
Activation="Irf7,Isg15,Ifit3,Ifi213,Ifi206,Ifi209,Ifi208,Ifi203,Ifi35,Stat1,Ifngr1,Ifngr2,Ikzf1,Cd28,Icos,Cd69,Tnfrsf4,Tnfrsf9,Tnfrsf18,Gzmk,Gzmb,Gzma,Ifng,Tnfa,Ki67,Klrg1,Prf1,Nkg7,Xcl1,Ctla2a,Ccr5,Ifit3b,Gzmc"
Exhaustion_metabolic_ectoenzymes="Cd39,Nt5e"
Transcriptional_regulators_linked_to_exhaustionstate="Jun,Ikzf1,Nfkb1,Stat1,Stat3,Tox,Tbx21,Tox2,Nr4a1,Nr4a2,Eomes,Batf,Irf4,Prdm1,Myb"
Memory="Klf2,Hif1a,Bcl11b,Satb1,Il7,Il7r,Sell,Tcf7,Lef1,Bcl2"
NKactivation="Ncam1,Klrg1"
NFkB_genes="Nfkbia,Nr4a1,Ccl3,Ccl4,Icam1"

markers$marker_genes = ''
gene_marker_all = c()
for(gene_marker in c("Tcell_inhibitory_checkpoints", "Activation",
                        "Exhaustion_metabolic_ectoenzymes","Transcriptional_regulators_linked_to_exhaustionstate",
                        "Memory","NKactivation","NFkB_genes")){
      tmp_gene = intersect(markers[,1], unlist(strsplit(get(gene_marker),",")))
      if(length(tmp_gene)>0){
            markers[which(markers[,1] %in% tmp_gene), 'marker_genes'] = str_c(markers[which(markers[,1] %in% tmp_gene), 'marker_genes'], ',', gene_marker)
      }
      gene_marker_all = c(gene_marker_all,  unlist(strsplit(get(gene_marker),",")))
}
genes_of_interest = unique(markers [markers$marker_genes!="", 1])
pdf(str_c('Results_',dtVar, '/heatmap/',celltype_i, '.pheatmap.pdf'), width=4, height=5)
m = c("Pdcd1","Klre1","Ccl3","Havcr2","Nkg7","Ctla4","Isg15","Irf7","Stat1","Cd69","Xcl1","Klf2","Cd160","Ifi208","Ifi209","Ifi35","Ifit3","Ifngr1","Cd28","Jak1","Nr4a1","Tox","Il7r","Tcf1")
m_genes = intersect(m, markers[,1])
pheatmap(log2(df[m_genes, ]+1), show_colnames =T, show_rownames = T,  cluster_rows = T, cluster_cols = FALSE, angle_col="45")
dev.off()

sessionInfo()