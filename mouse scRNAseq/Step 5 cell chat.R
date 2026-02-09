library(tidyverse)
library(readxl)
library(Seurat)
library(UCell)
library(glmGamPoi)
library(patchwork)
library(CellChat)
library(splitstackshape)
library(patchwork)
library(hexbin)
library(jsonlite)
library(stringr)
library(reshape2)
library(infercnv)
library(reticulate)
library(gridExtra)
library(DESeq2)
library(ComplexHeatmap)
library(geneconverter)
library(scales)
library(SingleCellExperiment)
library(slingshot)
library(Polychrome)
library(ggbeeswarm)
library(ggthemes)
library(RColorBrewer)
library(limma)
library(org.Mm.eg.db)
library(gprofiler2)
library(colorspace)
library(ggridges)
library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize= 32000*1024^2)
lapply(list.files("C:/bioinfo/R tools",full.names = T),source) %>% invisible()

obj.nk <- read_rds("Step2 Lymphoid cell/NK/NK.rds") %>% colnames()

obj.macro <- read_rds("Step3 Myeloid cell/Macrophage/Macro.rds") %>% colnames()





obj.epi <- read_rds("Step4 tumor cell/Epi.rds") %>% colnames()

obj.cd8 <- read_rds("Step2 Lymphoid cell/CD8/cd8.rds") %>% colnames()

obj.cd4.treg <- read_rds("Step2 Lymphoid cell/CD4/cd4.rds") %>% 
  subset(CD4.subset %>% str_detect('Treg')) %>% colnames()

obj.cd4 <- read_rds("Step2 Lymphoid cell/CD4/cd4.rds") %>% 
  subset(CD4.subset %>% str_detect('Treg') == F) %>% colnames()

obj.dc <- read_rds ('Step3 Myeloid cell/DC/DC.rds') %>% colnames()



obj.index <- c(obj.nk,
               obj.macro,
               obj.epi,
               obj.cd8,
               obj.cd4,
               obj.cd4.treg,
               obj.dc)




obj <-  read_rds('1.general.ident.assigned.rds')

obj.redundant <- obj %>% 
  subset(celltype.general.1 %in% c("Endothelial cell","Fibroblast","Mast cell")) 

obj <- obj[,c(obj.index,obj.redundant %>% colnames() )]


ct<- data.frame(celltype = c(rep('NK cell',length(obj.nk)),
                  rep('Macrophage',length(obj.macro)),
                  rep('Tumor cell',length(obj.epi)),
                  rep('CD8 T cell',length(obj.cd8)),
                  rep('CD4 T cell',length(obj.cd4)),
                  rep('CD4 Treg cell',length(obj.cd4.treg)),
                  rep('DCs',length(obj.dc)),
                  obj.redundant$celltype.general.1
                  )
                )


rownames(ct) <- c(obj.index%>%unlist(),obj.redundant %>% colnames() )

obj <- obj%>%AddMetaData(ct)

write_rds(obj,'cleaned.cells.rds')


###################################
obj <- read_rds('cleaned.cells.rds')

Idents(obj.list[[1]]) <- 'sample_id'

DimPlot(obj,group.by = 'celltype')

obj.list <- SplitObject(obj,split.by = 'group')


future::plan("multisession", workers = 1)
result <- sapply(obj.list,function(x) Run_cellchat(x,sample_col = 'sample_id',label_col = 'celltype',
             ccDB = CellChatDB.mouse,assay = 'RNA',
             search = c('Cell-Cell Contact','Secreted Signaling'),
             smooth = PPI.mouse))

result <- sapply(result, netAnalysis_computeCentrality)


write_rds(result,'cc.result.rds')



cellchat <- mergeCellChat(result,add.names =names(result))


cellchat.apd1 <- mergeCellChat(result[c('N8KO αPD1','WT αPD1')], add.names = c('N8KO αPD1','WT αPD1'))

cellchat.igg <- mergeCellChat(result[c('N8KO IgG','WT IgG')], add.names = c('N8KO IgG','WT IgG'))

write_rds(cellchat.apd1,'cc.apd1.rds')

write_rds(cellchat.igg,'cc.igg.rds')




result <- read_rds('cc.result.rds')



gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2










weight.max <- getMaxWeight(result, attribute = c("idents","count"))
par(mfrow = c(2,2), xpd=TRUE)
for (i in 1:length(result)) {
  netVisual_circle(result[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(result)[i]))
}


weight.max <- getMaxWeight(result, attribute = c("idents","weight"))
par(mfrow = c(2,2), xpd=TRUE)
for (i in 1:length(result)) {
  netVisual_circle(result[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 0.3, title.name = paste0("Strength of interactions - ", names(result)[i]))
}







gg1 <- netVisual_heatmap(cellchat,
                         comparison = c('WT IgG','N8KO IgG'),
                         title.name = 'WT IgG_vs_N8KO IgG_num_of_diff_interactions')

gg2 <- netVisual_heatmap(cellchat,
                         comparison = c('WT αPD1','N8KO αPD1'),
                         title.name = 'WT αPD1_vs_N8KO αPD1_num_of_diff_interactions')
#> Do heatmap based on a merged object
p <- (gg1 + gg2) + plot_layout(ncol = 2)

ggsave('heatmap_diff_interactions.png',p)





result <- sapply(result,function(x) subsetCellChat(x,idents.use = c('CD8 T cell',
                                                    'CD4 T cell',
                                                    'CD4 Treg cell',
                                                    'Macrophage',
                                                    'NK cell')))

num.link <- sapply(result, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(result)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(result[[i]], 
                                               title = names(result)[i], 
                                               weight.MinMax = weight.MinMax)
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
patchwork::wrap_plots(plots = gg) & xlim(2,9) & ylim(2,12) & 
  geom_vline(xintercept = 5,linetype='dashed',alpha=0.4) &
  geom_hline(yintercept = 6,linetype='dashed',alpha=0.4)



names(result)


plots <- list(
netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "NK cell", 
                                     comparison = c(4,2)) ,

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "NK cell", 
                                     comparison = c(1,3)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "CD8 T cell", 
                                     comparison = c(4,2)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "CD8 T cell", 
                                     comparison = c(1,3)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "Macrophage", 
                                     comparison = c(4,2)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "Macrophage", 
                                     comparison = c(1,3)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "Tumor cell", 
                                     comparison = c(4,2)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "Tumor cell", 
                                     comparison = c(1,3)),


netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "CD4 T cell", 
                                     comparison = c(4,2)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "CD4 T cell", 
                                     comparison = c(1,3)),


netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "DCs", 
                                     comparison = c(4,2)),

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "DCs", 
                                     comparison = c(1,3))

)

plots <- lapply(plots,function(x) x+
  scale_fill_manual(labels = c("Shared", "WT only",'N8KO only'),values = c('#383838','#17bdc2','#f8827a'))+
  scale_color_manual(labels = c("Shared", "WT only",'N8KO only'),values = c('#383838','#17bdc2','#f8827a'))
)

legend <- get_legend(plots[[12]])

plots <- lapply(plots,function(x) x+theme(legend.position = 'none'))

p <- patchwork::wrap_plots(plots,ncol = 3)


ggsave('interactions.png',p,width = 14,height =18)
ggsave('interactions.legend.png',legend)











c <- netVisual_bubble(cellchat, sources.use = 'Macrophage', 
                 targets.use = c('T cell'),  
                 comparison = c(1,3),
                 max.dataset = 3,
                 thresh = 0.01,
                 angle.x = 45,
                 remove.isolate = T,return.data = T)[[1]]



c <- netVisual_bubble(cellchat, sources.use = 'Epithelial', 
                      targets.use = c('T cell'),  
                      comparison = c(3,4),
                      max.dataset = 3,
                      thresh = 0.01,
                      angle.x = 45,
                      remove.isolate = T,return.data = T)[[1]]



netVisual_bubble(cellchat, sources.use = 'T cell', 
                 targets.use = c('Epithelial'),  
                 comparison = c(3,4),
                 max.dataset = 3,
                 thresh = 0.01,
                 angle.x = 45,
                 remove.isolate = T,return.data = T)



netVisual_bubble(cellchat, sources.use = 'Myeloid', 
                 targets.use = c('T cell'),  
                 comparison = c(3,4),
                 max.dataset = 3,
                 thresh = 0.001,
                 angle.x = 45,
                 remove.isolate = T,return.data = T)

netVisual_bubble(cellchat, sources.use = 'DCs', 
                 targets.use = c('T cell'),  
                 comparison = c(3,4),
                 max.dataset = 3,
                 thresh = 0.001,
                 angle.x = 45,
                 remove.isolate = T,return.data = T)



netVisual_bubble(cellchat, sources.use = 'Macrophage', 
                 targets.use = c('CD8 T cell'),  
                 comparison = c(1,3),
                 max.dataset = 3,
                 thresh = 0.001,
                 angle.x = 45,
                 remove.isolate = T,return.data = T)


netVisual_bubble(cellchat, sources.use = 2, 
                 targets.use = c(1,3),  
                 comparison = c(4, 2), 
                 angle.x = 45,
                 remove.isolate = T)





########### Increased/Decreased LR analysis




netVisual_bubble(cellchat, 
                        sources.use = 2, 
                        targets.use = c(1,3),  
                        comparison = c(2,4), 
                        max.dataset = 4, 
                        title.name = paste0("Increased signaling in ",names(result)[4]), 
                        angle.x = 45, 
                        remove.isolate = T)

netVisual_bubble(cellchat, 
                 sources.use = 2, 
                 targets.use = c(1,3),  
                 comparison = c(1,3), 
                 max.dataset = 1, 
                 title.name = paste0("Increased signaling in ",names(result)[1]), 
                 angle.x = 45, 
                 remove.isolate = T)



netVisual_bubble(cellchat, 
                 sources.use = 2, 
                 targets.use = c(1,3),  
                 comparison = c(2,4),
                        max.dataset = 2, 
                        title.name = paste0("Decreased signaling in ",names(result)[4]), 
                        angle.x = 45, 
                        remove.isolate = T)



netVisual_bubble(cellchat, 
                 sources.use = 2, 
                 targets.use = c(1,3),  
                 comparison = c(1,3),
                 max.dataset = 3, 
                 title.name = paste0("Decreased signaling in ",names(result)[1]), 
                 angle.x = 45, 
                 remove.isolate = T)



########## DEG - LR - enrichment analysis











DotPlot(obj.macro,c( 'Cd36','Cpt1a'),group.by='group')+
  ggtitle('Macrophage expression by group')+
  scale_color_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))+
  
  
  DotPlot(obj.macro,c( 'Cd36', 'Cpt1a', 'Srebf1','Srebf2', 'Acsf2', 'Txnrd1','Nfe2l2'),group.by='group')+
  ggtitle('Tumor cell expression by group')+
  scale_color_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))











