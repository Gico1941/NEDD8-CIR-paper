library(tidyverse)
library(readxl)
library(Seurat)
library(spacexr)
library(SingleR)
library(scales)
library(patchwork)
options(timeout = 60000)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize= 48000*1024^2)
options(max.print = 10)
lapply(list.files("C:/bioinfo/R tools",full.names = T),source) %>% invisible()
library(reshape2)




cc.list <- read_rds('spatial-cell-chat.Macro_niche.rds')
cc.list <- sapply(cc.list,function(x) subsetCellChat(x,idents.use = c('CD8 T cell',
                                                                     'CD4 T cell',
                                                                     'CD4 Treg cell',
                                                                     'Macrophage',
                                                                     'DCs',
                                                                     'Tumor cell',
                                                                     'Fibroblast')))









dt <- lapply(names(cc.list), function(x){
  sub = cc.list[[x]]@net$prob %>% melt() %>% dcast(Var3 ~ Var1+Var2)
  rownames(sub) <- sub$Var3
  sub <- sub[,-1]
  colnames(sub) <- paste0(colnames(sub),' + ',x) 
  sub$rn <- rownames(sub)
  return(sub)
}  )

names(dt) <- names(cc.list)




cc_matrix <- Reduce(function(x, y) merge(x, y, by='rn',all=T), dt)

cc_matrix[is.na(cc_matrix)] <- 0

rownames(cc_matrix) <- cc_matrix$rn
cc_matrix <- cc_matrix[,-1]



meta <- data.frame(row.names = colnames(cc_matrix),
                   niche = colnames(cc_matrix) %>% str_remove('.+\\+ '),
                   pairs = colnames(cc_matrix) %>% str_remove(' \\+.+'),
                   group = colnames(cc_matrix) %>% str_remove('.+\\+ ') 
                   %>% str_remove(' [:digit:]+') 
)


######## wilcox test paired
# cc_matrix$gene<- rownames(cc_matrix)
# test.dt <- cc_matrix %>% melt()
# 
# test.dt <- merge(test.dt,meta, by.x = 'variable',by.y=0 )
# 
# test <- apply(cc_matrix,1,function(x) {
#                                       sapply(unique(meta$pairs),function(y) {
#                                         index.1 <- grep(paste0(y, ' \\+ N8KO'), colnames(cc_matrix) )
# 
#                                         index.2 <- grep(paste0(y, ' \\+ WT'),colnames(cc_matrix))
# 
# 
#                                         return ( wilcox.test(x[index.1],x[index.2]) )
# 
#                                       })
#                                       })
# 
# 
# 
# 
# b <- test[[1]]























niche.cc.obj <- CreateSeuratObject(counts = cc_matrix %>%as.matrix() ,
                                   data = cc_matrix %>%as.matrix(),
                                   meta.data = meta,min.features = 5,min.cells = 2)

write_rds(niche.cc.obj,'niche.cc.obj.rds')


niche.cc.obj <- read_rds('niche.cc.obj.rds')


niche.cc.obj <- ScaleData(niche.cc.obj)
niche.cc.obj <- RunPCA(niche.cc.obj, npcs = 50, features = rownames(niche.cc.obj))
ElbowPlot(niche.cc.obj)
niche.cc.obj <- FindNeighbors(niche.cc.obj, reduction = "pca", dims = 1:15)
niche.cc.obj <- FindClusters(niche.cc.obj, resolution = 0.3)

niche.cc.obj <- RunUMAP(niche.cc.obj, dims = 1:15,seed.use = 123)


p1 <-DimPlot(niche.cc.obj,group.by = 'group')
p2 <-DimPlot(niche.cc.obj,group.by = 'pairs')+ theme(legend.position = 'none')
p3 <-DimPlot(niche.cc.obj,label = T)
p4 <- DimPlot(niche.cc.obj,group.by = 'niche') + theme(legend.position = 'none')

p1+p2+p3+p4

features <-  Features(niche.cc.obj)[intersect(grep('H2-',Features(niche.cc.obj),invert = T),
                                              grep('MIF',Features(niche.cc.obj),invert = T))]


niche.cc.obj$idents <- paste0(niche.cc.obj$pairs,'--',niche.cc.obj$group)
Idents(niche.cc.obj) <- 'idents'


mks.raw <- FindAllMarkers(niche.cc.obj,features = features)
mks.raw[,c('pair','group')] <- list(str_remove(mks.raw$cluster,'--.+'),str_remove(mks.raw$cluster,'.+--'))
mks.raw[,c('sender','receiver')] <- list(str_remove(mks.raw$pair,'_.+'),str_remove(mks.raw$pair,'.+_'))



pairs.plot <- c('Macrophage_CD8 T cell',
           'Macrophage_CD4 T cell',
           'CD4 Treg cell_CD8 T cell',
           #'Tumor cell_Macrophage',
           #'Fibroblast_Macrophage',
           'CD8 T cell_Macrophage',
           'CD4 T cell_Macrophage',
           'Macrophage_CD4 T cell',
           'Macrophage_CD4 Treg cell',
           'DCs_CD8 T cell',
           'DCs_CD4 T cell'
           
           
           )


genes.remove <- c('APP-CD74')




mks <- mks.raw %>% filter( p_val_adj <0.01 & pct.1>0.01 & avg_log2FC>1 & (pair %in% pairs.plot) )

genes <- mks$gene %>% unique() %>% str_remove(genes.remove)


ggplot(mks,aes(x=pair,y=gene,colour = avg_log2FC,size = -log10(p_val_adj)))+
  facet_wrap(~group)+
  geom_point()+
  scale_colour_gradientn(colors = c('#EEEEEF','#E0191B'))+
  theme_bw()+
  theme(axis.text.x = element_text(angle = -90))




p1 <- DotPlot(niche.cc.obj %>% 
                subset(group=='WT_aPD1' & pairs %in% pairs.plot),
              features = genes,group.by = 'pairs',scale = F)+
  coord_flip()+
  scale_colour_gradientn(colors = c('#EEEEEF','#E0191B'),name = 'Avg Comm Prob',
                         limits = c(0,0.04))+
  ggtitle('WT_aPD1')


p2 <-  DotPlot(niche.cc.obj %>% 
                 subset(group=='N8KO_aPD1'& pairs %in% pairs.plot),
               features = genes,group.by = 'pairs',scale = F)+
  coord_flip()+
  scale_colour_gradientn(colors = c('#EEEEEF','#E0191B'),name = 'Avg Comm Prob',
                         limits = c(0,0.04))+
  ggtitle('N8KO_aPD1')


p1+p2 & theme_bw()&  
  theme(axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = -90))












DotPlot(niche.cc.obj %>% 
          subset(pairs %in% pairs.plot),
        features = genes,group.by = 'idents',scale = T)+
  coord_flip()+
  scale_colour_gradientn(colors = c('#EEEEEF','#fa4c4c'),name = 'Avg Comm Prob')+
  theme_bw()+  
  theme(axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = -90))

















####### only the senders
# 
# niche.cc.obj@meta.data[,c('sender','receiver')] <- list(str_remove(niche.cc.obj$pairs,'_.+'),str_remove(niche.cc.obj$pairs,'.+_'))
# niche.cc.obj$idents <- paste0(niche.cc.obj$sender,'--',niche.cc.obj$group)
# Idents(niche.cc.obj) <- 'idents'
# 
# 
# mks.raw <- FindAllMarkers(niche.cc.obj,features = features)
# mks.raw[,c('pair','group')] <- list(str_remove(mks.raw$cluster,'--.+'),str_remove(mks.raw$cluster,'.+--'))
# 
# mks <- mks.raw %>% filter( p_val_adj <0.01 & pct.1>0.01 & avg_log2FC>1)
# 
# genes <- mks$gene %>% unique() %>% str_remove(genes.remove)
# 
# 
# 
# p1 <- DotPlot(niche.cc.obj %>% 
#                 subset(group=='WT_aPD1' ),
#               features = genes,group.by = 'sender',scale = F)+
#   coord_flip()+
#   scale_colour_gradientn(colors = c('#EEEEEF','#E0191B'),name = 'Avg Comm Prob',
#                          limits = c(0,0.04))+
#   ggtitle('WT_aPD1')
# 
# 
# p2 <-  DotPlot(niche.cc.obj %>% 
#                  subset(group=='N8KO_aPD1'& pairs %in% pairs.plot),
#                features = genes,group.by = 'sender',scale = F)+
#   coord_flip()+
#   scale_colour_gradientn(colors = c('#EEEEEF','#E0191B'),name = 'Avg Comm Prob',
#                          limits = c(0,0.04))+
#   ggtitle('N8KO_aPD1')
# 
# 
# p1+p2 & theme_bw()&  
#   theme(axis.text = element_text(size = 12),
#         axis.text.x = element_text(angle = -90))












































test.s <- sapply(niche.cc.obj$pairs %>% unique(), function(x) {
  
  dt <- niche.cc.obj %>% subset(pairs == x)
  
  Idents(dt) <- 'group'
  
  
  mks <- FindAllMarkers(dt,features = features ,
                        min.pct = 0.01)
  #if(nrow(mks)>0){
    #mks <- mks %>% filter(p_val_adj <0.01 & pct.1>0.1 & avg_log2FC>0)
    return(mks)
  #}
  
 
})



k<-test.s[[2]]
l<-do.call('rbind',test.s)

write_csv2(l,'cc.csv')

plot.cc <- mks %>% group_by(cluster) %>% top_n(1,avg_log2FC)

plot.matrix <- cc_matrix[plot.cc$gene %>% str_replace_all('-','_'),]


plot.matrix <- apply(plot.matrix,1,function(x) rescale(x,to=c(0,1))) %>% t() %>% melt()

plot.matrix$pair <- plot.matrix$Var2 %>% str_remove(' \\+.+')
plot.matrix$group <- plot.matrix$Var2 %>% str_remove('.+\\+ ') %>% str_remove(' [:digit:]+')
plot.matrix$niche <- plot.matrix$Var2 %>% str_remove('.+\\+ ')

ggplot(plot.matrix,aes(x=niche,y=Var1,fill = value))+geom_tile()






niche.cc.obj$ident <- paste(niche.cc.obj$group,niche.cc.obj$pairs)

Idents(niche.cc.obj) = 'ident'
mks <- FindAllMarkers(niche.cc.obj,features = Features(niche.cc.obj)[grep('H2-',Features(niche.cc.obj),invert = T)],
                      min.pct = 0.1)

mks <- mks %>% filter(p_val_adj <0.01&pct.1>0.1&avg_log2FC>0)

write_csv2(mks,'cc.mks.csv')

table(mks$cluster)



plot.mks <- rbind( mks %>% group_by(cluster) %>% top_n(5,avg_log2FC),
                   mks %>% group_by(cluster) %>% top_n(5,-avg_log2FC)) %>% unique()



write_csv2(mks,'cc.mks.uni.csv')


unique(plot.mks$gene)



## cluster niche pct
pct <- niche.cc.obj@meta.data[,c('niche','seurat_clusters')] %>% table() %>% prop.table(margin = 2) %>% melt()

ggplot(pct,aes(x=seurat_clusters,y=value,fill=ifelse(value>0.05, niche,NA)))+
  geom_bar(stat = 'identity')+ theme(legend.position = 'none')











#########

k<-niche.cc.obj@meta.data %>%filter(seurat_clusters==8) 

k<-niche.cc.obj@meta.data %>%filter(seurat_clusters==5) 

options(max.print = 30)

c<- k[,c('niche')] %>% table()








































########################################

result <- read_rds('Macro_spatial_cc_group_integrated.rds')
result <- sapply(result,function(x) subsetCellChat(x,idents.use = c('CD8 T cell',
                                                                    'CD4 T cell',
                                                                    'CD4 Treg cell',
                                                                    'Macrophage',
                                                                    'Tumor cell',
                                                                    'Fibtoblast',
                                                                    'DCs',
                                                                    'NK cell')))
result <- sapply(result, netAnalysis_computeCentrality)



cellchat <- mergeCellChat(result,add.names =names(result))



gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2





gg2 <- netVisual_heatmap(cellchat,
                         comparison = c('WT_aPD1','N8KO_aPD1'),
                         measure = c('weight'),
                         slot.name = 'net',
                         title.name = 'WT αPD1_vs_N8KO αPD1_num_of_diff_interactions')

#> Do heatmap based on a merged object
p <- (gg1 + gg2) + plot_layout(ncol = 2)

ggsave('heatmap_diff_interactions.png',p)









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
patchwork::wrap_plots(plots = gg) & xlim(0,3) & ylim(0,3) & 
  geom_vline(xintercept = 1.5,linetype='dashed',alpha=0.4) &
  geom_hline(yintercept = 1.5,linetype='dashed',alpha=0.4)







netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "Macrophage", 
                                     comparison = c(1,2))

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "CD4 T cell", 
                                     comparison = c(1,2))

netAnalysis_signalingChanges_scatter(cellchat, 
                                     idents.use = "CD8 T cell", 
                                     comparison = c(1,2))





netVisual_bubble(cellchat, sources.use = 'CD4 T cell', 
                 targets.use = c('Macrophage'),  
                 comparison = c(1,2),
                 max.dataset = 1,
                 thresh = 1,
                 angle.x = 45,
                 remove.isolate = T,return.data = T)



netVisual_bubble(cellchat, 
                 sources.use = 2, 
                 targets.use = c(1,3),  
                 comparison = c(1,2), 
                 max.dataset = 1, 
                 title.name = paste0("Increased signaling in ",names(result)[1]), 
                 angle.x = 45, 
                 remove.isolate = T)













