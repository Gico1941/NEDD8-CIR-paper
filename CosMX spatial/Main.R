library(tidyverse)
library(readxl)
library(Seurat)
library(spacexr)
library(SingleR)
library(scales)
options(timeout = 60000)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize= 48000*1024^2)
options(max.print = 10)
lapply(list.files("C:/bioinfo/R tools",full.names = T),source) %>% invisible()

# library(patchwork)
# library(splitstackshape)
# library(patchwork)
# library(hexbin)
# library(stringr)
# library(reshape2)
# library(reticulate)
# library(gridExtra)
# library(ComplexHeatmap)
# library(geneconverter)
# library(scales)
# library(SingleCellExperiment)
# library(slingshot)
# library(Polychrome)
# library(ggbeeswarm)
# library(ggthemes)
# library(RColorBrewer)
# 
# library(colorspace)

# lapply(list.files("C:/bioinfo/R tools",full.names = T),source) %>% invisible()



obj1 <- readRDS('seuratObject_241127_Yumeng.1.RDS')

obj2 <- readRDS('seuratObject_241127_Yumeng.2.RDS')

obj <- merge(obj1,obj2,merge.data = T,merge.dr = T)


write_rds(obj,'seuratObject_241127_Yumeng.all.RDS')

obj <- read_rds('seuratObject_241127_Yumeng.all.RDS')


obj <- obj%>% subset(qcCellsFlagged == F &
                       qcFlagsFOV == 'Pass' &
                       qcFlagsCellPropNeg == 'Pass' &
                       qcFlagsCellComplex == 'Pass' & 
                       qcFlagsCellArea == 'Pass' &
                       qcFlagsCellCounts == 'Pass')


obj$group <- 'None'


obj$group[which(obj$fov %in% c(1:66) & obj$slide_ID_numeric == 1)] <- 'N8KO_aPD1'
obj$group[which(obj$fov %in% c(67:161) & obj$slide_ID_numeric == 1)] <- 'WT_IgG'

obj$group[which(obj$fov %in% c(1:67) & obj$slide_ID_numeric == 2)] <- 'N8KO_IgG'
obj$group[which(obj$fov %in% c(68:169) & obj$slide_ID_numeric == 2)] <- 'WT_aPD1'




write_rds(obj,"seuratObject_241127_Yumeng.all.filtered.RDS")


c<-obj@meta.data[,c('slide_ID_numeric','fov')] %>% unique()

# obj$group %>% table()
# obj$sample %>% table()



obj <- read_rds("seuratObject_241127_Yumeng.all.filtered.RDS")

obj$group %>% unique()

#### assign general cell identity 

Idents(obj) <- obj@meta.data$RNA_nbclust_fef3510a.15e7.40d2.bf06.5e9899a4cd9a_1_clusters

DimPlot(obj,reduction = "approximateumap_8780619e.80bd.4225.aa00.e41e554b5832_1")

DotPlot(obj,c('Ptprc',
              'Ncr1','Nkg7','Klrb1c','Ncam1',
              'Krt8','Krt19','Epcam',
              'Il3ra','Tcf7','Plac8',
              'Pecam1','Cav1','Eng',
              'Col1a1','Col1a2','Col3a1','Col6a1','Col6a2','Fap',
              'Cd80','Cd68','Cd14','Itgax','Itgam','Csf1r',
              'C1qa','C1qb',
              'Prf1','Gzmb','Gzma',
              'Cd8a','Cd8b1','Cd3d','Cd3e',
              'Cd4','Foxp3','Il2ra'))+
  scale_colour_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))



######### SingleR

library(scRNAseq)
library(celldex)

obj.test <- as.SingleCellExperiment(obj)

ref <- celldex::MouseRNAseqData()

#ref$label.main %>% unique()

pred.obj <- SingleR(test = obj.test, ref = ref, assay.type.test=1,
                     labels = ref$label.main)


## save progress
#write_rds(pred.obj,'singleR-predict.rds')
pred.obj <- read_rds('singleR-predict.rds')
obj <- read_rds("seuratObject_241127_Yumeng.all.filtered.RDS")

obj$singleR_pre <- pred.obj$labels
#plot.dt <- obj@meta.data[,c('sample','singleR_pre')] %>% group_by(sample) %>% table() %>% prop.table(margin = 1)
plot.dt <- obj@meta.data[,c('singleR_pre')] %>% table() %>% prop.table() %>% data.frame()
colnames(plot.dt)[1] <- 'celltype'

cells_2_keep <- plot.dt %>% filter(Freq>0.015) %>% select(celltype)

obj <- obj %>% subset(singleR_pre %in% cells_2_keep$celltype)

## C1qa expression assign as macrophage & fov 67 is on the edge
obj$singleR_pre[which(obj$singleR_pre %in% c('Macrophages','Monocytes'))] <- 'Macrophages'

## plots
highlight <- 'Macrophages'

obj$highlight <- 'others'
obj$highlight[which(obj$singleR_pre == highlight)] <- highlight

obj$highlight[which(obj$singleR_pre == 'Epithelial cells')] <- 'Epithelial cells'



plot.list <- list(

ImageDimPlot(obj %>% subset(sample == 'N8KO_aPD1_1' & fov!=67),
             group.by = 'highlight',
             dark.background=T,crop = T,combine = T,
             cells = obj %>% subset(sample == 'N8KO_aPD1_1' & fov!=67) %>% Cells())+ggtitle('N8KO_aPD1_1'),


ImageDimPlot(obj %>% subset(sample == 'N8KO_aPD1_2' ),
             group.by = 'highlight',
             dark.background=T,crop = T,combine = T,
             cells = obj %>% subset(sample == 'N8KO_aPD1_2' ) %>% Cells())+ggtitle('N8KO_aPD1_2'),


ImageDimPlot(obj %>% subset(sample == 'WT_aPD1_1' ),
             group.by = 'highlight',
             dark.background=T,crop = T,combine = T,
             cells = obj %>% subset(sample == 'WT_aPD1_1'  ) %>% Cells())+ggtitle('WT_aPD1_1'),

ImageDimPlot(obj %>% subset(sample == 'WT_aPD1_2' & (fov %in% c(66,67)==F)),
             group.by = 'highlight',
             dark.background=T,crop = T,combine = T,
             cells = obj %>% subset(sample == 'WT_aPD1_2'  & (fov %in% c(66,67)==F) ) %>% Cells())+ggtitle('WT_aPD1_2')
)





# Addmodule score
sig <- read_xlsx('signature.xlsx')
obj <- calculate_sig(obj,sig,split.by = ',',h2m_conversion = F,ctrl = 5)

signatures.mm <- obj[[2]]
obj <- obj[[1]]


ImageFeaturePlot(obj %>% subset(sample == 'WT_aPD1_2' & (fov %in% c(66,67)==F) & highlight!='others' & fov %in% c(110:119)),
                 features = names(signatures.mm),
                 dark.background=T,crop = T,combine = T)

avg_heatmap(obj,names(signatures.mm),group_by = 'sample')

VlnPlot(obj,names(signatures.mm),group.by = 'singleR_pre',pt.size = 0,split.by = 'sample')
#Area_dt <- obj@meta.data[,c('singleR_pre','Area')] %>% group_by(singleR_pre) %>% aggregate(Area~singleR_pre,FUN=mean)










c<- obj@assays$RNA@data



DotPlot(obj ,c('Ptprc',
               'Ncr1','Nkg7','Klrb1c','Ncam1',
               'Krt8','Krt19','Epcam',
               'Il3ra','Tcf7','Plac8',
               'Pecam1','Cav1','Eng',
               'Col1a1','Col1a2','Col3a1','Col6a1','Col6a2','Fap',
               'Cd80','Cd68','Cd14','Itgax','Itgam','Csf1r',
               'C1qa','C1qb',
               'Prf1','Gzmb','Gzma',
               'Cd8a','Cd8b1','Cd3d','Cd3e',
               'Cd4','Foxp3','Il2ra'),group.by = 'singleR_pre')+
  scale_colour_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))





DimPlot(obj,reduction = "approximateumap_8780619e.80bd.4225.aa00.e41e554b5832_1",group.by = 'singleR_pre')

#pred.obj%>%rownames() == obj@meta.data%>%rownames()



##### RCTD
## reference
### both the scRNAseq and Spatial should be un-transformed raw counts


obj <- read_rds("seuratObject_241127_Yumeng.all.filtered.RDS")
ref.obj <- read_rds('../irineos_mice_scRNA_final_version/cleaned.cells.rds')


sub_meta <- ref.obj@meta.data[,c('celltype','nCount_SCT')] %>% as.data.frame()
colnames(sub_meta)[1] <- 'celltype'


sub_meta$cellname <- sub_meta%>%rownames()

sub_index <-  sub_meta  %>%
                      group_by(celltype) %>% slice_sample(n=300,replace=F)
  

  

sub.ref.obj <- ref.obj[,sub_index$cellname]



ct <- sub.ref.obj$celltype %>% str_replace('/','_') %>%as.factor()

DefaultAssay(sub.ref.obj) <- 'RNA'

sub.ref.obj$celltype <- ct

sub.ref.obj[['SCT']] <- NULL


ref.counts <- GetAssayData(sub.ref.obj,assay = 'RNA',layer = 'counts')
names(ct) <- colnames(sub.ref.obj)

ref.nUMI <- sub.ref.obj$nCount_RNA
names(ref.nUMI) <- colnames(sub.ref.obj)

ref <- Reference(ref.counts,ct ,ref.nUMI)

## query
query.counts <- GetAssayData(obj,assay = 'RNA',layer = 'counts')
query.coord <- GetTissueCoordinates(obj,image = 'X241127_Yumeng.1') %>% 
  rbind(GetTissueCoordinates(obj,image = 'X241127_Yumeng.2'))

rownames(query.coord) <- query.coord$cell
query.coord$cell <- NULL

query <- SpatialRNA(query.coord,query.counts,colSums(query.counts))

# ##  QC 1. avg counts
# pt <- colSums(query.counts) %>% as.data.frame()
# ggplot(pt,aes(y=.))+geom_boxplot()
# 
# #1. avg features
# pt <- c()
# 
# for(x in 1:1000){
#   pt <- c(pt,length(which(query.counts[,x] != 0))) 
# }
# 
# ggplot(pt %>% as.data.frame(),aes(y=.))+geom_boxplot()
# 



## run RCTD


RCTD <- create.RCTD(query,ref,max_cores = 12)

rm(list = ls()[ls() != 'RCTD'])
gc()
library(spacexr)

RCTD <- run.RCTD(RCTD,doublet_mode = 'doublet')



saveRDS(RCTD,'RCTD.rds')


#################

obj <- read_rds("seuratObject_241127_Yumeng.all.filtered.RDS")
RCTD <- read_rds('RCTD.rds')


re.df <- RCTD@results$results_df
re <- re.df$first_type
names(re) <- rownames(re.df)

levels(re) <- c(levels(re),'Unassigned')

obj$celltype_rctd <- re
obj$celltype_rctd[is.na(obj$celltype_rctd)] <- 'Unassigned'


#obj <- obj[,(is.na(obj$celltype_rctd) == F)]

write_rds(obj,'obj_RCTD_assigned_cell_type.rds')







Idents(obj) <- 'celltype_rctd'
mks <- FindAllMarkers(obj)
mks$gene <- rownames(mks)
mks$gene <- lapply(mks$gene,function(x) strsplit(x,'\\.')[[1]][1]) %>% unlist()


write_csv2(mks,'celltype_markers.csv')





















############# plotting 

obj <- read_rds('obj_RCTD_assigned_cell_type.new.rds')


DefaultBoundary(obj[["X241127_Yumeng.1"]]) <- 'segmentation'
DefaultBoundary(obj[["X241127_Yumeng.2"]]) <- 'segmentation'


DimPlot(obj,group.by = 'celltype_rctd',reduction = "approximateumap_b52b5f69.4508.48e8.808f.8da283c6b43c_1")

table(obj$celltype_rctd)

DotPlot(obj,c('Ptprc',
              'Ncr1','Nkg7','Klrb1c','Ncam1',
              'Krt8','Krt19','Epcam',
              'Il3ra','Tcf7','Plac8',
              'Pecam1','Cav1','Eng',
              'Col1a1','Col1a2','Col3a1','Col6a1','Col6a2','Fap',
              'Cd80','Cd68','Cd14','Itgax','Itgam','Csf1r',
              'C1qa','C1qb',
              'Prf1','Gzmb','Gzma',
              'Cd8a','Cd8b1','Cd3d','Cd3e',
              'Cd4','Foxp3','Il2ra'),group.by = 'celltype_rctd')+
  scale_colour_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))

table(obj$celltype_rctd)



obj$cells.show <- obj$celltype_rctd %>% 
  str_replace_all(c('DCs' = 'others',
                    'Endothelial cell' = 'others',
                    'Mast cell' = 'others',
                    "NK cell" = 'T_NK cell',
                    "T cell" = 'T_NK cell'))

obj$cells.show <- factor(obj$cells.show,levels= c("Macrophage_Monocyte",
                                                             "Fibroblast",
                                                             "Epithelial cell",
                                                             'T_NK cell',
                                                             "others",
                                                             'unassigned')) 





p <- ImageDimPlot(sub.obj %>% subset(slide_ID_numeric == 1 & fov %in% c(1:66) ),group.by = 'cells.show',
             cols = c('#EC6363','#63A5EC','#6BCC5E','#E7E07A','#BB7AE7','#CECECE'),coord.fixed = T,size = 0.1)
ggsave('N8KO_aPD1.svg',p)

p <- ImageDimPlot(sub.obj %>% subset(slide_ID_numeric == 1 & fov %in% c(67:169) ),group.by = 'cells.show',
             cols = c('#EC6363','#63A5EC','#6BCC5E','#E7E07A','#BB7AE7','#CECECE'),coord.fixed = T,size = 0.1)
ggsave('WT_IgG.svg',p)
  
p <- ImageDimPlot(sub.obj %>% subset(slide_ID_numeric == 2 & fov %in% c(1:67 ) ),group.by = 'cells.show',
             cols = c('#EC6363','#63A5EC','#6BCC5E','#E7E07A','#BB7AE7','#CECECE'),coord.fixed = T,size = 0.1)

ggsave('N8KO_IgG.svg',p)

  
p <- ImageDimPlot(sub.obj %>% subset(slide_ID_numeric == 2 & fov %in% c(68:161) ),group.by = 'cells.show',
             cols = c('#EC6363','#63A5EC','#6BCC5E','#E7E07A','#BB7AE7','#CECECE'),coord.fixed = T,size = 0.1)

ggsave('WT_aPD1.svg',p)


#ggsave('cell_idents.svg',p,height = 24,width = 30)


p1<- ImageDimPlot(obj %>% subset((celltype_rctd %in% c('Macrophage_Monocyte','T cell','NK cell' ))
                            & (group == 'WT_aPD1')),group.by = 'celltype_rctd',
             ,coord.fixed = T,
             cols = c('#EC6363','#63A5EC','#6BCC5E'))+
  ggtitle('WT_aPD1')
  
p2<-  ImageDimPlot(obj %>% subset((celltype_rctd %in% c('Macrophage_Monocyte','T cell','NK cell' ))
                              & (group == 'N8KO_aPD1')),group.by = 'celltype_rctd',
               ,coord.fixed = T,
               cols = c('#EC6363','#63A5EC','#6BCC5E'))+
    ggtitle('N8KO_aPD1')
  
p3<-  ImageDimPlot(obj %>% subset((celltype_rctd %in% c('Macrophage_Monocyte','T cell','NK cell' ))
                              & (group == 'WT_IgG')),group.by = 'celltype_rctd',
               ,coord.fixed = T,
               cols = c('#EC6363','#63A5EC','#6BCC5E'))+
    ggtitle('WT_IgG')
  
p4<-  ImageDimPlot(obj %>% subset((celltype_rctd %in% c('Macrophage_Monocyte','T cell','NK cell' ))
                              & (group == 'N8KO_IgG')),group.by = 'celltype_rctd',
               ,coord.fixed = T,
               cols = c('#EC6363','#63A5EC','#6BCC5E'))+
    ggtitle('N8KO_IgG')

p <- p1+p2+p3+p4


ggsave('all.svg',p,width=20,height=20)












## cell pct plot   
plot.dt <- sub.obj@meta.data[,c('sample','celltype_rctd')] %>% group_by(sample) %>% table() %>% prop.table(margin = 1)

ImageDimPlot(sub.obj %>%subset(sample =='N8KO_aPD1_1'),group.by = 'celltype_rctd')



ImageDimPlot(sub.obj %>%subset(sample =='N8KO_aPD1_2'),group.by = 'celltype_rctd')+
  theme_bw()

ImageDimPlot(sub.obj %>%subset(sample =='WT_aPD1_1'),group.by = 'celltype_rctd')

ImageDimPlot(sub.obj %>%subset(sample =='WT_aPD1_2'),group.by = 'celltype_rctd')

ImageDimPlot(sub.obj %>%subset(slide_ID_numeric == 1),group.by = 'celltype_rctd')

ImageDimPlot(sub.obj %>%subset(slide_ID_numeric == 2),group.by = 'celltype_rctd')

Idents(sub.obj) <-'group'

mks <- FindMarkers(sub.obj %>% subset(celltype_rctd == 'Macrophage_Monocyte'),ident.1='N8KO_aPD1',ident.2='WT_aPD1')

obj1 <- LoadNanostring('raw/flatFiles/241127_Yumeng1',fov = '241127.Yumeng1')
#obj%>%colnames()
meta <- read.csv('raw/flatFiles/241127_Yumeng1/241127_Yumeng1_metadata_file.csv.gz')

#meta$cell_ID
#meta$fov

obj <- AddMetaData(obj,meta)

write_rds(obj,'raw.slide1.rds')


obj <- read_rds('raw.slide1.rds')


obj <- obj%>% subset(qcCellsFlagged == F &
                     qcFlagsFOV == 'Pass' &
                     qcFlagsCellPropNeg == 'Pass' &
                     qcFlagsCellComplex == 'Pass' & 
                     qcFlagsCellArea == 'Pass' &
                     qcFlagsCellCounts == 'Pass')

obj <- obj %>% SCTransform(assay = 'Nanostring',clip.range=c(-10,10))

obj <- obj %>%
  RunPCA(assay = "SCT", npcs = 50)%>%
  RunUMAP(dims = 1:20,seed.use = 123,reduction='pca')%>%
  FindNeighbors( dims = 1:20, reduction = "pca",nn.method = "rann")%>%
  FindClusters(resolution = c(0.3,0.8))
  


obj$group <- NA
obj$group[which(obj$fov %in% c(1:67))] <- 'N8KO_aPD1'
obj$group[which(obj$fov %in% c(68:169))] <- 'WT_aPD1'

obj$sample <- NA
obj$sample[which(obj$fov %in% c(1:67))] <- 'N8KO_aPD1_1'
obj$sample[which(obj$fov %in% c(68:169))] <- 'WT_aPD1_1'

write_rds(obj,'preprocessed.slide1.rds')




obj <- LoadNanostring('raw/flatFiles/241127_Yumeng2',fov = '241127.Yumeng2')
#obj%>%colnames()
meta <- read.csv('raw/flatFiles/241127_Yumeng2/241127_Yumeng2_metadata_file.csv.gz')

#meta$cell_ID
#meta$fov

obj <- AddMetaData(obj,meta)

write_rds(obj,'raw.slide2.rds')


DimPlot(obj)
obj <- read_rds('raw.slide2.rds')


obj <- obj%>% subset(qcCellsFlagged == F &
                       qcFlagsFOV == 'Pass' &
                       qcFlagsCellPropNeg == 'Pass' &
                       qcFlagsCellComplex == 'Pass' & 
                       qcFlagsCellArea == 'Pass' &
                       qcFlagsCellCounts == 'Pass')

obj <- obj %>% SCTransform(assay = 'Nanostring',clip.range=c(-10,10))

obj <- obj %>%
  RunPCA(assay = "SCT", npcs = 50)%>%
  RunUMAP(dims = 1:20,seed.use = 123,reduction='pca')%>%
  FindNeighbors( dims = 1:20, reduction = "pca",nn.method = "rann")%>%
  FindClusters(resolution = c(0.3,0.8))

obj$group <- NA
obj$group[which(obj$fov %in% c(1:65))] <- 'N8KO_aPD1'
obj$group[which(obj$fov %in% c(66:161))] <- 'WT_aPD1'


obj$sample <- NA
obj$sample[which(obj$fov %in% c(1:65))] <- 'N8KO_aPD1_2'
obj$sample[which(obj$fov %in% c(66:161))] <- 'WT_aPD1_2'



write_rds(obj,'preprocessed.slide2.rds')




### slide 1

obj <- read_rds('preprocessed.slide1.rds')
DimPlot(obj,split.by = 'sample')



obj <- read_rds('preprocessed.slide2.rds')






















#write_rds(obj,'preprocessed.slide1.rds')
obj <- read_rds('preprocessed.slide1.rds')

Markers <- read_xlsx('Markers_expressed.xlsx',skip = 1) 

# calculate signature
obj <- calculate_sig(obj,Markers,h2m_conversion=F)
signatures.mm <- obj[[2]]
obj <- obj[[1]]

















DotPlot(obj,c('Ptprc',
              'Krt8','Epcam','Egfr','Krt19',
              'Cd3d','Cd3e','Cd8a','Cd4',
              'Cd209a','Itgax','Ccr7','Cd74','H2-Aa',
              'Itgam','Cd14','C1qa','C1qb',
              'Nkg7','Ncr1', "Klrk1", "Ncam1",
              'Col4a1','Col1a2','Col5a2'))+
  scale_color_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))

















Idents(obj) <- 'SCT_snn_res.0.8'
obj <- obj %>% subset(SCT_snn_res.0.8 %in% c(9,8,7,6,4,3,25,22,13))
obj  <- obj  %>%
  RunPCA(assay = "SCT", npcs = 50)%>%
  RunUMAP(dims = 1:50,seed.use = 123,reduction='pca')%>%
  FindNeighbors( dims = 1:50, reduction = "pca")%>%
  FindClusters(resolution = c(0.8))



DotPlot(obj,c('Ptprc',
              'Krt8','Epcam','Egfr','Krt19',
              'Cd3d','Cd3e','Cd8a','Cd4',
              'Cd209a','Itgax','Ccr7','Cd74','H2-Aa',
              'Itgam','Cd14','C1qa','C1qb',
              'Nkg7','Ncr1', "Klrk1", "Ncam1",
              'Col4a1','Col1a2','Col5a2'))+
  scale_color_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))






sub_obj <- obj %>%subset(SCT_snn_res.0.8 %in% c(6,4,1,0,8,9))



Idents(sub_obj ) <- 'SCT_snn_res.0.8'

sub_obj   <- sub_obj   %>%
  RunPCA(assay = "SCT", npcs = 50)%>%
  RunUMAP(dims = 1:50,seed.use = 123,reduction='pca')%>%
  FindNeighbors( dims = 1:50, reduction = "pca")%>%
  FindClusters(resolution = c(0.8))











DimPlot(obj)
DimPlot(obj)




















model_path  <- '../Celltypist_models'
use_condaenv('celltypist')
celltypist = import('celltypist') 
scanpy= import('scanpy')
pandas= import('pandas')
numpy= import('numpy')

#Model_download(model_path )           ######### install models, only need to run once
#Model_list(model_path)                ######### list available models

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)

#r

c <- Runcelltypist(obj,model='Adult_Mouse_Gut',majority_voting = F)
























DimPlot(obj)


#obj <- readRDS('raw/Yumeng_first_13_12_2024_10_34_02_282/seuratObject_241127_Yumeng.2.RDS')


#obj1 <- read_rds('preprocessed.slide1.rds'


# Idents(obj) <- 'RNA_nbclust_96b50e34.6813.4c9d.9f72.19c6b58cde0e_1_clusters'
# DimPlot(obj,
#         reduction = 'approximateumap_8780619e.80bd.4225.aa00.e41e554b5832_1',
#         group.by = 'RNA_nbclust_96b50e34.6813.4c9d.9f72.19c6b58cde0e_1_clusters',label = T)

Idents(obj) <- 'RNA_nbclust_fef3510a.15e7.40d2.bf06.5e9899a4cd9a_1_clusters'

DimPlot(obj,
        reduction = 'approximateumap_8780619e.80bd.4225.aa00.e41e554b5832_1')

DimPlot(obj2,
        reduction = 'approximateumap_8780619e.80bd.4225.aa00.e41e554b5832_1')


# Idents(obj) <- 'nn_b677c4b4.aef1.40a7.9e0f.5db99cd37f74_1_cluster_cluster_de75e084.a086.4140.a6ac.5111b8fcd85d_1'
# 
# DimPlot(obj,
#         reduction = 'approximateumap_8780619e.80bd.4225.aa00.e41e554b5832_1',label = T,raster = F)+
#   xlab('UMAP_1')+
#   ylab('UMAP_2')




Markers <- read_xlsx('Markers_expressed.xlsx',skip = 1) 

# calculate signature
obj <- calculate_sig(obj,Markers,h2m_conversion=F)
signatures.mm <- obj[[2]]
obj <- obj[[1]]

p <- FeaturePlot(obj,names(signatures.mm),raster = F)&
  scale_color_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))

pdf('sda.pdf',width=24,height=24)
print(p)
dev.off()

VlnPlot(obj,names(signatures.mm),pt.size = 0)

Idents(obj) <- ''


VlnPlot(obj,c('Ptprc',
              'Krt8','Epcam','Egfr','Krt19',
              'Cd3d','Cd3e','Cd8a','Cd4',
              'Cd209a','Itgax','Ccr7','Cd74','H2-Aa',
              'Itgam','Cd14','C1qa','C1qb',
              'Nkg7','Ncr1', "Klrk1", "Ncam1",
              'Col4a1','Col1a2','Col5a2'),pt.size=0)

VlnPlot(predicted_data,names(signatures.mm),pt.size=0,group.by = 'typist_prediction')




DotPlot(obj,c('Ptprc',
              'Krt8','Epcam','Egfr','Krt19',
              'Cd3d','Cd3e','Cd8a','Cd4',
              'Cd209a','Itgax','Ccr7','Cd74','H2-Aa',
              'Itgam','Cd14','C1qa','C1qb',
              'Nkg7','Ncr1', "Klrk1", "Ncam1",
              'Col4a1','Col1a2','Col5a2'))+
  scale_color_gradientn(colors = c('#2760DA','#EEEEEF','#E0191B'))

DotPlot(obj,c('Col4a1','Col1a2','Col5a2'))



s <- obj

s <- AddModuleScore(s,features =  list(bxamx = c('Cd8a','Cd3d','Cd3e','Ptprc')),ctrl = 5,name = 'CD8T sig')

 




predicted.cell.pct <- table(predicted_data$typist_prediction) %>% prop.table() * 100 
plot.cell.types <- names(predicted.cell.pct)[predicted.cell.pct>1]
predicted_data <- predicted_data %>% subset(typist_prediction %in% plot.cell.types)



plot.list <- lapply(predicted_data$typist_prediction %>% unique(),
                    function(x){ predicted_data %>% 
                        DimPlot(cells.highlight = colnames(predicted_data)[predicted_data$typist_prediction == x]) + 
                        # xlim(c(-15,15)) + 
                        # ylim(c(-17,17)) +
                        ggtitle(x)+
                        theme(legend.position="none")} )

do.call("grid.arrange", c(plot.list, 
                          ncol= length(plot.cell.types) ^ 0.5 %>% ceiling(),
                          top='obj cell Typist prediction (cell population with pct > 0.5%)'))


