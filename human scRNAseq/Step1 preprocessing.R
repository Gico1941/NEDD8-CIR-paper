library(dplyr)
library(Seurat)
library(readxl)
library(readr)
library(stringr)
library(scales)

lapply(list.files("E:/bioinfo/R tools",full.names = T),source) %>% invisible()
options(future.globals.maxSize= 32000*1024^2)
#### create obj

coh1 <- readRDS('1863-counts_cells_cohort1.rds')
meta1 <- read_delim('1872-BIOKEY_metaData_cohort1_web.csv',
                    delim = ',') %>% as.data.frame()
obj <- CreateSeuratObject(coh1,meta.data = meta1,
                          min.cells=3,min.features = 200)

#tnbc <- subset(obj,BC_type == 'TNBC' & expansion != 'n/a' & timepoint=='Pre')
obj <- subset(obj,expansion != 'n/a')
rm(coh1)
rm(meta1)
rm(requirements)

#### normalization

obj <- QC(obj,species = 'hs')

QC_plot(obj)

obj <- cell_filter(obj)


k<-table(obj@meta.data[,c('patient_id','timepoint','expansion')])



obj <- NormalizeData(obj)
obj <- cell_cycle_score(obj,species = 'hs')


write_rds(obj,'dataset1.rds')

##############
obj <- readRDS('dataset1.rds')

obj <- standard_process(obj,normalization = T,reduction = T)

DimPlot(obj,group.by = 'patient_id')



obj@assays$RNA@layers$data <- NA
obj <- SCTransform(obj,
                   vars.to.regress = c("nCount_RNA",
                                       "nFeature_RNA", 
                                       "HbRatio",
                                       "mitoRatio", 
                                       "HspRatio",
                                       'cc.difference'),
                   verbose = TRUE)



obj <- obj %>%
  RunPCA(assay = "SCT", npcs = 50)%>%
  FindNeighbors( dims = 1:20, reduction = "pca",nn.method = "rann")%>%
  FindClusters(resolution = c(0.8,2)) %>%
  RunUMAP(dims = 1:20,seed.use = 123,reduction='pca')

rm(coh1)
rm(meta1)
rm(requirements)

####






obj <- readRDS('all_cells_all_type_cancer.rds')



DimPlot(obj)
FeaturePlot(obj,c('KRT8','KRT18'))



obj <- obj %>% subset(cellType=='Cancer_cell')

N8 <- AverageExpression(obj,assays = 'SCT', group.by = 'timepoint',features = 'NEDD8') %>% as.data.frame()

obj$N8_status_cell <- NA

obj$N8_status_cell[obj@assays$SCT@data['NEDD8',] > N8$SCT.On & obj$timepoint == 'On'] <- 'N8 H'
obj$N8_status_cell[obj@assays$SCT@data['NEDD8',] <= N8$SCT.On & obj$timepoint == 'On' ] <- 'N8 L'
obj$N8_status_cell[obj@assays$SCT@data['NEDD8',] > N8$SCT.Pre & obj$timepoint == 'Pre'] <- 'N8 H'
obj$N8_status_cell[obj@assays$SCT@data['NEDD8',] <= N8$SCT.Pre & obj$timepoint == 'Pre' ] <- 'N8 L'


tb<-table(obj@meta.data[,c('N8_status_cell','patient_id')]) %>% prop.table(margin = 2)

## if N8 H cell >50% it's N8 H tumor else N8 L tumor

N8.H <- tb['N8 H',] > 0.5

obj$N8_status_tumor <- NA

obj$N8_status_tumor[obj$patient_id %in% colnames(tb)[N8.H] ] <- 'N8 H'

obj$N8_status_tumor[obj$patient_id %in% colnames(tb)[!N8.H] ] <- 'N8 L'


table(obj@meta.data[,c('N8_status_cell','expansion')])


table(obj@meta.data[,c('N8_status_tumor','expansion')])


Idents(obj) <- 'N8_status_tumor'

DEG <- FindMarkers(obj,ident.1 = 'N8 L')
DEG <- DEG %>% filter(p_val_adj < 0.001,abs(avg_log2FC) > 1)

DEG <- DEG[order(DEG$avg_log2FC,decreasing = T),]




write.csv2(DEG,'DEG.tumor_level.csv')





###########

obj <- readRDS('all_cells_all_type_cancer.rds')



obj$N8_status_tumor <- NA

obj$N8_status_tumor[obj$patient_id %in% colnames(tb)[N8.H] ] <- 'N8 H'

obj$N8_status_tumor[obj$patient_id %in% colnames(tb)[!N8.H] ] <- 'N8 L'

sub.obj <- obj %>% subset(cellType == 'Myeloid_cell')
#sub.obj <- obj %>% subset(cellType == 'Cancer_cell' & timepoint == 'Pre')
sub.obj$cellType %>% unique()
sub.obj$timepoint %>% unique()


Idents(sub.obj) <- 'N8_status_tumor'
DEG <- FindMarkers(sub.obj,ident.1 = 'N8 L')
DEG <- DEG %>% filter(p_val_adj < 0.001,abs(avg_log2FC) > 1,pct.1 >0.05)

DEG <- DEG[order(DEG$avg_log2FC,decreasing = T),]

DEG2RNK(DEG = DEG,log2fc_hold=0.25,p_hold = 0.01,name = 'DEG.Cancer cell.tumor_level_pre.rnk')


write.csv2(DEG,'DEG.Cancer cell.tumor_level_pre.csv')



FeaturePlot(sub.obj,c('C1QA','CD3D'))










library(geneconverter)
markers<- read_excel('macrophage markers.xlsx')
markers.split <- markers %>% str_split(',')
names(markers.split) <- colnames(markers)

markers.split <- sapply(markers.split,function(x) gene.mm.to.hs(x)$hs.gene %>% na.omit %>% as.vector)



sub.obj <- calculate_sig(sub.obj,markers.split,h2m_conversion = F)
signature <- sub.obj[[2]]
sub.obj<-sub.obj[[1]]


sub.obj$group <- paste(sub.obj$timepoint,sub.obj$N8_status_tumor)
### each group downsmaple 10k cells
# sub_obj <- lapply(unique(obj$group), function(x) obj%>% subset(group==x) %>% colnames() %>% sample(10000)) %>% unlist() 
# sub_obj <- obj[,sub_obj]


FeaturePlot(sub.obj,names(signature),split.by = 'group')&
  scale_colour_gradientn(colors = c('#5dade2','#EEEEEF','#e25d5d'))

FeaturePlot(sub.obj,names(signature))&
  scale_colour_gradientn(colors = c('#5dade2','#EEEEEF','#e25d5d'))

### avg signature score of all samples ( each sample down to 2000 cells)

sub_obj2 <- lapply(unique(obj$sample_id), function(x) obj%>% subset(sample_id==x) %>% colnames() %>% sample(2000)) %>% unlist() 
sub_obj2 <- obj[,sub_obj2]


avg_heatmap(sub.obj ,names(signature),
            group_by = 'group')+
  theme_bw()


DefaultAssay(sub.obj) <- 'RNA'
sub.obj[['SCT']] <- NULL
# sub.obj <- sub.obj %>% standard_process(normalization = T,reduction = T)




sub.obj <- sub.obj %>% SCTransform(clip.range = c(-5,5)) %>%
  RunPCA(assay = "SCT", npcs = 20)%>%
  FindNeighbors( dims = 1:20, reduction = "pca",nn.method = "rann")%>%
  FindClusters(resolution = c(0.8,2)) %>%
  RunUMAP(dims = 1:20,seed.use = 123,reduction='pca')


DimPlot(sub.obj)


DotPlot(sub.obj,c('CLEC9A', 'XCR1', 'CD1C', 'CCR7', 'CCL17', 'CCL19',
                         'CD1A', 'CD207'))

sub.obj <- sub.obj %>% subset(seurat_clusters %in% c(19,24,25,28,29,30) == F)


#write_rds(sub.obj,'Macrophage.rds')
sub.obj <- read_rds('Macrophage.rds')

meta <- sub.obj [,c('expansion','N8_status')]




FeaturePlot(sub.obj,c('CD68','ITGAX','CD14','LYZ','C1QA','C1QB'))



#obj$group <- paste(obj$timepoint,obj$expansion)
avg_heatmap(sub.obj ,names(signature),
            group_by = 'group')+
  theme_bw()




