library(tidyverse)
library(readxl)
library(Seurat)
library(spacexr)
library(SingleR)
library(scales)
library(reshape2)
options(timeout = 60000)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize= 48000*1024^2)
options(max.print = 10)
lapply(list.files("C:/bioinfo/R tools",full.names = T),source) %>% invisible()

### cell pct
obj <- read_rds('obj_RCTD_assigned_cell_type.rds')


### cell percent by group

pct <- obj@meta.data[,c('group','celltype_rctd')] %>% table() %>% prop.table(margin=1) %>% as.data.frame() 


ggplot(pct, aes(x = "", y = Freq, fill = celltype_rctd)) +
  facet_wrap(~group,scales = 'free')+
  geom_col(color = "black") +
  geom_text(aes(label = round(Freq,2)),
            position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y")

### cell count by group

pct <- obj@meta.data[,c('group','celltype_rctd')] %>% table()  %>% as.data.frame() 


ggplot(pct, aes(x = "", y = Freq, fill = celltype_rctd)) +
  facet_wrap(~group,scales = 'free')+
  geom_col(color = "black") +
  geom_text(aes(label = round(Freq,2)),
            position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y")

### Kernel density estimation - corrlation score

library(ks)

obj <- read_rds('obj_RCTD_assigned_cell_type.rds')

obj$celltype_rctd %>% unique()

obj@meta.data$celltype_rctd <- obj@meta.data$celltype_rctd %>% 
                                    str_replace_all('T cell','T_NK cell') %>% 
                                    str_replace_all('NK cell','T_NK cell')

types <- c('T_NK cell','Macrophage_Monocyte')

coord <- GetTissueCoordinates(obj,image = 'X241127_Yumeng.1') %>% 
  
  rbind(GetTissueCoordinates(obj,image = 'X241127_Yumeng.2'))

coord <- cbind(coord,obj@meta.data[,c('celltype_rctd','fov','slide_ID_numeric','group')])

coord.sub <- coord %>% filter(celltype_rctd %in% types)




result <- data.frame()



for(slide in coord.sub$slide_ID_numeric %>% unique()){
  
  fovs <- coord.sub%>%
    filter(slide_ID_numeric == slide)%>%
    dplyr::select(fov) %>% unique()
  
  for(n in fovs$fov){
    
    
    
    a <-  coord.sub %>% filter(celltype_rctd == types[1] & 
                                 
                                 slide_ID_numeric == slide &
                                 
                                 fov == n) %>% dplyr::select(x,y)
    
    
    
    b <-  coord.sub %>% filter(celltype_rctd == types[2] & 
                                 
                                 slide_ID_numeric == slide &
                                 
                                 fov == n) %>% dplyr::select(x,y)
    
    ## if less than 5 cells skip loop
    if(nrow(a) > 5 & nrow(b) > 5) { 
      min <- c(min(a$x, b$x), min(a$y, b$y))
      
      max <- c(max(a$x, b$x), max(a$y, b$y))
      
      a1 <- kde(a,xmin = min,xmax = max)$estimate
      
      b1 <- kde(b,xmin = min,xmax = max)$estimate
      
      
      #### linealized correlation score for each fov
      co.l <- cor(a1 %>% as.vector() , b1 %>% as.vector() , method = "pearson")
      
    
      
     }else{
        co.l <- 'NA'
      }
 
    # ### correlation co-efficient score for each fov
    # co.co_ef <- cor(a1 , b1 , method = "pearson")
    # 

    # ggplot(data.frame(x=a1 %>% as.vector(),y=b1 %>% as.vector()),aes(x,y))+
    #   geom_point()
    # ggplot(data.frame(x =co.co_ef%>% as.vector()),aes(x))+
    #   geom_density()
    
    re <- data.frame(celltype1=types[1],
                     celltype2=types[2],
                     slide=slide,
                     fov=n,
                     cor=co.l %>% unlist(),
                     group = coord.sub %>% filter(fov==n & slide_ID_numeric==slide) %>% dplyr::select(group) %>% unique())
    
    result <- rbind(result,re)
    
  }}

#write_csv2(result,'fov_cell_co_localization.csv')


############
result <- read_csv2('fov_cell_co_localization.csv')

result <- as.data.frame(result)

result$cor <- as.numeric(result$cor)

result$status <- lapply(result$cor, function(x) ifelse(is.na(x),'Not enough cell',ifelse(x > 0 ,'> 0','< 0'))) %>% unlist()



##### effective fov percentage () no NA fovs

plot_dt <- result[,c('group','status')] %>% table() %>% melt()

ggplot(plot_dt, aes(x = "", y = value, fill = status)) +
  facet_wrap(~group,scales = 'free')+
  geom_col(color = "black") +
  geom_text(aes(label = value),
            position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y")


##### cor boxplot

ggplot(result ,aes(x = group,y = cor,colour = group))+
  geom_boxplot()+
  geom_point(position = position_jitter())










### Kernel density estimation - corrlation  coefficient

library(ks)

obj <- read_rds('obj_RCTD_assigned_cell_type.rds')

obj$celltype_rctd %>% unique()

obj@meta.data$celltype_rctd <- obj@meta.data$celltype_rctd %>% 
  str_replace_all('T cell','T_NK cell') %>% 
  str_replace_all('NK cell','T_NK cell')

types <- c('T_NK cell','Macrophage_Monocyte')

coord <- GetTissueCoordinates(obj,image = 'X241127_Yumeng.1') %>% 
  
  rbind(GetTissueCoordinates(obj,image = 'X241127_Yumeng.2'))

coord <- cbind(coord,obj@meta.data[,c('celltype_rctd','fov','slide_ID_numeric','group')])

coord.sub <- coord %>% filter(celltype_rctd %in% types)




result <- data.frame()



for(slide in coord.sub$slide_ID_numeric %>% unique()){
  
  fovs <- coord.sub%>%
    filter(slide_ID_numeric == slide)%>%
    dplyr::select(fov) %>% unique()
  
  for(n in fovs$fov){
    
    
    
    a <-  coord.sub %>% filter(celltype_rctd == types[1] & 
                                 
                                 slide_ID_numeric == slide &
                                 
                                 fov == n) %>% dplyr::select(x,y)
    
    
    
    b <-  coord.sub %>% filter(celltype_rctd == types[2] & 
                                 
                                 slide_ID_numeric == slide &
                                 
                                 fov == n) %>% dplyr::select(x,y)
    
    ## if less than 5 cells skip loop
    if(nrow(a) > 5 & nrow(b) > 5) { 
      min <- c(min(a$x, b$x), min(a$y, b$y))
      
      max <- c(max(a$x, b$x), max(a$y, b$y))
      
      a1 <- kde(a,xmin = min,xmax = max)$estimate
      
      b1 <- kde(b,xmin = min,xmax = max)$estimate
      
      
      #### linealized correlation score for each fov
      co.l <- cor(a1  , b1  , method = "pearson")
      
      
      
    }else{
      co.l <- 'NA'
    }
    
    # ### correlation co-efficient score for each fov
    # co.co_ef <- cor(a1 , b1 , method = "pearson")
    # 
    
    # ggplot(data.frame(x=a1 %>% as.vector(),y=b1 %>% as.vector()),aes(x,y))+
    #   geom_point()
    # ggplot(data.frame(x =co.co_ef%>% as.vector()),aes(x))+
    #   geom_density()
    
    re <- data.frame(celltype1=types[1],
                     celltype2=types[2],
                     slide=slide,
                     fov=n,
                     cor=co.l %>% as.vector(),
                     group = coord.sub %>% filter(fov==n & slide_ID_numeric==slide) %>% dplyr::select(group) %>% unique())
    
    result <- rbind(result,re)
    
  }}
c<-data.frame(types[1],co.l)
#write_csv2(result,'fov_cell_co_localization_coefficient.csv')














