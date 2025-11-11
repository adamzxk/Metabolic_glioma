library(dplyr)
library(tidyverse)
library(tidyr)
####load files####
data_raw_neg <- readRDS("data_raw_Neg.rds")
data_raw_pos <- readRDS("data_raw_pos.rds")
# clinical_info <- read.csv("clinicalinfo_762.csv",header = T,check.names = F,
#                           row.names = 1)
# clinical_info <- read.csv("Kgroup/clinicalinfo_k_curated.csv",header = T,check.names = F,
#                           row.names = 1,fileEncoding = "GBK")
clinical_info <- read.csv("clinicalinfo_762_240110.csv",
                          header = T,
                          check.names = F,fileEncoding = "GBK",row.names = 1)
clinical_info <- subset(clinical_info,Recurrence.time=="0"&Path.ID %in% c("A","G","Gm","JN","O"))
# clinical_info <- read.csv("clinical_info_clustered.csv",
#                           header = T,
#                           check.names = F,fileEncoding = "Latin1",row.names = 1)
compound_info <- read.csv("compound_info_all.csv",header = T,check.names = F,
                          row.names = 1)

batchfeatures <- read.csv("batchfeatures.csv",header = T,check.names = F)
batchcolumn <- batchfeatures[batchfeatures$peaks %in% compound_columns,]
###merge data
data_raw_neg_sample <- data_raw_neg[data_raw_neg$type=="Sample",29:ncol(data_raw_neg)]
data_raw_neg_sample$samplename=rownames(data_raw_neg_sample)
data_raw_pos_sample <- data_raw_pos[data_raw_pos$type=="sample",30:ncol(data_raw_pos)]
data_raw_pos_sample$samplename=rownames(data_raw_pos_sample)

data_raw <- merge(x = data_raw_neg_sample, y = data_raw_pos_sample, by = "samplename")
###add clinical information
data_raw <- merge(x = clinical_info,y = data_raw,by = "samplename")

###select compounds
compound_columns <- subset(compound_info,RT>0)[,"peaks"]
# compound_columns <- subset(compound_info,node=="Pos")[,"peaks"]

##change compounds data as numeric
for (i in compound_columns) {
  data_raw[,i]=as.numeric(data_raw[,i])
}
remove(i)
# save raw data
# write.csv(data_raw,"data_raw_combiend_762.csv")
# 
# data_raw <- read.csv("data_raw_combiend_762.csv",row.names = 1)
# rownames(data_raw) <- data_raw$samplename
data_raw <- data_raw %>%
  mutate(batchgroup = case_when(
    run_group %in% c("K", "W", "G") ~ "batch1",
    TRUE ~ "batch2"
  ))

####normalize data(TIC)####
data_raw$TIC=rowSums(data_raw[,compound_columns])
# ### plot TIC
# library(ggpubr)
# library(ggplot2)
# # all sample
# TICplot <- ggline(data_raw[order(data_raw$run_group),], x="samplename", y="TIC",group = "run_group",color = "run_group")+
#   theme_pubr(x.text.angle = 45,base_size = 4)
# ggsave("TICplot_all.pdf",plot = TICplot,width = 40,height = 10)
# remove(TICplot)

### normalize and centralize
data_nbytic <- data_raw
data_nbytic[,compound_columns] <- sweep(data_nbytic[,compound_columns], 1, data_nbytic$TIC, "/")
rownames(data_nbytic) <- data_nbytic$samplename
data_lgz <- data_nbytic
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns])
rownames(data_lgz) <- data_lgz$samplename
### modify data type
numeric_cols <- c("PFS.time", "OS.time")
factor_cols <- c("PFS.status", "OS.status", "Recurrence", "Recurrence.time", 
                 "Gender", "Grade", "IDHmut", "Progression", 
                 "Chemo_underwent", "Radi_underwent", "Path.ID","Pathology",
                 "QCscore", "Pairgroup")#这些是分类（字符型）变量
clinical_info <- clinical_info %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
data_raw <- data_raw %>%
  mutate(samples = rownames(.)) %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
data_nbytic <- data_nbytic %>%
  mutate(samples = rownames(.)) %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
data_lgz <- data_lgz %>%
  mutate(samples = rownames(.)) %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
remove(numeric_cols,factor_cols)

####级别分组热图####
library(pheatmap)
bk <- seq(-2,2,0.01)
set.seed(123)
# subset(res,group=="Higher_in_Primary"|group=="Higher_in_Recurrent")[,"compound_name"]
anotations_col <- data_nbytic[,c("Grade"),drop=F]
ann_colors = list(
  IDHmut=c("0"="#003b64","1"="#fff200"),
  Recurrence=c("2"="#f8766d", "1"="#00bfc4"),
  group=c("Higher_in_Primary"="#a4cda4","Higher_in_Recurrent"="#bc9ce0","NS"="#ced6e0"),
  progression=c("2"="#5A9BD4","0"="#006600","1"="#CAACD8","3"="#CAACD8"),
  classification=c("Amino Acid"="#E41A1C","Lipid"="#FF7F00","Lipid (Fatty Acid)"= "#FFFF33",
                   "Organic Acid"="#4DAF4A", "Carbohydrate"="#377EB8","Nucleotide/Base"= "#A65628",
                   "Organonitrogen compounds"="#F781BF", "Organoheterocyclic compounds"="#984EA3",
                   "Benzenoids"="#999999")
)
orders <- order(data_lgz$Grade)
p <- pheatmap(t(data_lgz[orders,compound_columns]),
              annotation_col = anotations_col,
              # annotation_row = anotations_row,
              annotation_colors = ann_colors,
              annotation_legend = T,
              color = colorRampPalette(c("#a143cf","white","#fed601"))(length(bk)-1),
              cluster_cols = F,#treeheight_col = 5,
              cluster_rows = T,#treeheight_row = 0,
              clustering_method = "ward.D2",
              # scale = "row",
              show_colnames = T,
              show_rownames = T,
              fontsize_row = 8,
              fontsize_col = 8,
              # gaps_col = 41,
              # gaps_row = c(503,850),
              # legend_breaks=seq(-3,3,1),
              breaks=bk,
              cellheight = 9,
              cellwidth = 9,
              fontsize = 6,
              filename = "heatmap_grade1-4_CD.pdf",
              border = FALSE)
p
pdf(file = "heatmap_grade1-4_CD.pdf", height = 10000, width = 10000)#保存图片
# print(p)
dev.off()
# remove(bk,orders,p,ann_colors,anotations_col)
t(data_lgz[orders,compound_columns])[p$tree_row$order, ] %>% 
  write.csv("df.csv")
p$tree_row$order[1:5]


####groupT####
data_run <- data_lgz
nbytic <- data_nbytic
res <- data.frame()
for (compound in batchcolumn) {
  # extract matrix
  group1 <- data_run[data_run$batchgroup=="batch1",compound]
  group2 <- data_run[data_run$batchgroup=="batch2",compound]
  
  # The normality test is performed first
  shapiro <- shapiro.test(rbind(group1,group2))
  if(shapiro$p.value>0.05){
    t_test <- t.test(group1, group2,paired = FALSE)
    testmethod <- "t"
  }else{
    t_test <- wilcox.test(group1, group2,paired = FALSE)
    testmethod <- "w"
  }
  
  # log2FC
  group1_nbytic <- nbytic[data_run$batchgroup=="batch1",compound]
  group2_nbytic <- nbytic[data_run$batchgroup=="batch2",compound]
  log2FC_median <- log2(median(group1_nbytic) / median(group2_nbytic))
  log2FC_mean <- log2(mean(group1_nbytic) / mean(group2_nbytic))
  
  # add results to the empty dataframe
  res<- rbind(res, data.frame(
    compound_name = compound,
    log2FC_median = log2FC_median,
    log2FC_mean = log2FC_mean,
    log2FC_abs=abs(log2FC_mean),
    t_value = t_test$statistic,
    mean_in_group1 = mean(group1_nbytic),
    sd_in_group1 = sd(group1_nbytic),
    mean_in_group2 = mean(group2_nbytic),
    sd_in_group2 = sd(group2_nbytic),
    # meanintensity = mean(data_raw[,compound]),
    p_value = t_test$p.value,
    testmethod=testmethod
  ))
}
remove(compound,shapiro,group1,group2,log2FC_mean,log2FC_median,t_test,testmethod,nbytic)
# adjust p value
res$adjust_p <- p.adjust(res$p_value, method = "BH")
res$group<-as.factor(ifelse(res$p_value< 0.05 & abs(res$log2FC_mean) >= 0.5,
                            ifelse(res$log2FC_mean>= 0.5 ,'batch2','batch1'),'NS'))
####火山图####

####next####

####PCA####
library(scatterplot3d)
library(ggplot2)
library(ggrepel)
##计算PCA
data_run <- data_lgz
pca <- prcomp(data_run[,compound_columns],
              center = TRUE,
              scale. = F#the data has been scaled
)
pca$x<-data.frame(pca$x)# must be dataframe
# Extract the variance contribution & generate the axes title
pVar <- pca$sdev^2/sum(pca$sdev^2)
pVar = round(pVar,digits = 3)
colnames(pca$x)[1] = paste0("PC1 (",as.character(pVar[1] * 100 ),"%)")
colnames(pca$x)[2] = paste0("PC2 (",as.character(pVar[2] * 100 ),"%)")
colnames(pca$x)[3] = paste0("PC3 (",as.character(pVar[3] * 100 ),"%)")

pca$x = pca$x %>%
  rownames_to_column()

# 2D plot
c("#f8766d","#00bfc4")
c("#A1CCD1",'#BF382A', '#0C4B8E',"darkgoldenrod1")
df <- pca$x
p.pca1 <- ggplot(data = df,aes(x = df[,2],y = df[,3],
                               color = data_run$Path.ID))+
  stat_ellipse(aes(fill = as.character(data_run$Path.ID)),
               type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 3.5)+
  labs(x = colnames(df)[2],y = colnames(df)[3],color = "Path.ID",title = "PCA Scores Plot")+
  guides(fill = "none")+
  theme_bw()+
  scale_fill_manual(values = c("#A1CCD1",'#BF382A',"#00bfc4", '#0C4B8E',"darkgoldenrod1"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("#A1CCD1",'#BF382A',"#00bfc4", '#0C4B8E',"darkgoldenrod1"))+
  theme(plot.title = element_text(hjust = 0.5,size = 15),
        axis.text = element_text(size = 11),axis.title = element_text(size = 13),
        legend.text = element_text(size = 11),legend.title = element_text(size = 13),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
p.pca1
ggsave(p.pca1,filename = "PCA_Path.ID.pdf",width = 8,height = 6)
dev.off()

remove(df,p.pca1)

# 3D plot
library(plotly)
colorlist <- c("#A1CCD1",'#BF382A',"#00bfc4",'#0C4B8E',"darkgoldenrod1")
fig <- plot_ly(pca$x,
               text = ~paste0(rowname),
               x = ~pca$x[,2],
               y = ~pca$x[,3],
               z = ~pca$x[,4],
               color = ~subset(data_run,select = "IDHmut",drop = F)[,1],
               colors = colorlist)
fig <- fig %>% add_markers()
fig <- fig %>% layout(scene = list(xaxis = list(title = colnames(pca$x)[2]),
                                   yaxis = list(title = colnames(pca$x)[3]),
                                   zaxis = list(title = colnames(pca$x)[4])))

fig <- fig %>% config(displaylogo = FALSE)
fig
htmlwidgets::saveWidget(fig,"PCA_Path.ID.html")
remove(colorlist,fig,pVar)


####PCA group(PCAgroup=2)####
# k-means cluster,set centers=2 to define 2 cluster
kmeans_result <- kmeans(pca$x[,c(2:4)], centers=2)
# add PCAgroup to running data
data_run$PCAgroup_meta <- kmeans_result$cluster
# decide group type by baseline
library(tableone)
items <- c("QCscore","Store_time","PCAgroup","Path.ID")
# "Progression","Chemo_underwent","Radi_underwent","Recurrence"
tab1 <- CreateTableOne(data = data_run[,items],strata = "PCAgroup")
# out put PCAgroup, get intersection on web site jvenn
write.csv(data_run[,which(!colnames(data_run)%in%compound_columns),drop=F],file = "PCAgroup.csv")

# load sampleselection
sampleselection <- read.csv("sampleselection.csv",header = F)[,1]
### now, to redo PCA, and export basline chart
data_raw <- data_raw[sampleselection,]
#write the new clinical info
write.csv(data_raw[,which(!colnames(data_raw)%in%compound_columns),drop=F],"new_clinical_info.csv")

library(tableone)
items <- c("Gender","run_group","Path.ID","Grade")
# "Progression","Chemo_underwent","Radi_underwent","Recurrence"
tab1 <- CreateTableOne(data = data_raw[,items])
tab1tomat <- print(tab1,quote = F, noSpaces = TRUE, printToggle = F)
write.csv(tab1tomat,"baslinetable_762.csv")
remove(items,tab1,tab1tomat)





####t-SNE####
library(Rtsne)
library(ggplot2)
library(randomcoloR)
# distinct colors
#distinct_colors <- distinctColorPalette(41)
#distinct_colors <- distinct_colors[data_K_lgz$sample_id]
# saveRDS(distinct_colors,file = "distinct_colors_for_tsne.rds")
# distinct_colors <- read_rds("distinct_colors_for_tsne.rds")
# # 显示颜色
# barplot(rep(1, 41), col = distinct_colors, border = "white", space = 0)
data_run <- data_lgz
data_run <- data_lgz[sample(1:575,size = round(575*0.3)),]
data_run <- subset(data_lgz,run_group=="G"& OS.status=="1")

set.seed(123)
tsne_result <- Rtsne(data_run[,compound_columns[!compound_columns%in%c("Neg_148.03548_6.253")]], 
                     perplexity = floor((nrow(data_run[,compound_columns]) - 1) / 3),
                     dims = 3, verbose = TRUE, theta=0.0, max_iter = 1000)

tsne_data <- data.frame(
  X = tsne_result$Y[, 1],
  Y = tsne_result$Y[, 2],
  Z = tsne_result$Y[, 3],
  sample = data_run$samplename
)

p.tsne <- ggplot(tsne_data, aes(x = X, y = Y, label = sample, 
                                color=data_run$Grade)) +
  geom_point(size=5) +
  # geom_text(vjust = 1.5, hjust = 1.5, size = 3, color="black",check_overlap = FALSE) +
  theme_bw() +
  ggtitle("t-SNE Visualization")+
  scale_colour_manual(values = distinct_colors)
ggsave(p.tsne,filename = "Kgroup/tsne_2.pdf",width = 8,height = 6)
dev.off()  
remove(distinct_colors,tsne_result,tsne_data,p.tsne)

# 3D plot
library(plotly)
colorlist <- c("#A1CCD1",'#BF382A',"#00bfc4",'#0C4B8E',"darkgoldenrod1")
fig <- plot_ly(tsne_data,
               text = ~tsne_data[,"sample"],
               x = ~tsne_data[,1],
               y = ~tsne_data[,2],
               z = ~tsne_data[,3],
               color = ~subset(data_run,select = "OS.time",drop = F)[,1],
               colors = colorlist)
fig <- fig %>% add_markers()
fig <- fig %>% layout(scene = list(xaxis = list(title = colnames(tsne_data)[1]),
                                   yaxis = list(title = colnames(tsne_data)[2]),
                                   zaxis = list(title = colnames(tsne_data)[3])))

fig <- fig %>% config(displaylogo = FALSE)
fig
####concensus cluster####
data_run <- subset(data_lgz,run_group=="G")
library(ConsensusClusterPlus)
set.seed(123)
consensus <- ConsensusClusterPlus(t(data_run[,compound_columns]),
                                  maxK=9,reps=100,pItem=1,pFeature=1,
                                  title=getwd(),
                                  clusterAlg="km",
                                  distance="euclidean",
                                  seed=123,
                                  verbose = T,
                                  plot="pdf")
data_run$Cluster <- consensus[[4]][["consensusClass"]]
factor_cols <- c("Cluster","Grade","Path.ID",
                 "IDHmut")
data_run <- data_run %>%
  mutate(across(all_of(factor_cols), as.factor))
remove(factor_cols)
write.csv(data_run[,c("Cluster","Grade","Path.ID","IDHmut","OS.time","OS.status")],"data_run.csv")

clinical_info$Cluster<-consensus[[3]][["consensusClass"]]
data_lgz$Cluster <- consensus[[3]][["consensusClass"]]
data_lgz_order <- data_lgz[order(data_lgz$Cluster,decreasing = T),]
# hc <- consensus[[3]][["consensusTree"]]
anotations <- data_lgz_order[,c("Cluster","Grade","Path.ID",
                          "IDHmut")]

factor_cols <- c("Cluster","Grade","Path.ID",
                 "IDHmut")
anotations <- anotations %>%
  mutate(across(all_of(factor_cols), as.factor))
remove(factor_cols)

write.csv(clinical_info,file = "clinical_info_clustered.csv")
##调制注释色条
#install.packages("colourpicker")
library(colourpicker)
ann_colors = list(
  Cluster=c("1"="royalblue1", "2"="violetred1", "3"="darkgoldenrod1"),
  Path.ID = c(A="orangered", G="olivedrab4",Gm="navy",JN ="mediumturquoise",O="green"),
  Grade=c("1"="gray","2"="olivedrab", "3"="mediumorchid1", "4"="darkorange2"),
  IDHmut=c("1"="lightblue1", "0"="gray29"))
library(pheatmap)
#breaks
bk <- seq(-2,2,0.01) 
set.seed(123)

p <- pheatmap(t(data_lgz_order[,compound_columns]),
              annotation_col = anotations,
              color = colorRampPalette(c("green","black","red"))(length(bk)-1),
              cluster_cols = F,
              cluster_rows = T,treeheight_row = 0,
              show_rownames = F,
              # clustering_method = "ward.D2",
              # scale = "row",
              show_colnames = F,
              fontsize = 8,
              fontsize_row = 8,
              fontsize_col = 8,
              annotation_colors = ann_colors,
              legend_breaks=seq(-2,2,1),
              breaks=bk,
              # cellheight = 50,cellwidth = 1,
              border = FALSE)
p
pdf(file = "heatmap_all.pdf", height = 8, width = 16)#保存图片
print(p)
dev.off()
dev.off()

####survival####
library(survminer) # 加载包
library(survival) # 加载包
survival <- read.csv("data_run.csv",header = T,row.names = 1)

##计算组间生存
fit <- survfit(Surv(OS.time,OS.status) ~ Cluster, data = survival) # 数据集来源
fit # 查看拟合曲线信息
s<-ggsurvplot(fit, data = data_run,
              surv.median.line = "hv",
              conf.int = F,#加入看置信区间
              risk.table = TRUE,
              pval = TRUE,
              palette = "lancet",
              xlab = "Follow up time(d)",
              legend = c(0.8,0.75),
              legend.title = "")
s
pdf(file = "Survival_3cluster_PFS.pdf", height = 8, width = 12)#保存图片
print(s)
dev.off()


####频数分布直方图####
library(ggplot2)
library(ggpubr)
data <- read.csv("batchfeatures_mz.csv",header = T)
p <- ggplot(data,aes(mz))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = filter(data),
                 aes(mz,y=..density..),
                 bins = 30,alpha=0.7)+
  geom_density(data = filter(data),
               aes(mz,y=..density..),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,900),
                     breaks = c(0,150,300,450,600,750,900),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.005,0.003))+
  # scale_color_manual(values = c("#00bfc4","#f8766d"))+
  # scale_fill_manual(values = c("#00bfc4","#f8766d"))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_batchcolumn.pdf",height = 50,width = 85,units = "mm")
remove(data,p)

data <- read.csv("batchfeatures_RT.csv",header = T)
p <- ggplot(data,aes(RT))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = filter(data),
                 aes(RT,y=after_stat(count/sum(count))),
                 bins = 30,alpha=0.7)+
  geom_density(data = filter(data),
               aes(RT,y=..density..),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,8.2),
                     # breaks = c(0,100,200,300,400,500,600,700,800,900),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.004,0.004))+
  # scale_color_manual(values = c("#00bfc4","#f8766d"))+
  # scale_fill_manual(values = c("#00bfc4","#f8766d"))+
  labs(x='Retention time(min)',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_batchcolumn.pdf",height = 50,width = 85,units = "mm")
remove(data,p)
