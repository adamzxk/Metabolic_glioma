data_lgz <- subset(data_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_lgz[,compound_columns] <- data_lgz[,compound_columns]*10^12
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns],center = T,scale = T)

data_lgz <- subset(data_tf_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_lgz[,compound_tf_columns] <- data_lgz[,compound_tf_columns]*10^12
data_lgz[,compound_tf_columns] <- log10(data_lgz[,compound_tf_columns])
data_lgz[,compound_tf_columns] <- scale(data_lgz[,compound_tf_columns],center = T,scale = T)

####survival####
library(survminer) # 加载包
library(survival) # 加载包
survival <- data_lgz
survival <- data_val
##计算组间生存
fit <- survfit(Surv(PFS.time,PFS.status) ~ Path.ID, data = survival) # 数据集来源
fit # 查看拟合曲线信息
s<-ggsurvplot(fit, data = survival,
              surv.median.line = "hv",
              conf.int = T,#加入看置信区间
              risk.table = F,
              pval = T,
              palette = c("#3a76a4","#eac33e"),
              xlab = "Time after first operation(month)",
              legend = c(0.8,0.75),
              legend.title = "",
              # fun = "event",
              cumcensor = F,
              break.x.by = 12)
s
pdf(file = "Survival_AO_OS_IDHw_prediction_tf.pdf", height = 3, width = 4)#保存图片
print(s)
dev.off()
remove(survival,fit,s)

####groupT####
data_run <- subset(data_lgz,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- subset(data_quotients,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
nbytic <- data_quotients
res <- data.frame()
sample_group1 <- rownames(subset(data_run,Path.ID %in% c("A")))
sample_group2 <- rownames(subset(data_run,Path.ID %in% c("O")))
for (compound in colnames(data_quotients[,29:ncol(data_quotients)])) {
  # extract matrix
  group1 <- data_run[sample_group1,compound]
  group2 <- data_run[sample_group2,compound]
  
  # The normality test is performed first
  shapiro <- shapiro.test(c(group1,group2))
  if(shapiro$p.value>0.05){
    t_test <- t.test(group1, group2,paired = FALSE)
    testmethod <- "t"
  }else{
    t_test <- wilcox.test(group1, group2,paired = FALSE)
    testmethod <- "w"
  }
  
  # log2FC
  group1_nbytic <- nbytic[sample_group1,compound]
  group2_nbytic <- nbytic[sample_group2,compound]
  log2FC_median <- log2(median(group1_nbytic) / median(group2_nbytic))
  log2FC_mean <- log2(mean(group1_nbytic) / mean(group2_nbytic))
  
  # add results to the empty dataframe
  res<- rbind(res, data.frame(
    peaks = compound,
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
res$adjust_p <- p.adjust(res$p_value, method = "bonferroni")
res$group<-as.factor(ifelse(res$p_value< 0.05 & abs(res$log2FC_median) >= 0.5,
                            ifelse(res$log2FC_median>= 0.5 ,'A','O'),'NS'))
rownames(res) <- res$peaks
res_comp <- merge(x = compound_info,y = res,by = "peaks")
write.csv(x = res, file = "res_quotient_path_A_vs_O.csv")
####频率分布图####
library(ggplot2)
library(ggpubr)
data <- read.csv("频数分布_AO(log2FC0.5).csv",header = T)
p <- ggplot(data,aes(mz,fill=group))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = filter(data,group=='A'),
                 aes(mz,y=..density..,fill=group),
                 bins = 30,alpha=0.7)+
  geom_histogram(data = filter(data,group=='O'),
                 aes(mz,y=..density..,fill=group),
                 bins = 30,alpha=0.7)+
  geom_density(data = filter(data,group=='A'),
               aes(mz,y=..density..,color=group),
               fill='transparent',cex=1)+
  geom_density(data = filter(data,group=='O'),
               aes(mz,y=..density..,color=group),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,900),
                     breaks = c(0,150,300,450,600,750,900),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.005,0.003))+
  scale_color_manual(values = c("#3a76a4","#eac33e"))+
  scale_fill_manual(values = c("#3a76a4","#eac33e"))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_AO.pdf",height = 35,width = 55,units = "mm")
remove(data,p)

data <- read.csv("频数分布_AO(log2FC0.5).csv",header = T)
p <- ggplot(data,aes(RT))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = filter(data,group=='A'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 30,alpha=0.7)+
  geom_histogram(data = filter(data,group=='O'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 30,alpha=0.7)+
  geom_density(data = filter(data,group=='A'),
               aes(RT,y=..density..,color=group),
               fill='transparent',cex=1)+
  geom_density(data = filter(data,group=='O'),
               aes(RT,y=..density..,color=group),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,10),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.004,0.004))+
  scale_color_manual(values = c("#3a76a4","#eac33e"))+
  scale_fill_manual(values = c("#3a76a4","#eac33e"))+
  labs(x='Retention time(min)',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_AO.pdf",height = 35,width = 50,units = "mm")
remove(data,p)


########
####火山图####
library(ggplot2)
library(ggrepel)
#配色方案 
c("#009f4d", '#0C4B8E',"darkgoldenrod1",'#BF382A',"#00bfc4","#A1CCD1")
res <- read.csv(file = "res_tf_path_A_vs_O.csv",check.names = F,header = T,
                row.names = 1,fileEncoding = "GBK")
p <-ggplot(res, aes(log2FC_median, -log10(p_value), fill = group)) +
  # geom_point(alpha=0.6, size=2,shape = 21,color = "black",stroke=0.35)+
  # geom_point(alpha=0.9, size=3, shape = 21)+
  # xlim(-3,5)+#limitation for X(log2FC)
  # ylim(0,5)+
  geom_vline(xintercept = c(0), lty=2,color = 'gray', lwd=0.5) +
  geom_hline(yintercept = -log10(0.05), lty=2,color = 'gray', lwd=0.5)+
  ggthemes::theme_few()+
  # theme(plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"), aspect.ratio = 1) +
  theme(axis.title.x = element_text(size = 8, hjust = 0.5, face = "plain"),
        axis.title.y = element_text(size = 8, face = "plain"), 
        axis.text.y = element_text(size = 8, face = "plain", colour = "black"),
        axis.text.x = element_text(size = 8, face = "plain", colour = "black")) +
  theme(legend.position = "none",
        legend.text = element_text(size = 8), 
        legend.title = element_text(size = 8), 
        legend.spacing.y = unit(0.3, 'cm'), 
        legend.key.height = unit(0.3, 'cm'), legend.key.width = unit(0.3, 'cm'))+
  geom_point(data = subset(res, p_value <= 0.05), size=2.5,  aes(col = group), stroke=0, shape = 20,alpha=0.6)+
  geom_point(data = subset(res, p_value > 0.05), size=1.25, col = "gray", stroke = 0, shape = 20,alpha=0.4)+
  # scale_fill_manual(values = c( "#00bfc4","#f8766d","#CDCDCD"))+
  scale_color_manual(values = c( "#3a76a4","#eac33e","#CDCDCD"))
p
# ggsave("Kgroup/Volcano_gbm_化合物名称参考_RvsP.pdf",height = 20,width = 20)
# ggsave("Kgroup/Volcano_all_RvsP.pdf",height = 90,width = 100,units = "mm")
ggsave("Volcano_tf_Path.ID_A_vs_O.pdf",height = 50,width = 75,units = "mm")
remove(p,label_df,label_df_p,label_df_r)

####percent bar to show the res group####
# create data frame
data <- data.frame(
  Category = c("A", "O", "NS"),
  Count = c(76, 21, 179)
)
# add percentage
data$Percentage <- data$Count / sum(data$Count) * 100
# define colors
my_colors <- c("A" = "#3a76a4", 
               "O" = "#eac33e", 
               "NS" = "#CDCDCD")

# stacked bar plot
p <- ggplot(data, aes(x = factor(1), y = Percentage, fill = Category)) +
  geom_bar(stat = "identity", position = "stack", width = 0.5) +
  scale_y_continuous() +
  scale_fill_manual(values = my_colors) + 
  labs(x = "", y = "Percentage", title = "") +
  theme_classic() +
  theme(legend.position = "none")+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))+
  guides(fill = guide_legend(title = ""))
ggsave(plot = p,filename = "stackbar_res_tf_AO.pdf",
       height = 50, width = 20,units = "mm")
remove(data,my_colors,p)
####PCA####
library(scatterplot3d)
library(ggplot2)
library(ggrepel)
##计算PCA
# PCAlist <- read.csv("PCAlist.csv",row.names = 1)
data_run <- subset(data_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- data_run[!(rownames(data_run) %in% outlier),]
pca <- prcomp(data_run[,compound_columns],
              center = F,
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
c("#0dcb21","#818058")#2-3级颜色的两种混合结果（HSL和RGB）
df <- pca$x
p.pca1 <- ggplot(data = df,aes(x = df[,2],y = df[,3],
                               color = data_run$Path.ID))+
  # stat_ellipse(aes(fill = as.character(data_run$Path.ID)),
  #              type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 2)+
  labs(x = colnames(df)[2],y = colnames(df)[3],color = "Path.ID",title = "PCA Scores Plot")+
  guides(fill = "none")+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_fill_manual(values = c("#A1CCD1", '#0C4B8E',"darkgoldenrod1",'#BF382A',"#00bfc4","#009f4d"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("#A1CCD1", '#0C4B8E',"darkgoldenrod1",'#BF382A',"#00bfc4","#009f4d"))+
  theme(plot.title = element_text(hjust = 0.5,size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),legend.title = element_text(size = 8),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
p.pca1
ggsave(p.pca1,filename = "PCA_Grade.pdf",height = 90,width = 100,units = "mm")
dev.off()

remove(df,p.pca1)

# 3D plot,识别离群点
library(plotly)
colorlist <- c("#A1CCD1",'#BF382A',"#00bfc4",'#0C4B8E',"darkgoldenrod1")
fig <- plot_ly(pca$x,
               text = ~paste0(rowname),
               x = ~pca$x[,2],
               y = ~pca$x[,3],
               z = ~pca$x[,4],
               color = ~subset(data_run,select = "Path.ID",drop = F)[,1],
               colors = colorlist)
fig <- fig %>% add_markers()
fig <- fig %>% layout(scene = list(xaxis = list(title = colnames(pca$x)[2]),
                                   yaxis = list(title = colnames(pca$x)[3]),
                                   zaxis = list(title = colnames(pca$x)[4])))

fig <- fig %>% config(displaylogo = FALSE)
fig
# htmlwidgets::saveWidget(fig,"PCA_Path.ID.html")
remove(colorlist,fig,pVar)

outlier <- c("X147","M185","M181","G263","G434","G74","G382","G300","W50",
             "G189","G293","G519","X129","K123","W78","W73","W50")
library(survminer) # 加载包
library(survival) # 加载包
survival <- data_lgz[data_lgz$group %in% c("G","X","M","K"),]
survival <- data_run
survival <- read.csv("data_run.csv",header = T,row.names = 1)
survival <- survival[survival$Path.ID=="G",]
##计算组间生存
fit <- survfit(Surv(PFS.time,PFS.status) ~ Path.ID, data = survival) # 数据集来源
fit # 查看拟合曲线信息
s<-ggsurvplot(fit, data = survival,
              surv.median.line = "hv",
              conf.int = T,#加入看置信区间
              risk.table = F,
              pval = T,
              palette = c("#009f4d", '#0C4B8E',"darkgoldenrod1",'#BF382A'),
              xlab = "Time after first operation(month)",
              legend = c(0.8,0.75),
              legend.title = "",
              # fun = "event",
              cumcensor = F,
              break.x.by = 12)
s
pdf(file = "Survival_Grade_OS.pdf", height = 3, width = 4)#保存图片
print(s)
dev.off()
remove(survival,fit,s)
####PLS-DA####
# 加载所需的包
library(ropls)
library(ggplot2)
library(plotly)

data_run <- data_lgz
data_run <- data_run[!(rownames(data_run) %in% outlier),]
# 提取化合物的数据
compound_data <- data_run[, compound_columns]
group <- as.character(data_run$Path.ID)
# 进行PLSDA分析
plsda_result <- opls(compound_data, group, predI = 2)

###绘制散点图
# 提取得分
scores <- as.data.frame(getScoreMN(plsda_result))
scores$group <- data_run[rownames(scores),"Path.ID"]
scores$ID <- rownames(scores)

plsda.plot <- ggplot(data = scores,aes(x = scores[,1],y = scores[,2],
                                       color = group,
                                       # text=ID
                                       ))+
  stat_ellipse(aes(fill = as.character(data_run$Path.ID)),
               type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 2)+
  labs(x = colnames(scores)[1],y = colnames(scores)[2],color = "Path.ID",title = "PCA Scores Plot")+
  guides(fill = "none")+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_fill_manual(values = c("#3a76a4","#eac33e"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("#3a76a4","#eac33e"))+
  theme(plot.title = element_text(hjust = 0.5,size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),legend.title = element_text(size = 8),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
plsda.plot
ggsave(plsda.plot,filename = "PLSDA_AO.pdf",height = 90,width = 100,units = "mm")

plsda_plotly <- ggplotly(plsda.plot)



# 计算VIP分数
vip_scores <- getVipVn(plsda_result)

# 创建一个数据框来保存VIP分数
vip_df <- data.frame(
  compound_name = names(vip_scores),
  vip_score = vip_scores
)

# 对数据框按照VIP分数进行降序排序，并只选择前50行
vip_df <- vip_df[order(-vip_df$vip_score), ][1:50, ]
vip_df$log2FC_mean <- res$log2FC_mean[match(vip_df$compound_name, res$peaks)]
vip_df$log2FC_median <- res$log2FC_median[match(vip_df$compound_name, res$peaks)]
vip_df$peaks <- compound_info$Name[match(vip_df$compound_name, compound_info$peaks)]
###绘制棒棒糖图
# # 创建一个新列来表示在哪个组中增加
# vip_df$increase_in_group <- ifelse(vip_df$t > 0, "Group 2", "Group 1")
# vip_df <- vip_df[order(vip_df$vip_score,decreasing =T),]
# # 创建一个新列来表示颜色
# vip_df$color <- ifelse(vip_df$t > 0, "red", "blue")
# write.csv(vip_df,"vip_TF_LL-LH.csv")
# # # 截取化合物名称的前10个字符
# # vip_df$peaks <- substr(vip_df$peaks, 1, 10)
# # 绘制VIP评分图
# ggplot(vip_df, aes(x = vip_score, 
#                    y = reorder(compound_name,vip_score), 
#                    fill = color)) +
#   geom_col()+
#   scale_fill_manual(values = c("red", "blue")) +
#   # geom_text(aes(label = increase_in_group), hjust = -0.1) +
#   theme_minimal() +
#   labs(x = "VIP Score", y = "Compound Name", fill = "Increase in Group") +
#   theme(legend.position = "none")+
#   coord_cartesian(xlim = c(0, max(vip_df$vip_score) + 0.1))  # 限制X轴的长度



####热图####
library(pheatmap)
bk <- seq(-1,1,0.01)
set.seed(123)
# subset(res,group=="Higher_in_Primary"|group=="Higher_in_Recurrent")[,"compound_name"]
anotations_col <- data_lgz[,c("Grade","IDHmut","codel1p19q","MGMT","TERT","Gender","Age_level","Path.ID"),drop=F]
anotations_col <- data_lgz[,c("Grade","codel1p19q","MGMT","TERT","Path.ID"),drop=F]
ann_colors = list(
  Grade=c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"),
  Path.ID=c("A"="#3a76a4", "O"="#eac33e", "G"="#8e244d", "JN"="#A1CCD1", "Gm"="#6b0f24"),
  IDHmut=c("no"="#788cb6","yes"="#7d3f98","NA"="#d7dcdd"),
  codel1p19q=c("no"="#788cb6", "yes"="#decba5","NA"="#d7dcdd"),
  MGMT=c("no"="#788cb6", "yes"="#2e9fff","NA"="#d7dcdd"),
  TERT=c("no"="#788cb6", "yes"="#8aba56","NA"="#d7dcdd"),
  Gender=c("F"="#f54785", "M"="#001a57"),
  Age_level=c("≤30"="#338D11","30-40"="#8EBA77","40-50"="#E9E8DD","50-60"="#EFB27B","＞60"="#F67C1A")
)
# colorRampPalette(c("#338d11","#e9e8dd","#f67c1a"))(5)

##读取feature顺序
# featurecolumns <- subset(res,group %in% c("A","O"))[,"peaks"]
# featurecolumns <- subset(res,group %in% c("A","O") & log2FC_abs>1)[,"peaks"]
res_sub <- res[rownames(subset(vip_df,vip_score>1.5)),]
featurecolumns <- res_sub[order(res_sub$log2FC_mean),"peaks"]
orders <- rownames(data_lgz)[order(data_lgz$Path.ID)]
p <- pheatmap(t(data_lgz[orders,featurecolumns]),
              annotation_col = anotations_col,
              # annotation_row = anotations_row,
              annotation_colors = ann_colors,
              annotation_legend = T,
              color = colorRampPalette(c("#a143cf","white","#fed601"))(length(bk)-1),
              cluster_cols = F,#treeheight_col = 10,
              cluster_rows = F,#treeheight_row = 10,
              clustering_method = "ward.D2",
              scale = "none",
              show_colnames = T,
              show_rownames = F,
              fontsize_row = 8,
              fontsize_col = 8,fontsize = 8,
              # gaps_col = 41,
              # gaps_row = c(503,850),
              # legend_breaks=seq(-3,3,1),
              breaks=bk,
              # cellheight = 9,
              cellwidth = 8,
              # fontsize = 6,
              filename = "heatmap_AO_selectedfeatures_VIP1.5.pdf",
              border = FALSE)
dev.off()
p

heatmap_plotly <- ggplotly(p)
comporder <- p$tree_row$order
# pdf(file = "heatmap_grade1-4_CD.pdf", height = 10000, width = 10000)#保存图片
# print(p)

# remove(bk,orders,p,ann_colors,anotations_col)
# t(data_lgz[orders,compound_columns])[p$tree_row$order, ] %>% 
#   write.csv("df.csv")
# p$tree_row$order[1:5]

##绘制mz和RT折线图
library(ggplot2)
c("#f8766d","#00bfc4")
plot_data <- vip_df[featurecolumns,]
plot_data$compound_name <- factor(plot_data$compound_name, levels = unique(plot_data$compound_name))
plot_data$mean.area <- colMeans(data_nbytic[rownames(data_lgz),as.character(plot_data$compound_name)])
q <- ggplot(plot_data, aes(x = compound_name, y = log2FC_mean)) +
  geom_point(size=0.001,col="#1e2f55") +  # 添加散点
  # geom_smooth(method = "lm", se = FALSE) +  # 添加拟合曲线，不显示置信区间
  theme_classic() +  # 使用简洁主题
  labs(y = "VIP", x = "", title = "") +  # 添加标签并移除x轴标签
  # ylim(0,0.001)+
  coord_flip() +  # 顺时针旋转90度
  theme(axis.text.y = element_blank(),  # 隐藏x轴文本
        axis.ticks.y = element_blank(),  # 隐藏x轴刻度线
        axis.title.y = element_blank())  # 隐藏x轴标题
q
ggsave(plot = q,width = 20,height = 90,units = "mm",
       filename = "heatmap_log2FC_mean_AO.pdf")

####箱线图####
##复杂版本
library(ggplot2)
library(dplyr)
library(scales)
library(ggpubr)
#featurecolumns沿用热图版本
res_sub <- subset(res,group %in% c("A","O"))
featurecolumns <- res_sub[,"peaks"]
# featurecolumns <- compound_tf_columns
filepath <- "./代谢物箱线图_TF_AO/"
filepath <- "./箱线图_AO/"
data_run <- subset(data_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- subset(data_tf_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- subset(data_quotients,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
#补充boxplot图
boxtable <- read.csv("AO补充box2.csv",header = T, row.names = 1)
rownames(boxtable) <- boxtable$peaks
featurecolumns <- boxtable$peaks
my_comp <- list(c("A","O"))
for (compound in featurecolumns) {
  #compound = "Pos_103.0635_4.629"
  #compound_name <- boxtable[compound,"Name"]
  data_long <- data.frame(
    Condition=data_run$Path.ID,
    Value=data_run[,compound],
    ID=data_run$samplename
  )
  data_long <- data_long[order(data_long$Value,decreasing = T),]
  data_long <- data_long[-1,]
  p <- ggplot(data_long, aes(x = Condition, y = Value, fill=Condition)) +
    geom_boxplot(width = 0.5, outlier.shape = NA,fill=NA,
                 color=c("A"="#3a76a4", "O"="#eac33e")
                 ) +
    xlab("")+
    ylab("Norm.area")+
    # ylim(0,0.0012)+
    geom_point(size=0.8,alpha=0.8,shape=21, stroke=0.2,col="black",position = "jitter") +
    scale_fill_manual(values = c("A"="#3a76a4", "O"="#eac33e"))+
    scale_y_continuous(labels = label_number(accuracy = 0.000001))+
    ggtitle(compound_name) +
    theme(panel.background = element_blank(),  # 移除面板背景
          panel.grid = element_blank(),  # 移除网格线
          panel.border = element_blank(),  # 移除面板边框
          axis.line = element_line(color = "black", linewidth = 0.5)) +
    theme(legend.position = "none",
          title = element_text(size = 8),
          axis.text = element_text(size = 8),  # 设置轴文本的大小
          axis.title = element_text(size = 8),  # 设置轴标题的大小
          legend.text = element_text(size = 8),  # 设置图例文本的大小
          legend.title = element_text(size = 8), # 设置图例标题的大小
          axis.line = element_line(size = 0.5),
          plot.title = element_text(hjust = 0))+
    stat_compare_means(
      comparisons = my_comp,      # 指定两两比较
      method      = "wilcox.test",# 检验方法，想用 t 检验就写 "t.test"
      label       = "p.signif",   # 用星号显示显著性
      tip.length  = 0.01,         # 线帽长度
      size = 1,
      hide.ns     = FALSE          # 隐藏不显著的比较
    )
  p
  # ggsave(p,filename = paste0(filepath,"boxplot_",compound,compound_tf_info[compound,"name_with_ion"],".pdf"),width = 38,height = 40,units = "mm")
  ggsave(p,filename = paste0(filepath,"boxplot_",compound,"_",compound_name,".pdf"),width = 38,height = 40,units = "mm")
}

remove(compound,compound_name,data_long,p)
library(plotly)
p_ <- ggplotly(p)
####ROC分析####
data_run <- subset(data_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- subset(data_tf_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- subset(data_quotients,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_run <- read.csv("topcompound_select_tf.csv",header = T,check.names = F,row.names = 1,fileEncoding = "GBK")

data_run <- data_run[,c(colnames(data_run[,1:28]),"Pos_384.12058_5.37","Neg_169.00287_5.178","Neg_307.08238_6.152","Neg_153.00801_5.713")]
data_run$Path.ID <- as.character(data_run$Path.ID)
# 使用 pROC 包
library(pROC)
# 初始化结果汇总的数据框
results_summary <- data.frame(peaks = character(),
                              name = character(),
                              AUC = numeric(),
                              optimal_cutoff = numeric(),
                              stringsAsFactors = FALSE)
# 对 compound_column 中的每个化合物进行循环
for (compound in colnames(data_run[,29:ncol(data_run)])) {
  # 计算 ROC 曲线
  roc_result <- roc(data_run$Path.ID, data_run[[compound]], levels = c("A", "O"),)
  
  # 计算 AUC
  auc_value <- auc(roc_result)
  
  # 获取最优截断点
  coords_result <- coords(roc_result, "best", ret = c("threshold", "sensitivity", "specificity"))
  optimal_cutoff <- coords_result["threshold"][1,1]
  
  # 汇总结果
  results_summary <- rbind(results_summary, data.frame(peaks = compound,
                                                       name = compound_tf_info[compound,"names"],
                                                       AUC = auc_value,
                                                       optimal_cutoff = optimal_cutoff))
}

# 显示或保存 results_summary
remove(roc_result,auc_value,coords_result,optimal_cutoff)
write.csv(results_summary,"ROC_quotient_topcompoundselect_AO.csv")
####ROC绘图####
library(pROC)
library(ggplot2)
#选择数据
data_run <- data_tf_nbytic[rownames(data_lgz),]
###单个化合物绘图
# 假设 selected_compound 是您选择的化合物列名
selected_compound <- c("Pos_404.20108_5.824")
# 计算选定化合物的 ROC
roc_result <- roc(data_run$Path.ID, 
                  data_run[[selected_compoundound]],
                  aur=T,ci=TRUE,
                  # smooth=TRUE,#开启平滑后AUC可能变小
                  levels = c("A", "O"))
## 
p <- ggroc(roc_result,
           legacy.axes = T,# 将X轴改为0-1，（默认是1-0）
           )+
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), 
               color="darkgrey", linetype=4)+
  theme_bw() +# 设置背景
  ggtitle(selected_compound)+
  annotate("text",x=0.75,y=0.125,label=paste("AUC = ", round(roc_result$auc,3)))
p

###多个化合物绘制到同一个图片
#计算
roc_result <- roc(Path.ID~Pos_404.20108_5.824+Neg_795.55075_1.124+Pos_190.09477_5.422+Neg_160.08308_4.8+predictions,
                  data=data_run,
                  aur=T,
                  ci=TRUE,
                  smooth=T,
                  levels = c("A", "O"))
#绘图
p <- ggroc(roc_result, legacy.axes = TRUE)+
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1), color="darkgrey", linetype=4)+
  theme_bw(base_line_size = 0.5,base_size = 8)+
  ggtitle('')+
  ggsci::scale_color_lancet()+
  theme(panel.background = element_blank(),  # 移除面板背景
        panel.grid = element_blank(),  # 移除网格线
        legend.position = "none",
        axis.text = element_text(size = 8),  # 设置轴文本的大小
        axis.title = element_text(size = 8),  # 设置轴标题的大小
        legend.text = element_text(size = 8),  # 设置图例文本的大小
        legend.title = element_text(size = 8),# 设置图例标题的大小
        text = element_text(size = 8)
        )+
  annotate("text",x=0.75,y=0.125,label=paste("Formylmethionine:", round(roc_result$Pos_404.20108_5.824$auc,3)))+
  annotate("text",x=0.75,y=0.25,label=paste("Pantothenate:", round(roc_result$Neg_795.55075_1.124$auc,3)))+
  annotate("text",x=0.75,y=0.375,label=paste("Xanthosine:", round(roc_result$Pos_190.09477_5.422$auc,3)))+
  annotate("text",x=0.75,y=0.5,label=paste("SAH:", round(roc_result$Neg_160.08308_4.8$auc,3)))+
  annotate("text",x=0.75,y=0.625,label=paste("SAH:", round(roc_result$predictions$auc,3)))

p
ggsave("ROC_path_AO_4features.pdf",plot = p,
       width = 60,height = 50,units = "mm")

####logistic回归模型####
# 加载必要的包
library(stats)
data_run$Path.ID <- as.factor(data_run$Path.ID)
# 假设compound_column中的列已经是数值类型，直接作为模型的预测变量
model <- glm(Path.ID ~ Pos_384.12058_5.37 + Neg_169.00287_5.178 + Neg_307.08238_6.152 + Neg_153.00801_5.713,
             data = data_run, family = binomial)
# 输出模型摘要
summary(model)
# 模型预测
# 这里我们使用数据框中的所有数据进行预测，实际应用中应该分为训练集和测试集
predictions <- predict(model, type = "response")
data_run$predictions <- predictions
# 绘制ROC曲线
roc_curve <- roc(Path.ID ~ predictions, data = data_run)
plot(roc_curve)
# 计算AUC值
auc(roc_curve)
print(formula(model))

###验证集尝试
data_val <- subset(data_nbytic,IDHmut=="no"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_val$Path.ID <- as.character(data_val$Path.ID)
data_val$Path.ID <- as.factor(data_val$Path.ID)
# 使用现有模型对验证集进行预测，获取概率
validation_pred_prob <- predict(model, newdata = data_val, type = "response")

# 将概率转换为类别标签，这里使用0.5作为阈值
validation_pred_class <- ifelse(validation_pred_prob > 0.5, "O", "A")

# 将预测的类别添加到验证集数据框中
data_val$prediction <- validation_pred_prob
data_val$Predicted_Class <- validation_pred_class

write.csv(data_val[,c(colnames(data_val[,1:34]),"Predicted_Class","prediction")],"data_val.csv")

####差异通路TCGA验证####
###差异通路基因集提取
library(IOBR)
library(GSEABase)
gsnamelist <- c("Arginine_and_Proline_Metabolism","Glutathione_Metabolism","Purine_Metabolism",
                "Cysteine_and_Methionine_Metabolism","Taurine_and_Hypotaurine_Metabolism","Pyrimidine_Metabolism",
                "Alanine_Aspartate_and_Glutamate_Metabolism",
                "Arginine_Biosynthesis","Purine_Biosynthesis","Methionine_Cycle","Pyrimidine_Biosynthesis")
templist<-list()
for (j in gsnamelist) {
  tempgs<-GeneSet(setName=j,signature_metabolism[[j]])
  templist[[j]]<-tempgs
  
}
gsmeta_all<-GeneSetCollection(templist)

###加载数据
load("data_save.Rdata")
counts=counts[,1:699]#删掉最后一列基因名
#删除不需要的数据
remove(counts_with_HC,tpm,tpm_with_HC,signature_metabolism_custom)
###用IBOR计算TPM
tpm_IOBR<- count2tpm(countMat = counts,
                        idType = "SYMBOL",
                        org = "hsa")
###计算ssgsea
library(GSVA)
##旧版本
ssgsea <- GSVA::gsva(expr = tpm_IOBR,
               gset.idx.list = gsmeta_all,
               method = "ssgsea",
               ssgsea.norm = T)
##新版本，优先使用旧版本代码，如果跑不通再跑新版本
# Ensure a numeric matrix (not a tibble/data.frame)
expr_mat <- as.matrix(tpm_IOBR)
# Build a parameter object for ssGSEA
param <- GSVA::ssgseaParam(expr_mat, gsmeta_all)
# Run GSVA with the parameter object
ssgsea_scores <- GSVA::gsva(param)
##

# write.csv(t(ssgsea),"ssgsea_tcga.csv")
write.csv(t(ssgsea),"ssgsea_tcga_IOBRtransTPM_z.csv")#分列并添加sampleid列

ssgsea <- read.csv("ssgsea_tcga_IOBRtransTPM_z.csv",header = T,check.names = F,row.names = 1)
clinicalinfo_TCGA <- read.csv("clinicalinfo_TCGA.csv",header = T,check.names = F,
                              row.names = 1,fileEncoding = "GBK")
ssgsea <- merge(x = clinicalinfo_TCGA,y = ssgsea,by="sampleid")

###绘图
library(ggplot2)
library(rstatix)
library(ggpubr)
data_run <- subset(ssgsea,IDH=="Mutant" & Grade %in% c("G2","G3") & Path.ID %in% c("A","O"))
data_run[,gsnamelist]=scale(data_run[,gsnamelist])
# compound="Pyrimidine_Metabolism"
filepath <- "./Pathway_AO_tcga/"
for (compound in gsnamelist) {
  my_comparisons <- list(c("A", "O"))
  data_long <- data.frame(
    Condition=data_run$Path.ID,
    Value=data_run[,compound]
  )
  data_long <- data_long[order(data_long$Value,decreasing = T),]
  data_long <- data_long[-1,]
  p <- ggplot(data_long, aes(x = Condition, y = Value, color=Condition)) +
    # geom_boxplot(width = 0.5, outlier.shape = NA,fill=NA,
    #              color=c("A"="#3a76a4", "O"="#eac33e")
    # ) +
    geom_violin()+
    geom_boxplot(width = 0.2,outlier.shape = NA)+
    xlab("")+
    ylab("ssgsea")+
    # ylim(0,5)+
    # geom_point(size=0.8,alpha=0.8,shape=21, stroke=0.2,col="black",position = "jitter") +
    scale_color_manual(values = c("A"="#3a76a4", "O"="#eac33e"))+
    ggtitle(compound) +
    theme(panel.background = element_blank(),  # 移除面板背景
          panel.grid = element_blank(),  # 移除网格线
          panel.border = element_blank(),  # 移除面板边框
          axis.line = element_line(color = "black", linewidth = 0.5)) +
    theme(legend.position = "none",
          title = element_text(size = 8),
          axis.text = element_text(size = 8),  # 设置轴文本的大小
          axis.title = element_text(size = 8),  # 设置轴标题的大小
          legend.text = element_text(size = 8),  # 设置图例文本的大小
          legend.title = element_text(size = 8), # 设置图例标题的大小
          axis.line = element_line(size = 0.5),
          plot.title = element_text(hjust = 0)) +
    stat_compare_means(comparisons = my_comparisons)
  p
  
  ggsave(p,filename = paste0(filepath,"violinplot_",compound,".pdf"),width = 30,height = 35,units = "mm")
  
}
####差异通路基因的TCGA验证（接上通路分析）####
###通路关键基因
genetoplot <- c("AHCY","MTR","BHMT",
                "CBS","CTH",
                "CDO1","GADL1","FMO1","FMO2","FMO3","FMO4","FMO5",
                "GCLC","GCLM","GSS")
genetoplot <- c("AHCY","BHMT",
                "CBS","CTH",
                "GCLC","GCLM","GSS")
genetoplot %in% rownames(tpm_IOBR)#验证、核对基因名
write.csv(t(tpm_IOBR[genetoplot,]),"tpm_IOBR_genetoplot.csv")#手动更改sampleid
##构建数据
genetoshow <- read.csv("tpm_IOBR_genetoplot.csv",header = T,check.names = F,row.names = 1)
clinicalinfo_TCGA <- read.csv("clinicalinfo_TCGA.csv",header = T,check.names = F,
                              row.names = 1,fileEncoding = "GBK")
genetoshow <- merge(x = clinicalinfo_TCGA,y = genetoshow,by="sampleid")

data_run <- subset(genetoshow,IDH=="Mutant" & Grade %in% c("G2","G3") & Path.ID %in% c("A","O"))
data_run[,genetoplot]=scale(data_run[,genetoplot])

# 载入必要的库
library(ggplot2)
library(tidyr)
library(dplyr)

# 将数据转换为长格式
data_long <- pivot_longer(data_run[,c("Path.ID",genetoplot)], 
                          cols = all_of(genetoplot), 
                          names_to = "Gene", 
                          values_to = "Expression")

# 确保 Path.ID 在这里被当作分组因子
data_long$Path.ID <- factor(data_long$Path.ID, levels = c("A", "O"))
data_long$Gene <- factor(data_long$Gene)  # 如果Gene列也需要作为分类变量处理
# # 绘制柱状图
# p <- ggplot(data_long, aes(x = Gene, y = Expression, fill = Path.ID)) +
#   geom_bar(stat = "summary", fun = "mean", position = position_dodge(0.7), width = 0.7) +
#   labs(title = "Expression Levels of Genes in Groups A and O",
#        x = "Gene",
#        y = "Average Expression") +
#   scale_fill_manual(values = c("A" = "#00AFBB", "O" = "#FC4E07"), 
#                     name = "Group") +
#   theme_minimal() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# p

# 绘制小提琴图
library(rstatix)
library(ggpubr)
my_comparisons <- list(c("A", "O"))
p <- ggplot(data_long, aes(x = Gene, y = Expression, fill = Path.ID)) +
  geom_violin(trim = T,scale = "area") +  # 绘制小提琴，不裁剪尾部，每个小提琴面积相同
  labs(x = "Gene",
       y = "Expression") +
  scale_fill_manual(values = c("A"="#3a76a4", "O"="#eac33e")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(panel.background = element_blank(),  # 移除面板背景
        panel.grid = element_blank(),  # 移除网格线
        panel.border = element_blank(),  # 移除面板边框
        axis.line = element_line(color = "black", linewidth = 0.5)) +
  theme(legend.position = "none",
        title = element_text(size = 8),
        axis.text = element_text(size = 8),  # 设置轴文本的大小
        axis.title = element_text(size = 8),  # 设置轴标题的大小
        legend.text = element_text(size = 8),  # 设置图例文本的大小
        legend.title = element_text(size = 8), # 设置图例标题的大小
        axis.line = element_line(size = 0.5),
        plot.title = element_text(hjust = 0))+
  stat_compare_means(method = "wilcox", data = data_long, aes(x = Gene, y = Expression,), label = "p.signif")
p
ggsave("violinplot_mutli_genes_AO_renew.pdf",plot = p,
       width = 70,height = 50,units = "mm")
