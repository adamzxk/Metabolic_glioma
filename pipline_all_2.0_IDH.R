###全部数据####
data_lgz <- data_nbytic
data_lgz <- subset(data_lgz,Met_Gene_mismatch2=="no")
data_lgz[,compound_columns] <- data_lgz[,compound_columns]*10^12
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns],center = T,scale = T)


data_lgz <- data_nbytic
data_lgz$SAM_SAH <- data_lgz$Pos_398.1362_7.222 / data_lgz$Pos_384.12058_5.37
data_lgz <- subset(data_lgz,Met_Gene_mismatch2=="no")
data_lgz[,c(compound_columns,"SAM_SAH")] <- data_lgz[,c(compound_columns,"SAM_SAH")]*10^12
data_lgz[,c(compound_columns,"SAM_SAH")] <- log10(data_lgz[,c(compound_columns,"SAM_SAH")])
data_lgz[,c(compound_columns,"SAM_SAH")] <- scale(data_lgz[,c(compound_columns,"SAM_SAH")],center = T,scale = T)



data_lgz <- subset(data_nbytic,Grade %in% c("1","2"))
data_lgz <- subset(data_lgz,!(Grade=="2"&IDHmut=="no"))
data_lgz <- subset(data_lgz,Met_Gene_mismatch=="no")
data_lgz[,compound_columns] <- data_lgz[,compound_columns]*10^12
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns],center = T,scale = T)

data_lgz <- subset(data_nbytic,Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_lgz <- subset(data_lgz,Met_Gene_mismatch=="no")
data_lgz[,compound_columns] <- data_lgz[,compound_columns]*10^12
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns],center = T,scale = T)

data_lgz <- subset(data_nbytic,Grade %in% c("4"))
data_lgz <- subset(data_lgz,Met_Gene_mismatch=="no")
data_lgz[,compound_columns] <- data_lgz[,compound_columns]*10^12
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns],center = T,scale = T)
###本地库数据####
data_lgz <- subset(data_tf_nbytic,Grade %in% c("2","3") & Path.ID %in% c("A","O"))
data_lgz <- subset(data_lgz,Met_Gene_mismatch=="no")
data_lgz[,compound_tf_columns] <- data_lgz[,compound_tf_columns]*10^12
data_lgz[,compound_tf_columns] <- log10(data_lgz[,compound_tf_columns])
data_lgz[,compound_tf_columns] <- scale(data_lgz[,compound_tf_columns],center = T,scale = T)

data_lgz <- subset(data_tf_nbytic,Grade %in% c("4"))
data_lgz <- subset(data_lgz,Met_Gene_mismatch=="no")
data_lgz[,compound_tf_columns] <- data_lgz[,compound_tf_columns]*10^12
data_lgz[,compound_tf_columns] <- log10(data_lgz[,compound_tf_columns])
data_lgz[,compound_tf_columns] <- scale(data_lgz[,compound_tf_columns],center = T,scale = T)

data_lgz <- subset(data_tf_nbytic,Grade %in% c("1","2"))
data_lgz <- subset(data_lgz,!(Grade=="2"&IDHmut=="no"))
data_lgz <- subset(data_lgz,Met_Gene_mismatch=="no")
data_lgz[,compound_tf_columns] <- data_lgz[,compound_tf_columns]*10^12
data_lgz[,compound_tf_columns] <- log10(data_lgz[,compound_tf_columns])
data_lgz[,compound_tf_columns] <- scale(data_lgz[,compound_tf_columns],center = T,scale = T)

data_lgz <- data_tf_nbytic
data_lgz <- subset(data_lgz,Met_Gene_mismatch2=="no")
data_lgz[,compound_tf_columns] <- data_lgz[,compound_tf_columns]*10^12
data_lgz[,compound_tf_columns] <- log10(data_lgz[,compound_tf_columns])
data_lgz[,compound_tf_columns] <- scale(data_lgz[,compound_tf_columns],center = T,scale = T)
####survival####
library(survminer) # 加载包
library(survival) # 加载包
survival <- data_lgz
##计算组间生存
fit <- survfit(Surv(PFS.time,PFS.status) ~ IDHmut, data = survival) # 数据集来源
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

#####
####PCA####
library(scatterplot3d)
library(ggplot2)
library(ggrepel)
##计算PCA
# PCAlist <- read.csv("PCAlist.csv",row.names = 1)
data_run <- data_lgz
# data_run <- data_run[!(rownames(data_run) %in% outlier),]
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
                               color = data_run$IDHmut))+
  # stat_ellipse(aes(fill = as.character(data_run$Path.ID)),
  #              type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 1.25)+
  labs(x = colnames(df)[2],y = colnames(df)[3],color = "IDHmut",title = "PCA Scores Plot")+
  guides(fill = "none")+
  ggthemes::theme_few()+
  theme(legend.position = "bottom")+
  scale_fill_manual(values = c("no"="#217b97","yes"="#9e2997"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("no"="#217b97","yes"="#9e2997"))+
  theme(plot.title = element_text(hjust = 0.5,size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),legend.title = element_text(size = 8),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
p.pca1
ggsave(p.pca1,filename = "PCA_IDH_grade4_modified.pdf",height = 80,width = 80,units = "mm")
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
               color = ~subset(data_run,select = "IDHmut",drop = F)[,1],
               colors = colorlist)
fig <- fig %>% add_markers()
fig <- fig %>% layout(scene = list(xaxis = list(title = colnames(pca$x)[2]),
                                   yaxis = list(title = colnames(pca$x)[3]),
                                   zaxis = list(title = colnames(pca$x)[4])))

fig <- fig %>% config(displaylogo = FALSE)
fig
# htmlwidgets::saveWidget(fig,"PCA_Path.ID.html")
remove(colorlist,fig,pVar)

# outlier <- c("X147","M185","M181","G263","G434","G74","G382","G300","W50",
#              "G189","G293","G519","X129","K123","W78","W73","W50")

#####
####PLS-DA####
# 加载所需的包
library(ropls)
library(ggplot2)
library(plotly)
data_run <- data_lgz
# data_run <- data_run[!(rownames(data_run) %in% outlier),]
# 提取化合物的数据
compound_data <- data_run[, compound_tf_columns]
group <- as.character(data_run$IDHmut)
# 进行PLSDA分析
plsda_result <- opls(compound_data, group, predI = 2)

###绘制散点图
# 提取得分
scores <- as.data.frame(getScoreMN(plsda_result))
scores$group <- data_run[rownames(scores),"IDHmut"]
scores$ID <- rownames(scores)

plsda.plot <- ggplot(data = scores,aes(x = scores[,1],y = scores[,2],
                                       color = group,
                                       # text=ID
))+
  # stat_ellipse(aes(fill = as.character(data_run$Path.ID)),
  #              type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 2)+
  labs(x = colnames(scores)[1],y = colnames(scores)[2],color = "Path.ID",title = "PCA Scores Plot")+
  guides(fill = "none")+
  ggthemes::theme_few()+
  theme(legend.position = "bottom")+
  scale_fill_manual(values = c("#217b97","#9e2997"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("no"="#217b97","yes"="#9e2997"))+
  theme(plot.title = element_text(hjust = 0.5,size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),legend.title = element_text(size = 8),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
plsda.plot
ggsave(plsda.plot,filename = "PLSDA_IDH_grade4.pdf",height = 80,width = 80,units = "mm")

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



#####
####groupT####
intersect_compounds <- read.csv("intersect_2sets_compounds_modified.csv",row.names = 1,check.names = F)[,"peaks"]
data_run <- subset(data_lgz, Grade %in% c("2","3","4"))
nbytic <- data_nbytic
res <- data.frame()
sample_group1 <- rownames(subset(data_run,IDHmut %in% c("yes")))
sample_group2 <- rownames(subset(data_run,IDHmut %in% c("no")))
for (compound in intersect_compounds) {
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
res$group<-as.factor(ifelse(res$p_value< 0.05 & abs(res$log2FC_median) >= 0,
                            ifelse(res$log2FC_median>= 0 ,'M','W'),'NS'))
rownames(res) <- res$peaks
res_comp <- merge(x = compound_info,y = res,by = "peaks")
write.csv(x = res_comp, file = "res_IDH_grade12_modified_intersect.csv")

#####
####频率分布图####
library(ggplot2)
library(ggpubr)
library(scales)
data <- read.csv("频数分布_IDH(intersect2sets).csv",header = T)
p <- ggplot(data,aes(mz,fill=group))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = subset(data,group=='W'),
                 aes(mz,y=after_stat(count/sum(count)),fill=group),
                 bins = 41,alpha=0.7)+      
  geom_histogram(data = subset(data,group=='M'),
                 aes(mz,y=after_stat(count/sum(count)),fill=group),
                 bins = 41,alpha=0.7)+
  # scale_x_continuous(limits = c(0,1000),
  #                    # breaks = c(0,150,300,450,600,750,900),
  #                    expand = c(0,0))+
  scale_y_continuous(labels = label_number(accuracy = 0.001))+
  scale_color_manual(values = c("W"="#217b97","M"="#9e2997"))+
  scale_fill_manual(values = c("W"="#217b97","M"="#9e2997"))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_IDH_2sets_bar.pdf",height = 40,width = 60,units = "mm")


p <- ggplot(data,aes(mz,fill=group))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_density(data = subset(data,group=='W'),
               aes(mz,color=group),
               fill='transparent',cex=1)+
  geom_density(data = subset(data,group=='M'),
                     aes(mz,color=group),
                     fill='transparent',cex=1)+
        # scale_x_continuous(limits = c(0,900),
        #                    # breaks = c(0,150,300,450,600,750,900),
        #                    expand = c(0,0))+
        # scale_y_continuous(limits = c(-0.005,0.003))+
        scale_color_manual(values = c("W"="#217b97","M"="#9e2997"))+
        labs(x='m/z',y='Frequency')+ #自定义轴标题
        theme_pubr()+    #换个背景主题
        theme(legend.position = 'none',
              axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_IDH_2sets_fit.pdf",height = 40,width = 60,units = "mm")
remove(data,p)

data <- read.csv("频数分布_IDH(intersect2sets).csv",header = T)
p <- ggplot(data,aes(RT))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = subset(data,group=='W'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 40,alpha=0.7)+
  geom_histogram(data = subset(data,group=='M'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 40,alpha=0.7)+
  scale_x_continuous(limits = c(0,10.213),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  scale_fill_manual(values = c("W"="#217b97","M"="#9e2997"))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_IDH_2sets_bar.pdf",height = 40,width = 60,units = "mm")
remove(data,p)
  
  
data <- read.csv("频数分布_IDH(intersect2sets).csv",header = T)
p <- ggplot(data,aes(RT))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品  
  geom_density(data = subset(data,group=='M'),
               aes(RT,y=after_stat(density),color=group),
               fill='transparent',cex=1)+
  geom_density(data = subset(data,group=='W'),
               aes(RT,y=after_stat(density),color=group),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,10.213),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.004,0.004))+
  scale_color_manual(values = c("W"="#217b97","M"="#9e2997"))+
  labs(x='Retention time(min)',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_IDH_2sets_fit.pdf",height = 40,width = 55,units = "mm")
remove(data,p)

###2HG分布
library(dplyr)
library(ggpubr)
#用CD数据
data_run <- data_nbytic
data_long <- data.frame(
  Condition=data_run$IDHmut,
  Value=data_run[,"Neg_148.0355_6.269"],
  ID=data_run$samplename,
  Grade=data_run$Grade)
data_long <- data_long %>%
  mutate(IDHnew = case_when(
    Grade == "1" ~ "1",
    Grade %in% c("2", "3","4")&Condition=="yes" ~ "yes",
    Grade %in% c("2", "3","4")&Condition=="no" ~ "no",
  ))
p <- ggplot(data_long,aes(x = Value, fill = IDHnew, color = IDHnew))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品  
  geom_density(alpha=0.6,adjust =0.8)+
  scale_color_manual(values = c("no"="#217b97","yes"="#9e2997","1"="#A3B48D"))+
  scale_fill_manual(values = c("no"="#217b97","yes"="#9e2997","1"="#A3B48D"))+
  labs(x='D-2HG',y='Density')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(
    legend.text = element_text(size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
p
ggsave(plot=p, filename = "2HG_distribution_density.pdf",height = 55,width = 60,units = "mm")

p <- ggplot(data_long, aes(x = IDHnew, y = Value, fill=IDHnew, color=IDHnew)) +
  geom_boxplot(width = 0.8, outlier.shape = NA,fill=NA) +
  xlab("")+
  ylab("Norm.area")+
  # ylim(0,0.0012)+
  geom_jitter(size=1,alpha=0.8,shape=21, stroke=0,width = 0.3) +
  scale_fill_manual(values = c("no"="#217b97","yes"="#9e2997","1"="#A3B48D"))+
  scale_color_manual(values = c("no"="#217b97","yes"="#9e2997","1"="#A3B48D"))+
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
        plot.title = element_text(hjust = 0))
p
ggsave(plot=p, filename = "2HG_boxplot.pdf",height = 50,width = 40,units = "mm")

#####
####火山图####
library(ggplot2)
library(ggrepel)
#配色方案 
c("#009f4d", '#0C4B8E',"darkgoldenrod1",'#BF382A',"#00bfc4","#A1CCD1")
res <- read.csv(file = "res_tf_IDH_grade23.csv",check.names = F,header = T,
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
  geom_point(data = subset(res, p_value <= 0.05), size=1.5,  aes(col = group), stroke=0, shape = 20,alpha=0.6)+
  geom_point(data = subset(res, p_value > 0.05), size=0.5, col = "gray", stroke = 0, shape = 20,alpha=0.4)+
  # scale_fill_manual(values = c( "#00bfc4","#f8766d","#CDCDCD"))+
  scale_color_manual(values = c( "W"="#217b97","M"="#9e2997","NS"="#CDCDCD"))
p
# ggsave("Kgroup/Volcano_gbm_化合物名称参考_RvsP.pdf",height = 20,width = 20)
# ggsave("Kgroup/Volcano_all_RvsP.pdf",height = 90,width = 100,units = "mm")
ggsave("Volcano_tf_IDH_grade12_modified.pdf",height = 50,width = 60,units = "mm")
remove(p,label_df,label_df_p,label_df_r)

#####
####percent bar to show the res group####
# create data frame
data <- data.frame(
  Category = c("M", "W", "NS"),
  Count = c(914, 2372, 2189)
)
# add percentage
data$Percentage <- data$Count / sum(data$Count) * 100
# define colors
my_colors <- c("M" = "#9e2997", 
               "W" = "#217b97", 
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
ggsave(plot = p,filename = "stackbar_res_IDH_grade4_modified.pdf",
       height = 50, width = 20,units = "mm")
remove(data,my_colors,p)
#####
####箱线图\小提琴图####
##复杂版本
#featurecolumns沿用热图版本
intersect_compounds <- read.csv("intersect_2sets_tf_compounds_modified.csv",row.names = 1,check.names = F)[,"peaks"]
featurecolumns <- intersect_compounds

filepath <- "./箱线图_IDH/"
# data_run <- subset(data_tf_nbytic,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))
# data_run <- subset(data_quotients,IDHmut=="yes"& Grade %in% c("2","3") & Path.ID %in% c("A","O"))


remove(compound,data_long,p)


###柱状图
##定义函数summarySE
summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  library(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with
  # N, mean, and sd
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )
  
  # Rename the "mean" column    
  datac <- rename(datac, c("mean" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the mean
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval: 
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}
##计算
library(dplyr)
library(ggpubr)
library(ggplot2)
library(scales)
intersect_compounds <- read.csv("intersect_2sets_tf_compounds_modified.csv",row.names = 1,check.names = F)[,"peaks"]
featurecolumns <- intersect_compounds
filepath <- "./柱状图_IDH/"
data_run <- data_nbytic[rownames(data_lgz),]
data_run$Grade <- as.character(data_run$Grade)
#计算SAM/SAH比值
data_run <- data_nbytic[rownames(data_lgz),]
data_run$Grade <- as.character(data_run$Grade)
data_run$SAM_SAH <- data_run$Pos_398.1362_7.222 / data_run$Pos_384.12058_5.37

compound <- "Neg_175.04636_6.253"
for (compound in featurecolumns) {
  data_long <- data.frame(
    Condition=data_run$IDHmut,
    Value=data_run[,compound],
    ID=data_run$samplename,
    Grade=data_run$Grade
  )
  data_long <- data_long %>%
    mutate(Grade_new = case_when(
      Grade == "1" ~ "1",
      Grade %in% c("2", "3") ~ "2_3",
      Grade == "4" ~ "4"
    ))
  Data_summary <- summarySE(data_long, measurevar="Value", groupvars=c("Grade_new","Condition"))
  # data_long <- data_long[order(data_long$Value,decreasing = T),]
  # data_long <- data_long[-1,]
  p <- ggplot(Data_summary, aes(x = Grade_new, y = Value, fill=Condition,color=Condition)) +
    geom_point(pch=19,position=position_dodge(0.9),size=1,color="black")+ #绘制均值为点图
    geom_bar(stat = "identity",position = "dodge",alpha = 0.7) + #绘制条形图
    
    #如果误差条想表示标准差：请设置 ymin = value-sd, ymax=value+sd
    #如果误差条想表示标准误：请设置 ymin = value-se, ymax=value+se
    geom_errorbar(aes(ymin = Value-ci, ymax=Value+ci), #误差条表示95%的置信区间
                  width=0.1, #误差条末端短横线的宽度
                  position=position_dodge(0.9),
                  color="black",
                  alpha = 0.7,
                  size=0.5) +
    scale_y_continuous(labels = label_number(accuracy = 0.000001))+
    scale_fill_manual(values = c("no"="#217b97","yes"="#9e2997"))+
    scale_color_manual(values = c("no"="#217b97","yes"="#9e2997"))+
    xlab("")+
    ylab("Norm.area")+
    theme_bw()+
    # ylim(0,0.002)+
    # ggtitle(compound_tf_info[compound,"names"]) +
    ggtitle(paste0("m/z ", compound_info[compound,"mz"])) +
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
          plot.title = element_text(hjust = 0,size = 8))
  p
  ggsave(p,filename = paste0(filepath,"barplot_",compound,"_",".pdf"),width = 40,height = 40,units = "mm")
  ggsave(p,filename = paste0(filepath,"barplot_","glutamine",".pdf"),width = 32,height = 40,units = "mm")

  }

library(plotly)
p_ <- ggplotly(p)
####改图阶段柱状图####
library(ggplot2)
library(dplyr)
library(ggpubr)
library(scales)
filepath <- "./柱状图_IDH/CD/"
ppidh <- function(compound,compound_name){
  # 数据预处理一致
  data_run <- data_combined_nbytic[rownames(data_lgz),]
  data_run$Grade <- as.character(data_run$Grade)
  data_run$SAM_SAH <- data_run$Pos_398.1362_7.222 / data_run$Pos_384.12058_5.37
  data_long <- data.frame(
    Condition = data_run$IDHmut,
    Value = data_run[, compound],
    ID = data_run$samplename,
    Grade = data_run$Grade
  )
  
  # Grade 分类处理一致
  data_long <- data_long %>%
    mutate(Grade_new = case_when(
      Grade == "1" ~ "1",
      Grade %in% c("2", "3") ~ "2_3",
      Grade == "4" ~ "4"
    )) %>%
    mutate(
      Condition = factor(Condition, levels = c("no", "yes")),
      Grade_new = factor(Grade_new, levels = c("1", "2_3", "4"))
    )
  
  # 使用 stat_summary 可视化：
  pd <- position_dodge2(width = 0.9, preserve = "single")
  
  p <- ggplot(data_long, aes(x = Grade_new, y = Value, fill = Condition, color = Condition)) +
    stat_summary(
      fun = "median", geom = "bar", position = pd, alpha = 0.8
    ) +
    stat_summary(
      fun.data = "median_hilow", fun.args = list(conf.int = 0.5), geom = "errorbar",
      position = pd, width = 0.3, col="black",alpha = 0.8
    ) +
    stat_summary(
      fun.data = "mean_se", fun.args = list(conf.int = 0.5), geom = "errorbar",
      position = pd, width = 0.3, col="black",alpha = 0.8
    ) +
    # geom_jitter(
    #   position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.5, jitter.height = 0),
    #   size = 0.4, shape=21, stroke=0.05,col="black",alpha=0.3
    # ) +
    scale_y_continuous(
      #limits = c(0,5),
      labels = label_number(accuracy = 0.000001)) +
    scale_fill_manual(values = c("no" = "#217b97", "yes" = "#9e2997")) +
    scale_color_manual(values = c("no" = "#217b97", "yes" = "#9e2997")) +
    labs(x = "", y = "Norm.area") +
    ggtitle(compound_name) +
    theme_classic() +
    theme(legend.position = "none",
          title = element_text(size = 8),
          axis.text = element_text(size = 8),  # 设置轴文本的大小
          axis.title = element_text(size = 8),  # 设置轴标题的大小
          legend.text = element_text(size = 8),  # 设置图例文本的大小
          legend.title = element_text(size = 8), # 设置图例标题的大小
          axis.line = element_line(size = 0.5),
          plot.title = element_text(hjust = 0,size = 8)) 
  p
  ggsave(p,filename = paste0(filepath,"barplot_",compound,"_",compound_name,".pdf"),width = 44,height = 40,units = "mm")
}
ppidh("SAM_SAH","SAM-SAH")
compoundlist <- read.csv("res_IDH_grade12_modified_intersect.csv",header = T, row.names = 1)
compoundlist <- subset(compoundlist, adjust_p<0.05 & Tags %in% c("C"))[,"peaks"]
for (compound in compoundlist) {
  #compound <- "Pos_531.34702_0.519"
  ppidh(compound,paste0("mz ",compound_info[compound,"mz"]))
}

###追加统计量
compound_list <- c("Neg_175.04636_6.253","Pos_222.06682_7.022","Neg_113.05736_1.687",
                   "Pos_243.08465_3.046","Neg_268.07963_2.349","Neg_172.01212_5.944",
                   "Neg_75.03051_5.194","Neg_112.02574_0.915","Neg_204.08831_3.469",
                   "Neg_103.06181_6.16","Pos_105.04279_5.384","Neg_147.0515_6.16","SAM_SAH")
compound_list <- compoundlist
# 空的列表用于存储每个 compound 的结果
results <- list()
# 循环处理每个 compound
for(compound in compound_list) {
  # 提取数据
  data_run <- data_combined_nbytic[rownames(data_lgz), ]
  data_run$Grade <- as.character(data_run$Grade)
  data_run$SAM_SAH <- data_run$Pos_398.1362_7.222 / data_run$Pos_384.12058_5.37
  # 构建长格式数据
  data_long <- data.frame(
    Condition = data_run$IDHmut,
    Value = data_run[[compound]],  # 注意使用 [[ ]] 提取列
    ID = data_run$samplename,
    Grade = data_run$Grade
  )
  
  # 构建 Grade_new 分组：2 和 3 合并为 "2_3"
  data_long <- data_long %>%
    mutate(Grade_new = case_when(
      Grade == "1" ~ "1",
      Grade %in% c("2", "3") ~ "2_3",
      Grade == "4" ~ "4"
    )) %>%
    mutate(
      Condition = factor(Condition, levels = c("no", "yes")),
      Grade_new = factor(Grade_new, levels = c("1", "2_3", "4"))
    )
  
  # 筛选 Grade_new 为 "2_3" 或 "4"
  subdata <- data_long %>% filter(Grade_new %in% c("2_3", "4"))
  
  # 按 Grade_new 分组进行统计检验
  stats_result <- subdata %>%
    group_by(Grade_new) %>%
    summarise(
      p_value = wilcox.test(Value ~ Condition)$p.value,
      .groups = 'drop'
    ) %>%
    mutate(compound = compound) %>%
    mutate(name = compound_info[compound,"Name"])
  
  # 追加到结果列表中
  results[[compound]] <- stats_result
}

# 合并为一个数据框
final_result <- do.call(rbind, results)

# 写入 CSV
#write.csv(final_result, file = "./统计结果_IDH/IDHmut_Pvalues_by_compound_and_grade.csv", row.names = FALSE)


#####
####venn plot_差异代谢物####
library(VennDiagram)
###读取T检验结果，构建xset
##无名字
res1 <- read.csv("res_IDH_grade23_modified.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res1) <- res1$peaks
res2 <- read.csv("res_IDH_grade4_modified.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res2) <- res2$peaks
res3 <- read.csv("res_IDH_grade12_modified.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res3) <- res3$peaks
##有名字
res1 <- read.csv("res_tf_IDH_grade23_modified.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res1) <- res1$peaks
res2 <- read.csv("res_tf_IDH_grade4_modified.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res2) <- res2$peaks
res3 <- read.csv("res_tf_IDH_grade12_modified.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
##形成list
xset = list(
  grade2_3=subset(res1,group=="W")[,"peaks"],
  grade4=subset(res2,group=="W")[,"peaks"]
  # grade1_2=subset(res3,group=="W")[,"peaks"]
)

# 样本五组维恩图
venn.plot <- venn.diagram(
  xset,
  filename = NULL, # 导出文件名
  scaled = TRUE,
  col = "black", # 维恩图每个组边的颜色
  fill = c(grade2_3="#0099e5",grade4="#ff4c4c"), # 各组的填充颜色
  alpha = 0.50, # 透明度
  cex = c(1.5), # 向量给出每个区域标签的大小
  cat.col = c(grade2_3="#0099e5",grade4="#ff4c4c"), # 向量给出每个类别名称的颜色
  cat.cex = 1.5, # 向量给出每个类别名称的大小
  cat.fontface = "bold", # 向量给出每个类别名称的字体
  margin = 0.05 # 以网格单位表示图表周围空白的数量
)
pdf('Venn_2set_tf_IDH_modified_W.pdf', width = 4, height = 4)
grid.draw(venn.plot)
dev.off()
##输出交集化合物名称
intersect_compoundsW <- intersect(x=subset(res2,group=="W")[,"peaks"],
                                             y=subset(res1,group=="W")[,"peaks"])
intersect_compoundsM <- intersect(x=subset(res2,group=="M")[,"peaks"],
                                              y=subset(res1,group=="M")[,"peaks"])
intersect_compounds <- c(intersect_compoundsW,intersect_compoundsM)
write.csv(res1[intersect_compounds,],"intersect_2sets_tf_compounds_modified.csv")
remove(intersect_compoundsM,intersect_compoundsW)
#####
####venn plot_相关代谢物####
library(VennDiagram)
###读取T检验结果，构建xset
##无名字
res1 <- read.csv("cor_2HG_M_modified2.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res1) <- res1$peaks
res2 <- read.csv("cor_2HG_W_modified2.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res2) <- res2$peaks

##有名字
res1 <- read.csv("cor_tf_2HG_M_modified2.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res1) <- res1$peaks
res2 <- read.csv("cor_tf_2HG_W_modified2.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res2) <- res2$peaks
##形成list
xset = list(
  IDHwt_cor_pos=subset(res1,p_value<0.05&正负=="1")[,"peaks"],
  IDHwt_cor_neg=subset(res1,p_value<0.05&正负=="0")[,"peaks"],
  IDHmut_cor_pos=subset(res2,p_value<0.05&正负=="1")[,"peaks"],
  IDHmut_cor_neg=subset(res2,p_value<0.05&正负=="0")[,"peaks"]
)

# 样本五组维恩图
venn.plot <- venn.diagram(
  xset,
  filename = NULL, # 导出文件名
  scaled = TRUE,
  col = "black", # 维恩图每个组边的颜色
  fill = c(IDHwt_cor_pos="#0099e5",IDHwt_cor_neg="#ff4c4c",IDHmut_cor_pos="#80d380",IDHmut_cor_neg="#f7f785"), # 各组的填充颜色
  alpha = 0.50, # 透明度
  cex = c(1.5), # 向量给出每个区域标签的大小
  cat.col = c(IDHwt_cor_pos="#0099e5",IDHwt_cor_neg="#ff4c4c",IDHmut_cor_pos="#80d380",IDHmut_cor_neg="#f7f785"), # 向量给出每个类别名称的颜色
  cat.cex = 1.5, # 向量给出每个类别名称的大小
  cat.fontface = "bold", # 向量给出每个类别名称的字体
  margin = 0.05 # 以网格单位表示图表周围空白的数量
)
pdf('Venn_cor_4set_IDH_modified2.pdf', width = 4, height = 4)
grid.draw(venn.plot)
dev.off()
##输出交集化合物名称
intersect_compoundsW <- intersect(x=subset(res2,group=="W")[,"peaks"],
                                  y=subset(res1,group=="W")[,"peaks"])
intersect_compoundsM <- intersect(x=subset(res2,group=="M")[,"peaks"],
                                  y=subset(res1,group=="M")[,"peaks"])
intersect_compounds <- c(intersect_compoundsW,intersect_compoundsM)
write.csv(res1[intersect_compounds,],"intersect_2sets_tf_compounds_modified.csv")
remove(intersect_compoundsM,intersect_compoundsW)
#####
####热图####
##限定数据
library(pheatmap)
bk <- seq(-2,2,0.01)
set.seed(123)
# subset(res,group=="Higher_in_Primary"|group=="Higher_in_Recurrent")[,"compound_name"]
anotations_col <- data_lgz[,c("Grade","IDHmut","codel1p19q","MGMT","TERT","Gender","Age_level","Path.ID"),drop=F]
anotations_col <- data_lgz[,c("Grade","codel1p19q","MGMT","TERT","Path.ID"),drop=F]
ann_colors = list(
  Grade=c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"),
  Path.ID=c("A"="#3a76a4", "O"="#eac33e", "G"="#8e244d", "JN"="#A1CCD1", "Gm"="#6b0f24"),
  IDHmut=c("no"="#217b97","yes"="#9e2997","NA"="#d7dcdd"),
  codel1p19q=c("no"="#788cb6", "yes"="#decba5","NA"="#d7dcdd"),
  MGMT=c("no"="#788cb6", "yes"="#2e9fff","NA"="#d7dcdd"),
  TERT=c("no"="#788cb6", "yes"="#8aba56","NA"="#d7dcdd"),
  Gender=c("F"="#f54785", "M"="#001a57"),
  Age_level=c("≤30"="#338D11","30-40"="#8EBA77","40-50"="#E9E8DD","50-60"="#EFB27B","＞60"="#F67C1A")
)
# colorRampPalette(c("#338d11","#e9e8dd","#f67c1a"))(5)

##读取feature顺序
intersect_compounds <- read.csv("intersect_2sets_compounds_modified.csv",row.names = 1,check.names = F)[,"peaks"]
featurecolumns <- intersect_compounds
orders <- rownames(data_lgz)[order(data_lgz$IDHmut)]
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
              # cellwidth = 8,
              filename = "heatmap_IDH_order_in_IDHmut_modified.pdf",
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

#####
####相关性分析####
###person
#这里根据每次用的数据进行修改
#Z值相关
data_run <- data_lgz
data_run <- subset(data_lgz,Grade%in%c("1","2","3","4")&IDHmut=="yes")

# #原始值相关
# data_run <- data_nbytic[rownames(data_lgz),]
# data_run <- subset(data_run,IDHmut=="yes")
# data_run <- data_lgz
# 创建一个空的dataframe来保存结果
result <- data.frame()
# 循环遍历每一列
for (i in compound_tf_columns) {
  # 计算相关性
  correlation <- cor.test(data_run[,"Grade"], data_run[,i],method = "kendall")
  
  # 计算离散程度
  dispersion <- sd(data_run[,i])
  
  # 将结果保存到dataframe
  result <- rbind(result, data.frame(
    peaks = i,
    r = correlation$estimate,
    rPorN = ifelse(correlation$estimate>0,1,0),
    rabs = abs(correlation$estimate),
    p_value = correlation$p.value,
    dispersion = dispersion
  ))
}

#输出结果列表，注意修改文件名
write.csv(x = merge(x = result,y = compound_tf_info,by="peaks"),file = "cor_tf_2HG_IDHwt_grade_modified2.csv")

#####
####相关性热图####
library(corrplot)
library(ggcorrplot)
library(ggpubr)
data_run <- subset(data_lgz,Grade %in% c("1") & IDHmut=="no")
data_run <- data_run[,compound_tf_columns]
colnames(data_run)=compound_tf_info[compound_tf_columns,"name_with_ion"]
mycol <- colorRampPalette(c("#0AA1FF","white", "#F5CC16"), alpha = TRUE)
corr <- round(cor(data_run), 3)
pmat <- cor_pmat(data_run)
pdf(file = "cor.pdf",width = 100,height = 100)
corrplot(corr, p.mat = pmat, 
         insig = "blank",method = 'color', 
         order = 'hclust',tl.pos = T,
         col=mycol(200))
dev.off()

#####
####相关性散点图（带分布）####
library(ggplot2)
library(ggExtra)
data_run <- data_nbytic[rownames(data_lgz),]
data_run <- data_lgz
data_run <- subset(data_lgz,Grade %in% c("2","3","4"))
data_run$IDHgroup <- ifelse(
  data_run$Grade=="1",
  "grade1",
  ifelse(
    data_run$IDHmut=="yes",
    "IDHmut",
    "IDHwt"
  )
)
# compound_name="Neg_162.05121_6.302"
p <- ggplot(data_run, aes(x = Neg_148.0355_6.269, y = Pos_768.58426_0.81)) +
  geom_point(aes(color = IDHgroup), size = 0.2) +  # Add points
  geom_smooth(aes(color = IDHgroup, fill = IDHgroup), method = "lm") +  # Add regression line with confidence interval
  labs(x = "2HG", y = "m/z 769.59135", title = "") +  # Add labels and title
  ggthemes::theme_few() +  # Use gray theme
  theme(text = element_text(size = 8),
        legend.position = "none",
        title = element_text(size = 8),
        axis.text = element_text(size = 8),  # 设置轴文本的大小
        axis.title = element_text(size = 8),  # 设置轴标题的大小
        legend.text = element_text(size = 8),  # 设置图例文本的大小
        legend.title = element_text(size = 8)) +  # Bold labels (adjust as needed)
  ggpubr::stat_cor(aes(color = IDHgroup),label.x.npc = "left",label.y.npc = "top")+
  scale_color_manual(values = c("IDHwt"="#217b97","IDHmut"="#9e2997","grade1"="#A3B48D"))+
  scale_fill_manual(values = c("IDHwt"="#217b97","IDHmut"="#9e2997","grade1"="#A3B48D"))
p
pp <- ggMarginal(p,type = "density",alpha=0.6,
                 groupColour = T,groupFill = T)
pp
filename <- paste0("./corplot/","2HG-Pos_768.58426_0.81.pdf")
ggsave(plot = pp,filename = filename,width = 60,height = 50,units = "mm")           

#####
####相关性散点图-简单版####
library(ggplot2)

data_run <- data_nbytic[rownames(data_lgz),]
data_run <- data_lgz
data_run <- subset(data_lgz,Grade %in% c("2","3","4"))
data_run$IDHgroup <- ifelse(
  data_run$Grade=="1",
  "grade1",
  ifelse(
    data_run$IDHmut=="yes",
    "IDHmut",
    "IDHwt"
  )
)
# compound_name="Neg_162.05121_6.302"
p <- ggplot(data_run, aes(x = Neg_130.02502_6.267, y = Neg_104.04579_3.521)) +
  geom_point(aes(color = IDHgroup), size = 0.1) +  # Add points
  geom_smooth(aes(color = IDHgroup, fill = IDHgroup), method = "lm") +  # Add regression line with confidence interval
  labs(x = "D-2HG", y = "SAM_SAH", title = "") +  # Add labels and title
  ggthemes::theme_few() +  # Use gray theme
  theme(text = element_text(size = 8),
        legend.position = "none",
        title = element_text(size = 8),
        axis.text = element_text(size = 8),  # 设置轴文本的大小
        axis.title = element_text(size = 8),  # 设置轴标题的大小
        legend.text = element_text(size = 8),  # 设置图例文本的大小
        legend.title = element_text(size = 8)) +  # Bold labels (adjust as needed)
  ggpubr::stat_cor(aes(color = IDHgroup),label.x.npc = "left",label.y.npc = "top")+
  scale_color_manual(values = c("IDHwt"="#217b97","IDHmut"="#9e2997","grade1"="#A3B48D"))+
  scale_fill_manual(values = c("IDHwt"="#217b97","IDHmut"="#9e2997","grade1"="#A3B48D"))
p
pp <- ggMarginal(p,type = "density",alpha=0.6,
                 groupColour = T,groupFill = T)
pp
filename <- paste0("./corplot/","2HG-SAM_SAH.pdf")
ggsave(plot = pp,filename = filename,width = 60,height = 50,units = "mm")       
#####
####风险评分模型的多因素分析####
#载入R包
library(plyr)
library(survminer) # 加载包
library(survival) # 加载包
data_run <- subset(data_lgz,IDHmut=="yes")
# 无需对变量手动进行文本-因子转化
# 也无需对删失值进行处理，程序会自动进行
# 构建模型的y，多因素则只需修改这一行代码和第3-(2)步代码
# y<- Surv(time=clinical$OS.time,event=clinical$OS==1)
# y<- Surv(time=clinical$PFI.time,event=clinical$PFI==1)
y<- Surv(time=data_run$OS.time,event=data_run$OS.status=="1")
#批量单因素回归模型建立：Uni_cox_model
Uni_cox_model<- function(x){
  FML <- as.formula(paste0 ("y~",x))
  cox<- coxph(FML,data=data_run)#这里修改数据来源
  cox1<-summary(cox)
  HR <- round(cox1$coefficients[,2],3)#保留3位小数
  PValue <- round(cox1$coefficients[,5],3)
  CI5 <-round(cox1$conf.int[,3],3)
  CI95 <-round(cox1$conf.int[,4],3)
  Uni_cox_model<- data.frame('Characteristics' = x,
                             'HR' = HR,
                             'CI5' = CI5,
                             'CI95' = CI95,
                             'p' = PValue)
  return(Uni_cox_model)}  
#3.将想要进行的单因素回归变量输入模型
#3-(1)查看变量的名字和序号
# names(clinical)
#3-(2)输入变量序号
# variable.names<- colnames(clinical)[c(8,4,15,16,17,11,12,24)] 
variable.names<- compound_columns
#4.输出结果
Uni_cox <- lapply(variable.names, Uni_cox_model)
Uni_cox <- ldply(Uni_cox,data.frame)
write.csv(Uni_cox,file = "cox_uni_OS_compounds_lgz_M.csv")






###多因素
#多因素模型建立
mul_cox_model<- as.formula(paste0 ("y~",
                                   paste0(c(Uni_cox$Characteristics[Uni_cox$p<0.05],"Age"),
                                          collapse = "+")))
#y<- Surv(time=clinical[rownames(m),]$OS.time,event=clinical[rownames(m),]$OS==1)#1为复发
mul_cox<-coxph(mul_cox_model,data=data_nbytic,)
cox4<-summary(mul_cox) 

#3.提取多因素回归的信息
mul_HR<- round(cox4$coefficients[,2],3) 
mul_PValue<- round(cox4$coefficients[,5],3) 
mul_CI1<-round(cox4$conf.int[,3],3)
mul_CI2<-round(cox4$conf.int[,4],3)

#4.多因素结果优化并成表：mul_cox1
mul_CI<-paste(mul_CI1,'-',mul_CI2)
mul_cox1<- data.frame("HR"=mul_HR,"CI"=mul_CI, "P"=mul_PValue)
write.csv(mul_cox1,file = "cox_multi_OS_compounds_raw.csv")


# #5.优化表格，这里举例HR+95% CI+P 风格
# Uni_cox$CI<-paste(Uni_cox$CI5,'-',Uni_cox$CI95)
# Uni_cox<-Uni_cox[,-3:-4]


remove(y,variable.names,mul_cox,cox4,
       mul_HR,mul_PValue,mul_CI1,mul_CI2,mul_CI)

#####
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
roc_result <- roc(IDHmut~Neg_148.0355_6.269+Neg_304.05887_6.263+Neg_176.02748_6.28+Neg_86.03519_6.267+Neg_196.03373_6.294+Neg_104.0458_6.269+Neg_130.02502_6.267,
                  data=data_run,
                  aur=T,
                  ci=TRUE,
                  smooth=T,
                  levels = c("yes", "no"))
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
  annotate("text",x=0.75,y=0.125,label=paste("Neg_148.0355_6.269:", round(roc_result$Neg_148.0355_6.269$auc,3)))+
  annotate("text",x=0.75,y=0.25,label=paste("Neg_304.05887_6.263:", round(roc_result$Neg_304.05887_6.263$auc,3)))+
  annotate("text",x=0.75,y=0.375,label=paste("Neg_176.02748_6.28:", round(roc_result$Neg_176.02748_6.28$auc,3)))+
  annotate("text",x=0.75,y=0.5,label=paste("Neg_86.03519_6.267:", round(roc_result$Neg_86.03519_6.267$auc,3)))+
  annotate("text",x=0.75,y=0.675,label=paste("Neg_176.02748_6.28:", round(roc_result$Neg_104.0458_6.269$auc,3)))+
  annotate("text",x=0.75,y=0.8,label=paste("Neg_86.03519_6.267:", round(roc_result$Neg_130.02502_6.267$auc,3)))+
  annotate("text",x=0.75,y=0.925,label=paste("Neg_196.03373_6.294:", round(roc_result$Neg_196.03373_6.294$auc,3)))

p
ggsave("ROC_path_AO_4features.pdf",plot = p,
       width = 60,height = 50,units = "mm")
