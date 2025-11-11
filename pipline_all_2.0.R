library(dplyr)


####临床信息####
library(readxl)
library(tidyverse)
library(tidyr)
clinical_info <- as.data.frame(
  read_excel("clinicalinfo_575_病理原版_4分类.xlsx",na = "NA"))
rownames(clinical_info) <- clinical_info$samplename
###转换变量类型
numeric_cols <- c("PFS.time", "OS.time","PFS.status", "OS.status","tumorvolume")
factor_cols <- c("run_group","Gender", "Grade", "IDHmut", "codel1p19q","MGMT",
                 "TERT","化疗与否","放疗","Pathology","Path.ID")#这些是分类（字符型）变量
clinical_info <- clinical_info %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
###按照级别、病理和IDH把患者分为6组
clinical_info$pathgroup <- ifelse(
  clinical_info$Grade %in% c("2","3") & clinical_info$IDHmut=="yes" & clinical_info$Path.ID=="A", "g23mutA",
  ifelse(
    clinical_info$Grade %in% c("2","3") & clinical_info$IDHmut=="yes" & clinical_info$Path.ID=="O","g23mutO",
    ifelse(
      clinical_info$Grade %in% c("2","3") & clinical_info$IDHmut=="no" & clinical_info$Met_Gene_mismatch2=="no","g23wt-2HGlow",
      ifelse(
        clinical_info$Grade %in% c("2","3") & clinical_info$IDHmut=="no" & clinical_info$Met_Gene_mismatch2=="yes","g23wt-2HGhigh",
        ifelse(
          clinical_info$Grade %in% c("4") & clinical_info$IDHmut=="yes" & clinical_info$Path.ID=="A", "g4mutA",
          ifelse(
            clinical_info$Grade %in% c("4") & clinical_info$IDHmut=="no" & clinical_info$Path.ID=="G", "gbm",
            ifelse(
              clinical_info$Grade %in% c("1"),"Grade1",
              "others"
            )
          )
        )
      )
    )
  )
)
str(clinical_info)

clinical_info$gradegroup <- ifelse(
  clinical_info$Grade %in% c("2","3") , "grade23",
  ifelse(
    clinical_info$Grade %in% c("4") , "grade4","grade1"
  )
)
## 基线特征描述统计
library(dplyr)
library(autoReg)
baslinedata <- clinical_info[,c("Gender","Age","IDHmut","codel1p19q","MGMT","TERT",
                                "化疗与否","放疗"
                                # ,"Store_time","pathgroup"
                                )]
ft=gaze(data=baslinedata) %>% myft()
ft
# library(rrtable)
# table2pptx(ft) #Exported table as Report.pptx
# table2docx(ft) #Exported table as Report.docx
remove(baslinedata,ft)
detach("package:rrtable", unload=TRUE)
detach("package:moonBook", unload=TRUE)
detach("package:autoReg", unload=TRUE)
#####
####绘制6分组生存曲线####
library(survminer);library(survival);library(ggpubr)
fit_OS <- survfit(Surv(OS.time,OS.status) ~ gradegroup,  # 创建生存对象 
                  data = clinical_info) # 数据集来源
fit_PFS <- survfit(Surv(PFS.time,PFS.status) ~ gradegroup,  # 创建生存对象 
                   data = clinical_info) # 数据集来源
fit_OS # 查看拟合曲线信息
s<-ggsurvplot(fit_OS, data = clinical_info,
              surv.median.line = "hv",
              conf.int = F,#加入看置信区间
              risk.table = F,
              pval = F,
              palette = c("#A1CCD1","#818058",'#BF382A'),
              xlab = "OS(month)",
              ylab = "survival probability",
              legend = c(0.8,0.75),
              legend.title = "",
              # fun = "event",
              cumcensor = F,
              break.x.by = 24
)
ggpar(s, 
      font.main = c(8),
      font.x = c(8),
      font.y = c(8),
      font.caption = c(8), 
      font.legend = c(8), 
      font.tickslab = c(8),
      font.xtickslab = c(8), 
      font.ytickslab = c(8))
s
pdf(file = "OS_gradegroup2.pdf", height = 3, width = 4,onefile = FALSE)#保存图片
print(s)
dev.off()
#####
####化合物信息####
compound_info <- read.csv("compoundsinfo_posandneg_normbyQC.csv",header = T,check.names = F)
rownames(compound_info) <- compound_info$peaks
compound_columns <- subset(compound_info,RT>0)[,"peaks"]
compound_columns_qualified <- subset(compound_info,RT>0 & Tags %in% c("A","B","C"))[,"peaks"]

compound_tf_info <- read.csv("compoundsinfo_posandneg_TFselect.csv",header = T,check.names = F)
rownames(compound_tf_info) <- compound_tf_info$peaks
compound_tf_columns <- subset(compound_tf_info,RT>0)[,"peaks"]

compound_combined_info <- read.csv("compoundsinfo_posandneg_normbyQC_mergeTF.csv",header = T,check.names = F)
rownames(compound_combined_info) <- compound_combined_info$peaks
compound_combined_columns <- subset(compound_combined_info,RT>0)[,"peaks"]
###merge data
##CDdata
data_Neg <- read.csv("../Neg/Neg_2164_nbytic.csv",header = T,check.names = FALSE,
                     row.names = 1)
data_Pos <- read.csv("../Pos/Pos_3317_nbytic.csv",header = T,check.names = FALSE,
                     row.names = 1)
data_nbytic <- merge(x = data_Pos, y = data_Neg, by = "samplename")
rownames(data_nbytic) <- data_nbytic$samplename
# ##TF挑选
# data_Neg <- read.csv("../Neg/Neg_TF_nbytic.csv",header = T,check.names = FALSE,
#                      row.names = 1)
# data_tf_nbytic$Neg_148.0355_6.269 <- data_Neg[rownames(data_tf_nbytic),"Neg_148.0355_6.269"]
# data_Pos <- read.csv("../Pos/Pos_TF_nbytic.csv",header = T,check.names = FALSE,
#                      row.names = 1)
# data_tf_nbytic <- merge(x = data_Pos, y = data_Neg, by = "samplename")
# rownames(data_tf_nbytic) <- data_tf_nbytic$samplename
# remove(data_Neg,data_Pos)
# ##导出给雨薇
# write.csv(x = data_nbytic,file = "data_nbytic_0625.csv")
# write.csv(x = data_tf_nbytic,file = "data_nbytic_tf.csv")
# 
data_nbytic <- read.csv("data_nbytic_0625.csv",header = T,check.names = F,row.names = 1,
                        fileEncoding = "GBK")
data_tf_nbytic <- read.csv("data_nbytic_tf.csv",header = T,check.names = F,row.names = 1,
                        fileEncoding = "GBK")
###合并新的临床信息进文件
data_nbytic <- merge(x = clinical_info,y = data_nbytic,by = "samplename")
rownames(data_nbytic) <- data_nbytic$samplename
data_tf_nbytic <- merge(x = clinical_info,y = data_tf_nbytic,by = "samplename")
rownames(data_tf_nbytic) <- data_nbytic$samplename
###计算平均密度
compound_info$mean_in_samples <- colMeans(data_nbytic[,compound_info$peaks])
compound_tf_info$mean_in_samples <- colMeans(data_tf_nbytic[,compound_tf_info$peaks])
###明确数据类型
numeric_cols <- c("PFS.time", "OS.time","PFS.status", "OS.status","tumorvolume")
factor_cols <- c("run_group","Gender", "Grade", "IDHmut", "codel1p19q","MGMT",
                 "TERT","化疗与否","放疗","Pathology","Path.ID")#这些是分类（字符型）变量
clinical_info <- clinical_info %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
numeric_cols <- c("PFS.time", "OS.time","PFS.status", "OS.status","tumorvolume",compound_columns)
data_nbytic <- data_nbytic %>%
  mutate(samples = rownames(.)) %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))
numeric_cols <- c("PFS.time", "OS.time","PFS.status", "OS.status","tumorvolume",compound_tf_columns)
data_tf_nbytic <- data_tf_nbytic %>%
  mutate(samples = rownames(.)) %>%
  mutate(across(all_of(numeric_cols), as.numeric)) %>%
  mutate(across(all_of(factor_cols), as.factor))

remove(numeric_cols,factor_cols)

###合并CD与tf数据
featurelist <- read.csv("CD中缺少的tf化合物列表.csv",header = T,row.names = 1)
featurename <- featurelist$peaks
data_combined_nbytic <- cbind(
  data_nbytic,
  data_tf_nbytic[, featurename, drop = FALSE]
)
remove(featurelist,featurename)
#####
####一些确认的峰合并（暂不执行/弃用）####
data_nbytic[,"Neg_240.17134_0.881"] <- data_nbytic[,"Neg_240.17134_0.881"]+data_nbytic[,"Neg_240.17134_1.024"]
data_nbytic[,"Pos_218.12612_7.262"] <- data_nbytic[,"Pos_218.12612_7.262"]+data_nbytic[,"Pos_218.12618_7.036"]
data_nbytic[,"Pos_231.15756_7.66"] <- data_nbytic[,"Pos_231.15756_7.66"]+data_nbytic[,"Pos_231.15758_7.457"]
#####
##转换小数为整数（暂不执行/弃用）####
# range(data_nbytic[,compound_columns])
# #[1] 4.88000e-09 7.94418e-01
data_inte <- data_nbytic
data_inte[,compound_columns] <- data_nbytic[,compound_columns]*10^12

data_inte <- data_tf_nbytic
data_inte[,compound_tf_columns] <- data_tf_nbytic[,compound_tf_columns]*10^12

write.csv(data_inte[,c("Grade","IDHmut","Path.ID",compound_columns)],"data_inte_forMetaboanalyst.csv")
write.csv(subset(data_inte,Grade %in% c("2","3") & Path.ID %in% c("A","O"))[,c("Grade","IDHmut","Path.ID",compound_columns)],"data_inte_forMetaboanalyst_AO.csv")
#####
####normalize####
### normalize and centralize
##CD
data_lgz <- data_nbytic
# data_lgz <- subset(data_lgz,Met_Gene_mismatch2=="no")
# data_lgz[,compound_columns] <- data_lgz[,compound_columns]*10^12
data_lgz[,compound_columns] <- log10(data_lgz[,compound_columns])
data_lgz[,compound_columns] <- scale(data_lgz[,compound_columns],center = T,scale = T)
##本地库
data_lgz <- data_tf_nbytic
# data_lgz <- subset(data_lgz,Met_Gene_mismatch2=="no")
# data_lgz[,compound_tf_columns] <- data_lgz[,compound_tf_columns]*10^12
data_lgz[,compound_tf_columns] <- log10(data_lgz[,compound_tf_columns])
data_lgz[,compound_tf_columns] <- scale(data_lgz[,compound_tf_columns],center = T,scale = T)
###合并库
data_lgz <- data_combined_nbytic
data_lgz[,compound_combined_columns] <- log10(data_lgz[,compound_combined_columns])
data_lgz[,compound_combined_columns] <- scale(data_lgz[,compound_combined_columns],center = T,scale = T)
#####
####计算化合物配对商####
# Load the data
df <- as.data.frame(t(data_tf_nbytic[,compound_tf_columns]))
# define compound names
compound_names <- compound_info_172$peaks
# Initialize an empty data frame to store the new rows
new_df <- data.frame()
# # Loop over all pairs of compounds
# for (comp1 in 1:(nrow(df)-1)) {
#   for (comp2 in (comp1+1):nrow(df)) {
#     # Calculate quotients
#     quotients <- df[comp1,] / df[comp2,]
#     # Add row name
#     rownames(quotients) <- paste(compound_names[comp1], compound_names[comp2], sep="_")
#     
#     # Add new row to the data frame
#     new_df <- rbind(new_df, quotients)
#   }
# }
# #拼接表格
# compound_quotients <- rownames(new_df)
# new_df <- as.data.frame(t(new_df))
# data_raw <- cbind(data_raw,new_df)
# write.csv(data_raw,"K_neg172_quotients_with_clinic.csv")
# data_run <- data_raw

##并行运算
library(parallel)

df <- as.data.frame(t(data_tf_nbytic[,compound_tf_columns]))
compound_names <- compound_tf_columns

# Define the number of cores you want to use
numCores <- detectCores() - 2

# Initialize a cluster with the defined number of cores
cl <- makeCluster(numCores)

# Export variables and libraries to the cluster
clusterExport(cl, c("df", "compound_names"))
clusterEvalQ(cl, library(parallel))

results_list <- parLapply(cl, 1:(nrow(df)-1), function(comp1) {
  lapply((comp1+1):nrow(df), function(comp2) {
    quotients <- df[comp1,] / df[comp2,]
    rownames(quotients) <- paste(compound_names[comp1], compound_names[comp2], sep="_")
    quotients
  })
})

# Stop the cluster when it is no longer needed
stopCluster(cl)

new_df <- do.call(rbind, unlist(results_list, recursive = FALSE))

##生成新的表格用于分析
data_quotients <- as.data.frame(t(new_df))
data_quotients$samplename <- rownames(data_quotients)
data_quotients <- merge(x = clinical_info,y = data_quotients,by = "samplename")
rownames(data_quotients) <- data_quotients$samplename
compound_quotients_columns <- colnames(data_quotients[,29:37978])


#####
####热图####
library(pheatmap)
bk <- seq(-2,2,0.01)
set.seed(123)
# subset(res,group=="Higher_in_Primary"|group=="Higher_in_Recurrent")[,"compound_name"]
anotations_col <- data_nbytic[,c("Grade","IDHmut","codel1p19q","MGMT","TERT","Gender","Age_level","Path.ID"),drop=F]
anotations_col <- data_nbytic[,c("Grade","IDHmut"),drop=F]
anotations_col <- data_combined_nbytic[,c("Grade"),drop=F]
ann_colors = list(
  Grade=c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"),
  Path.ID=c("A"="#439fd3", "O"="#335238", "G"="#8e244d", "JN"="#A1CCD1", "Gm"="#6b0f24"),
  IDHmut=c("no"="#788cb6","yes"="#7d3f98","NA"="#d7dcdd"),
  codel1p19q=c("no"="#788cb6", "yes"="#decba5","NA"="#d7dcdd"),
  MGMT=c("no"="#788cb6", "yes"="#2e9fff","NA"="#d7dcdd"),
  TERT=c("no"="#788cb6", "yes"="#8aba56","NA"="#d7dcdd"),
  Gender=c("F"="#f54785", "M"="#001a57"),
  Age_level=c("≤30"="#338D11","30-40"="#8EBA77","40-50"="#E9E8DD","50-60"="#EFB27B","＞60"="#F67C1A")
)
# colorRampPalette(c("#338d11","#e9e8dd","#f67c1a"))(5)

##读取feature顺序
featureorder <- read.csv(file = "heatmap_order_grade1_23_4.csv",header = T,check.names = F)
featureorder <- read.csv(file = "级别气泡图_有名字.csv",header = T,check.names = F)
featureorder <- read.csv(file = "heatmap筛选_log2_0.6_可信化合物list.csv",header = T,check.names = F)
featureorder <- read.csv(file = "PCA_PC1loadingsf_top500.csv",header = T,check.names = F)
featureorder <- read.csv(file = "PCA_tf_PC1loadings_top50.csv",header = T,check.names = F)
rownames(featureorder) <- featureorder$peaks
featurecolumns <- featureorder$peaks
orders <- order(data_combined_nbytic$Grade)
data <- as.data.frame(t(data_combined_nbytic[orders,featurecolumns]))
rownames(data) <- featureorder$name
p <- pheatmap(data,
              annotation_col = anotations_col,
              # annotation_row = featureorder[,"name",drop=F],
              annotation_colors = ann_colors,
              annotation_legend = T,
              color = colorRampPalette(c("#a143cf","white","#fed601"))(length(bk)-1),
              cluster_cols = F,#treeheight_col = 10,
              cluster_rows = T,#treeheight_row = 10,
              # clustering_method = "ward.D2",
              scale = "row",
              show_colnames = F,
              show_rownames = T,
              fontsize_row = 6,
              fontsize_col = 6,fontsize = 6,
              # gaps_col = 41,
              # gaps_row = c(503,850),
              # legend_breaks=seq(-3,3,1),
              breaks=bk,
              cellheight = 9,
              # cellwidth = 9,
              # fontsize = 6,
              filename = "heatmap_allpantients_筛选_log2_0.6_可信化合物list_cluster.pdf",
              border = FALSE)
p
comporder <- p$tree_row$order
# pdf(file = "heatmap_grade1-4_CD.pdf", height = 10000, width = 10000)#保存图片
# print(p)
dev.off()
# remove(bk,orders,p,ann_colors,anotations_col)
# t(data_lgz[orders,compound_columns])[p$tree_row$order, ] %>% 
#   write.csv("df.csv")
# p$tree_row$order[1:5]

##绘制mz和RT折线图
library(ggplot2)
c("#f8766d","#00bfc4")
p <- ggplot(compound_info[featurecolumns,], aes(x = peaks, y = mean_in_samples)) +
  geom_point(size=1,col="#631d76") +  # 添加散点
  # geom_smooth(method = "lm", se = FALSE) +  # 添加拟合曲线，不显示置信区间
  theme_classic() +  # 使用简洁主题
  labs(y = "RT", x = "", title = "") +  # 添加标签并移除x轴标签
  ylim(0,0.0001)+
  coord_flip() +  # 顺时针旋转90度
  theme(axis.text.y = element_blank(),  # 隐藏x轴文本
        axis.ticks.y = element_blank(),  # 隐藏x轴刻度线
        axis.title.y = element_blank())  # 隐藏x轴标题
p
ggsave(plot = p,width = 30,height = 120,units = "mm",
       filename = "heatmap_meanintensity_grade1_23_4.pdf")

#####
####groupT####
###data
data_run <- data_lgz
nbytic <- data_nbytic
res <- data.frame()
sample_group1 <- rownames(data_run)[data_run$Grade %in% c("1")]
sample_group2 <- rownames(data_run)[data_run$Grade %in% c("2","3","4")]
for (compound in compound_columns) {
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
res$adjust_p <- p.adjust(res$p_value, method = "BH")
res$group<-as.factor(ifelse(res$adjust_p< 0.05 & abs(res$log2FC_median) >= 1,
                            ifelse(res$log2FC_median>= 1 ,'Grade_1','Grade_234'),'NS'))
res_comp <- merge(x = res,y = compound_info,by = "peaks") %>% 
  write.csv(file = "res_Grade_1_vs_Grade_234.csv",fileEncoding = "UTF-8")

###data_tf
data_run <- data_lgz
nbytic <- data_tf_nbytic
res <- data.frame()
sample_group1 <- rownames(data_run)[data_run$Grade %in% c("4")]
sample_group2 <- rownames(data_run)[data_run$Grade %in% c("1","2","3")]
for (compound in compound_tf_columns) {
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
res$adjust_p <- p.adjust(res$p_value, method = "BH")
res$group<-as.factor(ifelse(res$adjust_p< 0.05 & abs(res$log2FC_median) >= 1,
                            ifelse(res$log2FC_median>= 1 ,'Grade_4','Grade_123'),'NS'))
res_comp <- merge(x = res,y = compound_tf_info,by = "peaks") %>% 
  write.csv(file = "res_tf_Grade_4_vs_Grade_123.csv")



#####
####比例饼图####
c("#A1CCD1",'#BF382A', '#0C4B8E',"darkgoldenrod1")

df <- data.frame(
  group = c("higher","DE","rest"),
  value = c(164,2948-164,5475-2948-164)
)
df$percent_value=round(df$value/sum(df$value)*100,digits = 2)
labs <- paste0(df$group,"(",df$percent_value,"%)")
ggdonutchart(df,"value",
             label = labs,
             fill = "group",
             color = "white",
             palette = c("#8a959e","#A1CCD1","#d4d7da")) %>% 
  ggsave(filename="pieplot_grade1.pdf",height = 4,width = 4)

df <- data.frame(
  group = c("higher","DE","rest"),
  value = c(285,4133-285,5475-4133-285)
)
df$percent_value=round(df$value/sum(df$value)*100,digits = 2)
labs <- paste0(df$group,"(",df$percent_value,"%)")
ggdonutchart(df,"value",
             label = labs,
             fill = "group",
             color = "white",
             palette = c("#8a959e","#A1CCD1","#d4d7da")) %>% 
  ggsave(filename="pieplot_grade23.pdf",height = 4,width = 4)


df <- data.frame(
  group = c("higher","DE","rest"),
  value = c(319,4111-319,5475-4111-319)
)
df$percent_value=round(df$value/sum(df$value)*100,digits = 2)
labs <- paste0(df$group,"(",df$percent_value,"%)")
ggdonutchart(df,"value",
             label = labs,
             fill = "group",
             color = "white",
             palette = c("#8a959e","#A1CCD1","#d4d7da")) %>% 
  ggsave(filename="pieplot_grade4.pdf",height = 4,width = 4)
#####
####箱线图####
#简化版本
# p <- ggboxplot(
#   data = data_inte,x = "Grade",y=compound,
#   # add = "boxplot",add.params = list(fill="white"),
#   fill = "Grade",color = "#6d6e71",
#   palette = c("#A1CCD1",'#0C4B8E',"darkgoldenrod1",'#BF382A')
# )
# p
##复杂版本
#读入热图相关特征列表
featureorder <- read.csv(file = "heatmap_order_grade1_23_4.csv",
                         header = T,check.names = F)
featurecolumns <- subset(featureorder,tag %in% c("A","B","C"))[,"peaks"]
featurecolumns <- compound_tf_columns
filepath <- "./级别特异代谢物箱线图_TF/"

for (compound in featurecolumns) {
  data_long <- data.frame(
    Condition=data_inte$Grade,
    Value=data_inte[,compound]
  )
  p <- ggplot(data_long, aes(x = Condition, y = Value, fill=Condition)) +
    geom_boxplot(width = 0.5, outlier.shape = NA,fill=NA,
                 color=c("1"="#A1CCD1","2"='#0C4B8E',"3"="darkgoldenrod1","4"='#BF382A')) +
    xlab("")+
    ylab("Norm.area")+
    geom_point(size=0.8,alpha=0.8,shape=21, stroke=0.2,col="black",position = "jitter") +
    scale_fill_manual(values = c("1"="#A1CCD1","2"='#0C4B8E',"3"="darkgoldenrod1","4"='#BF382A'))+
    ggtitle(compound_tf_info[compound,"name_with_ion"]) +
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
  ggsave(p,filename = paste0(filepath,"boxplot_",compound,compound_tf_info[compound,"name_with_ion"],".pdf"),width = 45,height = 40,units = "mm")
}

remove(compound,data_long,p)

###改图，分三组重做
library(ggplot2)
library(ggpubr)
library(scales)
data_nbytic$gradegroup <- ifelse(
  data_nbytic$Grade=="1","grade1",ifelse(
    data_nbytic$Grade=="4","grade4","grade2&3"
  )
)
data_combined_nbytic$gradegroup <- ifelse(
  data_combined_nbytic$Grade=="1","grade1",ifelse(
    data_combined_nbytic$Grade=="4","grade4","grade2&3"
  )
)
my_comp <- list(c("grade1","grade2&3"),
                c("grade1","grade4"),
                c("grade2&3","grade4"))
aalist <- read.csv("AAlist.csv",header = T,check.names = F,fileEncoding = "GBK",
                   row.names = 1)
filepath="级别特异箱线图_修改后/"

#for (compound in aalist$peaks) {
  # compound_name=aalist[compound,2]
  compound="Neg_109.90769_2.355"
  #compound_name="NAD"
  data_long <- data.frame(
    Condition=data_combined_nbytic$gradegroup,
    Value=data_combined_nbytic[,compound]
  )
  
  p <- ggplot(data_long, aes(x = Condition, y = Value, fill=Condition)) +
    xlab("")+
    ylab("Norm.area")+
    geom_point(size=0.8,alpha=0.8,shape=21, stroke=0.2,col="black",position = "jitter") + 
    scale_fill_manual(values = c("grade1"="#A1CCD1","grade2&3"="#818058","grade4"='#BF382A'))+
    geom_boxplot(width = 0.5, outlier.shape = NA,fill=NA,
                 color=c("grade1"="#A1CCD1","grade2&3"="#818058","grade4"='#BF382A')) +
    # scale_y_continuous(labels = function(x) format(x, scientific = TRUE),
    #                    # limits = c(0,0.00006)
    #                    )+
    scale_y_continuous(labels = label_number(accuracy = 0.000001))+
    ggtitle(paste("m/z",compound_info[compound,"mz"])) +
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
    stat_compare_means(
      comparisons = my_comp,      # 指定两两比较
      method      = "wilcox.test",# 检验方法，想用 t 检验就写 "t.test"
      label       = "p.signif",   # 用星号显示显著性
      tip.length  = 0.01,         # 线帽长度
      size = 1,
      hide.ns     = FALSE          # 隐藏不显著的比较
    )
  p
  ggsave(p,filename = paste0(filepath,"boxplot_",
                             compound_info[compound,"mz"],
                             # "_",compound_name,
                             ".pdf"),
         width = 35,height = 32,units = "mm")
  
#}



#####
####火山图####
library(ggplot2)
library(ggrepel)
#配色方案 
c("#009f4d", '#0C4B8E',"darkgoldenrod1",'#BF382A',"#00bfc4","#A1CCD1")
res <- read.csv(file = "res_Grade_4_vs_Grade_123.csv",check.names = F,header = T,
                row.names = 1,fileEncoding = "GBK")
res$group<-as.factor(ifelse(res$adjust_p< 0.05 & abs(res$log2FC_median) >= 0,
                            ifelse(res$log2FC_median>= 0 ,'Grade_4','Grade_123'),'NS'))
p <-ggplot(res, aes(log2FC_median, -log10(adjust_p), fill = group)) +
  # geom_point(alpha=0.6, size=2,shape = 21,color = "black",stroke=0.35)+
  # geom_point(alpha=0.9, size=3, shape = 21)+
  # xlim(-4,5.5)+#limitation for X(log2FC)
  # ylim(0,5)+
  geom_vline(xintercept = 0, lty=2,color = 'gray', lwd=0.5) +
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
  scale_color_manual(values = c( "#0C4B8E","#BF382A","#CDCDCD"))
p
# ggsave("Kgroup/Volcano_gbm_化合物名称参考_RvsP.pdf",height = 20,width = 20)
# ggsave("Kgroup/Volcano_all_RvsP.pdf",height = 90,width = 100,units = "mm")
ggsave("Volcano_Grade_4_vs_Grade123.pdf",height = 55,width = 55,units = "mm")
remove(p,label_df,label_df_p,label_df_r)

#####
####针对2HG的补充和分析####
Neg_148.0355_6.269
##寻找与2HG高度相关的化合物
###person
# 你可以使用cor.test()函数来计算相关性，并获取r值和p值。cor.test()返回一个列表，其中包括r值（estimate）和p值（p.value）。你可以为每个化合物执行这个函数，然后将结果保存到一个新的dataframe中。离散程度通常可以通过计算标准差来得到。
# 
# 以下是一个例子，我假设你的dataframe叫做data_run：
data_run <- data_nbytic#这里根据每次用的数据进行修改
# 创建一个空的dataframe来保存结果
result <- data.frame()
# 循环遍历每一列
for (i in compound_columns) {
  # 计算相关性,注意这里是PFS还是OS
  correlation <- cor.test(data_run$Neg_148.0355_6.269, data_run[,i])
  
  # 计算离散程度
  dispersion <- sd(data_run[,i])
  
  # 将结果保存到dataframe
  result <- rbind(result, data.frame(
    compound = i,
    r = correlation$estimate,
    p_value = correlation$p.value,
    dispersion = dispersion
  ))
}

# # 将结果按照compound列设置为行名
# row.names(result) <- result$compound
# # 删除compound列
# result$compound <- NULL
#输出结果列表，注意修改文件名
write.csv(result,file = "cor_compound_2HG.csv")

###绘图
library(ggpubr)
library(ggpmisc)
top_compounds <- head(result[order(result$r,decreasing = F),], 25)
##单组化合物绘图
p <- ggscatter(data_nbytic,x="Neg_303.06254_6.263",y="Neg_304.05887_6.263",
               ylab = "Neg_304.05887_6.263",xlab = "Neg_303.06254_6.263",
               title = "",
               font.label = "bold",
               ggtheme = theme_bw(),
               color = "black", size = 1, # 点的颜色与大小
               add = "reg.line",  # 添加回归线
               add.params = list(color = "blue", fill = "lightgray"), # 回归线的颜色设置为红色，区间颜色设置为灰色
               conf.int = TRUE, # 添加回归线的置信区间
               cor.coef = TRUE, # 添加相关系数
               cor.coeff.args = list(method = "pearson", label.sep = "\n"))+#选择Pearson相关
  theme(axis.text.x = element_text(size = 8,face = "plain",colour = "black"),
        axis.text.y = element_text(size = 8,face = "plain",colour = "black"),
        axis.title = element_text(size = 8,face = "bold",colour = "black"),
        legend.text = element_text(size = 8,face = "bold",colour = "black")
        )+
  stat_poly_eq(
    aes(label = paste(after_stat(eq.label), ..adj.rr.label.., sep = '~~~~')),
    formula = y ~ x,  parse = TRUE,
    size = 2, #公式字体大小
    label.x = 0.1,  #位置 ，0-1之间的比例
    label.y = 0.95)

ggsave(filename = "Neg_303.06254_6.263-Neg_304.05887_6.263.pdf",plot = p,
       device = "pdf",dpi = "retina",height = 50,width = 60,units = "mm" 
       )

##多个相关做在一张图
# 创建一个空的plot列表
plots <- list()
# 为每个化合物创建一个plot
for (i in 1:25) {
  compound_name <- row.names(top_compounds)[i]
  p <- ggscatter(data_run,x="PFS.time",y=compound_name,
                 ylab = "Intensity",xlab = "PFS.time(months)",
                 title = compound_name,
                 font.label = "bold",
                 ggtheme = theme_gray(),
                 color = "black", size = 1, # 点的颜色与大小
                 add = "reg.line",  # 添加回归线
                 add.params = list(color = "blue", fill = "lightgray"), # 回归线的颜色设置为红色，区间颜色设置为灰色
                 conf.int = TRUE, # 添加回归线的置信区间
                 cor.coef = TRUE, # 添加相关系数
                 cor.coeff.args = list(method = "pearson", label.x = 3, label.sep = "\n"),#选择Pearson相关
  )
  plots[[i]] <- p
}
# 将所有的plots合并为一个grid
grid <- ggarrange(plotlist = plots)
# 保存grid为PDF
ggsave("cor_compounds_pfs_O_r_top-25.pdf", 
       grid,width = 20,height = 15,limitsize = F)

#####
####one-way ANOVA(单线程版本)####
# 加载必要的库
library(MASS)
library(car)
library(dplyr)

# 初始化结果汇总表格
results_summary <- data.frame(
  compound = character(),
  test_used = character(),
  initial_normality_p_min = numeric(),
  initial_homogeneity_p = numeric(),
  transformed = logical(),
  transformation_method = character(),
  post_transformation_normality_p_min = numeric(),
  ##以下是根据不同比较进行调整的部分
  mean_G1 = numeric(),median_G1=numeric(),
  mean_G2=numeric(),median_G2=numeric(),
  mean_G3=numeric(),median_G3=numeric(),
  mean_G4=numeric(),median_G4=numeric(),
  ##结束,注意与循环语句中的内容保持一致
  p_value = numeric(),
  stringsAsFactors = FALSE
)

# 定义一个函数，用于正态性检验并返回最小p值
check_normality <- function(data, group_column, value_column) {
  normality_results <- by(data[[value_column]], data[[group_column]], shapiro.test)
  min(sapply(normality_results, function(x) x$p.value))
}
# 指定分组变量名，这里可以更换为 "Grade" 或任何其他列名
group_column_name <- "Grade"
# 对每个化合物进行循环分析，注意定义用哪个数据
for (compound in compound_columns) {
  data <- data_nbytic[c(group_column_name, compound)]
  transformed <- FALSE
  transformation_method <- NA
  post_transformation_normality_p_min <- NA
  
  # 初始正态性检验
  initial_normality_p_min <- check_normality(data, group_column_name, compound)
  
  # 方差齐性检验，确保分组信息为因子类型
  # data$group <- as.factor(data$group)
  initial_homogeneity_p <- leveneTest(reformulate(group_column_name, response = compound), data = data)$'Pr(>F)'[1]
  
  # 选择分析方法
  if (initial_normality_p_min > 0.05 && initial_homogeneity_p > 0.05) {
    # 使用一般ANOVA
    test_used <- 'ANOVA'
    aov_results <- aov(reformulate(group_column_name, response = compound), data = data)
    p_value <- summary(aov_results)[[1]]$'Pr(>F)'[1]
  } else if (initial_normality_p_min > 0.05 && initial_homogeneity_p <= 0.05) {
    # 使用Welch ANOVA
    test_used <- 'Welch ANOVA'
    welch_results <- oneway.test(reformulate(group_column_name, response = compound), data = data)
    p_value <- welch_results$p.value
  } else {
    # 数据转换前确保所有值为正
    min_val <- min(data[[compound]], na.rm = TRUE)
    offset <- ifelse(min_val <= 0, abs(min_val) + 1, 0)
    data[[compound]] <- data[[compound]] + offset
    
    transformed <- TRUE
    transformation_method <- 'Box-Cox with offset'
    bc_transform <- boxcox(lm(reformulate(group_column_name, response = compound), data = data), lambda = seq(-2, 2, by = 0.1))
    lambda <- bc_transform$x[which.max(bc_transform$y)]
    if (lambda == 0) {
      data[[compound]] <- log(data[[compound]])
    } else {
      data[[compound]] <- (data[[compound]]^lambda - 1) / lambda
    }
    
    # 转换后正态性检验
    post_transformation_normality_p_min <- check_normality(data, group_column_name, compound)
    
    # 使用Welch ANOVA
    test_used <- 'Transformed Data with Welch ANOVA'
    welch_results <- oneway.test(reformulate(group_column_name, response = compound), data = data)
    p_value <- welch_results$p.value
  }
  
  # 汇总结果
  results_summary <- rbind(results_summary, data.frame(
    compound = compound,
    test_used = test_used,
    initial_normality_p_min = initial_normality_p_min,
    initial_homogeneity_p = initial_homogeneity_p,
    transformed = transformed,
    transformation_method = transformation_method,
    post_transformation_normality_p_min = post_transformation_normality_p_min,
    p_value = p_value
  ))
}


###另一种循环策略
for (compound in colnames(data_quotients[,29:ncol(data_quotients)])) {
  data <- data_quotients[c(group_column_name, compound)]#注意这里用的数据
  transformed <- FALSE
  transformation_method <- NA
  post_transformation_normality_p_min <- NA
  
  # Initial normality and homogeneity tests
  initial_normality_p_min <- check_normality(data, group_column_name, compound)
  initial_homogeneity_p <- leveneTest(reformulate(group_column_name, response = compound), data = data)$'Pr(>F)'[1]
  
  # Decision logic for test selection based on your strategy
  if (initial_normality_p_min > 0.05) {
    if (initial_homogeneity_p > 0.05) {
      # Ordinary ANOVA
      test_used <- 'ANOVA'
      aov_results <- aov(reformulate(group_column_name, response = compound), data = data)
      p_value <- summary(aov_results)[[1]]$'Pr(>F)'[1]
    } else {
      # Welch ANOVA
      test_used <- 'Welch ANOVA'
      welch_results <- oneway.test(reformulate(group_column_name, response = compound), data = data, var.equal = FALSE)
      p_value <- welch_results$p.value
    }
  } else {
    # Transform data and then Kruskal-Wallis test if variances are equal or not
    # Assuming log transformation, can be changed based on data distribution
    data[[compound]] <- log(data[[compound]] + abs(min(data[[compound]], na.rm = TRUE)) + 1)
    transformed <- TRUE
    transformation_method <- 'Log'
    post_transformation_normality_p_min <- check_normality(data, group_column_name, compound)
    # Kruskal-Wallis test after transformation
    test_used <- 'Kruskal-Wallis'
    kw_results <- kruskal.test(reformulate(group_column_name, response = compound), data = data)
    p_value <- kw_results$p.value
  }
  
  # Append results
  results_summary <- rbind(results_summary, data.frame(
    compound = compound,
    test_used = test_used,
    initial_normality_p_min = initial_normality_p_min,
    initial_homogeneity_p = initial_homogeneity_p,
    transformed = transformed,
    transformation_method = transformation_method,
    post_transformation_normality_p_min = post_transformation_normality_p_min,
    ##以下是根据不同比较进行调整的部分
    mean_G1=mean(data[data$Grade=="1",compound]),median_G1=median(data[data$Grade=="1",compound]),
    mean_G2=mean(data[data$Grade=="2",compound]),median_G1=median(data[data$Grade=="2",compound]),
    mean_G3=mean(data[data$Grade=="3",compound]),median_G1=median(data[data$Grade=="3",compound]),
    mean_G4=mean(data[data$Grade=="4",compound]),median_G1=median(data[data$Grade=="4",compound]),
    ##结束
    p_value = p_value
  ))
}

results_summary$adjust.p <- p.adjust(results_summary$p_value, method = "bonferroni")
# 输出结果
write.csv(results_summary, 'ANOVA_quotient_Grade_summary.csv', row.names = FALSE)

#####
####PCA####
library(scatterplot3d)
library(ggplot2)
library(ggrepel)
library(tidyverse)
##计算PCA
# PCAlist <- read.csv("PCAlist.csv",row.names = 1)
data_run <- data_lgz
data_run <- data_lgz[!(rownames(data_lgz) %in% outlier),]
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
c("#0dcb21","#818058")#2-3级颜色的两种混合结果（HSL和RGB）
df <- pca$x
p.pca1 <- ggplot(data = df,aes(x = df[,2],y = df[,3],
                               color = data_run$Grade))+
  stat_ellipse(aes(fill = as.character(data_run$Grade)),
               type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 1)+
  labs(x = colnames(df)[2],y = colnames(df)[3],color = "Grade",title = "PCA Scores Plot")+
  guides(fill = "none")+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_fill_manual(values = c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"))+
  theme(plot.title = element_text(hjust = 0.5,size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),legend.title = element_text(size = 8),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
p.pca1
ggsave(p.pca1,filename = "PCA_tf_Grade.pdf",height = 90,width = 100,units = "mm")
dev.off()

remove(df,p.pca1)

# 获取主成分的特征向量
loadings <- data.frame(pca$rotation)
# 计算变量对PC1的贡献
contribution <- abs(loadings[, 1, drop=F])
# 输出对PC1贡献度
contribution$peaks <- rownames(contribution)
write.csv(x = merge(x = contribution,y = compound_info,by="peaks"),file = "PCA_PC1loadings.csv")

remove(loadings,contribution)

# 3D plot,识别离群点
library(plotly)
colorlist <- c("#A1CCD1",'#BF382A',"#00bfc4",'#0C4B8E',"darkgoldenrod1")
fig <- plot_ly(pca$x,
               text = ~paste0(rowname),
               x = ~pca$x[,2],
               y = ~pca$x[,3],
               z = ~pca$x[,4],
               color = ~subset(data_run,select = "group",drop = F)[,1],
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

####PC1loading可视化#####
###CD features,top500
library(ggplot2)
library(ggpubr)
library(scales)
###mz
data <- read.csv("PCA_PC1loadingsf_top500.csv",header = T)
p <- ggplot(data,aes(mz))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = data,
                 aes(mz,y=after_stat(count/sum(count))),
                 bins = 41,alpha=0.7)+
  scale_y_continuous(labels = label_number(accuracy = 0.001))+
  # scale_color_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  # scale_fill_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_PC1top500_bar.pdf",height = 50,width = 60,units = "mm")

p <- ggplot(data,aes(mz))+ 
  geom_density(data = data,
               aes(mz),
               fill='transparent',cex=1)+
  scale_y_continuous(labels = label_number(accuracy = 0.001))+
  # scale_color_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_PC1top500_fit.pdf",height = 50,width = 60,units = "mm")

###RT
p <- ggplot(data,aes(RT))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = data,
                 aes(RT,y=after_stat(count/sum(count))),
                 bins = 40,alpha=0.7)+
  scale_x_continuous(limits = c(0,10.213),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  # scale_fill_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='RT(min)',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_PC1top500_bar.pdf",height = 50,width = 60,units = "mm")

p <- ggplot(data,aes(RT))+ 
  geom_density(data = data,
               aes(RT,y=after_stat(density)),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,10.213),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.004,0.004))+
  # scale_color_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='RT(min)',y='Intensity')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_PC1top500_fit.pdf",height = 50,width = 60,units = "mm")
remove(data,p)

#####
####PLS-DA####
# 加载所需的包
library(ropls)
library(ggplot2)
library(plotly)

data_run <- data_lgz
data_run <- data_run[!(rownames(data_run) %in% outlier),]
# 提取化合物的数据
compound_data <- data_run[, compound_columns]
group <- as.character(data_run$Grade)
# 进行PLSDA分析
plsda_result <- opls(compound_data, group, predI = 4)

###绘制散点图
# 提取得分
scores <- as.data.frame(getScoreMN(plsda_result))
scores$group <- data_run[rownames(scores),"Grade"]
scores$ID <- rownames(scores)

plsda.plot <- ggplot(data = scores,aes(x = scores[,1],y = scores[,2],
                                       color = group,
                                       # text=ID
))+
  stat_ellipse(aes(fill = as.character(data_run$Grade)),
               type = "norm",geom = "polygon",alpha = 0.25,color = NA)+ # confidence ellipse (math.)
  geom_point(size = 1)+
  labs(x = colnames(scores)[1],y = colnames(scores)[2],color = "Path.ID",title = "PCA Scores Plot")+
  guides(fill = "none")+
  theme_bw()+
  theme(legend.position = "bottom")+
  scale_fill_manual(values = c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"))+ #color keep stay with TICplot
  scale_colour_manual(values = c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"))+
  theme(plot.title = element_text(hjust = 0.5,size = 8),
        axis.text = element_text(size = 8),axis.title = element_text(size = 8),
        legend.text = element_text(size = 8),legend.title = element_text(size = 8),
        plot.margin = unit(c(0.4,0.4,0.4,0.4),'cm'))
plsda.plot
ggsave(plsda.plot,filename = "PLSDA_Grade.pdf",height = 90,width = 100,units = "mm")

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
####t-SNE####
library(Rtsne)
library(ggplot2)
library(randomcoloR)
# distinct colors
#distinct_colors <- distinctColorPalette(41)
#distinct_colors <- distinct_colors[data_K_lgz$sample_id]
# saveRDS(distinct_colors,file = "distinct_colors_for_tsne.rds")
distinct_colors <- read_rds("distinct_colors_for_tsne.rds")
# # 显示颜色
# barplot(rep(1, 41), col = distinct_colors, border = "white", space = 0)
data_run <- data_lgz
# data_run <- data_lgz[sample(1:575,size = round(575*0.3)),]#随机取样
# data_run <- subset(data_lgz,run_group=="G"& OS.status=="1")
# [!compound_columns%in%c("Neg_148.03548_6.253")]#2HG
set.seed(123)
tsne_result <- Rtsne(data_run[,compound_columns], 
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
               color = ~subset(data_run,select = "group",drop = F)[,1],
               colors = colorlist)
fig <- fig %>% add_markers()
fig <- fig %>% layout(scene = list(xaxis = list(title = colnames(tsne_data)[1]),
                                   yaxis = list(title = colnames(tsne_data)[2]),
                                   zaxis = list(title = colnames(tsne_data)[3])))

fig <- fig %>% config(displaylogo = FALSE)
fig
#####
####concensus cluster(有意义)####
data_run <- data_lgz
data_run <- subset(data_lgz,Grade %in% c("2","3","4"))
data_run <- subset(data_lgz,Grade %in% c("2","3") & IDHmut =="no" & Met_Gene_mismatch2=="no")
data_run <- subset(data_lgz,Grade %in% c("2","3") & IDHmut =="yes" & Met_Gene_mismatch2=="no")
data_run <- subset(data_lgz,Grade %in% c("2","3") & IDHmut =="yes" & Met_Gene_mismatch2=="no" & Path.ID=="A")
data_run <- subset(data_lgz,Grade %in% c("4") & IDHmut =="no" & Met_Gene_mismatch2=="no")
data_run <- subset(data_lgz,Grade %in% c("4") & IDHmut =="no" & Met_Gene_mismatch2=="no" & MGMT =="no")
data_run <- subset(data_lgz,Grade %in% c("4") & IDHmut =="no" & Met_Gene_mismatch2=="no" & MGMT =="yes")
compounds <- subset(compound_combined_info,Tags2 %in% c("A","B","TF"))[,"peaks"]
library(ConsensusClusterPlus)
set.seed(123)
consensus <- ConsensusClusterPlus(t(data_run[,compounds]),
                                  maxK=9,reps=100,pItem=0.8,pFeature=1,
                                  clusterAlg="km",
                                  distance="euclidean",
                                  seed=123,
                                  verbose = T,
                                  plot="pdf")
data_run$Cluster <- consensus[[4]][["consensusClass"]]
factor_cols <- c("Cluster","IDHmut",
                 "Grade","Path.ID","codel1p19q", "MGMT", "TERT"
                 )
data_run <- data_run %>%
  mutate(across(all_of(factor_cols), as.factor))
remove(factor_cols)
write.csv(data_run[,c("Cluster","Grade","group","Path.ID","IDHmut","OS.time","OS.status")],"data_run.csv")

# clinical_info$Cluster<-consensus[[3]][["consensusClass"]]
data_run$Cluster <- consensus[[4]][["consensusClass"]]
data_run_order <- data_run[order(data_run$Cluster,decreasing = T),]
# hc <- consensus[[3]][["consensusTree"]]
anotations <- data_run_order[,c("Cluster","IDHmut",
                                "Grade","Path.ID","codel1p19q", "MGMT", "TERT")
                             ]
factor_cols <- c("Cluster","IDHmut",
                 "Grade","Path.ID","codel1p19q", "MGMT", "TERT"
)
data_run_order <- data_run_order %>%
  mutate(across(all_of(factor_cols), as.factor))
remove(factor_cols)
##调制注释色条
#install.packages("colourpicker")
library(colourpicker)
ann_colors = list(
  Grade=c("1"="#A1CCD1","2"="#0C4B8E","3"="darkgoldenrod1","4"="#BF382A"),
  Path.ID=c("A"="#3a76a4", "O"="#eac33e", "G"="#6b0f24", "JN"="#A1CCD1"),
  IDHmut=c("no"="#217b97","yes"="#9e2997","NA"="#d7dcdd"),
  codel1p19q=c("no"="#788cb6", "yes"="#decba5","NA"="#d7dcdd"),
  MGMT=c("no"="#788cb6", "yes"="#2e9fff","NA"="#d7dcdd"),
  TERT=c("no"="#788cb6", "yes"="#8aba56","NA"="#d7dcdd"),
  Gender=c("F"="#f54785", "M"="#001a57"),
  Age_level=c("≤30"="#338D11","30-40"="#8EBA77","40-50"="#E9E8DD","50-60"="#EFB27B","＞60"="#F67C1A")
)
library(pheatmap)
#breaks
bk <- seq(-2,2,0.01) 
set.seed(123)

p <- pheatmap(t(data_run_order[,compounds]),
              annotation_col = anotations,
              color = colorRampPalette(c("#a143cf","white","#fed601"))(length(bk)-1),
              cluster_cols = F,
              cluster_rows = T,treeheight_row = 0,
              show_rownames =F,
              clustering_method = "ward.D2",
              # scale = "row",
              show_colnames = F,
              fontsize = 8,
              fontsize_row = 8,
              fontsize_col = 8,
              annotation_colors = ann_colors,
              legend_breaks=seq(-2,2,1),
              breaks=bk,
              # cellheight = 50,cellwidth = 1,
              border = FALSE,
              filename = "heatmap_concensus_combinedcompounds_grade234_4clusters.jpg")
p
# pdf(file = "heatmap_all.pdf", height = 8, width = 16)#保存图片
# print(p)
dev.off()
dev.off()
##提取图中行名
write.csv(x = compounds[p$tree_row[["order"]]],file ="heatmap_concensus_combinedcompounds_2clusters.csv" )
###看看生存
library(survminer);
library(survival);
library(ggpubr)
data_run_surv <- subset(data_run, Grade %in% c("2","3"))
data_run_surv <- subset(data_run, Grade %in% c("2","3","4") & IDHmut =="no")
data_run_surv <- subset(data_run, Grade %in% c("4") & IDHmut =="no" & MGMT =="yes" & Cluster %in% c("2","3"))
data_run_surv <- subset(data_run, Grade %in% c("4") & IDHmut =="no" & MGMT =="yes" & 化疗与否=="yes")
# data_run <- subset(data_run,Cluster %in% c("3","4"))
fit_OS <- survfit(Surv(OS.time,OS.status) ~ Cluster,  # 创建生存对象 
                  data = data_run_surv) # 数据集来源
fit_PFS <- survfit(Surv(PFS.time,PFS.status) ~ Cluster,  # 创建生存对象 
                   data = data_run_surv) # 数据集来源
# 查看拟合曲线信息
fit_OS
s<-ggsurvplot(fit = fit_OS, data = data_run_surv,
              surv.median.line = "hv",
              conf.int = F,#加入看置信区间
              risk.table = F,
              pval = T,
              # palette = c("#788cb6","#2e9fff"),
              xlab = "OS(month)",
              ylab = "survival probability",
              legend = c(0.8,0.75),
              legend.title = "",
              # fun = "event",
              cumcensor = F,
              break.x.by = 24
)
s
pdf(file = "Survival_Grade23_concensuscluster_OS.pdf", height = 3, width = 4,onefile = FALSE)#保存图片
print(s)
dev.off()
remove(survival,fit_OS,s)

fit_PFS
s<-ggsurvplot(fit = fit_PFS, data = data_run_surv,
              surv.median.line = "hv",
              conf.int = F,#加入看置信区间
              risk.table = F,
              pval = T,
              # palette = c("#788cb6","#2e9fff"),
              xlab = "PFS(month)",
              ylab = "survival probability",
              legend = c(0.8,0.75),
              legend.title = "",
              # fun = "event",
              cumcensor = F,
              break.x.by = 24
)
s
pdf(file = "Survival_Grade23_concensuscluster_PFS.pdf", height = 3, width = 4,onefile = FALSE)#保存图片
print(s)
dev.off()
remove(survival,fit_PFS,s)
#####
####survival####
library(survminer) # 加载包
library(survival) # 加载包
survival <- data_lgz[data_lgz$group %in% c("G","X","M","K"),]
survival <- data_lgz
survival <- read.csv("data_run.csv",header = T,row.names = 1)
survival <- survival[survival$Path.ID=="G",]
##计算组间生存
fit <- survfit(Surv(OS.time,OS.status) ~ Cluster, data = survival) # 数据集来源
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

#####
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
#####
####频率分布图####
library(ggplot2)
library(ggpubr)
library(scales)
###mz
data <- read.csv("频数分布_1_23_4(log2FC1.25).csv",header = T)
p <- ggplot(data,aes(mz,fill=group))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = filter(data,group=='Grade1'),
                 aes(mz,y=after_stat(count/sum(count)),fill=group),
                 bins = 41,alpha=0.7)+
  geom_histogram(data = filter(data,group=='Grade2_3'),
                 aes(mz,y=after_stat(count/sum(count)),fill=group),
                 bins = 41,alpha=0.7)+
  geom_histogram(data = filter(data,group=='Grade4'),
                 aes(mz,y=after_stat(count/sum(count)),fill=group),
                 bins = 41,alpha=0.7)+
  scale_y_continuous(labels = label_number(accuracy = 0.001))+
  scale_color_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  scale_fill_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_1_23_4_bar.pdf",height = 50,width = 60,units = "mm")

p <- ggplot(data,aes(mz,fill=group))+ 
  geom_density(data = subset(data,group=='Grade1'),
               aes(mz,color=group),
               fill='transparent',cex=1)+
  geom_density(data = subset(data,group=='Grade2_3'),
               aes(mz,color=group),
               fill='transparent',cex=1)+
  geom_density(data = subset(data,group=='Grade4'),
               aes(mz,color=group),
               fill='transparent',cex=1)+
  scale_y_continuous(labels = label_number(accuracy = 0.001))+
  scale_color_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='m/z',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "mz_distribution_1_23_4_fit.pdf",height = 50,width = 60,units = "mm")

###RT
data <- read.csv("频数分布_1_23_4(log2FC1.25).csv",header = T)
p <- ggplot(data,aes(RT))+ #x轴就是测序深度，y轴是频数，用填充颜色区分两个两个样品
  geom_histogram(data = subset(data,group=='Grade1'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 40,alpha=0.7)+
  geom_histogram(data = subset(data,group=='Grade2_3'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 40,alpha=0.7)+
  geom_histogram(data = subset(data,group=='Grade4'),
                 aes(RT,y=after_stat(count/sum(count)),fill=group),
                 bins = 40,alpha=0.7)+
  scale_x_continuous(limits = c(0,10.213),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  scale_fill_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='RT(min)',y='Frequency')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_1_23_4_bar.pdf",height = 50,width = 60,units = "mm")

p <- ggplot(data,aes(RT))+ 
  geom_density(data = subset(data,group=='Grade1'),
               aes(RT,y=after_stat(density),color=group),
               fill='transparent',cex=1)+
  geom_density(data = subset(data,group=='Grade2_3'),
               aes(RT,y=after_stat(density),color=group),
               fill='transparent',cex=1)+
  geom_density(data = subset(data,group=='Grade4'),
               aes(RT,y=after_stat(density),color=group),
               fill='transparent',cex=1)+
  scale_x_continuous(limits = c(0,10.213),
                     breaks = c(0,1,2,3,4,5,6,7,8,9,10),
                     expand = c(0,0))+
  # scale_y_continuous(limits = c(-0.004,0.004))+
  scale_color_manual(values = c("#A1CCD1","#818058",'#BF382A'))+
  labs(x='RT(min)',y='Intensity')+ #自定义轴标题
  theme_pubr()+    #换个背景主题
  theme(legend.position = 'none',
        axis.text = element_text(size = 8),axis.title = element_text(size = 8))#去掉图例
ggsave(plot=p, filename = "RT_distribution_1_23_4_fit.pdf",height = 50,width = 60,units = "mm")
remove(data,p)

#####
####groupT####
data_run <- QC_lgz
nbytic <- QC_nbytic
res <- data.frame()
for (compound in batchcolumn) {
  # extract matrix
  group1 <- data_run[data_run$group=="batch1",compound]
  group2 <- data_run[data_run$group=="batch2",compound]
  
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
  group1_nbytic <- nbytic[data_run$group=="batch1",compound]
  group2_nbytic <- nbytic[data_run$group=="batch2",compound]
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
p <-ggplot(res, aes(log2FC_median, -log10(p_value), fill = group)) +
  # geom_point(alpha=0.6, size=2,shape = 21,color = "black",stroke=0.35)+
  # geom_point(alpha=0.9, size=3, shape = 21)+
  # xlim(-4,5.5)+#limitation for X(log2FC)
  # ylim(0,5)+
  scale_fill_manual(values = c( "#00bfc4","#f8766d","#CDCDCD"))+
  geom_vline(xintercept = c(0), lty=2,color = 'gray', lwd=0.5) +
  geom_hline(yintercept = -log10(0.05), lty=2,color = 'gray', lwd=0.5)+ 
  theme_bw() +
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
  geom_point(data = subset(res, p_value <= 0.05), size=2.5, col = "black", stroke = 0.35, shape = 21,alpha=0.6)+
  geom_point(data = subset(res, p_value > 0.05), size=1.25, col = "gray", stroke = 0.3, shape = 21,alpha=0.4)
p
ggsave(filename = "volcano_QC_raw.pdf",plot = p,height = 70,width = 75,units = "mm")



#####
####有名字化合物气泡图####
library(ggplot2)
library(reshape2)

# 读取数据
data <- read.csv("级别气泡图_有名字.csv")

# 按原始表格中的倒序设置因子级别
data$name_short <- factor(data$name_short, levels = rev(unique(data$name_short)))

# 计算-log10(p值)
data$log10p_grade1 <- -log10(data$p_grade1)
data$log10p_grade2_3 <- -log10(data$p_grade2_3)
data$log10p_grade4 <- -log10(data$p_grade4)

# 重塑数据以便绘图
data_melted <- melt(data, id.vars = "name_short", 
                    measure.vars = c("mean_grade1", "mean_grade2_3", "mean_grade4"),
                    variable.name = "Grade", value.name = "Mean")

data_melted$p_value <- melt(data, id.vars = "name_short", 
                            measure.vars = c("p_grade1", "p_grade2_3", "p_grade4"))$value

data_melted$log10p <- -log10(data_melted$p_value)

# 将Grade列的名称映射到相应的级别
data_melted$Grade <- factor(data_melted$Grade, 
                            levels = c("mean_grade1", "mean_grade2_3", "mean_grade4"),
                            labels = c("Grade 1", "Grade 2_3", "Grade 4"))

# 绘制气泡图
p <- ggplot(data_melted, aes(x = Grade, y = name_short, size = log10p, color =Mean )) +
  geom_point(alpha = 0.7) +
  # scale_size_continuous(breaks = c(5, 10, 15, 20,25,30,35,40,45,50)) +
  scale_color_gradient(low = "lightblue", high = "blue") +
  theme_minimal() +
  labs(x = "Grade", y = "Compound", size = "-log10(p-value)", color = "Mean Value") +
  theme(axis.text.y = element_text(size = 6),
        axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
        legend.position = "right")
ggsave(plot = p,filename = "bubble_grade_tf.pdf",width = 80,height = 193,units = "mm")

#####
####代谢物-生存期COX分析####
#载入R包
library(plyr)
library(survminer) # 加载包
library(survival) # 加载包
###按照级别、病理和IDH把患者分为6组
data_run <- subset(data_lgz, Grade %in% c("2","3","4") & Path.ID %in% c("A","O","G"))
data_run$pathgroup <- ifelse(
  data_run$Grade %in% c("2","3") & data_run$IDHmut=="yes" & data_run$Path.ID=="A", "g23mutA",
  ifelse(
    data_run$Grade %in% c("2","3") & data_run$IDHmut=="yes" & data_run$Path.ID=="O","g23mutO",
    ifelse(
      data_run$Grade %in% c("2","3") & data_run$IDHmut=="no" & data_run$Met_Gene_mismatch2=="no","g23wt-2HGlow",
      ifelse(
        data_run$Grade %in% c("2","3") & data_run$IDHmut=="no" & data_run$Met_Gene_mismatch2=="yes","g23wt-2HGhigh",
        ifelse(
          data_run$Grade %in% c("4") & data_run$IDHmut=="yes" & data_run$Path.ID=="A", "g4mutA",
          ifelse(
            data_run$Grade %in% c("4") & data_run$IDHmut=="no" & data_run$Path.ID=="G", "gbm",
            "others"
          )
        )
      )
    )
  )
)
##选择分组
# data_run <- subset(data_run,pathgroup=="gbm")
##COX分析中需要注意几点：
# 无需对变量手动进行文本-因子转化
# 也无需对删失值进行处理，程序会自动进行
# 构建模型的y，多因素则只需修改这一行代码和第3-(2)步代码
# y<- Surv(time=clinical$OS.time,event=clinical$OS==1)
# y<- Surv(time=clinical$PFI.time,event=clinical$PFI==1)
y<- Surv(time=data_run$OS.time,event=data_run$OS.status==1)
#批量单因素回归模型建立：Uni_cox_model
Uni_cox_model<- function(x){
  FML <- as.formula(paste0 ("y~",x))
  cox<- coxph(FML,data=data_run)#这里修改数据来源
  cox1<-summary(cox)
  HR <- round(cox1$coefficients[,2],3)#保留3位小数
  PValue <- round(cox1$coefficients[,5],3)
  CI5 <-round(cox1$conf.int[,3],3)
  CI95 <-round(cox1$conf.int[,4],3)
  Uni_cox_model<- data.frame('peaks' = x,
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
variable.names<- compound_tf_columns#注意修改化合物集合
#4.输出结果
Uni_cox <- lapply(variable.names, Uni_cox_model)
Uni_cox <- ldply(Uni_cox,data.frame)
Uni_cox <- Uni_cox[order(Uni_cox$p,decreasing = F),]
write.csv(merge(x= Uni_cox,y = compound_tf_info,by="peaks"),
          file = "cox_uni_tf_OS_grade23-wt-2hglow.csv")

###多因素
#多因素模型建立
mul_cox_model<- as.formula(paste0 ("y~",
                                   paste0(c(Uni_cox$peaks[1:100],"Age","IDHmut"),
                                          collapse = "+")))
#y<- Surv(time=clinical[rownames(m),]$OS.time,event=clinical[rownames(m),]$OS==1)#1为复发
mul_cox<-coxph(mul_cox_model,data=data_run)#这里注意更换数据集
cox4<-summary(mul_cox) 

#3.提取多因素回归的信息
mul_HR<- round(cox4$coefficients[,2],3) 
mul_PValue<- round(cox4$coefficients[,5],3) 
mul_CI1<-round(cox4$conf.int[,3],3)
mul_CI2<-round(cox4$conf.int[,4],3)

#4.多因素结果优化并成表：mul_cox1
mul_CI<-paste(mul_CI1,'-',mul_CI2)
mul_cox<- data.frame("HR"=mul_HR,"CI"=mul_CI, "P"=mul_PValue)
remove(cox4,mul_HR,mul_PValue,mul_CI,mul_CI1,mul_CI2)
mul_cox$peaks <- rownames(mul_cox)
write.csv(merge(x= Uni_cox,y = compound_tf_info,by="peaks"),file = "cox_multi_OS_tf_allpatients.csv")


# #5.优化表格，这里举例HR+95% CI+P 风格
# Uni_cox$CI<-paste(Uni_cox$CI5,'-',Uni_cox$CI95)
# Uni_cox<-Uni_cox[,-3:-4]


remove(y,variable.names,mul_cox,cox4,
       mul_HR,mul_PValue,mul_CI1,mul_CI2,mul_CI)

#####
#####log-rank计算生存相关#####
# Load necessary libraries
library(survival)
library(dplyr)
###按照级别、病理和IDH把患者分为6组
data_run <- subset(data_lgz, Grade %in% c("2","3","4") & Path.ID %in% c("A","O","G"))
data_run$pathgroup <- ifelse(
  data_run$Grade %in% c("2","3") & data_run$IDHmut=="yes" & data_run$Path.ID=="A", "g23mutA",
  ifelse(
    data_run$Grade %in% c("2","3") & data_run$IDHmut=="yes" & data_run$Path.ID=="O","g23mutO",
    ifelse(
      data_run$Grade %in% c("2","3") & data_run$IDHmut=="no" & data_run$Met_Gene_mismatch2=="no","g23wt-2HGlow",
      ifelse(
        data_run$Grade %in% c("2","3") & data_run$IDHmut=="no" & data_run$Met_Gene_mismatch2=="yes","g23wt-2HGhigh",
        ifelse(
          data_run$Grade %in% c("4") & data_run$IDHmut=="yes" & data_run$Path.ID=="A", "g4mutA",
          ifelse(
            data_run$Grade %in% c("4") & data_run$IDHmut=="no" & data_run$Path.ID=="G", "gbm",
            "others"
          )
        )
      )
    )
  )
)
##选择分组
# data_run <- subset(data_run,pathgroup=="g23mutA")
# Assuming data_run is your data frame and compound_columns is your vector of metabolites
# Initialize a results data frame to store the results
results <- data.frame(Metabolite = character(),
                      Threshold = character(),
                      P_value = numeric(),
                      Median_OS_High = numeric(),
                      Median_OS_Low = numeric(),
                      Median_OS_Diff = numeric(),
                      stringsAsFactors = FALSE)

# Function to calculate median survival time
calc_median_survival <- function(time, status) {
  fit <- survfit(Surv(time, status) ~ 1)
  median(fit$time)
}

# Define the thresholds
thresholds <- c(0.25, 0.5, 0.75)

# Loop through each metabolite in compound_columns
for (metabolite in compound_columns) {
  for (threshold in thresholds) {
    # Define high and low groups based on the threshold
    cutoff <- quantile(data_run[[metabolite]], threshold)
    data_run$Group <- ifelse(data_run[[metabolite]] > cutoff, "High", "Low")
    
    # Perform the log-rank test
    surv_diff <- survdiff(Surv(OS.time, OS.status) ~ Group, data = data_run)
    p_value <- 1 - pchisq(surv_diff$chisq, length(surv_diff$n) - 1)
    
    # Calculate median OS for high and low groups
    median_os_high <- calc_median_survival(data_run$OS.time[data_run$Group == "High"], 
                                           data_run$OS.status[data_run$Group == "High"])
    median_os_low <- calc_median_survival(data_run$OS.time[data_run$Group == "Low"], 
                                          data_run$OS.status[data_run$Group == "Low"])
    median_os_diff <- abs(median_os_high - median_os_low)
    
    # Add the results to the results data frame
    results <- rbind(results, data.frame(peaks = metabolite,
                                         Threshold = paste0(threshold * 100, "%"),
                                         P_value = p_value,
                                         Median_OS_High = median_os_high,
                                         Median_OS_Low = median_os_low,
                                         Median_OS_Diff = median_os_diff,
                                         stringsAsFactors = FALSE))
  }
}

###
results <- data.frame(Metabolite = character(),
                      Threshold = character(),
                      P_value = numeric(),
                      Median_PFS_High = numeric(),
                      Median_PFS_Low = numeric(),
                      Median_PFS_Diff = numeric(),
                      stringsAsFactors = FALSE)

# Function to calculate median survival time
calc_median_survival <- function(time, status) {
  fit <- survfit(Surv(time, status) ~ 1)
  median(fit$time)
}

# Define the thresholds
thresholds <- c(0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75)

# Loop through each metabolite in compound_columns
for (metabolite in compound_columns) {
  for (threshold in thresholds) {
    # Define high and low groups based on the threshold
    cutoff <- quantile(data_run[[metabolite]], threshold)
    data_run$Group <- ifelse(data_run[[metabolite]] > cutoff, "High", "Low")
    
    # Perform the log-rank test
    surv_diff <- survdiff(Surv(PFS.time, PFS.status) ~ Group, data = data_run)
    p_value <- 1 - pchisq(surv_diff$chisq, length(surv_diff$n) - 1)
    
    # Calculate median PFS for high and low groups
    median_PFS_high <- calc_median_survival(data_run$PFS.time[data_run$Group == "High"], 
                                           data_run$PFS.status[data_run$Group == "High"])
    median_PFS_low <- calc_median_survival(data_run$PFS.time[data_run$Group == "Low"], 
                                          data_run$PFS.status[data_run$Group == "Low"])
    median_PFS_diff <- abs(median_PFS_high - median_PFS_low)
    
    # Add the results to the results data frame
    results <- rbind(results, data.frame(peaks = metabolite,
                                         Threshold = paste0(threshold * 100, "%"),
                                         P_value = p_value,
                                         Median_PFS_High = median_PFS_high,
                                         Median_PFS_Low = median_PFS_low,
                                         Median_PFS_Diff = median_PFS_diff,
                                         stringsAsFactors = FALSE))
  }
}


# View the results
write.csv(x = merge(x=results,y=compound_info,by="peaks"),
          file = "survival_logrank_g23mutA.csv")

#####
####使用autoReg进行cox回归####
library(autoReg)
library(survival)
library(car)
###按照级别、病理和IDH把患者分为6组
##选择分组
data_run <- subset(data_run,pathgroup=="g23wt-2HGlow")

# 设置data_run，注意这里的数据结构，后续代码依赖于此

data_run <- data_run[,c("OS.time", "OS.status",compound_columns)]
data_run <- na.omit(data_run)
data_run <- data_run[data_run$OS.time > 0, ]

# 单变量Cox回归分析
univ_models <- lapply(names(data_run)[-c(1, 2)], function(var) {
  formula <- as.formula(paste("Surv(OS.time, OS.status) ~", var))
  coxph(formula, data = data_run)
})

# 提取显著变量
significant_vars <- names(data_run)[-c(1, 2)][sapply(univ_models, function(model) {
  summary(model)$coefficients[5] < 0.01
})]

# 构建多因素Cox回归模型
multi_formula <- as.formula(paste("Surv(OS.time, OS.status) ~ ", paste(significant_vars, collapse = " + ")))
fit <- coxph(multi_formula, data = data_run,control = coxph.control(iter.max = 1000))

# 查看模型结果
summary(fit)

# 共线性检测，计算VIF值
vif_values <- vif(fit)

# 打印VIF值
print(vif_values)

# 处理共线性
while(any(vif_values > 10)) {
  # 找出 VIF 最高的变量
  high_vif_var <- names(vif_values)[which.max(vif_values)]
  
  # 检查在多因素模型中的显著性
  p_values <- summary(fit)$coefficients[, 5]
  
  # 如果 VIF 最高的变量在多因素模型中显著，找到一个不显著且 VIF 高的变量移除
  if (p_values[high_vif_var] < 0.05) {
    non_significant_vars <- names(p_values[p_values >= 0.05])
    non_significant_vars <- non_significant_vars[non_significant_vars %in% names(vif_values[vif_values > 10])]
    if (length(non_significant_vars) > 0) {
      high_vif_var <- non_significant_vars[which.max(vif_values[non_significant_vars])]
    }
  }
  
  # 更新显著变量列表
  significant_vars <- setdiff(significant_vars, high_vif_var)
  
  # 重新构建模型
  multi_formula <- as.formula(paste("Surv(OS.time, OS.status) ~", paste(significant_vars, collapse = " + ")))
  fit <- coxph(multi_formula, data = data_run,control = coxph.control(iter.max = 1000))
  
  # 重新计算VIF值
  vif_values <- vif(fit)
  

}
# 打印更新后的VIF值
print(vif_values)
# 打印最终模型结果
summary(fit)

# ###Lasso回归（因为LASSO的过程无法决定哪个变量更重要，所以不用这种方法）
# # 加载必要的包
# library(glmnet)
# 
# # 准备数据
# x <- as.matrix(data_run[, compound_tf_columns])
# y <- Surv(data_run$OS.time, data_run$OS.status)
# 
# # 使用 Lasso 回归
# fit <- cv.glmnet(x, y, family = "cox", alpha = 1)
# plot(fit)
# coef(fit, s = "lambda.min")
# FML <- as.formula(paste0("Surv(OS.time, OS.status) ~",paste(compound_tf_columns,collapse = "+")))
# fit <- coxph(FML,data=data_run,control = coxph.control(iter.max = 1000))

result <- autoReg(fit,uni=T,multi=T,final=T,threshold=0.05)
result_AIC <- autoReg(fit,
                      uni=TRUE,
                      multi=TRUE,
                      final=TRUE,
                      backward = FALSE,
                      forward = FALSE,
                      stepwise = TRUE,
                      threshold=0.05,
                      criterion = "AIC",
                      details=T)
result_AIC <- as.data.frame(result_AIC)
result_AIC$peaks <- result_AIC$name
###写出结果
write.csv(merge(x=result_AIC,y=compound_tf_info,by="peaks"),
          file = "cox_multi_tf_OS_grade4-wt-g.csv")




#####
####Venn_plot生存相关代谢物####
library(venn)  
library(VennDiagram)
###读取T检验结果，构建xset
##无名字
res1 <- read.csv("cox_uni_OS_grade23-mut-A.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res1) <- res1$peaks
res2 <- read.csv("cox_uni_OS_grade23-mut-O.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res2) <- res2$peaks
res3 <- read.csv("cox_uni_OS_grade23-wt-2hghigh.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res3) <- res3$peaks
res4 <- read.csv("cox_uni_OS_grade23-wt-2hglow.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res4) <- res4$peaks
res5 <- read.csv("cox_uni_OS_grade4-mut-A.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res5) <- res5$peaks
res6 <- read.csv("cox_uni_OS_grade4-wt-G.csv",check.names = F,header = T,
                 row.names = 1,fileEncoding = "GBK")
rownames(res6) <- res6$peaks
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
  g23mutA=subset(res1,p<0.05)[,"peaks"],
  g23mutO=subset(res2,p<0.05)[,"peaks"],
  g23wthigh=subset(res3,p<0.05)[,"peaks"],
  g23wtlow=subset(res4,p<0.05)[,"peaks"],
  g4mutA=subset(res5,p<0.05)[,"peaks"],
  GBM=subset(res6,p<0.05)[,"peaks"]
)

# 样本6组维恩图

venn(xset,
     filename = NULL, # 导出文件名
     scaled = TRUE,
     col = "black", # 维恩图每个组边的颜色
     zcolor='style', # 调整颜色，style是默认颜色，bw是无颜色，当然也可以自定义颜色
     opacity = 0.3,  # 调整颜色透明度
     box = F,        # 是否添加边框
     ilcs = 0.1,     # 数字大小
     sncs = 1        # 组名字体大小
)
venn.plot <- venn.diagram(
  x=xset,
  filename = NULL, # 导出文件名
  scaled = TRUE,
  col = "black", # 维恩图每个组边的颜色
  # fill = c(grade2_3="#0099e5",grade4="#ff4c4c"), # 各组的填充颜色
  alpha = 0.50, # 透明度
  cex = c(1.5), # 向量给出每个区域标签的大小
  # cat.col = c(grade2_3="#0099e5",grade4="#ff4c4c"), # 向量给出每个类别名称的颜色
  cat.cex = 1.5, # 向量给出每个类别名称的大小
  cat.fontface = "bold", # 向量给出每个类别名称的字体
  margin = 0.05 # 以网格单位表示图表周围空白的数量
)
pdf('Venn_test.pdf', width = 4, height = 4)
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
####根据化合物中位数绘制生存曲线####
library(survival)
library(survminer)
# Compute the median value of the compound
# data_run <- subset(data_nbytic,Path.ID=="A")
# data_run <- data_tf_nbytic
data_run <- subset(data_lgz,Grade %in% c("2","3") & IDHmut=="yes" & Path.ID=="A")
compound <- "Neg_227.01836_1.313"
median_value <- median(data_run[,compound], na.rm = TRUE)
median_value <- quantile(data_run[,compound], na.rm = TRUE)[2]
# Create a new binary group variable based on the median
data_run$group <- ifelse(data_run[,compound] > median_value, "High", "Low")

###OS
# Perform survival analysis using the Kaplan-Meier estimate
fit <- survfit(Surv(time = OS.time,event = OS.status) ~ group,  # 创建生存对象，注意终点事件列要是数值型 
               data = data_run) # 数据集来源
fit # 查看拟合曲线信息
# Plot the survival curves
ggsurvplot(fit, data = data_run, pval = TRUE,
           legend.labs=c("High", "Low"),
           xlab = "OS(months)", ylab = "Survival probability")


###PFS
# Perform survival analysis using the Kaplan-Meier estimate
fit <- survfit(Surv(time = PFS.time,event = PFS.status) ~ group,  # 创建生存对象，注意终点事件列要是数值型 
               data = data_run) # 数据集来源
fit # 查看拟合曲线信息
# Plot the survival curves
ggsurvplot(fit, data = data_run, pval = TRUE,
           legend.labs=c("High", "Low"),
           xlab = "Time", ylab = "Survival probability")

#####
