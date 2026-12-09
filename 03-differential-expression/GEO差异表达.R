
####GEO单基因差异箱式图####

#设置工作文件夹
getwd()
setwd("D:/1Shengxing/GEO/BRCA/GSE22820")
getwd()

library("pacman")
p_load(tidyverse,data.table,limma)

#输入矩阵
rm(list=ls())
exp_file <-"GSE22820.csv"
biof <-fread(exp_file,header=T,sep=",",check.names=T)
biof <-as.matrix(biof)      #转换成矩阵
#得到行名为基因名的矩阵，如果已经是行名为基因名的矩阵，忽略修改行名这一步
rownames(biof)<-biof[,1]    #把第一列作为行名
biof <-biof[,-1]            #删除第一列
dim(biof)
#得到df2
id<-c(1:19596)         #这里需要手动输入，是你的矩阵的行数
df2<-cbind(id,rownames(biof))
df2<-as.data.frame(df2)
#继续biof
#转换为数值型向量
abiof=apply(biof,2,as.numeric)
rownames(abiof)<-rownames(biof)
abiof<-log(abiof,2)
#查看是否均一化
boxplot(abiof)

options(stringsAsFactors=F)#不让字符串转化为因子
library(limma)

#design matrix
#####两种导入癌和癌旁信息的方式，根据行列情况选择
#1.直接输入，适用于癌和癌旁分开的
group<-c(rep("Tumor",176),rep("Normal",10))
#2.txt导入，适用于癌和癌旁杂乱无序的
a<-"NM.txt"
a<-fread(a,header=F,sep="\t",check.names=F)
a<-as.data.frame(a)
group<-c(a[,1])
group
####如果有多个分组####
b<-"NM1.txt"
b<-fread(b,header=F,sep="\t",check.names=F)
b<-as.data.frame(b)
group<-c(b[,1])
group
####分析并绘图
data<-data.frame(gene=biof["MYC",],group=group)
data = filter(data, group!='Tx')#去掉未知行
data$gene<-as.numeric(data$gene)
data$group <- factor(data$group,levels = c("Ta", "T1", "T2", "T3-4"))
ggplot(data=data,aes(x=group,y=gene,color=group))+
  stat_boxplot(geom="errorbar",width=0.1,size=1,position=position_dodge(0.6),color="black")+
  geom_boxplot(col="black",size=0.5,fill=c("#5669E3","#EE881D","#AE6F34","#F2370F"),outlier.shape = 1,
               outlier.size = 3,outlier.stroke = 1,outlier.alpha = 70, width=0.6)+  #geom_point(position="jitter",size=2.5)+#stat_compare_means(label.y = 320)+#添加全局pvalue
  stat_compare_means(label.y = 1,size =6)+
  #stat_compare_means(comparisons=list(c("Ta", "T1", "T2", "T3-4")),label="p.format")+
  scale_color_manual(values = c("#5669E3","#EE881D","#AE6F34", "#F2370F"))+
  ylab("MYC log2(FPKM)") + ggtitle("GSE32894 cohort")+
  stat_n_text(size =7)+#标注样本量
  theme_classic()+  theme(legend.position="none")+#去除分组信息
  theme(plot.title = element_text(hjust = 0.5,size =20))+#调整标题大小和位置#
  theme(axis.title.x = element_text(size =20))+#去除标题element_blank(none)
  theme(axis.text.x = element_text(size =20, color = "black", vjust = 0.5, hjust = 0.5)) +
  theme(axis.title.y = element_text(size = 22,color = "black", vjust = 0.5, hjust = 0.5))+
  theme(axis.text.y = element_text(size =20, color = "black", vjust = 0.5, hjust = 0.5))
dev.new()
write.csv(data,file = "data.csv")
##此时可以直接跳至单基因分析，或继续下一步进行全基因差异分析
design <-model.matrix(~0+factor(group))
colnames(design)<-levels(factor(group))
rownames(design)<-colnames (biof)
#contrast matrix
contrast.matrix<-makeContrasts(Tumor-Normal,levels=design)
contrast.matrix

####limma DEG####

fit<-lmFit(abiof,design)
fit2<-contrasts.fit(fit,contrast.matrix)
fit2<-eBayes(fit2)
options(digits = 4)
DEG<-topTable(fit2,coef=1,n=Inf)
DEG["PAK4",]
write.csv(DEG,file = "DEG.csv")

df<-DEG
id<-c(rownames(df))
df1<-cbind(id,df)
rownames(df1)<-NULL

df1<-as.data.frame(df1)
df2<-as.data.frame(df2)

con_data<-inner_join(df1,df2,by="id")

con_data$group<-ifelse(con_data$P.Value>0.05,"no_change",
                  ifelse(DEG$logFC>1.5,"up",
                         ifelse(DEG$logFC<-1.5,"down","no_change")))
table(con_data$group)


####single gene expression####
####2组####
#只要有group和biof就可以进行
library(ggplot2)
library(ggpubr)#p value
library(dplyr)
library(ggsci)
library(EnvStats)
data<-data.frame(gene=biof["MYC",],group=group)
data = filter(data, group!='X')#去掉未知行
data$gene<-as.numeric(data$gene)
data$group <- factor(data$group,levels = c("NMIBC", "MIBC"))
ggplot(data=data,aes(x=group,y=gene,color=group))+
  stat_boxplot(geom="errorbar",width=0.1,size=1,position=position_dodge(0.6),color="black")+
  geom_boxplot(col="black",size=0.5,fill=c("#5669E3", "#F2370F"),outlier.shape = 1,
             outlier.size = 3,outlier.stroke = 1,outlier.alpha = 70, width=0.6)+  #geom_point(position="jitter",size=2.5)+#stat_compare_means(label.y = 320)+#添加全局pvalue
  stat_compare_means(comparisons=list(c("NMIBC", "MIBC")),label="p.format")+
  scale_color_manual(values = c("#5669E3", "#F2370F"))+
  ylab("MYC log2(FPKM)") + ggtitle("GSE120736 cohort")+
  stat_n_text(size =7)+#标注样本量
  theme_classic()+  theme(legend.position="none")+#去除分组信息
  theme(plot.title = element_text(hjust = 0.5,size =20))+#调整标题大小和位置#
  theme(axis.title.x = element_text(size =20))+#去除标题element_blank(none)
  theme(axis.text.x = element_text(size =20, color = "black", vjust = 0.5, hjust = 0.5)) +
  theme(axis.title.y = element_text(size = 22,color = "black", vjust = 0.5, hjust = 0.5))+
  theme(axis.text.y = element_text(size =20, color = "black", vjust = 0.5, hjust = 0.5))
dev.new()
write.csv(data,file = "data.csv")

#theme_gray()：默认主题，浅灰色背景，白色网格线，无边框。
#theme_bw()：白色背景，浅灰色网格线，黑色边框。
#theme_linedraw()：白色背景，黑色网格线，黑色边框。
#theme_light()：白色背景，浅灰色坐标轴，浅灰色网格线，浅灰色边框。
#theme_dark()：灰黑色背景，灰色网格线，无边框。
#theme_minimal()：白色背景，浅灰色网格线，无坐标轴，无边框。
#theme_classic()：白色背景，无网格线，无边框。
#theme_void()：完全空白，只显示几何对象。
#theme_bw()+ theme(panel.grid=element_blank())白色背景，黑色边框。

####3组####
library(ggplot2)
library(ggpubr)#p value
library(dplyr)
library(ggsci)
library(EnvStats)
data<-data.frame(gene=biof["MYC",],group=group)
data = filter(data, group!='X')#去掉未知行
data$gene<-as.numeric(data$gene)
data$group <- factor(data$group,levels = c("Normal","NMIBC", "MIBC"))
ggplot(data=data,aes(x=group,y=gene,color=group))+
  stat_boxplot(geom="errorbar",width=0.1,size=1,position=position_dodge(0.6),color="black")+
  geom_boxplot(col="black",size=0.5,fill=c("#5669E3","#EE881D", "#F2370F"),outlier.shape = 1,
               outlier.size = 3,outlier.stroke = 1,outlier.alpha = 70, width=0.6)+  #geom_point(position="jitter",size=2.5)+#stat_compare_means(label.y = 320)+#添加全局pvalue
  stat_compare_means(comparisons=list(c("Normal","NMIBC", "MIBC")),label="p.format")+
  scale_color_manual(values = c("#5669E3","#EE881D", "#F2370F"))+
  ylab("RBPMS log2(FPKM)") + ggtitle("GSE3167 cohort")+
  stat_n_text(size =7)+#标注样本量
  theme_classic()+  theme(legend.position="none")+#去除分组信息
  theme(plot.title = element_text(hjust = 0.5,size =20))+#调整标题大小和位置#
  theme(axis.title.x = element_text(size =20))+#去除标题element_blank(none)
  theme(axis.text.x = element_text(size =20, color = "black", vjust = 0.5, hjust = 0.5)) +
  theme(axis.title.y = element_text(size = 22,color = "black", vjust = 0.5, hjust = 0.5))+
  theme(axis.text.y = element_text(size =20, color = "black", vjust = 0.5, hjust = 0.5))
dev.new()
write.csv(data,file = "data.csv")
####火山图和热图#### 

#基础版
DEG$p<- -log10(DEG$P.Value)
ggplot(data=DEG,aes(x=logFC,y=p,color=group))+geom_point()

