library(readxl)
library(survival)
library(dplyr)
library(tidyr)
library(survminer)

Southwest_AS <- read_excel("rawdata/Southwest_AS.xlsx", 
                              sheet = "cohort_GBM")
 View(Southwest_AS)
 
 colnames(Southwest_AS) <- c("sample","ID","DFS","DFS_Status","OS","OS_Status","age","gender","Histology","Grade","IDH","ATRX",
                             "P53","MGMT","TERT","Chr1p/19q","Chr7 gain","Chr10 loss","Chr7 gain/10 loss","Ki67","EGFR","CDKN2A",
                             "surgery","tumor status" ,"pos-treatment","fga","AS","AS_AMP","AS_DEL","Chr1p","Chr1q","Chr2p","Chr2q",
                             "Chr3p", "Chr3q", "Chr4p","Chr4q","Chr5p","Chr5q","Chr6p","Chr6q","Chr7p","Chr7q","Chr8p","Chr8q", 
                             "Chr9p","Chr9q","Chr10p","Chr10q","Chr11p","Chr11q", "Chr12p","Chr12q","Chr13q","Chr14q","Chr15q",
                             "Chr16p","Chr16q","Chr17p","Chr17q","Chr18p","Chr18q","Chr19p","Chr19q","Chr20p","Chr20q","Chr21q","Chr22q")
 
 SurvAS <- dplyr::select(Southwest_AS,"sample","ID","DFS","DFS_Status","OS","OS_Status","fga","AS","AS_AMP","AS_DEL","Chr1p","Chr1q","Chr2p","Chr2q",
                         "Chr3p", "Chr3q", "Chr4p","Chr4q","Chr5p","Chr5q","Chr6p","Chr6q","Chr7p","Chr7q","Chr8p","Chr8q", 
                         "Chr9p","Chr9q","Chr10p","Chr10q","Chr11p","Chr11q", "Chr12p","Chr12q","Chr13q","Chr14q","Chr15q",
                         "Chr16p","Chr16q","Chr17p","Chr17q","Chr18p","Chr18q","Chr19p","Chr19q","Chr20p","Chr20q","Chr21q","Chr22q")

 SurvArm <- function(Arm=Arm,data= data,Class = Class) { 
   data <- as.data.frame(data)
   data<- mutate(data,group=NA)
   if(Class==1){
     data<- mutate(data,group=NA)
     data[,"group"]<- ifelse(data[,Arm] == 1, "Amp","NoAmp")
     fit <- survfit(Surv(OS, OS_Status) ~ group, data = data) 
     summary(fit)
     fit
     p <- ggsurvplot(fit,
                     data = data,
                     legend.title = paste(Arm ,"IDHwt status"),#定义图例的名称
                     legend.labs = c("Amp","NoAmp"),#一定要跟table的顺序一致
                     legend = "top",#图例位置
                     pval = T, #显示p值以及log-rank检验
                     pval.method = TRUE,#添加p值的检验方法
                     #conf.int = TRUE,#添加置信区间
                     risk.table = TRUE, #在图下方添加风险表
                     risk.table.col = "strata", #根据数据分组为风险表添加颜色
                     risk.table.y.text = F,#风险表Y轴是否显示分组的名称,F为以线条展示分组
                     linetype = "strata", #改变不同组别的生存曲线的线型
                     surv.median.line = "hv", #标注出中位生存时间
                     xlab = "Time", #x轴标题
                     xlim = c(0,120), #展示x轴的范围
                     ylab = "Overall survival rate",
                     break.time.by = 12, #x轴间隔
                     size = 1, #线条大小
                     ggtheme = theme_bw(), #为图形添加网格
                     palette = c("#944ddf","#00BFFF")#图形颜色风格
     )
     
   }
   if (Class==-1) {
     data[,"group"]<- ifelse(data[,Arm] == -1, "del","Nodel")
     fit <- survfit(Surv(OS, OS_Status) ~ group, data = data) 
     summary(fit)
     fit
     p <- ggsurvplot(fit,
                     data = data,
                     legend.title =  paste(Arm ,"IDHwt status"),#定义图例的名称
                     legend.labs = c("del","Nodel"),#一定要跟table的顺序一致
                     legend = "top",#图例位置
                     pval = T, #显示p值以及log-rank检验
                     pval.method = TRUE,#添加p值的检验方法
                     #conf.int = TRUE,#添加置信区间
                     risk.table = TRUE, #在图下方添加风险表
                     risk.table.col = "strata", #根据数据分组为风险表添加颜色
                     risk.table.y.text = F,#风险表Y轴是否显示分组的名称,F为以线条展示分组
                     linetype = "strata", #改变不同组别的生存曲线的线型
                     surv.median.line = "hv", #标注出中位生存时间
                     xlab = "Time", #x轴标题
                     xlim = c(0,120), #展示x轴的范围
                     ylab = "Overall survival rate",
                     break.time.by = 12, #x轴间隔
                     size = 1, #线条大小
                     ggtheme = theme_bw(), #为图形添加网格
                     palette = c("#944ddf","#00BFFF")#图形颜色风格
     )
   }
   if (Class==0) {
     data[,"group"]<- ifelse(data[,Arm] == 0, "Stable","Changed")
     fit <- survfit(Surv(OS, OS_Status) ~ group, data = data) 
     summary(fit)
     fit
     p <- ggsurvplot(fit,
                     data = data,
                     legend.title = paste(Arm ,"IDHwt status"),#定义图例的名称
                     legend.labs = c("Changed","Stable"),#一定要跟table的顺序一致
                     legend = "top",#图例位置
                     pval = T, #显示p值以及log-rank检验
                     pval.method = TRUE,#添加p值的检验方法
                     #conf.int = TRUE,#添加置信区间
                     risk.table = TRUE, #在图下方添加风险表
                     risk.table.col = "strata", #根据数据分组为风险表添加颜色
                     risk.table.y.text = F,#风险表Y轴是否显示分组的名称,F为以线条展示分组
                     linetype = "strata", #改变不同组别的生存曲线的线型
                     surv.median.line = "hv", #标注出中位生存时间
                     xlab = "Time", #x轴标题
                     xlim = c(0,120), #展示x轴的范围
                     ylab = "Overall survival rate",
                     break.time.by = 12, #x轴间隔
                     size = 1, #线条大小
                     ggtheme = theme_bw(), #为图形添加网格
                     palette = c("#944ddf","#00BFFF")#图形颜色风格
     )
   }
   p
 } 
 library(export)
 SurvArm(Arm = "Chr19q",SurvAS,Class = 1)  
 graph2tif(file="output/Chr19q_Sourthwest.tif",dpi=600,width=8,heigh=9)
 SurvArm(Arm = "Chr19q",SurvAS,Class = 0)       
 SurvArm(Arm = "Chr19q",SurvAS,Class = -1)      
 