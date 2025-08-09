library(graphics)
library(GEOquery)
library(survival)
library(SummarizedExperiment)
library(survminer)
gset2 = getGEO('GSE78754', destdir=".",AnnotGPL = F, getGPL = F)
gset2[[1]]
pdata2 <- pData(gset2[[1]])
exp2 <- exprs(gset2[[1]])
exp2 <- as.data.frame(exp2)
write.csv(pdata2,file = "clinical_tz.csv",row.names = T)
write.csv(exp2,file="GSE78754_exp.csv",row.names = T)
tz <- c("cg19427472","cg13431205","cg03085377","cg18481241")
exp_tz <- exp2[tz,]
exp_tz <- t(exp_tz)
colnames(pdata2)
surv_tz <- pdata2[,42:43]
surv_tz <- cbind(exp_tz,surv_tz)
surv_tz <- as.data.frame(surv_tz)
surv_tz$OS.time<- surv_tz[,5]
surv_tz$OS<- surv_tz[,6]
surv_tz <- surv_tz[,-(5:6)]
surv_tz$OS <- gsub("dead","1",surv_tz$OS)#更改内容，替换
surv_tz$OS <- gsub("alive","0",surv_tz$OS)
surv_tz$OS[surv_tz$OS%in%"NA"] <- NA
surv_tz$OS.time[surv_tz$OS.time%in%"NA"] <- NA#赋予空值
surv_tz <- na.omit(surv_tz)
median(surv_tz$cg18481241)#取中位数
surv_tz$group <- ifelse(surv_tz$cg18481241 > median(surv_tz$cg18481241),"High","Low")
surv_tz$group <- factor(surv_tz$group, levels = c("Low","High"))
class(surv_tz$group)
class(surv_tz)
table(surv_tz$group)
class(surv_tz$OS.time)
surv_tz$OS.time <- as.numeric(surv_tz$OS.time)
surv_tz$OS <- as.numeric(surv_tz$OS)
plot(rescut,"cg03085377",palette="npg")
rescat <- surv_categorize(rescut)
fit <- survfit(Surv(OS.time, OS)~cg03085377, data = rescat)#拟合生存曲线
title <- expression(atop(bold("Kaplan-Meier survival of cg03085377"),   
                         atop(italic("TNBC"),   
                              "(GEO data)")))  
summary(rescut)
ggsurvplot(fit,
           data = rescat,
           pval = T,
           title=title,
           conf.int = F, # 显示置信区间
           risk.table = F, # 显示风险表
           risk.table.col = "strata",
           palette = c("#87CEEB", "#800080"), # 配色采用jco
           legend.labs = c( "cg03085377-high(n=57)","cg03085377-low(n=6)"),
           size = 0.5,
           xlim = c(0,15), # x轴长度，一般为0-10年
           break.time.by = 2, # x轴步长为20个月
           legend.title = "",
           
           ylab = "Probability of OS", # 修改y轴标签
           xlab = "Time (years)", # 修改x轴标签
           ncensor.plot.height = 0.25,
           risk.table.y.text = FALSE)
ggsurv <- ggsurvplot(fit,
                     data = rescat,
                     pval = F,
                     title=title,
                     conf.int = F, # 显示置信区间
                     risk.table = F, # 显示风险表
                     risk.table.col = "strata",
                     palette = c("#87CEEB", "#800080"), # 配色采用jco
                     legend.labs = c( "cg03085377-high(n=57)","cg03085377-low(n=6)"),
                     size = 0.5,
                     xlim = c(0,15), # x轴长度，一般为0-10年
                     break.time.by = 2, # x轴步长为20个月
                     legend.title = "",
                     
                     ylab = "Probability of OS", # 修改y轴标签
                     xlab = "Time (years)", # 修改x轴标签
                     ncensor.plot.height = 0.25,
                     risk.table.y.text = FALSE)
p <- ggsurv$plot  
# 向ggplot对象添加文本  
# 注意：你可能需要根据你的图形调整x和y的值  
HR_val <- 3.75  
CI_lower <-  1.54 
CI_upper <- 9.11
P <- 0.0017
label <- paste0("P=",round(P,4),"\n",
                "HR(high v low) =", round(HR_val,  2),  "; ", "95% CI:", round(CI_lower,  2),  "-", round(CI_upper, 2),  
                sep = "")
p + annotate("text",x=-0.5,y=0.1, label = label,  
             parse = FALSE, hjust = 0, vjust = 0,
             cex=3) + theme(plot.title = element_text(hjust = 0.5, vjust = 1.5),
                            panel.border = element_rect(colour = "black", fill = NA, size = 1),
                            legend.text = element_text(size = 8),#改图例文本的大小
                            legend.position = c(0.115,0.3),
                            legend.background = element_blank(),#改变图例的位置，变成透明
                            plot.margin = unit(c(1, 1, 1, 1), "lines"),
                            legend.margin = margin(0.01, 0.01, 0.01, 0.01, "pt"))
tiff("example_plot.tif", width = 8, height = 6, units = "in", res = 600)            
library(ggplot2)

dev.off()
####cut off####
BiocManager::install("cutoff")
library(cutoff)
res.cut <- cutoff::logrank(data = aim_surv,
                           time = "OS.time",
                           y = "OS", #生存事件名称
                           x = "cg03085377",#变量名称
                           cut.numb = 1, #截点个数
                           n.per = 0.1, #分组后每组样本量占总样本量的最小比例
                           y.per = 0.01, #分组后每组中较少结果的最小比例
                           p.cut = 0.1,
                           round = 5) #保留几位小数
res.cut[order(res.cut$pvalue,decreasing  = F),]
aim_surv$Group = ifelse(aim_surv$cg03085377 <= res.cut[order(res.cut$pvalue,decreasing  = F),][1,1],"low","high")
fit <- survfit(Surv(DSS.time,OS ) ~ Group, data = aim_surv)#拟合生存曲线
ggsurvplot(fit,
           data = aim_surv,
           pval = T,
           title="cg03085377",
           conf.int = T, # 显示置信区间
           risk.table.col = "strata",
           risk.table = TRUE, # 显示风险表,
           palette = "hue", # 配色采用jco
           size = 1,
           xlim = c(0,8000), # x轴长度，一般为0-10年
           break.time.by = 2000, # x轴步长为20个月
           legend.title = "",
           surv.median.line = "hv", # 限制垂直和水平的中位生存
           ylab = "Survival probability (%)", # 修改y轴标签
           xlab = "Time", # 修改x轴标签
           ncensor.plot.height = 0.25,
           risk.table.y.text = FALSE)
library(graphics)
plot(rescut,"cg18481241",palette="npg")
rescat <- surv_categorize(rescut)
fit <- survfit(Surv(OS.time, OS)~cg18481241, data = rescat)#拟合生存曲线
title <- expression(atop(bold("Kaplan-Meier survival of cg18481241"),   
                         atop(italic("TNBC"),   
                              "(GEO data)")))  
summary(rescut)
table(rescat$cg18481241)
ggsurvplot(fit,
           data = rescat,
           pval = T,
           title=title,
           conf.int = F, # 显示置信区间
           risk.table = T, # 显示风险表
           risk.table.col = "strata",
           palette = c("#87CEEB", "#800080"), # 配色采用jco
           legend.labs = c( "cg18481241-high(n=52)","cg18481241-low(n=11)"),
           size = 0.5,
           xlim = c(0,15), # x轴长度，一般为0-10年
           break.time.by = 2, # x轴步长为20个月
           legend.title = "",
           
           ylab = "Probability of OS", # 修改y轴标签
           xlab = "Time (years)", # 修改x轴标签
           ncensor.plot.height = 0.25,
           risk.table.y.text = FALSE)
ggsurv <- ggsurvplot(fit,
                     data = rescat,
                     pval = F,
                     title=title,
                     conf.int = F, # 显示置信区间
                     risk.table = T, # 显示风险表
                     risk.table.col = "strata",
                     palette = c("#87CEEB", "#800080"), # 配色采用jco
                     legend.labs = c( "cg18481241-high(n=52)","cg18481241-low(n=11)"),
                     size = 0.5,
                     xlim = c(0,15), # x轴长度，一般为0-10年
                     break.time.by = 2, # x轴步长为20个月
                     legend.title = "",
                     
                     ylab = "Probability of OS", # 修改y轴标签
                     xlab = "Time (years)", # 修改x轴标签
                     ncensor.plot.height = 0.25,
                     risk.table.y.text = FALSE)
p <- ggsurv$plot  
# 向ggplot对象添加文本  
# 注意：你可能需要根据你的图形调整x和y的值  
HR_val <- 1.82  
CI_lower <- 0.89  
CI_upper <- 3.76
P <- 0.096
label <- paste0("P=",round(P,4),"\n",
                "HR(high v low) =", round(HR_val,  2),  "; ", "95% CI:", round(CI_lower,  2),  "-", round(CI_upper, 2),  
                sep = "")
p + annotate("text",x=0.0,y=0.1, label = label,  
             parse = FALSE, hjust = 0, vjust = 0,
             cex=3) + theme(plot.title = element_text(hjust = 0.5, vjust = 1.5),
                            panel.border = element_rect(colour = "black", fill = NA, size = 1),
                            legend.text = element_text(size = 8),#改图例文本的大小
                            legend.position = c(0.15,0.3),legend.background = element_blank(),#改变图例的位置，变成透明
                            plot.margin = unit(c(1, 1, 1, 1), "lines"),
                            legend.margin = margin(0.1, 0.1, 0.1, 0.1, "pt"))
tiff("example_plot1.tif", width = 8, height = 6, units = "in", res = 600)            
library(ggplot2)

dev.off()
table(rescat$cg18481241)