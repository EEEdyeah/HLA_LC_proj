
A750<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_A750.txt',h=T)
A750$EGFR_score<-ifelse(A750$Aff_nM<=500,1,0)
A750<-A750[,c('HLA','EGFR_score')]

EGFR_scored<-A750
# 1. 构建查找向量：names = HLA，values = Final_HLA_Score
hla_score_lookup <- setNames(
  EGFR_scored$EGFR_score,
  EGFR_scored$HLA
)


CHN<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/All23116_HLA_I.WGS3020.Pgroup_2_4field.2field.HLAmarker.tsv.imgt3600.2field.updated.txt',h=T)
CHN<-CHN[,c(1:7)]
library(dplyr)

# 2. 对 CHN 中所有 HLA 列进行替换
CHN_scored <- CHN %>%
  mutate(
    across(
      c(A_1, A_2, B_1, B_2, C_1, C_2),
      ~ hla_score_lookup[.x]
    )
  )
CHN_scored$A_EGFR1<-abs(CHN_scored$A_1+ CHN_scored$A_2)
CHN_scored$B_EGFR1<-abs(CHN_scored$B_1+ CHN_scored$B_2)
CHN_scored$C_EGFR1<-abs(CHN_scored$C_1+ CHN_scored$C_2)
CHN_scored$NPP_total<-CHN_scored$A_EGFR1+CHN_scored$B_EGFR1+CHN_scored$C_EGFR1#总分

####
load('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_merged_all.Rdata')
hla_data1<-merge.data.frame(hla_data,CHN_scored,by='Sample')

c <- glm(case == 2 ~ NPP_total  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
cat("NPP_total OR:", exp(c$coefficients["NPP_total"]), 
    "SE:", summary(c)$coefficients["NPP_total", 2], 
    "P-value:", summary(c)$coefficients["NPP_total", 4], 
    "95% CI:", exp(c$coefficients["NPP_total"] - 1.96 * summary(c)$coefficients["NPP_total", 2]), 
    "-", exp(c$coefficients["NPP_total"] + 1.96 * summary(c)$coefficients["NPP_total", 2]), "\n")



get_HLA_result <- function(var) {
  var_name <- deparse(substitute(var))
  coef_name <- paste0("as.factor(", var_name, ")")
  x <- summary(c)$coefficients[startsWith(rownames(summary(c)$coefficients), coef_name),,drop = FALSE]
  if (nrow(x) == 0) {stop(paste0("没有找到变量: ", var_name,"\n请检查变量是否使用了 as.factor()"))}
  data.frame(
    Variable = var_name,Level = sub(".*\\)", "", rownames(x)),
    OR = sprintf("%.2f", exp(x[, "Estimate"])),CI = sprintf("%.2f-%.2f",exp(x[, "Estimate"] - 1.96 * x[, "Std. Error"]),exp(x[, "Estimate"] + 1.96 * x[, "Std. Error"])),
    P = x[, "Pr(>|z|)"],row.names = NULL)
}
####
load('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_merged_all.Rdata')

hla_data1<-merge.data.frame(hla_data,CHN_scored,by='Sample')

hla_data1$HLA_I_full_hete<-as.numeric(hla_data1$HLA_I_full_hete)
hla_data1$HLA_I_full_hete[hla_data1$HLA_I_full_hete==2 & hla_data1$NPP_total>0]<-3
c <- glm(case == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)

c <- glm(AD == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)


#第二种算法---
hla_data1<-merge.data.frame(hla_data,CHN_scored,by='Sample')

hla_data1$HLA_I_full_hete<-as.numeric(hla_data1$HLA_I_full_hete)
hla_data1$HLA_I_full_hete[hla_data1$HLA_I_full_hete==2 ]<-3  #杂合
hla_data1$HLA_I_full_hete[hla_data1$HLA_I_full_hete==3 & hla_data1$NPP_total>0]<-4 #杂合携带EGFR高亲和
hla_data1$HLA_I_full_hete[hla_data1$HLA_I_full_hete==1 & hla_data1$NPP_total>0]<-2 #纯和携带EGFR高亲和
c <- glm(case == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)

c <- glm(AD == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)

