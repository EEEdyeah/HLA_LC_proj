L858R<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_L858R.txt',h=T)
L858R$EGFR_score<-ifelse(L858R$MT.Aff_nM<=500 & L858R$Ratio<0.8 & L858R$WT.Aff_nM>500,1,0)
#L858R$EGFR_score<-ifelse(L858R$MT.Aff_nM<=500 & L858R$Ratio<=0.33 & L858R$WT.Aff_nM>500,1,0) #sensitive analysis
EGFR_scored<-L858R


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
table(hla_data1$HLA_I_full_hete)
#    1     2     3 
# 6197 10436 12414 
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
table(hla_data1$HLA_I_full_hete)

#    1     2     3     4 
# 3691  2506 10436 12414

c <- glm(case == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)

c <- glm(AD == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)


##############################
#ILCCO<-read.table('/public/home/N202302/software/HLA-HED/example/ILCCO.HLA_I.genotype.txt',h=T)
ILCCO<-read.table('~/chr6/ILCCO/imputation/ILCCO.imputed.HLA_I.genotype.txt',h=T)

# 2. 对 CHN 中所有 HLA 列进行替换
ILCCO_scored <- ILCCO %>%
  mutate(
    across(
      c(A1, A2, B1, B2, C1, C2),
      ~ hla_score_lookup[.x]
    )
  )

ILCCO_scored$A_EGFR1<-abs(ILCCO_scored$A1+ ILCCO_scored$A2)
ILCCO_scored$B_EGFR1<-abs(ILCCO_scored$B1+ ILCCO_scored$B2)
ILCCO_scored$C_EGFR1<-abs(ILCCO_scored$C1+ ILCCO_scored$C2)
ILCCO_scored$NPP_total<-ILCCO_scored$A_EGFR1+ILCCO_scored$B_EGFR1+ILCCO_scored$C_EGFR1#总分

load('/public/home/N202302/chr6/ILCCO/imputation/ILCCO_analysis.Rdata')
combined1<-merge.data.frame(combined,ILCCO_scored,by.x='IID',by.y='Sample')



c <- glm(disease1 == 1 ~ NPP_total  +sex +age_cat +batch +smoke+pca1+pca2, data = combined1, family = binomial())
cat("NPP_total OR:", exp(c$coefficients["NPP_total"]), 
    "SE:", summary(c)$coefficients["NPP_total", 2], 
    "P-value:", summary(c)$coefficients["NPP_total", 4], 
    "95% CI:", exp(c$coefficients["NPP_total"] - 1.96 * summary(c)$coefficients["NPP_total", 2]), 
    "-", exp(c$coefficients["NPP_total"] + 1.96 * summary(c)$coefficients["NPP_total", 2]), "\n")



#携带HLA-I杂合携带EGFR高亲和基因
load('ILCCO_analysis.Rdata')
combined1<-merge.data.frame(combined,ILCCO_scored,by.x='IID',by.y='Sample')
combined1$HLA_I_full_hete<-as.numeric(combined1$HLA_I_full_hete)
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==2 & combined1$NPP_total>0]<-3


c <- glm(disease1 == 1 ~ as.factor(HLA_I_full_hete)  +sex +age_cat +batch +smoke+pca1+pca2, data = combined1, family = binomial())
get_HLA_result(HLA_I_full_hete)

c <- glm(AD == 1 ~ as.factor(HLA_I_full_hete)  +sex +age_cat +batch +smoke+pca1+pca2, data = combined1, family = binomial())
get_HLA_result(HLA_I_full_hete)


#UKB
#UKB<-read.table('/public/home/N202302/chr6/UKB_48796_HLA/lungcancer_HLA/UKB.64689.HLA_I.genotype.txt',h=T)
load('/HLA_het_LC.Rdata')

library(survival)
library(dplyr)
library(broom)

ID<-read.table('UKB.64689.HLA_II.HEDscore.txt',h=T)
UKB<-read.table('UKB.64689.HLA_I.genotype.txt',h=T)
UKB$Sample=ID$Sample
# 2. 对 CHN 中所有 HLA 列进行替换
UKB_scored <- UKB %>%
  mutate(
    across(
      c(A1, A2, B1, B2, C1, C2),
      ~ hla_score_lookup[.x]
    )
  )


UKB_scored$A_EGFR1<-abs(UKB_scored$A1+ UKB_scored$A2)
UKB_scored$B_EGFR1<-abs(UKB_scored$B1+ UKB_scored$B2)
UKB_scored$C_EGFR1<-abs(UKB_scored$C1+ UKB_scored$C2)
UKB_scored$NPP_total<-UKB_scored$A_EGFR1+UKB_scored$B_EGFR1+UKB_scored$C_EGFR1#总分

combined1<-merge.data.frame(data,UKB_scored,by.x='f.eid',by.y='Sample')



library(knitr)
m <- coxph(Surv(LC.days, LC.status) ~ NPP_total + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])



#HLA-I杂合中携带高亲和基因型
combined1$HLA_I_full_hete<-as.numeric(combined1$HLA_I_full_hete)
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==1 & combined1$NPP_total>0]<-3

m <- coxph(Surv(LC.days, LC.status) ~  as.factor(HLA_I_full_hete) + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])


m <- coxph(Surv(ADC.days, ADC.status) ~  as.factor(HLA_I_full_hete) + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])


