###########
###########
A750<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_A750.txt',h=T)
A750$EGFR_score<-ifelse(A750$Aff_nM<=500,1,0)
A750<-A750[,c('HLA','EGFR_score')]
L858R<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_L858R.txt',h=T)

L858R$EGFR_score<-ifelse(L858R$MT.Aff_nM<=500 & L858R$Ratio<0.8 & L858R$WT.Aff_nM>500,1,0)
#L858R$EGFR_score<-ifelse(L858R$MT.Aff_nM<=500 & L858R$Ratio<=0.33 & L858R$WT.Aff_nM>500,1,0) #sensitive analysis

L858R<-L858R[,c('HLA','EGFR_score')]
EGFR_scored <- merge(A750, L858R, by = "HLA", all = TRUE)
EGFR_scored$EGFR_score <- rowSums(EGFR_scored[, c("EGFR_score.x", "EGFR_score.y")], na.rm = TRUE)


# 
hla_score_lookup <- setNames(
  EGFR_scored$EGFR_score,
  EGFR_scored$HLA
)

CHN<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/All23116_HLA_I.WGS3020.Pgroup_2_4field.2field.HLAmarker.tsv.imgt3600.2field.updated.txt',h=T)
CHN<-CHN[,c(1:7)]
library(dplyr)
# 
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


CHN_scored$A_EGFR<-abs(CHN_scored$A_1- CHN_scored$A_2)
CHN_scored$B_EGFR<-abs(CHN_scored$B_1- CHN_scored$B_2)
CHN_scored$C_EGFR<-abs(CHN_scored$C_1- CHN_scored$C_2)
CHN_scored$NPS<-CHN_scored$A_EGFR+CHN_scored$B_EGFR+CHN_scored$C_EGFR



####
load('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_merged_all.Rdata')
hla_data1<-merge.data.frame(hla_data,CHN_scored,by='Sample')

target_vars <- c("NPP_total", "A_EGFR1", "B_EGFR1", "C_EGFR1")
for (var in target_vars) {
  form <- as.formula(paste0("case == 2 ~ ", var, " + age_cat + gender + smoke_new + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5"))
  fit <- glm(form, data = hla_data1, family = binomial())
  res <- summary(fit)$coefficients
  est <- res[var, "Estimate"]
  se  <- res[var, "Std. Error"]
  p   <- res[var, "Pr(>|z|)"]
  or    <- exp(est)
  low   <- exp(est - 1.96 * se)
  high  <- exp(est + 1.96 * se)
  output <- sprintf("%s: %.3f [%.3f-%.3f] %.6f", var, or, low, high, p)
  cat(output, "\n")
}


target_vars <- c("NPP_total", "A_EGFR1", "B_EGFR1", "C_EGFR1")
for (var in target_vars) {
  form <- as.formula(paste0("AD == 2 ~ ", var, " + age_cat + gender + smoke_new + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5"))
  fit <- glm(form, data = hla_data1, family = binomial())
  res <- summary(fit)$coefficients
  est <- res[var, "Estimate"]
  se  <- res[var, "Std. Error"]
  p   <- res[var, "Pr(>|z|)"]
  or    <- exp(est)
  low   <- exp(est - 1.96 * se)
  high  <- exp(est + 1.96 * se)
  output <- sprintf("%s: %.3f [%.3f-%.3f] %.3f", var, or, low, high, p)
  cat(output, "\n")
}



###carring High-affinity
load('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_merged_all.Rdata')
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
hla_data1<-merge.data.frame(hla_data,CHN_scored,by='Sample')

hla_data1$HLA_I_full_hete<-as.numeric(hla_data1$HLA_I_full_hete)
hla_data1$HLA_I_full_hete[hla_data1$HLA_I_full_hete==2 & hla_data1$NPP_total>0]<-3
#table(hla_data1$HLA_I_full_hete)
#    1     2     3 
# 6197  6976 15874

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
# 2717  3480  6976 15874 
c <- glm(case == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)

c <- glm(AD == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)

c <- glm(SC == 2 ~ as.factor(HLA_I_full_hete)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data1, family = binomial())
get_HLA_result(HLA_I_full_hete)


############################## 

ILCCO<-read.table('ILCCO.imputed.HLA_I.genotype.txt',h=T)

# 2. 对 CHN 中所有 HLA 列进行替换
ILCCO_scored <- ILCCO %>%
  mutate(
    across(
      c(A1, A2, B1, B2, C1, C2),
      ~ hla_score_lookup[.x]
    )
  )


ILCCO_scored$A_EGFR1<-ILCCO_scored$A1+ ILCCO_scored$A2
ILCCO_scored$B_EGFR1<-ILCCO_scored$B1+ ILCCO_scored$B2
ILCCO_scored$C_EGFR1<-ILCCO_scored$C1+ ILCCO_scored$C2
ILCCO_scored$NPP_total<-ILCCO_scored$A_EGFR1+ILCCO_scored$B_EGFR1+ILCCO_scored$C_EGFR1#总分


####画中欧人群NPP_total分数
library(ggplot2)
library(patchwork)
library(scales) 

df_chn <- data.frame(score = CHN_scored$NPP_total, Population = "CHN")
df_eur <- data.frame(score = ILCCO_scored$NPP_total, Population = "EUR")

plot_dist <- function(data, title, fill_color, line_color) {
  ggplot(data, aes(x = score)) +
    # 1. 柱状图：将 y 改为占比
    geom_histogram(aes(y = after_stat(count / sum(count))), 
                   binwidth = 0.5, 
                   fill = fill_color, 
                   alpha = 0.3, 
                   color = "white") +
    # 2. 密度曲线：乘以 0.5 (即 binwidth) 从而在视觉上对齐百分比柱子
    geom_density(aes(y = after_stat(density * 0.5)), 
                 color = line_color, linewidth = 1, adjust = 5) + 
    scale_x_continuous(breaks = 0:6, limits = c(-0.5, 6.5)) +
    # 3. 统一 Y 轴：设置为百分比，上限 50%
    scale_y_continuous(labels = percent_format(), limits = c(0, 0.5)) +
    labs(title = title, x = "NPP_total Score", y = "Percentage (%)") +
    theme_minimal() +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 10)
    )
}

p1 <- plot_dist(df_chn, "CHN Population", "#FBB4AE", "#E41A1C")
p2 <- plot_dist(df_eur, "EUR Population (ILCCO)", "#B3CDE3", "#377EB8")

final_plot <- p1 + p2
ggsave("NPP_total_Plot_ILCCO.pdf", final_plot, width = 9, height = 5, device = "pdf")

mean_chn <- mean(CHN_scored$NPP_total, na.rm = TRUE)
mean_eur <- mean(ILCCO_scored$NPP_total, na.rm = TRUE)
print(paste("CHN Mean Score:", round(mean_chn, 2)))
print(paste("EUR Mean Score:", round(mean_eur, 2)))
[1] "CHN Mean Score: 0.95"
[1] "EUR Mean Score: 1.04"
wilcox.test(CHN_scored$NPP_total, ILCCO_scored$NPP_total)# p-value < 2.2e-16
############

load('/public/home/N202302/chr6/ILCCO/imputation/ILCCO_analysis.Rdata')
combined1<-merge.data.frame(combined,ILCCO_scored,by.x='IID',by.y='Sample')

target_vars <- c("NPP_total", "A_EGFR1", "B_EGFR1", "C_EGFR1")
for (var in target_vars) {
  form <- as.formula(paste0("disease1 == 1 ~ ", var, " +sex +age_cat +batch +smoke+pca1+pca2"))
  fit <- glm(form, data = combined1, family = binomial())
  res <- summary(fit)$coefficients
  est <- res[var, "Estimate"]
  se  <- res[var, "Std. Error"]
  p   <- res[var, "Pr(>|z|)"]
  or    <- exp(est)
  low   <- exp(est - 1.96 * se)
  high  <- exp(est + 1.96 * se)
  output <- sprintf("%s: %.2f [%.2f-%.2f] %.2f", var, or, low, high, p)
  cat(output, "\n")
}


target_vars <- c("NPP_total", "A_EGFR1", "B_EGFR1", "C_EGFR1")
for (var in target_vars) {
  form <- as.formula(paste0("AD == 1 ~ ", var, " +sex +age_cat +batch +smoke+pca1+pca2"))
  fit <- glm(form, data = combined1, family = binomial())
  res <- summary(fit)$coefficients
  est <- res[var, "Estimate"]
  se  <- res[var, "Std. Error"]
  p   <- res[var, "Pr(>|z|)"]
  or    <- exp(est)
  low   <- exp(est - 1.96 * se)
  high  <- exp(est + 1.96 * se)
  output <- sprintf("%s: %.2f [%.2f-%.2f] %.2f", var, or, low, high, p)
  cat(output, "\n")
}


#携带HLA-I杂合携带EGFR高亲和基因
load('/public/home/N202302/chr6/ILCCO/imputation/ILCCO_analysis.Rdata')
combined1<-merge.data.frame(combined,ILCCO_scored,by.x='IID',by.y='Sample')

combined1$HLA_I_full_hete<-as.numeric(combined1$HLA_I_full_hete)
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==2 & combined1$NPP_total>0]<-3
table(combined1$HLA_I_full_hete)
#    1     2     3 
# 7359  7373 17002 

c <- glm(disease1 == 1 ~ as.factor(HLA_I_full_hete)  +sex +age_cat +batch +smoke+pca1+pca2, data = combined1, family = binomial())
get_HLA_result(HLA_I_full_hete)
 
c <- glm(AD == 1 ~ as.factor(HLA_I_full_hete)  +sex +age_cat +batch +smoke+pca1+pca2, data = combined1, family = binomial())
get_HLA_result(HLA_I_full_hete)



combined1$HLA_I_full_hete<-as.numeric(combined1$HLA_I_full_hete)
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==2 ]<-3  #杂合
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==3 & combined1$NPP_total>0]<-4 #杂合携带EGFR高亲和
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==1 & combined1$NPP_total>0]<-2 #纯和携带EGFR高亲和
table(combined1$HLA_I_full_hete)


#    1     2     3     4 
# 2867  4492  7373 17002 


#UKB
load('HLA_het_LC.Rdata')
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


####画中欧人群NPP_total分数
library(ggplot2)
library(patchwork)
library(scales) 

df_chn <- data.frame(score = CHN_scored$NPP_total, Population = "CHN")
df_eur <- data.frame(score = UKB_scored$NPP_total, Population = "EUR")

plot_dist <- function(data, title, fill_color, line_color) {
  ggplot(data, aes(x = score)) +
    # 1. 柱状图：将 y 改为占比
    geom_histogram(aes(y = after_stat(count / sum(count))), 
                   binwidth = 0.5, 
                   fill = fill_color, 
                   alpha = 0.3, 
                   color = "white") +
    # 2. 密度曲线：乘以 0.5 (即 binwidth) 从而在视觉上对齐百分比柱子
    # 调低 adjust 到 2，因为 6 太扁平会导致曲线顶端太矮，2 比较美观
    geom_density(aes(y = after_stat(density * 0.5)), 
                 color = line_color, linewidth = 1, adjust = 10) + 
    scale_x_continuous(breaks = 0:6, limits = c(-0.5, 6.5)) +
    # 3. 统一 Y 轴：设置为百分比，上限 50%
    scale_y_continuous(labels = percent_format(), limits = c(0, 0.5)) +
    labs(title = title, x = "NPP_total Score", y = "Percentage (%)") +
    theme_minimal() +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 10)
    )
}

p1 <- plot_dist(df_chn, "CHN Population", "#FBB4AE", "#E41A1C")
p2 <- plot_dist(df_eur, "EUR Population (UKB)", "#B3CDE3", "#377EB8")

final_plot <- p1 + p2
ggsave("HLA_Combined_Plot_UKB.pdf", final_plot, width = 9, height = 5, device = "pdf")

mean_chn <- mean(CHN_scored$NPP_total, na.rm = TRUE)
mean_eur <- mean(UKB_scored$NPP_total, na.rm = TRUE)
print(paste("CHN Mean Score:", round(mean_chn, 2)))
print(paste("EUR Mean Score:", round(mean_eur, 2)))
[1] "CHN Mean Score: 0.95"
[1] "EUR Mean Score: 1.13"
wilcox.test(CHN_scored$NPP_total, UKB_scored$NPP_total)#p-value < 2.2e-16

#############

library(knitr)
m <- coxph(Surv(LC.days, LC.status) ~  NPP_total + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])

m <- coxph(Surv(ADC.days, ADC.status) ~  NPP_total + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])





library(knitr)
m <- coxph(Surv(LC.days, LC.status) ~ HLA_I_full_hete +NPS + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])


#HLA-I杂合中携带高亲和基因型
combined1$HLA_I_full_hete<-as.numeric(combined1$HLA_I_full_hete)
combined1$HLA_I_full_hete[combined1$HLA_I_full_hete==1 & combined1$NPP_total>0]<-2

m <- coxph(Surv(LC.days, LC.status) ~  as.factor(HLA_I_full_hete) + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])


m <- coxph(Surv(ADC.days, ADC.status) ~  as.factor(HLA_I_full_hete) + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = combined1)
kable(summary(m)$conf.int[1:2, ])
kable(summary(m)$coef[1:2, ])


