#### 配置环境
cd miniconda3/bin && source activate
mamba env create -f /public/home/songmy/HLA/environment.yml
source activate tapa
# 手动在https://github.com/immunogenomics/HLA-TAPAS下载包
# /public/home/songmy/HLA/HLA-TAPAS-master
# 授权plink
chmod +x /public/home/songmy/HLA/HLA-TAPAS-master/dependency/plink


#### 截取HLA区段   38版数据  chr6：25000000：35000000
/public/software/plink-2.0/plink2 \
  --bgen /public/data/GWAS/2023-10-31_imputed_2.0/imputed_v2.0_b38/CKB_imputed_v2_b38_chr6.bgen ref-first \
  --sample /public/data/GWAS/2023-10-31_imputed_2.0/imputed_v2.0_b38/23_gsid.sample \
  --chr 6 \
  --from-bp 25000000 \
  --to-bp 35000000 \
  --make-bed \
  --out /public/home/songmy/HLA/HLAset/HLA_merged_all

#### 把位点名称中的：替换为_ (可以只修改bim文件)
cd /public/home/songmy/HLA/HLAset
awk 'BEGIN{OFS="\t"} {$2=gensub(/:/, "_", "g", $2); print}' \
    /public/home/songmy/HLA/HLAset/HLA_merged_all.bim \
    > HLA_merged_all_renamed.bim
cp /public/home/songmy/HLA/HLAset/HLA_merged_all.bed HLA_merged_all_renamed.bed
cp /public/home/songmy/HLA/HLAset/HLA_merged_all.fam HLA_merged_all_renamed.fam


##### 由于10万人同时跑的话会报错，因此拆分样本子集，8000一组 (进入tapa环境后运行这个脚本)
cd /public/home/songmy/HLA/HLAset
/public/home/songmy/HLA/HLAset/split_sample.sh /public/home/songmy/HLA/HLAset/HLA_merged_all_renamed.fam 8000  #会生成一些subset结尾的样本ID文本文件

for i in {1..13}; do
    /public/home/songmy/HLA/HLA-TAPAS-master/dependency/plink \
    --bfile /public/home/songmy/HLA/HLAset/HLA_merged_all_renamed \
    --keep subset_${i}.txt \
    --make-bed \
    --out /public/home/songmy/HLA/HLAset/HLA_merged_all_renamed_subset${i} \
    --noweb
done

vi /public/home/songmy/pbs/SNP2HLA_subset.pbs
#----------------------------------
#PBS -N SNP2HLA_subset${SUBSET}
#PBS -l nodes=node29:ppn=8
#PBS -l walltime=500:00:00
#PBS -o /public/home/songmy/pbs/output/SNP2HLA_subset${SUBSET}.out
#PBS -e /public/home/songmy/pbs/error/SNP2HLA_subset${SUBSET}.err

cd /public/home/songmy/miniconda3/bin
source activate
source activate tapa

cd /public/home/songmy/HLA/HLA-TAPAS-master   # 主目录

python -m SNP2HLA \
    --target /public/home/songmy/HLA/HLAset/HLA_merged_all_renamed_subset${SUBSET} \
    --reference WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix/WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix \
    --out /public/home/songmy/HLA/imputed/20260112update/HLA.imp.subset${SUBSET} \
    --nthreads 8 \
    --mem 64g
#-------------------------------------

###### 循环投递13个任务，跑13个人群
for i in {1..13}; do
    sed "s/\${SUBSET}/${i}/g" /public/home/songmy/pbs/SNP2HLA_subset.pbs \
        > /public/home/songmy/pbs/SNP2HLA_subset${i}.pbs
    qsub /public/home/songmy/pbs/SNP2HLA_subset${i}.pbs
done



### 合并样本
#构建索引
cd /public/home/songmy/HLA/imputed/20260112update
for f in HLA.imp.subset*.bgl.phased.vcf.gz; do
    echo "Indexing $f ..."
    bcftools index "$f"
done


for i in {1..13}; do
  echo "processing $i ..."
  bcftools view -i 'ID=@/public/home/songmy/HLA/WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix/WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix.HLAmarkers' HLA.imp.subset${i}.bgl.phased.vcf.gz -Oz -o HLA.imp.subset${i}.HLAmarker.bgl.phased.vcf.gz
  bcftools view -i 'INFO/AR2>=0.3' HLA.imp.subset${i}.HLAmarker.bgl.phased.vcf.gz -Oz -o HLA.imp.subset${i}.HLAmarker.bgl.phased.QC.vcf.gz
  bcftools index HLA.imp.subset${i}.HLAmarker.bgl.phased.QC.vcf.gz
done

rm HLA.imp.subset*.HLAmarker.bgl.phased.vcf.gz #去除中间文件

#合并
bcftools merge -Oz -o HLA_merged.HLAmarker.bgl.phased.QC.vcf.gz HLA.imp.subset{1..13}.HLAmarker.bgl.phased.QC.vcf.gz
bcftools index HLA_merged.HLAmarker.bgl.phased.QC.vcf.gz


#转换成raw用于R读取计算
/public/software/plink-1.90/plink \
    --vcf /public/home/songmy/HLA/imputed/20260112update/HLA_merged.HLAmarker.bgl.phased.QC.vcf.gz \
    --recode A \
    --out /public/home/songmy/HLA/imputed/20260112update/HLA_merged.HLAmarker.Pgroup_2_4field.bgl.phased.QC.recode \
    --keep-allele-order


##############################################################################
##############################################################################
# 关联分析部分 
# 定义路径
setwd('/public/home/songmy/HLA')
library(data.table)
library(dplyr)
library(broom)
library(zoo)
library(tidyr)
library(survival)
library(knitr)

#####  共100640名有基因分型数据的对象
raw<-fread('/public/home/songmy/HLA/imputed/20260112update/HLA_merged.HLAmarker.Pgroup_2_4field.bgl.phased.QC.recode.raw',h=T)
base <- fread("/public/home/songmy/DAR-2022-00370-V1/data_baseline_gwas_SMY.csv")
## 新版结局删掉了csid: 2022-00280-5032005 
base <- filter(base,csid!="2022-00280-5032005")  # 100639  

####### 提取结局
dee <-data.frame(fread("/public/home/songmy/DAR-2022-00370-V1/ep_data_2024_00146_all_20250704.csv", h=T))
dee$ICD  <- substr(dee$diagnosis,1,3)
lc_first <- dee %>% 
    subset(grepl("^C3[3-4]",ICD)) %>% 
    group_by(csid)  %>% 
    arrange(ep_date) %>% 
    slice_min(ep_date,n=1) %>% 
    distinct(csid,ep_date,.keep_all = TRUE) %>%  
    mutate(lc=1)  %>% 
    select(csid,ep_date,lc)  %>% 
    rename("lc_date"="ep_date")

dee1  <- dee %>%
 distinct(csid, .keep_all = TRUE)  %>%
 select("csid","censoring_date","censoring_reason")  

######################################## 生成分析数据库 ###########################################
covar  <-  base %>% select(-c(censoring_date,censoring_reason))
covar <- merge(covar,lc_first,by="csid",all.x=T)
covar <- merge(covar,dee1,by="csid",all.x=T)
### 填补缺失值
covar$lc [is.na(covar$lc)] <- 0
covar$lc_date [is.na(covar$lc_date)] <- covar$censoring_date [is.na(covar$lc_date)] 
# 肺癌的随访时间变量
covar <- transform(covar, Age=age_at_study_date_x100/100)
covar$lc_age <- (as.Date(covar$lc_date,format="%Y-%m-%d")-as.Date(covar$dob_anon,format="%Y-%m-%d"))/365.25
covar$lcpy <- as.numeric(covar$lc_age-covar$Age)

# 去除基线自报有恶性肿瘤的人群
covar <- filter(covar,cancer_diag==0)  # 100218 
table(covar$lc)
#     0     1 
# 97415  2803

# 生成HLA杂合相关变量
hla_data <- raw %>% select(FID, IID, starts_with("HLA_A"), starts_with("HLA_B"), starts_with("HLA_C"), starts_with("HLA_DRB1"), starts_with("HLA_DQA1"), starts_with("HLA_DQB1"), starts_with("HLA_DPA1"), starts_with("HLA_DPB1"))

hla_data <- hla_data %>%
  mutate(HLA_A_hete = ifelse(rowSums(select(., starts_with("HLA_A")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_B_hete = ifelse(rowSums(select(., starts_with("HLA_B")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_C_hete = ifelse(rowSums(select(., starts_with("HLA_C")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DRB1_hete = ifelse(rowSums(select(., starts_with("HLA_DRB1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DQA1_hete = ifelse(rowSums(select(., starts_with("HLA_DQA1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DQB1_hete = ifelse(rowSums(select(., starts_with("HLA_DQB1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DPA1_hete = ifelse(rowSums(select(., starts_with("HLA_DPA1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DPB1_hete = ifelse(rowSums(select(., starts_with("HLA_DPB1")) == 1, na.rm = TRUE) > 0, 1, 0))

hla_data <- hla_data %>%
  mutate(
    HLA_I_full_hete = ifelse(HLA_A_hete == 1 & HLA_B_hete == 1 & HLA_C_hete == 1, 1, 0),
    HLA_II_full_hete = ifelse(HLA_DRB1_hete == 1 & HLA_DQA1_hete == 1 & HLA_DQB1_hete == 1 & HLA_DPA1_hete == 1 & HLA_DPB1_hete == 1, 1, 0)
  )

####### 补充判定：两个基因型都分型失败则判定NA 
HLA_geno<-read.table('/public/home/songmy/HLA/imputed/20260112update/HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLA_updated.imgt3600.2field.chped.txt',h=T)
na_samples <- list(
  A     = HLA_geno$Sample[HLA_geno$A_1    == 0 & HLA_geno$A_2    == 0],
  B     = HLA_geno$Sample[HLA_geno$B_1    == 0 & HLA_geno$B_2    == 0],
  C     = HLA_geno$Sample[HLA_geno$C_1    == 0 & HLA_geno$C_2    == 0],
  DRB1  = HLA_geno$Sample[HLA_geno$DRB1_1 == 0 & HLA_geno$DRB1_2 == 0],
  DQA1  = HLA_geno$Sample[HLA_geno$DQA1_1 == 0 & HLA_geno$DQA1_2 == 0],
  DQB1  = HLA_geno$Sample[HLA_geno$DQB1_1 == 0 & HLA_geno$DQB1_2 == 0],
  DPA1  = HLA_geno$Sample[HLA_geno$DPA1_1 == 0 & HLA_geno$DPA1_2 == 0],
  DPB1  = HLA_geno$Sample[HLA_geno$DPB1_1 == 0 & HLA_geno$DPB1_2 == 0],
  ## 关键：full-level NA 判定
  HLA_I  = HLA_geno$Sample[
    (HLA_geno$A_1 == 0 & HLA_geno$A_2 == 0) |
    (HLA_geno$B_1 == 0 & HLA_geno$B_2 == 0) |
    (HLA_geno$C_1 == 0 & HLA_geno$C_2 == 0)
  ],
  HLA_II = HLA_geno$Sample[
    (HLA_geno$DRB1_1 == 0 & HLA_geno$DRB1_2 == 0) |
    (HLA_geno$DQA1_1 == 0 & HLA_geno$DQA1_2 == 0) |
    (HLA_geno$DQB1_1 == 0 & HLA_geno$DQB1_2 == 0) |
    (HLA_geno$DPA1_1 == 0 & HLA_geno$DPA1_2 == 0) |
    (HLA_geno$DPB1_1 == 0 & HLA_geno$DPB1_2 == 0)
  ]
)
hla_data <- hla_data %>%
  mutate(
    HLA_A_hete = if_else(IID %in% na_samples$A,    NA_real_, HLA_A_hete),
    HLA_B_hete = if_else(IID %in% na_samples$B,    NA_real_, HLA_B_hete),
    HLA_C_hete = if_else(IID %in% na_samples$C,    NA_real_, HLA_C_hete),

    HLA_DRB1_hete = if_else(IID %in% na_samples$DRB1, NA_real_, HLA_DRB1_hete),
    HLA_DQA1_hete = if_else(IID %in% na_samples$DQA1, NA_real_, HLA_DQA1_hete),
    HLA_DQB1_hete = if_else(IID %in% na_samples$DQB1, NA_real_, HLA_DQB1_hete),
    HLA_DPA1_hete = if_else(IID %in% na_samples$DPA1, NA_real_, HLA_DPA1_hete),
    HLA_DPB1_hete = if_else(IID %in% na_samples$DPB1, NA_real_, HLA_DPB1_hete),
    HLA_I_full_hete = if_else(IID %in% na_samples$HLA_I,  NA_real_, HLA_I_full_hete),
    HLA_II_full_hete = if_else(IID %in% na_samples$HLA_II, NA_real_, HLA_II_full_hete)
  )


################ 整合+协变量处理
df  <- merge(hla_data,covar,by.x="IID",by.y="ccvid") # [1] 100218    760
# df  <- merge(df,HED_data,by.x="IID",by.y="Sample") # [1] 100218    770


### 协变量处理
df$smoking_3g [df$smoking_category==1|df$smoking_category==2]  <- 0 # "never-smoker"
df$smoking_3g [df$smoking_category==3] <- 1 # 戒烟
df$smoking_3g [df$smoking_category==4] <- 2 # 现在吸烟或戒烟
# table(df$smoking_3g) 
#     0     1     2 
# 65736  6852 27630 
df$smoking_3g_ls [df$smoking_category==1]  <- 0 # "never-smoker"
df$smoking_3g_ls [df$smoking_category==3|df$smoking_category==2] <- 1 # 戒烟
df$smoking_3g_ls [df$smoking_category==4] <- 2 # 现在吸烟或戒烟
# table(df$smoking_3g_ls) 
#     0     1     2 
# 60085 12503 27630

# 被动吸烟
df$sec_smoke <- ifelse(df$ever_lived_with_smoker==0,0,1)
# table(df$sec_smoke) 
#     0     1 
# 26053 74165 


df$age_cat <- cut(df$Age, breaks=c(-Inf,40,50,60,70,Inf))



######################################## 统计分析 ###########################################

### 基线表
table(df$lc,df$is_female)
       0     1
  0 41240 56175
  1  1620  1183
mean(df[df$lc==1,]$Age)  # 59.64412
sd(df[df$lc==1,]$Age)  #  9.432333
mean(df[df$lc==0,]$Age)  # 53.51414
sd(df[df$lc==0,]$Age)  # 10.99989


### 描述图1b
library(tidyverse)
hla_freq <- HLA_geno %>%
  # 1. 将数据转为长格式
  pivot_longer(
    cols = -Sample, 
    names_to = "Locus_Full", 
    values_to = "Allele"
  ) %>%
  # 2. 拆分位点名。正则表达式含义：匹配最后一个下划线，后面紧跟1或2
  # 这样可以处理 A_1 (-> A) 和 DPA1_1 (-> DPA1)
  separate(Locus_Full, into = c("Locus", "Index"), sep = "_(?=[12]$)", fill = "right") %>%
  # 3. 过滤掉缺失值（如果有）
  filter(!is.na(Allele) & Allele != "") %>%
  # 4. 按位点和基因名分组统计次数
  group_by(Locus, Allele) %>%
  summarise(Count = n(), .groups = "drop_last") %>%
  # 5. 计算频率：在该位点内，当前基因次数 / 总次数
  mutate(
    Total_In_Locus = sum(Count),
    Frequency = Count / Total_In_Locus
  ) %>%
  arrange(Locus, desc(Frequency))
print(hla_freq)

# 导出到 Excel
write.csv(hla_freq, "/public/home/songmy/HLA/smy_code_check/hla_freq.csv", row.names = FALSE)


## 表3  杂合频率
df %>%
  # 选择所有包含 "_hete" 的列
  select(contains("_hete")) %>%
  # 转换为长格式：一列是位点名，一列是 0/1 值
  pivot_longer(cols = everything(), names_to = "Locus", values_to = "Value") %>%
  # 如果某人在 A 位点是 NA，这一行会被删掉；但如果他在 B 位点有值，B 那一行会保留
  filter(!is.na(Value)) %>%
  # 按位点分组统计
  group_by(Locus) %>%
  summarise(
    Count_1 = sum(Value == 1, na.rm = TRUE),   # 统计 1 的数量
    Total = n(),                               # 总样本量
    Ratio = Count_1 / Total,                   # 计算构成比
    Percentage = paste0(round(Ratio * 100, 2), "%") # 转为百分比字符串（可选）
  )

  # A tibble: 10 × 5
   Locus            Count_1  Total Ratio Percentage
   <chr>              <int>  <int> <dbl> <chr>     
 1 HLA_A_hete         88371 100217 0.882 88.18%    
 2 HLA_B_hete         94239 100216 0.940 94.04%    
 3 HLA_C_hete         89850 100218 0.897 89.65%    
 4 HLA_DPA1_hete      58671 100218 0.585 58.54%    
 5 HLA_DPB1_hete      78377 100200 0.782 78.22%    
 6 HLA_DQA1_hete      81947 100218 0.818 81.77%    
 7 HLA_DQB1_hete      87509 100218 0.873 87.32%    
 8 HLA_DRB1_hete      91329  99089 0.922 92.17%    
 9 HLA_II_full_hete   43384  99071 0.438 43.79%    
10 HLA_I_full_hete    79110 100215 0.789 78.94%   



##########  跟NPS统一新模型
hla_variables <- c('HLA_I_full_hete','HLA_II_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", "HLA_DRB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DPA1_hete", "HLA_DPB1_hete")

results_smy2 <- NULL
for (i in hla_variables) {
  formula <- as.formula(paste("Surv(lcpy, lc) ~ as.factor(", i, ") + strata(region_code) + as.factor(age_cat) + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 + bmi_calc + indoor_pollution + self_rated_health"))

  model <- coxph(formula, data = df)
  sm <- summary(model)
  results_smy2 <- rbind(
      results_smy2,
      data.frame(
        hla_type = i, 
        HR  = sm$conf.int[1, "exp(coef)"],
        CI_lower = sm$conf.int[1, "lower .95"],
        CI_upper = sm$conf.int[1, "upper .95"],
        P_value  = sm$coefficients[1, "Pr(>|z|)"]))
}
results_smy2
           hla_type        HR  CI_lower  CI_upper    P_value
1   HLA_I_full_hete 0.8949412 0.8193930 0.9774550 0.01363565
2  HLA_II_full_hete 0.9449890 0.8762321 1.0191412 0.14209530
3        HLA_A_hete 0.9096735 0.8146086 1.0158324 0.09275646
4        HLA_B_hete 0.9856735 0.8440986 1.1509937 0.85526692
5        HLA_C_hete 0.8807021 0.7847693 0.9883619 0.03085736
6     HLA_DRB1_hete 0.9188124 0.8047447 1.0490485 0.21058239
7     HLA_DQA1_hete 0.9406705 0.8566502 1.0329315 0.20011280
8     HLA_DQB1_hete 1.0127049 0.9061772 1.1317558 0.82382299
9     HLA_DPA1_hete 0.9564635 0.8873276 1.0309860 0.24490863
10    HLA_DPB1_hete 0.9393246 0.8600896 1.0258591 0.16387831






# 杂合数量结果
df$HLA_I_num <- as.numeric(df$HLA_A_hete)+as.numeric(df$HLA_B_hete)+as.numeric(df$HLA_C_hete)
df$HLA_II_num <- as.numeric(df$HLA_DPA1_hete)+as.numeric(df$HLA_DPB1_hete)+as.numeric(df$HLA_DQA1_hete)+as.numeric(df$HLA_DQB1_hete)+as.numeric(df$HLA_DRB1_hete)
 summary(df$HLA_I_num)
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NAs 
  0.000   3.000   3.000   2.719   3.000   3.000       3
 summary(df$HLA_II_num)
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NAs 
  0.000   3.000   4.000   3.984   5.000   5.000    1147

m <- coxph(Surv(lcpy, lc) ~ HLA_I_num  +as.factor(sec_smoke)+ Age + is_female + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df )
summary(m)

                               coef  exp(coef)   se(coef)      z Pr(>|z|)    
HLA_I_num                 -6.013e-02  9.416e-01  2.942e-02 -2.044  0.04094 *  
                        exp(coef) exp(-coef) lower .95 upper .95
HLA_I_num                 9.416e-01  1.062e+00 8.889e-01 9.975e-01

m <- coxph(Surv(lcpy, lc) ~ HLA_II_num  +as.factor(sec_smoke)+ Age + is_female + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df )
summary(m)

                                coef  exp(coef)   se(coef)      z Pr(>|z|)    
HLA_II_num                -3.005e-02  9.704e-01  1.596e-02 -1.883  0.05976 .
                          exp(coef) exp(-coef) lower .95 upper .95
HLA_II_num                9.704e-01  1.031e+00 9.405e-01 1.001e+00

######2026.9.23新增   HLA_I_num和II放在一个模型
m <- coxph(Surv(lcpy, lc) ~ HLA_I_num + HLA_II_num  +as.factor(sec_smoke)+ Age + is_female + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df )
summary(m)



#####################以上是新增内容





# 吸烟分层---------------

hla_variables <- c('HLA_I_full_hete','HLA_II_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", "HLA_DRB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DPA1_hete", "HLA_DPB1_hete")
results_smy <- NULL
for (i in hla_variables) {
  formula <- as.formula(paste("Surv(lcpy, lc) ~", i,"+ Age + is_female  + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05"))
  cox <- coxph(formula, data = df,subset=smoking_3g %in% c(0))
  sm <- summary(cox)
  results_smy <- rbind(
      results_smy,
      data.frame(
        hla_type = i, 
        group = "Never-smoker",
        HR  = sm$conf.int[1, "exp(coef)"],
        CI_lower = sm$conf.int[1, "lower .95"],
        CI_upper = sm$conf.int[1, "upper .95"],
        P_value  = sm$coefficients[1, "Pr(>|z|)"],
        N = cox$n,
        Events = cox$nevent))
}

for (i in hla_variables) {
  formula <- as.formula(paste("Surv(lcpy, lc) ~", i,"+ Age + is_female  + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05"))
  cox <- coxph(formula, data = df,subset=smoking_3g %in% c(1,2))
  sm <- summary(cox)
  results_smy <- rbind(
      results_smy,
      data.frame(
        hla_type = i, 
        group = "ever-smoker",
        HR  = sm$conf.int[1, "exp(coef)"],
        CI_lower = sm$conf.int[1, "lower .95"],
        CI_upper = sm$conf.int[1, "upper .95"],
        P_value  = sm$coefficients[1, "Pr(>|z|)"],
        N = cox$n,
        Events = cox$nevent))
}

results_smy







############################################################################################################
############################################################################################################
############################################################################################################
######## 新抗原部分
A750<-read.table('/public/home/songmy/HLA/imputed/20260112update/HLA_A750.txt',h=T)
L858R<-read.table('/public/home/songmy/HLA/imputed/20260112update/HLA_L858R.txt',h=T)

A750$EGFR_score<-ifelse(A750$Aff_nM<=500,1,0)  # 高亲和
A750<-A750[,c('HLA','EGFR_score')]
L858R$EGFR_score<-ifelse(L858R$MT.Aff_nM<=500 & L858R$Ratio<0.8 & L858R$WT.Aff_nM>500,1,0)  #  高亲和
L858R<-L858R[,c('HLA','EGFR_score')]

EGFR_scored <- merge(A750, L858R, by = "HLA", all = TRUE)
names(EGFR_scored) <- c("HLA", "EGFR_A750", "EGFR_L858R")

Nofunction_genes <- c('A*02:88','A*02:53','A*24:370','B*39:116','B*51:98','C*04:371','C*07:451')
EGFR_scored$EGFR_A750 [EGFR_scored$HLA %in% Nofunction_genes]<-0
EGFR_scored$EGFR_L858R [EGFR_scored$HLA %in% Nofunction_genes]<-0

EGFR_scored$EGFR_score <- rowSums(EGFR_scored [, c("EGFR_A750", "EGFR_L858R")], na.rm = TRUE)


CKB<-read.table('/public/home/songmy/HLA/imputed/20260112update/HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLA_I.imgt3600.2field.chped.txt',h=T)

#  构建查找向量
hla_score_lookup <- setNames(
  EGFR_scored$EGFR_score,   
  EGFR_scored$HLA
)

CKB_scored <-CKB %>%
  mutate(
    across(
      c(A1, A2, B1, B2, C1, C2),
      ~ hla_score_lookup[.x]
    )
  )

#  构建查找向量
hla_score_lookup <- setNames(
  EGFR_scored$EGFR_A750,   
  EGFR_scored$HLA
)

CKB_A750 <-CKB %>%
  mutate(
    across(
      c(A1, A2, B1, B2, C1, C2),
      ~ hla_score_lookup[.x]
    )
  )


#  构建查找向量
hla_score_lookup <- setNames(
  EGFR_scored$EGFR_L858R,   
  EGFR_scored$HLA
) 
CKB_L858R <-CKB %>%
  mutate(
    across(
      c(A1, A2, B1, B2, C1, C2),
      ~ hla_score_lookup[.x]
    )
  )

CKB_total <- merge(merge(CKB_A750,CKB_L858R,by="Sample"),CKB_scored,by="Sample")   # .x后缀是A750；.y后缀是L858R；无后缀是总score
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")


#####  EGFR L858R突变 NPS效应
df1$A_L858R <- abs(df1$A1.y- df1$A2.y)
df1$B_L858R <- abs(df1$B1.y- df1$B2.y)
df1$C_L858R <- abs(df1$C1.y- df1$C2.y)

df1$NPS_L858R <- df1$A_L858R + df1$B_L858R + df1$C_L858R
summary(df1$NPS_L858R)
  Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NAs 
 0.0000  0.0000  0.0000  0.5608  1.0000  3.0000    1774 







############################################################################################################

df1$A_EGFR1 <- df1$A1+ df1$A2
df1$B_EGFR1 <- df1$B1+ df1$B2
df1$C_EGFR1 <- df1$C1+ df1$C2


df1$NPP_total<-df1$A_EGFR1 + df1$B_EGFR1 + df1$C_EGFR1 #总分
summary(df1$NPP_total)
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NAs 
 0.0000  0.0000  1.0000  0.9451  1.0000  5.0000    1774 


library(ggplot2)
library(patchwork)
library(scales) 

df_chn <- data.frame(score = df1$NPP_total, Population = "CHN")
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


p1 <- plot_dist(df_chn, "CKB Population", "#FBB4AE", "#E41A1C")
ggsave("/public/home/songmy/HLA/smy_code_check/CKB_NPP_tota_distribution.pdf", p1, width = 5, height = 5, device = "pdf")
mean(df1$NPP_total, na.rm = TRUE)




#############################################################2026.9.23新增，可能需要从新抗原部分开始运行
#对HLA_I_full_hete进行分类，分成纯合、杂合、杂合&携带EGFR高亲和三类
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")

df1$HLA_I_full_hete<-as.numeric(df1$HLA_I_full_hete)  #因子型变成数字
#如果HLA_I_full_hete是1，2分类的话，2代表杂合
df1$HLA_I_full_hete[df1$HLA_I_full_hete==2 & df1$NPP_total>0]<-3   #NPP_total>0代表携带了EGFR高亲和，生成3变量，代表杂合&且携带EGFR高亲和基因型
table(df1$HLA_I_full_hete)
m <- coxph(Surv(lcpy, lc) ~  as.factor(HLA_I_full_hete) + strata(region_code) + as.factor(age_cat) + bmi_calc + indoor_pollution + self_rated_health + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df1) 
summary(m) #期望结果，3是显著的，2是否显著都可以


#第二种分类--- 纯合、纯合&携带EGFR高亲和、杂合、杂合&携带EGFR高亲和 四类
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")

df1$HLA_I_full_hete<-as.numeric(df1$HLA_I_full_hete)
df1$HLA_I_full_hete[df1$HLA_I_full_hete==2 ]<-3  #如果HLA_I_full_hete是1，2分类的话，2代表杂合，把2改成3
df1$HLA_I_full_hete[df1$HLA_I_full_hete==3 & df1$NPP_total>0]<-4 #杂合&携带EGFR高亲和为4
df1$HLA_I_full_hete[df1$HLA_I_full_hete==1 & df1$NPP_total>0]<-2 #纯和&携带EGFR高亲和为2
table(df1$HLA_I_full_hete)
m <- coxph(Surv(lcpy, lc) ~  as.factor(HLA_I_full_hete) + strata(region_code) + as.factor(age_cat) + bmi_calc + indoor_pollution + self_rated_health + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df1) 
summary(m) #看下结果，不一定放正文


##################################################
#仅算EGFR L858R/A750亚组高亲和基因型
df1$NPP_total_L858R<-df1$A1.y+ df1$A2.y + df1$B1.y+ df1$B2.y + df1$C1.y+ df1$C2.y #L858R 总分
df1$NPP_total_A750<-df1$A1.x+ df1$A2.x + df1$B1.x+ df1$B2.x + df1$C1.x+ df1$C2.x #A750 总分


#L858R亚组
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")
df1$HLA_I_full_hete<-as.numeric(df1$HLA_I_full_hete)  #因子型变成数字
#如果HLA_I_full_hete是1，2分类的话，2代表杂合
df1$HLA_I_full_hete[df1$HLA_I_full_hete==2 & df1$NPP_total_L858R>0]<-3   #NPP_total_L858R>0代表携带了EGFR L858R高亲和
table(df1$HLA_I_full_hete)
m <- coxph(Surv(lcpy, lc) ~  as.factor(HLA_I_full_hete) + strata(region_code) + as.factor(age_cat) + bmi_calc + indoor_pollution + self_rated_health + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df1) 
summary(m) #期望结果，3是显著的，2是否显著都可以

#第二种分类--- 纯合、纯合&携带EGFR高亲和、杂合、杂合&携带EGFR高亲和 四类
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")

df1$HLA_I_full_hete<-as.numeric(df1$HLA_I_full_hete)
df1$HLA_I_full_hete[df1$HLA_I_full_hete==2 ]<-3  #
df1$HLA_I_full_hete[df1$HLA_I_full_hete==3 & df1$NPP_total_L858R>0]<-4 
df1$HLA_I_full_hete[df1$HLA_I_full_hete==1 & df1$NPP_total_L858R>0]<-2 
table(df1$HLA_I_full_hete)
m <- coxph(Surv(lcpy, lc) ~  as.factor(HLA_I_full_hete) + strata(region_code) + as.factor(age_cat) + bmi_calc + indoor_pollution + self_rated_health + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df1) 
summary(m) #看下结果，不一定放正文


#A750亚组
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")
df1$HLA_I_full_hete<-as.numeric(df1$HLA_I_full_hete)  #因子型变成数字
#如果HLA_I_full_hete是1，2分类的话，2代表杂合
df1$HLA_I_full_hete[df1$HLA_I_full_hete==2 & df1$NPP_total_A750>0]<-3   #NPP_total_L858R>0代表携带了EGFR A750高亲和
table(df1$HLA_I_full_hete)
m <- coxph(Surv(lcpy, lc) ~  as.factor(HLA_I_full_hete) + strata(region_code) + as.factor(age_cat) + bmi_calc + indoor_pollution + self_rated_health + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df1) 
summary(m) #A750亚组在NJLCC不显著，看下CKB结果


#第二种分类--- 纯合、纯合&携带EGFR高亲和、杂合、杂合&携带EGFR高亲和 四类
df1 <- merge(df,CKB_total,by.x="IID",by.y="Sample")

df1$HLA_I_full_hete<-as.numeric(df1$HLA_I_full_hete)
df1$HLA_I_full_hete[df1$HLA_I_full_hete==2 ]<-3  #
df1$HLA_I_full_hete[df1$HLA_I_full_hete==3 & df1$NPP_total_A750>0]<-4 
df1$HLA_I_full_hete[df1$HLA_I_full_hete==1 & df1$NPP_total_A750>0]<-2 
table(df1$HLA_I_full_hete)
m <- coxph(Surv(lcpy, lc) ~  as.factor(HLA_I_full_hete) + strata(region_code) + as.factor(age_cat) + bmi_calc + indoor_pollution + self_rated_health + is_female  + as.factor(smoking_3g_ls) + as.factor(sec_smoke) + gwas_array_type + national_pc01 + national_pc02 + national_pc03 +national_pc04 +national_pc05 , data = df1) 
summary(m) #看下结果，不一定放正文

##########################################################以上是2026.9.23新增

