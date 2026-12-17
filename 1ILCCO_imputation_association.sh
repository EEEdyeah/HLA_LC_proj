

#split sample size
split_sample.sh ILCCO_hla.fam 6000
for i in {1..10}; do
    ~/software/plink --bfile ILCCO_hla --keep subset_${i}.txt --make-bed --out ILCCO_hla_subset${i} --noweb --keep-allele-order
done


SNP2HLA_m.csh ILCCO_hla_subset1 T1DGC_REF imputation/ILCCO_hla_1.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset2 T1DGC_REF imputation/ILCCO_hla_2.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset3 T1DGC_REF imputation/ILCCO_hla_3.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset4 T1DGC_REF imputation/ILCCO_hla_4.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset5 T1DGC_REF imputation/ILCCO_hla_5.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset6 T1DGC_REF imputation/ILCCO_hla_6.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset7 T1DGC_REF imputation/ILCCO_hla_7.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset8 T1DGC_REF imputation/ILCCO_hla_8.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset9 T1DGC_REF imputation/ILCCO_hla_9.hg18_imputed plink 20000 1000
SNP2HLA_m.csh ILCCO_hla_subset10 T1DGC_REF imputation/ILCCO_hla_10.hg18_imputed plink 20000 1000


# 2. QC
for i in {1..10}
do
    echo "processing: ${i} ..."

    R2_FILE="ILCCO_hla_${i}.hg18_imputed.bgl.r2"
    BFILE_INPUT="ILCCO_hla_${i}.hg18_imputed" 
    OUT_PREFIX="batch_${i}_filtered"
    # R2 >= 0.3
    awk '$2 >= 0.3 {print $1}' $R2_FILE > high_quality_snps_${i}.txt
    plink --bfile $BFILE_INPUT \
          --extract high_quality_snps_${i}.txt \
          --make-bed \
          --out $OUT_PREFIX --keep-allele-order
    if [ $i -gt 1 ]; then
        echo "$OUT_PREFIX" >> merge_list.txt
    fi
done
plink --bfile batch_1_filtered \
      --merge-list merge_list.txt \
      --make-bed \
      --out ILCCO_hla_combined_R03 --keep-allele-order --allow-no-sex



###++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
library(data.table)
eur_onco = read.table('Europe_Oncoarray_covar',h=T)
#eur_onco = subset(eur_onco,!is.na(case))
ID<-fread('updated_phenotype_FEB_20_2018.txt',h=T)
ID<-data.frame(ID[,c(1,2,3,4,18)])
eur_onco<-merge.data.frame(ID,eur_onco,by.x='random',by.y='ID_1')

eur_onco$histology = ifelse(eur_onco$group_histo==0,0,
                     ifelse(eur_onco$group_histo==4,2,  #2-- ADC
                     ifelse(eur_onco$group_histo==1,1,3))) #1--SC

eur_onco$smoke = ifelse(eur_onco$typesmok==3,1,  #smoke--1
                 ifelse(eur_onco$typesmok==1,3,   #non-smoke--3
                 ifelse(eur_onco$typesmok%in%c(2,4),2,-9))) #exsmoke--2

eur_onco$age_cat <- cut(
  eur_onco$age,
  breaks = c(-Inf, 0 , 40, 50, 60, 70, Inf),
  labels = c('Missing',"<=40", "41-50", "51-60", "61-70", ">70"),
  right = TRUE
)

eur_onco = subset(eur_onco,!eur_onco$disease1==-9)
eur_onco = subset(eur_onco,eur_onco$ineligible==-9)
eur_onco = subset(eur_onco,eur_onco$status==-9)
eur_onco = subset(eur_onco,eur_onco$caret==-9)

write.table(eur_onco,'ILCCO_hla.covar',quote=F,row.names=F,sep='\t')

###++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
###++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

plink --bfile ILCCO_hla.hg19_imputed.merged --recodeA --out ILCCO_hla.hg19_imputed.merged.recode

library(dplyr)
library(data.table)
raw<-fread('ILCCO_hla_combined_R03.hg19.HLAmarkers.reffixed.recode.raw',h=T)
covar <- fread('ILCCO_hla.covar')


HLA <- raw %>% select(FID, IID, starts_with("HLA_A"), starts_with("HLA_B"), starts_with("HLA_C"), 
                        starts_with("HLA_DRB1"), starts_with("HLA_DQA1"), starts_with("HLA_DQB1"), 
                        starts_with("HLA_DPA1"), starts_with("HLA_DPB1"))
HLA<-data.frame(HLA)

HLA <- HLA %>%
  mutate(HLA_A_hete = ifelse(rowSums(select(., starts_with("HLA_A")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_B_hete = ifelse(rowSums(select(., starts_with("HLA_B")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_C_hete = ifelse(rowSums(select(., starts_with("HLA_C")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DRB1_hete = ifelse(rowSums(select(., starts_with("HLA_DRB1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DQA1_hete = ifelse(rowSums(select(., starts_with("HLA_DQA1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DQB1_hete = ifelse(rowSums(select(., starts_with("HLA_DQB1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DPA1_hete = ifelse(rowSums(select(., starts_with("HLA_DPA1")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DPB1_hete = ifelse(rowSums(select(., starts_with("HLA_DPB1")) == 1, na.rm = TRUE) > 0, 1, 0))
HLA <- HLA %>%
  mutate(
    HLA_I_full_hete = ifelse(HLA_A_hete == 1 & HLA_B_hete == 1 & HLA_C_hete == 1, 1, 0),
    HLA_II_full_hete = ifelse(HLA_DRB1_hete == 1 & HLA_DQA1_hete == 1 & HLA_DQB1_hete == 1 & HLA_DPA1_hete == 1 & HLA_DPB1_hete == 1, 1, 0)
  )



HLA<-HLA[,c("IID", "HLA_A_hete", "HLA_B_hete", "HLA_C_hete", "HLA_DRB1_hete", "HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DPA1_hete", "HLA_DPB1_hete", "HLA_I_full_hete", "HLA_II_full_hete", 
 "HED_A", "HED_B", "HED_C", "Mean_HE", "dpa1_distance", "dpb1_distance", "dqa1_distance", "dqb1_distance", "drb1_distance",
 "SITE", 'batch', "sex", "pca1", "pca2", "pca3", "age_cat", "smoke", "AD", "SC","case",'disease1','ethnicity')]


combined<-HLA
##########################excluding imputation failure sample
HLA_geno<-read.table('ILCCO.imputed.HLA.genotype.txt',h=T) 

na_samples <- list(
  A     = HLA_geno$Sample[HLA_geno$A_1    == 0 & HLA_geno$A_2    == 0],
  B     = HLA_geno$Sample[HLA_geno$B_1    == 0 & HLA_geno$B_2    == 0],
  C     = HLA_geno$Sample[HLA_geno$C_1    == 0 & HLA_geno$C_2    == 0],
  DRB1  = HLA_geno$Sample[HLA_geno$DRB1_1 == 0 & HLA_geno$DRB1_2 == 0],
  DQA1  = HLA_geno$Sample[HLA_geno$DQA1_1 == 0 & HLA_geno$DQA1_2 == 0],
  DQB1  = HLA_geno$Sample[HLA_geno$DQB1_1 == 0 & HLA_geno$DQB1_2 == 0],
  DPA1  = HLA_geno$Sample[HLA_geno$DPA1_1 == 0 & HLA_geno$DPA1_2 == 0],
  DPB1  = HLA_geno$Sample[HLA_geno$DPB1_1 == 0 & HLA_geno$DPB1_2 == 0],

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
combined <- combined %>%
  mutate(
    HLA_A_hete    = if_else(IID %in% na_samples$A,    NA_real_, HLA_A_hete),
    HLA_B_hete    = if_else(IID %in% na_samples$B,    NA_real_, HLA_B_hete),
    HLA_C_hete    = if_else(IID %in% na_samples$C,    NA_real_, HLA_C_hete),

    HLA_DRB1_hete = if_else(IID %in% na_samples$DRB1, NA_real_, HLA_DRB1_hete),
    HLA_DQA1_hete = if_else(IID %in% na_samples$DQA1, NA_real_, HLA_DQA1_hete),
    HLA_DQB1_hete = if_else(IID %in% na_samples$DQB1, NA_real_, HLA_DQB1_hete),
    HLA_DPA1_hete = if_else(IID %in% na_samples$DPA1, NA_real_, HLA_DPA1_hete),
    HLA_DPB1_hete = if_else(IID %in% na_samples$DPB1, NA_real_, HLA_DPB1_hete),

    HLA_I_full_hete  = if_else(IID %in% na_samples$HLA_I,  NA_real_, HLA_I_full_hete),
    HLA_II_full_hete = if_else(IID %in% na_samples$HLA_II, NA_real_, HLA_II_full_hete)
  )


#het rate---------------------------
hets <- c('HLA_I_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
    'HLA_II_full_hete',"HLA_DPA1_hete", "HLA_DPB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DRB1_hete")
sapply(hets, function(x){
  tb <- table(combined[[x]])
  hetero_rate <- tb["1"] / sum(tb)
  return(hetero_rate)
})

#---------------------------



vec.num <- c(
  "pca1", "pca2", "pca3",    
  "HED_A", "HED_B", "HED_C", "Mean_HE",
  "dpa1_distance", "dpb1_distance", "dqa1_distance", "dqb1_distance", "drb1_distance", "Mean_HE_II"
)

vec.factor <- c(
  "HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
  "HLA_DRB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DPA1_hete", "HLA_DPB1_hete", 
  "HLA_I_full_hete", "HLA_II_full_hete" ,
  "case", "AD", "SC",
  "age_cat", "sex", "SITE", "smoke",'batch'
)

for(i in 1:ncol(combined)){
  if(colnames(combined)[i] %in% vec.num){
    combined[[i]] <- as.numeric(combined[[i]])
  }else if (colnames(combined)[i] %in% vec.factor){
    combined[[i]] <- as.factor(combined[[i]])
  }else{
    combined[[i]] <- combined[[i]]
  }
}

#rm(list = setdiff(ls(), "combined"))
#save.image('ILCCO_analysis.Rdata')


hla_variables <- c('HLA_I_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
    'HLA_II_full_hete',"HLA_DPA1_hete", "HLA_DPB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DRB1_hete", 
    "Mean_HE", "HED_A", "HED_B", "HED_C", 
    'HLA_II_HED',"dpa1_distance", "dpb1_distance", "dqa1_distance", "dqb1_distance", "drb1_distance")

#LC
c <- glm(disease1 == 1 ~ HLA_I_full_hete+ HLA_II_full_hete  +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
#summary(c)
cat("HLA_I_full_hete OR:", exp(c$coefficients["HLA_I_full_hete1"]), 
    "SE:", summary(c)$coefficients["HLA_I_full_hete1", 2], 
    "P-value:", summary(c)$coefficients["HLA_I_full_hete1", 4], 
    "95% CI:", exp(c$coefficients["HLA_I_full_hete1"] - 1.96 * summary(c)$coefficients["HLA_I_full_hete1", 2]), 
    "-", exp(c$coefficients["HLA_I_full_hete1"] + 1.96 * summary(c)$coefficients["HLA_I_full_hete1", 2]), "\n")
cat("HLA_II_full_hete OR:", exp(c$coefficients["HLA_II_full_hete1"]), 
    "SE:", summary(c)$coefficients["HLA_II_full_hete1", 2], 
    "P-value:", summary(c)$coefficients["HLA_II_full_hete1", 4], 
    "95% CI:", exp(c$coefficients["HLA_II_full_hete1"] - 1.96 * summary(c)$coefficients["HLA_II_full_hete1", 2]), 
    "-", exp(c$coefficients["HLA_II_full_hete1"] + 1.96 * summary(c)$coefficients["HLA_II_full_hete1", 2]), "\n")


results <- data.frame(Locus = character(),OR = numeric(),CI_lower = numeric(),CI_upper = numeric(),
    P_value = numeric(),Events = integer(),N = integer(),stringsAsFactors = FALSE)

for (i in hla_variables) {
  formula <- as.formula(paste("disease1 == 1 ~", i, "+ sex + age_cat + batch + smoke +pca1+pca2"))
  c <- glm(formula, data = combined, family = binomial())
  sm <- summary(c)
  # ===== 1. OR / CI / P =====
  beta <- sm$coefficients[2, 1]
  SE   <- sm$coefficients[2, 2]
  p_value <- sm$coefficients[2, 4]
  OR <- exp(beta)
  CI_lower <- exp(beta - 1.96 * SE)
  CI_upper <- exp(beta + 1.96 * SE)
  # ===== 2. Events & N（重点）=====
  mf <- model.frame(c)
  N <- nrow(mf)
  Events <- sum(mf$`disease1 == 1`)
  # ===== 3. 汇总 =====
  results <- rbind(results,data.frame(Locus = i,OR = OR,CI_lower = CI_lower,CI_upper = CI_upper,
                                      P_value = p_value,Events = Events,N = N, SE = SE))
}
print(results)

#ADC
c <- glm(AD == 1 ~ HLA_I_full_hete+ HLA_II_full_hete  + sex + age_cat + batch + smoke +pca1+pca2, data = combined, family = binomial())
summary(c)
cat("HLA_I_full_hete OR:", exp(c$coefficients["HLA_I_full_hete1"]), 
    "SE:", summary(c)$coefficients["HLA_I_full_hete1", 2], 
    "P-value:", summary(c)$coefficients["HLA_I_full_hete1", 4], 
    "95% CI:", exp(c$coefficients["HLA_I_full_hete1"] - 1.96 * summary(c)$coefficients["HLA_I_full_hete1", 2]), 
    "-", exp(c$coefficients["HLA_I_full_hete1"] + 1.96 * summary(c)$coefficients["HLA_I_full_hete1", 2]), "\n")
cat("HLA_II_full_hete OR:", exp(c$coefficients["HLA_II_full_hete1"]), 
    "SE:", summary(c)$coefficients["HLA_II_full_hete1", 2], 
    "P-value:", summary(c)$coefficients["HLA_II_full_hete1", 4], 
    "95% CI:", exp(c$coefficients["HLA_II_full_hete1"] - 1.96 * summary(c)$coefficients["HLA_II_full_hete1", 2]), 
    "-", exp(c$coefficients["HLA_II_full_hete1"] + 1.96 * summary(c)$coefficients["HLA_II_full_hete1", 2]), "\n")

results <- data.frame(Locus = character(),OR = numeric(),CI_lower = numeric(),CI_upper = numeric(),
    P_value = numeric(),Events = integer(),N = integer(),stringsAsFactors = FALSE)

for (i in hla_variables) {
  formula <- as.formula(paste("AD == 1 ~", i, " + sex + age_cat + batch + smoke +pca1+pca2"))
  c <- glm(formula, data = combined, family = binomial())
  sm <- summary(c)
  # ===== 1. OR / CI / P =====
  beta <- sm$coefficients[2, 1]
  SE   <- sm$coefficients[2, 2]
  p_value <- sm$coefficients[2, 4]
  OR <- exp(beta)
  CI_lower <- exp(beta - 1.96 * SE)
  CI_upper <- exp(beta + 1.96 * SE)
  # ===== 2. Events & N（重点）=====
  mf <- model.frame(c)
  N <- nrow(mf)
  Events <- sum(mf$`AD == 1`)
  # ===== 3. 汇总 =====
  results <- rbind(results,data.frame(Locus = i,OR = OR,CI_lower = CI_lower,CI_upper = CI_upper,
                                      P_value = p_value,Events = Events,N = N, SE = SE))
}
print(results)

#SqCC
c <- glm(SC == 1 ~ HLA_I_full_hete+ HLA_II_full_hete  +sex +age_cat +batch +smoke+pca1+pca2, data = combined, family = binomial())
summary(c)
cat("HLA_I_full_hete OR:", exp(c$coefficients["HLA_I_full_hete1"]), 
    "SE:", summary(c)$coefficients["HLA_I_full_hete1", 2], 
    "P-value:", summary(c)$coefficients["HLA_I_full_hete1", 4], 
    "95% CI:", exp(c$coefficients["HLA_I_full_hete1"] - 1.96 * summary(c)$coefficients["HLA_I_full_hete1", 2]), 
    "-", exp(c$coefficients["HLA_I_full_hete1"] + 1.96 * summary(c)$coefficients["HLA_I_full_hete1", 2]), "\n")
cat("HLA_II_full_hete OR:", exp(c$coefficients["HLA_II_full_hete1"]), 
    "SE:", summary(c)$coefficients["HLA_II_full_hete1", 2], 
    "P-value:", summary(c)$coefficients["HLA_II_full_hete1", 4], 
    "95% CI:", exp(c$coefficients["HLA_II_full_hete1"] - 1.96 * summary(c)$coefficients["HLA_II_full_hete1", 2]), 
    "-", exp(c$coefficients["HLA_II_full_hete1"] + 1.96 * summary(c)$coefficients["HLA_II_full_hete1", 2]), "\n")


results <- data.frame(Locus = character(),OR = numeric(),CI_lower = numeric(),CI_upper = numeric(),
    P_value = numeric(),Events = integer(),N = integer(),stringsAsFactors = FALSE)

for (i in hla_variables) {
  formula <- as.formula(paste("SC == 1 ~", i, "+ sex + age_cat + batch + smoke +pca1+pca2"))
  c <- glm(formula, data = combined, family = binomial())
  sm <- summary(c)
  # ===== 1. OR / CI / P =====
  beta <- sm$coefficients[2, 1]
  SE   <- sm$coefficients[2, 2]
  p_value <- sm$coefficients[2, 4]
  OR <- exp(beta)
  CI_lower <- exp(beta - 1.96 * SE)
  CI_upper <- exp(beta + 1.96 * SE)
  # ===== 2. Events & N（重点）=====
  mf <- model.frame(c)
  N <- nrow(mf)
  Events <- sum(mf$`SC == 1`)
  # ===== 3. 汇总 =====
  results <- rbind(results,data.frame(Locus = i,OR = OR,CI_lower = CI_lower,CI_upper = CI_upper,
                                      P_value = p_value,Events = Events,N = N, SE = SE))
}
print(results)



##smoking strata LC--------------------------------------------------------------------
calculate_all_results <- function(data, var_list) {
  
  results <- data.frame()
  base_formula <- "disease1 == 1 ~ %s + sex + age_cat + batch + pca1 + pca2"
  
  # ---------- 新增：提取模型样本量 & 事件数 ----------
  get_N_events <- function(model) {
    mf <- model.frame(model)
    N <- nrow(mf)
    Events <- sum(mf$disease1 == 1)
    return(c(N = N, Events = Events))
  }
  
  for (var_name in var_list) {
    
    # ---------- 构建公式 ----------
    formula_str <- sprintf(base_formula, var_name)
    model_formula <- as.formula(formula_str)
    
    # ---------- 分层拟合模型 ----------
    model_non   <- glm(model_formula, data = data,
                       family = binomial(),
                       subset = smoke %in% c(3))
    
    model_smoke <- glm(model_formula, data = data,
                       family = binomial(),
                       subset = smoke %in% c(1,2))
    
    # ---------- 自动识别变量系数名 ----------
    get_coef_name <- function(model, var_name) {
      grep(paste0("^", var_name), names(coef(model)), value = TRUE)[1]
    }
    
    c0 <- get_coef_name(model_non, var_name)
    c1 <- get_coef_name(model_smoke, var_name)
    
    # ---------- 提取 OR / CI / P ----------
    extract_results <- function(model, coef_name) {
      if (is.na(coef_name)) {
        return(list(OR = NA, CI_low = NA, CI_high = NA, P = NA, SE = NA))
      }
      
      beta <- coef(model)[coef_name]
      se   <- summary(model)$coefficients[coef_name, 2]
      p    <- summary(model)$coefficients[coef_name, 4]
      
      list(
        OR      = exp(beta),
        SE      = se,
        CI_low  = exp(beta - 1.96 * se),
        CI_high = exp(beta + 1.96 * se),
        P       = p
      )
    }
    
    r0 <- extract_results(model_non,   c0)
    r1 <- extract_results(model_smoke, c1)
    
    # ---------- 新增：模型 N / Events ----------
    ne0 <- get_N_events(model_non)
    ne1 <- get_N_events(model_smoke)
    
    # ---------- 异质性检验 ----------
    if (is.na(r0$OR) | is.na(r1$OR)) {
      hetero_p <- NA
    } else {
      log_diff <- log(r1$OR) - log(r0$OR)
      SE_diff  <- sqrt(r0$SE^2 + r1$SE^2)
      Q <- (log_diff / SE_diff)^2
      hetero_p <- 1 - pchisq(Q, df = 1)
    }
    
    # ---------- 汇总结果 ----------
    results <- rbind(results, data.frame(
      Variable = var_name,
      
      OR_NonSmoker      = r0$OR,
      SE_NonSmoker      = r0$SE,
      CI_low_NonSmoker  = r0$CI_low,
      CI_high_NonSmoker = r0$CI_high,
      P_NonSmoker       = r0$P,
      N_NonSmoker       = ne0["N"],
      Events_NonSmoker  = ne0["Events"],
      
      OR_Smoker      = r1$OR,
      SE_Smoker      = r1$SE,
      CI_low_Smoker  = r1$CI_low,
      CI_high_Smoker = r1$CI_high,
      P_Smoker       = r1$P,
      N_Smoker       = ne1["N"],
      Events_Smoker  = ne1["Events"],
      
      Heterogeneity_P = hetero_p
    ))
  }
  
  return(results)
}
result_table <- calculate_all_results(combined, hla_variables)
knitr::kable(result_table, row.names = FALSE, format = "simple")


#ADC
calculate_all_results <- function(data, var_list) {
  results <- data.frame()
  base_formula <- "AD == 1 ~ %s + sex + age_cat + batch +pca1+pca2"
  
  for (var_name in var_list) {
    
    # ----------------- 构建公式 -----------------
    formula_str <- sprintf(base_formula, var_name)
    model_formula <- as.formula(formula_str)
    
    # ----------------- 拟合两个模型 -----------------
    model_non   <- glm(model_formula, data = data, family = binomial(), subset = smoke %in% c(3))
    model_smoke <- glm(model_formula, data = data, family = binomial(), subset = smoke %in% c(1,2))
    
    # ----------------- 提取系数名（兼容因子） -----------------
    get_coef_name <- function(model, var_name) {
      grep(paste0("^", var_name), names(coef(model)), value = TRUE)[1]
    }
    
    c0 <- get_coef_name(model_non, var_name)
    c1 <- get_coef_name(model_smoke, var_name)
    
    # ----------------- 提取结果函数 -----------------
    extract_results <- function(model, coef_name) {
      if (is.na(coef_name)) return(list(OR = NA, CI_low = NA, CI_high = NA, P = NA, SE = NA))
      
      beta <- coef(model)[coef_name]
      se   <- summary(model)$coefficients[coef_name, 2]
      p    <- summary(model)$coefficients[coef_name, 4]
      
      list(
        OR      = exp(beta),
        SE      = se,
        CI_low  = exp(beta - 1.96 * se),
        CI_high = exp(beta + 1.96 * se),
        P       = p
      )
    }
    
    r0 <- extract_results(model_non,   c0)
    r1 <- extract_results(model_smoke, c1)
    
    # ----------------- 异质性检验 -----------------
    if (is.na(r0$OR) | is.na(r1$OR)) {
      hetero_p <- NA
    } else {
      log_diff <- log(r1$OR) - log(r0$OR)
      SE_diff  <- sqrt(r0$SE^2 + r1$SE^2)
      Q <- (log_diff / SE_diff)^2
      hetero_p <- 1 - pchisq(Q, df = 1)
    }
    
    # ----------------- 保存结果（两个 SE 都输出） -----------------
    results <- rbind(results, data.frame(
      Variable = var_name,
      OR_NonSmoker      = r0$OR,
      SE_NonSmoker      = r0$SE,
      CI_low_NonSmoker  = r0$CI_low,
      CI_high_NonSmoker = r0$CI_high,
      P_NonSmoker       = r0$P,
      
      OR_Smoker      = r1$OR,
      SE_Smoker      = r1$SE,
      CI_low_Smoker  = r1$CI_low,
      CI_high_Smoker = r1$CI_high,
      P_Smoker       = r1$P,
      
      Heterogeneity_P = hetero_p
    ))
  }
  
  return(results)
}
result_table <- calculate_all_results(combined, hla_variables)
knitr::kable(result_table, row.names = FALSE, format = "simple")

#SC
calculate_all_results <- function(data, var_list) {
  results <- data.frame()
  base_formula <- "SC == 1 ~ %s + sex + age_cat + batch +pca1+pca2"
  
  for (var_name in var_list) {
    
    # ----------------- 构建公式 -----------------
    formula_str <- sprintf(base_formula, var_name)
    model_formula <- as.formula(formula_str)
    
    # ----------------- 拟合两个模型 -----------------
    model_non   <- glm(model_formula, data = data, family = binomial(), subset = smoke %in% c(3))
    model_smoke <- glm(model_formula, data = data, family = binomial(), subset = smoke %in% c(1,2))
    
    # ----------------- 提取系数名（兼容因子） -----------------
    get_coef_name <- function(model, var_name) {
      grep(paste0("^", var_name), names(coef(model)), value = TRUE)[1]
    }
    
    c0 <- get_coef_name(model_non, var_name)
    c1 <- get_coef_name(model_smoke, var_name)
    
    # ----------------- 提取结果函数 -----------------
    extract_results <- function(model, coef_name) {
      if (is.na(coef_name)) return(list(OR = NA, CI_low = NA, CI_high = NA, P = NA, SE = NA))
      
      beta <- coef(model)[coef_name]
      se   <- summary(model)$coefficients[coef_name, 2]
      p    <- summary(model)$coefficients[coef_name, 4]
      
      list(
        OR      = exp(beta),
        SE      = se,
        CI_low  = exp(beta - 1.96 * se),
        CI_high = exp(beta + 1.96 * se),
        P       = p
      )
    }
    
    r0 <- extract_results(model_non,   c0)
    r1 <- extract_results(model_smoke, c1)
    
    # ----------------- 异质性检验 -----------------
    if (is.na(r0$OR) | is.na(r1$OR)) {
      hetero_p <- NA
    } else {
      log_diff <- log(r1$OR) - log(r0$OR)
      SE_diff  <- sqrt(r0$SE^2 + r1$SE^2)
      Q <- (log_diff / SE_diff)^2
      hetero_p <- 1 - pchisq(Q, df = 1)
    }
    
    # ----------------- 保存结果（两个 SE 都输出） -----------------
    results <- rbind(results, data.frame(
      Variable = var_name,
      OR_NonSmoker      = r0$OR,
      SE_NonSmoker      = r0$SE,
      CI_low_NonSmoker  = r0$CI_low,
      CI_high_NonSmoker = r0$CI_high,
      P_NonSmoker       = r0$P,
      
      OR_Smoker      = r1$OR,
      SE_Smoker      = r1$SE,
      CI_low_Smoker  = r1$CI_low,
      CI_high_Smoker = r1$CI_high,
      P_Smoker       = r1$P,
      
      Heterogeneity_P = hetero_p
    ))
  }
  
  return(results)
}
result_table <- calculate_all_results(combined, hla_variables)
knitr::kable(result_table, row.names = FALSE, format = "simple")

#num
combined$HLA_I_num <-as.numeric(as.character(combined$HLA_A_hete)) +as.numeric(as.character(combined$HLA_B_hete)) +as.numeric(as.character(combined$HLA_C_hete))
combined$HLA_II_num<-as.numeric(as.character(combined$HLA_DPA1_hete))+as.numeric(as.character(combined$HLA_DPB1_hete))+as.numeric(as.character(combined$HLA_DQA1_hete))+as.numeric(as.character(combined$HLA_DQB1_hete))+as.numeric(as.character(combined$HLA_DRB1_hete))

get_HLA_result <- function(var) {
  var_name <- deparse(substitute(var))
  coef_name <- paste0("as.factor(", var_name, ")")
  x <- summary(c)$coefficients[startsWith(rownames(summary(c)$coefficients), coef_name),,drop = FALSE]
  if (nrow(x) == 0) {stop(paste0("没有找到变量: ", var_name,"\n请检查变量是否使用了 as.factor()"))}
  data.frame(
    Variable = var_name,Level = sub(".*\\)", "", rownames(x)),
    OR = sprintf("%.2f", exp(x[, "Estimate"])),CI = sprintf("%.2f-%.2f",exp(x[, "Estimate"] - 1.96 * x[, "Std. Error"]),exp(x[, "Estimate"] + 1.96 * x[, "Std. Error"])),
    P = ifelse(x[, "Pr(>|z|)"] < 0.001,"<0.001",sprintf("%.3f", x[, "Pr(>|z|)"])),row.names = NULL)
}

c <- glm(disease1 == 1 ~ HLA_I_num + HLA_II_num  +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
cat("HLA_I_num OR:", exp(c$coefficients["HLA_I_num"]), 
    "SE:", summary(c)$coefficients["HLA_I_num", 2], 
    "P-value:", summary(c)$coefficients["HLA_I_num", 4], 
    "95% CI:", exp(c$coefficients["HLA_I_num"] - 1.96 * summary(c)$coefficients["HLA_I_num", 2]), 
    "-", exp(c$coefficients["HLA_I_num"] + 1.96 * summary(c)$coefficients["HLA_I_num", 2]), "\n")
cat("HLA_II_num OR:", exp(c$coefficients["HLA_II_num"]), 
    "SE:", summary(c)$coefficients["HLA_II_num", 2], 
    "P-value:", summary(c)$coefficients["HLA_II_num", 4], 
    "95% CI:", exp(c$coefficients["HLA_II_num"] - 1.96 * summary(c)$coefficients["HLA_II_num", 2]), 
    "-", exp(c$coefficients["HLA_II_num"] + 1.96 * summary(c)$coefficients["HLA_II_num", 2]), "\n")

c <- glm(disease1 == 1 ~ as.factor(HLA_I_num)+as.factor(HLA_II_num) +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
get_HLA_result(HLA_I_num)
get_HLA_result(HLA_II_num)


c <- glm(AD == 1 ~ HLA_I_num + HLA_II_num  +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
cat("HLA_I_num OR:", exp(c$coefficients["HLA_I_num"]), 
    "SE:", summary(c)$coefficients["HLA_I_num", 2], 
    "P-value:", summary(c)$coefficients["HLA_I_num", 4], 
    "95% CI:", exp(c$coefficients["HLA_I_num"] - 1.96 * summary(c)$coefficients["HLA_I_num", 2]), 
    "-", exp(c$coefficients["HLA_I_num"] + 1.96 * summary(c)$coefficients["HLA_I_num", 2]), "\n")
cat("HLA_II_num OR:", exp(c$coefficients["HLA_II_num"]), 
    "SE:", summary(c)$coefficients["HLA_II_num", 2], 
    "P-value:", summary(c)$coefficients["HLA_II_num", 4], 
    "95% CI:", exp(c$coefficients["HLA_II_num"] - 1.96 * summary(c)$coefficients["HLA_II_num", 2]), 
    "-", exp(c$coefficients["HLA_II_num"] + 1.96 * summary(c)$coefficients["HLA_II_num", 2]), "\n")

c <- glm(AD == 1 ~ as.factor(HLA_I_num)+as.factor(HLA_II_num) +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
get_HLA_result(HLA_I_num)
get_HLA_result(HLA_II_num)

c <- glm(SC == 1 ~ HLA_I_num + HLA_II_num  +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
cat("HLA_I_num OR:", exp(c$coefficients["HLA_I_num"]), 
    "SE:", summary(c)$coefficients["HLA_I_num", 2], 
    "P-value:", summary(c)$coefficients["HLA_I_num", 4], 
    "95% CI:", exp(c$coefficients["HLA_I_num"] - 1.96 * summary(c)$coefficients["HLA_I_num", 2]), 
    "-", exp(c$coefficients["HLA_I_num"] + 1.96 * summary(c)$coefficients["HLA_I_num", 2]), "\n")
cat("HLA_II_num OR:", exp(c$coefficients["HLA_II_num"]), 
    "SE:", summary(c)$coefficients["HLA_II_num", 2], 
    "P-value:", summary(c)$coefficients["HLA_II_num", 4], 
    "95% CI:", exp(c$coefficients["HLA_II_num"] - 1.96 * summary(c)$coefficients["HLA_II_num", 2]), 
    "-", exp(c$coefficients["HLA_II_num"] + 1.96 * summary(c)$coefficients["HLA_II_num", 2]), "\n")

c <- glm(SC == 1 ~ as.factor(HLA_I_num)+as.factor(HLA_II_num) +sex +age_cat  +smoke+pca1+pca2 +batch, data = combined, family = binomial())
get_HLA_result(HLA_I_num)


