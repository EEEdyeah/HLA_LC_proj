conda activate tapa
cd /public/home/N202302/software/HLA-TAPAS

nohup python -m SNP2HLA \
    --target /public/home/N202302/chr6/WGS/GRCh38/dataset/HLA_merged_all \
    --reference ./Myref/WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix \
    --out ./MyImputation_V2/HLA_merged_all.hg38.WGS3020.Pgroup_2_4field \
    --nthreads 64 \
    --mem 128g > impute.log 2>&1 &

#extract HLA  geno
grep HLA WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix.bim | awk '{print $2}' >WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix.HLAmarkers
bcftools view -i'ID=@../Myref/WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix.HLAmarkers' HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.bgl.phased.vcf.gz  -Oz -o HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLAmarker.bgl.phased.vcf.gz
#QC
bcftools view -i 'INFO/AR2>=0.3' HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLAmarker.bgl.phased.vcf.gz -Oz -o HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLAmarker.bgl.phased.QC.vcf.gz



######################association
cd /public/home/N202302/software/HLA-TAPAS/MyImputation_V2
~/software/plink --vcf HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLAmarker.bgl.phased.QC.vcf.gz --recodeA --out HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLAmarker.recode --keep-allele-order
conda activate R44

#####################R
library(data.table)
library(dplyr)
setwd('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2')
raw<-fread('HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.HLAmarker.recode.raw',h=T)  
covar <- fread('/public/home/N202302/chr6/WGS/imputation/combined_6_rpWGS_29053_coded.covar')
raw$FID <- ifelse(
  !(raw$FID %in% covar$FID),
  paste(raw$FID, raw$IID, sep = "_"),
  raw$FID
)



hla_data <- raw %>% select(FID, IID, starts_with("HLA_A"), starts_with("HLA_B"), starts_with("HLA_C"), 
                                starts_with("HLA_DRB1"), starts_with("HLA_DQA1"), starts_with("HLA_DQB1"), 
                                starts_with("HLA_DPA1"), starts_with("HLA_DPB1"))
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
    HLA_II_full_hete = ifelse(HLA_DRB1_hete == 1 & HLA_DQA1_hete == 1 & HLA_DQB1_hete == 1 & HLA_DPA1_hete == 1 & HLA_DPB1_hete == 1, 1, 0),
    HLA_DR_DQAB_hete = ifelse(HLA_DRB1_hete == 1 & HLA_DQA1_hete == 1 & HLA_DQB1_hete == 1 , 1, 0)
  )
hla_data<-hla_data[,c(1,2,272:282)]

#combine WGS sample+++++++++++++++++++++++++
WGS<-read.table('/public/home/N202302/software/HATK/MyNomenCleaner/hlaHD_phe_4digits_6004.HIBAG.imgt3600.Pgroup.noSuffix.chped',h=T)
names(WGS)<-c("FID", "IID", "PID", "MID", "Sex", "Phe", "A_1", "A_2", "B_1", "B_2", "C_1", "C_2", 
              "DPA1_1", "DPA1_2", "DPB1_1", "DPB1_2", "DQA1_1", "DQA1_2", "DQB1_1", "DQB1_2", "DRB1_1", "DRB1_2")
WGS <- WGS %>%
  mutate(
    A_1 = trimws(A_1),
    A_2 = trimws(A_2),
    B_1 = trimws(B_1),
    B_2 = trimws(B_2),
    C_1 = trimws(C_1),
    C_2 = trimws(C_2),
    DPA1_1 = trimws(DPA1_1),
    DPA1_2 = trimws(DPA1_2),
    DPB1_1 = trimws(DPB1_1),
    DPB1_2 = trimws(DPB1_2),
    DQA1_1 = trimws(DQA1_1),
    DQA1_2 = trimws(DQA1_2),
    DQB1_1 = trimws(DQB1_1),
    DQB1_2 = trimws(DQB1_2),
    DRB1_1 = trimws(DRB1_1),
    DRB1_2 = trimws(DRB1_2)
  ) %>%
  mutate(
    HLA_A_hete    = ifelse(A_1 != A_2, 1, 0),
    HLA_B_hete    = ifelse(B_1 != B_2, 1, 0),
    HLA_C_hete    = ifelse(C_1 != C_2, 1, 0),
    HLA_DPA1_hete = ifelse(DPA1_1 != DPA1_2, 1, 0),
    HLA_DPB1_hete = ifelse(DPB1_1 != DPB1_2, 1, 0),
    HLA_DQA1_hete = ifelse(DQA1_1 != DQA1_2, 1, 0),
    HLA_DQB1_hete = ifelse(DQB1_1 != DQB1_2, 1, 0),
    HLA_DRB1_hete = ifelse(DRB1_1 != DRB1_2, 1, 0)
  )
WGS <- WGS %>%
  mutate(
    HLA_I_full_hete = ifelse(HLA_A_hete == 1 & HLA_B_hete == 1 & HLA_C_hete == 1, 1, 0),
    HLA_II_full_hete = ifelse(HLA_DRB1_hete == 1 & HLA_DQA1_hete == 1 & HLA_DQB1_hete == 1 & HLA_DPA1_hete == 1 & HLA_DPB1_hete == 1, 1, 0),
  )
WGS <- WGS[,c(1,2,23:33)]

hla_data<-rbind(hla_data,WGS)


table(hla_data$FID %in% covar$FID)

hla_data <- merge(hla_data, covar, by.x= 'FID',by.y = 'FID')



##########################excluding sample genotyping failure 
HLA_geno<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/All23116_HLA_I.WGS3020.Pgroup_2_4field.2field.HLAmarker.tsv.imgt3600.2field.updated.txt',h=T)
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
hla_data <- hla_data %>%
  mutate(
    HLA_A_hete    = if_else(Sample %in% na_samples$A,    NA_real_, HLA_A_hete),
    HLA_B_hete    = if_else(Sample %in% na_samples$B,    NA_real_, HLA_B_hete),
    HLA_C_hete    = if_else(Sample %in% na_samples$C,    NA_real_, HLA_C_hete),

    HLA_DRB1_hete = if_else(Sample %in% na_samples$DRB1, NA_real_, HLA_DRB1_hete),
    HLA_DQA1_hete = if_else(Sample %in% na_samples$DQA1, NA_real_, HLA_DQA1_hete),
    HLA_DQB1_hete = if_else(Sample %in% na_samples$DQB1, NA_real_, HLA_DQB1_hete),
    HLA_DPA1_hete = if_else(Sample %in% na_samples$DPA1, NA_real_, HLA_DPA1_hete),
    HLA_DPB1_hete = if_else(Sample %in% na_samples$DPB1, NA_real_, HLA_DPB1_hete),

    HLA_I_full_hete  = if_else(Sample %in% na_samples$HLA_I,  NA_real_, HLA_I_full_hete),
    HLA_II_full_hete = if_else(Sample %in% na_samples$HLA_II, NA_real_, HLA_II_full_hete)
  )
##########################################################################################################################################################

#het rate
hets <- c('HLA_I_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
    'HLA_II_full_hete',"HLA_DPA1_hete", "HLA_DPB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DRB1_hete")
sapply(hets, function(x){
  tb <- table(hla_data[[x]])
  hetero_rate <- tb["1"] / sum(tb)
  return(hetero_rate)
})

hets <- c(
  HLA_I_het   = "HLA_I_full_hete",
  A_het       = "HLA_A_hete",
  B_het       = "HLA_B_hete",
  C_het       = "HLA_C_hete",
  HLA_II_het  = "HLA_II_full_hete",
  DPA1_het    = "HLA_DPA1_hete",
  DPB1_het    = "HLA_DPB1_hete",
  DQA1_het    = "HLA_DQA1_hete",
  DQB1_het    = "HLA_DQB1_hete",
  DRB1_het    = "HLA_DRB1_hete"
)

het_table <- do.call(rbind, lapply(names(hets), function(locus) {
  x <- WGS[[hets[locus]]]
  # 排除 NA
  x <- x[!is.na(x)]
  het_n <- sum(x == 1)
  total_n <- length(x)
  het_pct <- het_n / total_n * 100
  data.frame(
    Loci = locus,
    `Heterozygous (n)` = het_n,
    `Total (n)` = total_n,
    `Heterozygous (%)` = round(het_pct, 1),
    check.names = FALSE
  )
}))
rownames(het_table) <- NULL




vec.num <- c(
  "age",
  "PCA1", "PCA2", "PCA3", "PCA4", "PCA5", "PCA6", "PCA7", "PCA8", "PCA9", "PCA10", "PCA11", "PCA12", "PCA13", "PCA14", "PCA15", "PCA16", "PCA17", "PCA18", "PCA19", "PCA20",          
  "packyear", 
  "HED_A", "HED_B", "HED_C", "Mean_HE",
  "dpa1_distance", "dpb1_distance", "dqa1_distance", "dqb1_distance", "drb1_distance", "HLA_II_HED"
)

vec.factor <- c(
  "HLA_A_hete", "HLA_B_hete", "HLA_C_hete", "HLA_DRB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DPA1_hete", "HLA_DPB1_hete", "HLA_I_full_hete", "HLA_II_full_hete" , "HLA_DR_DQAB_hete","Mean_HE_cat","HLA_II_HED_cat",
  "case", "AD", "SC", "Smoker", "nonSmoker", "Male", "Female", "noSmoke_Female", "Smoke_Male", "noSmoke_Female_AD", 
  "age_60_elder", "age_60_younger", "gender", "smoke_new", "source", "smoke_raw", "histology"
)

for(i in 1:ncol(hla_data)){
  if(colnames(hla_data)[i] %in% vec.num){
    hla_data[[i]] <- as.numeric(hla_data[[i]])
  }else if (colnames(hla_data)[i] %in% vec.factor){
    hla_data[[i]] <- as.factor(hla_data[[i]])
  }else{
    hla_data[[i]] <- hla_data[[i]]
  }
}

hla_data$age_cat <- cut(
  hla_data$age,
  breaks = c(-Inf, 40, 50, 60, 70, Inf),
  labels = c("<=40", "41-50", "51-60", "61-70", ">70"),
  right = TRUE
)
hla_data$age_cat <- addNA(hla_data$age_cat)
levels(hla_data$age_cat)[is.na(levels(hla_data$age_cat))] <- "Missing"
#####LC

hla_variables <- c('HLA_I_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
    'HLA_II_full_hete',"HLA_DPA1_hete", "HLA_DPB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DRB1_hete", 
    "Mean_HE", "HED_A", "HED_B", "HED_C", 
    'HLA_II_HED',"dpa1_distance", "dpb1_distance", "dqa1_distance", "dqb1_distance", "drb1_distance")
#rm(list = setdiff(ls(), "hla_data"))
#save.image('HLA_merged_all.Rdata')
load('HLA_merged_all.Rdata')
#getOption("width")
#options(width = 100)

c <- glm(case == 2 ~ HLA_I_full_hete+ HLA_II_full_hete  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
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
  formula <- as.formula(paste("case == 2 ~", i,"+ age_cat + gender + smoke_new + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5"))
  c <- glm(formula, data = hla_data, family = binomial())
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
  Events <- sum(mf$`case == 2`)
  # ===== 3. 汇总 =====
  results <- rbind(results,data.frame(Locus = i,OR = OR,CI_lower = CI_lower,CI_upper = CI_upper,
                                      P_value = p_value,Events = Events,N = N, SE = SE))
}
print(results)

#ADC
c <- glm(AD == 2 ~ HLA_I_full_hete+ HLA_II_full_hete + age_cat + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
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
  formula <- as.formula(paste("AD == 2 ~", i,"+ age_cat + gender + smoke_new + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5"))
  c <- glm(formula, data = hla_data, family = binomial())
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
  Events <- sum(mf$`AD == 2`)
  # ===== 3. 汇总 =====
  results <- rbind(results,data.frame(Locus = i,OR = OR,CI_lower = CI_lower,CI_upper = CI_upper,
                                      P_value = p_value,Events = Events,N = N, SE = SE))
}
print(results)



#SqCC
c <- glm(SC == 2 ~ HLA_I_full_hete+ HLA_II_full_hete + age_cat + gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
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
  formula <- as.formula(paste("SC == 2 ~", i,"+ age_cat + gender + smoke_new + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5"))
  c <- glm(formula, data = hla_data, family = binomial())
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
  Events <- sum(mf$`SC == 2`)
  # ===== 3. 汇总 =====
  results <- rbind(results,data.frame(Locus = i,OR = OR,CI_lower = CI_lower,CI_upper = CI_upper,
                                      P_value = p_value,Events = Events,N = N, SE = SE))
}
print(results)


####################################################################################
####################################################################################
##smoking strata
calculate_all_results <- function(data, var_list) {
  
  results <- data.frame()
  base_formula <- "case == 2 ~ %s + age_cat + gender + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5 +PCA6"
  
  # ---------- 新增：获取模型样本量和事件数 ----------
  get_N_events <- function(model) {
    mf <- model.frame(model)
    N <- nrow(mf)
    Events <- sum(mf$`case == 2`)
    return(c(N = N, Events = Events))
  }
  
  for (var_name in var_list) {
    
    # ----------------- 构建公式 -----------------
    formula_str <- sprintf(base_formula, var_name)
    model_formula <- as.formula(formula_str)
    
    # ----------------- 拟合两个模型 -----------------
    model_non   <- glm(
      model_formula,
      data = data,
      family = binomial(),
      subset = smoke_new == 3
    )
    
    model_smoke <- glm(
      model_formula,
      data = data,
      family = binomial(),
      subset = smoke_new == 1
    )
    
    # ----------------- 提取系数名（兼容因子） -----------------
    get_coef_name <- function(model, var_name) {
      grep(paste0("^", var_name), names(coef(model)), value = TRUE)[1]
    }
    
    c0 <- get_coef_name(model_non, var_name)
    c1 <- get_coef_name(model_smoke, var_name)
    
    # ----------------- 提取结果函数 -----------------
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
    
    # ----------------- 新增：样本量 & 事件数 -----------------
    ne0 <- get_N_events(model_non)
    ne1 <- get_N_events(model_smoke)
    
    # ----------------- 异质性检验 -----------------
    if (is.na(r0$OR) | is.na(r1$OR)) {
      hetero_p <- NA
    } else {
      log_diff <- log(r1$OR) - log(r0$OR)
      SE_diff  <- sqrt(r0$SE^2 + r1$SE^2)
      Q <- (log_diff / SE_diff)^2
      hetero_p <- 1 - pchisq(Q, df = 1)
    }
    
    # ----------------- result -----------------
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
result_table <- calculate_all_results(hla_data, hla_variables)
knitr::kable(result_table, row.names = FALSE, format = "simple")

#ADC
calculate_all_results <- function(data, var_list) {
  
  results <- data.frame()
  base_formula <- "AD == 2 ~ %s + age_cat + gender + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5 +PCA6"
  
  # ---------- 新增：获取模型样本量和事件数 ----------
  get_N_events <- function(model) {
    mf <- model.frame(model)
    N <- nrow(mf)
    Events <- sum(mf$`AD == 2`)
    return(c(N = N, Events = Events))
  }
  
  for (var_name in var_list) {
    
    # ----------------- 构建公式 -----------------
    formula_str <- sprintf(base_formula, var_name)
    model_formula <- as.formula(formula_str)
    
    # ----------------- 拟合两个模型 -----------------
    model_non   <- glm(
      model_formula,
      data = data,
      family = binomial(),
      subset = smoke_new == 3
    )
    
    model_smoke <- glm(
      model_formula,
      data = data,
      family = binomial(),
      subset = smoke_new %in% c(1,2)
    )
    
    # ----------------- 提取系数名（兼容因子） -----------------
    get_coef_name <- function(model, var_name) {
      grep(paste0("^", var_name), names(coef(model)), value = TRUE)[1]
    }
    
    c0 <- get_coef_name(model_non, var_name)
    c1 <- get_coef_name(model_smoke, var_name)
    
    # ----------------- 提取结果函数 -----------------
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
    
    # ----------------- 新增：样本量 & 事件数 -----------------
    ne0 <- get_N_events(model_non)
    ne1 <- get_N_events(model_smoke)
    
    # ----------------- 异质性检验 -----------------
    if (is.na(r0$OR) | is.na(r1$OR)) {
      hetero_p <- NA
    } else {
      log_diff <- log(r1$OR) - log(r0$OR)
      SE_diff  <- sqrt(r0$SE^2 + r1$SE^2)
      Q <- (log_diff / SE_diff)^2
      hetero_p <- 1 - pchisq(Q, df = 1)
    }
    
    # ----------------- 保存结果 -----------------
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
result_table <- calculate_all_results(hla_data, hla_variables)
knitr::kable(result_table, row.names = FALSE, format = "simple")

#SC
calculate_all_results <- function(data, var_list) {
  results <- data.frame()
  base_formula <- "SC == 2 ~ %s + age_cat + gender + source + PCA1 + PCA2 + PCA3 + PCA4 + PCA5"
  
  for (var_name in var_list) {
    
    # ----------------- 构建公式 -----------------
    formula_str <- sprintf(base_formula, var_name)
    model_formula <- as.formula(formula_str)
    
    # ----------------- 拟合两个模型 -----------------
    model_non   <- glm(model_formula, data = data, family = binomial(), subset = smoke_new == 3)
    model_smoke <- glm(model_formula, data = data, family = binomial(), subset = smoke_new == 1)
    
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
result_table <- calculate_all_results(hla_data, hla_variables)
knitr::kable(result_table, row.names = FALSE, format = "simple")




# het number
hla_data$HLA_I_num <-as.numeric(as.character(hla_data$HLA_A_hete)) +as.numeric(as.character(hla_data$HLA_B_hete)) +as.numeric(as.character(hla_data$HLA_C_hete))
hla_data$HLA_II_num<-as.numeric(as.character(hla_data$HLA_DPA1_hete))+as.numeric(as.character(hla_data$HLA_DPB1_hete))+as.numeric(as.character(hla_data$HLA_DQA1_hete))+as.numeric(as.character(hla_data$HLA_DQB1_hete))+as.numeric(as.character(hla_data$HLA_DRB1_hete))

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
c <- glm(case == 2 ~ HLA_I_num + HLA_II_num+ age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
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

c <- glm(case == 2 ~ as.factor(HLA_I_num)+as.factor(HLA_II_num)  + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
get_HLA_result(HLA_I_num)
get_HLA_result(HLA_II_num)
   Variable Level   OR        CI     P
1 HLA_I_num     1 0.88 0.70-1.11 0.271
2 HLA_I_num     2 0.92 0.75-1.12 0.402
3 HLA_I_num     3 0.86 0.71-1.04 0.121
    Variable Level   OR        CI     P
1 HLA_II_num     1 1.08 0.85-1.37 0.520
2 HLA_II_num     2 1.09 0.90-1.32 0.396
3 HLA_II_num     3 1.03 0.86-1.23 0.750
4 HLA_II_num     4 0.95 0.80-1.14 0.610
5 HLA_II_num     5 0.96 0.81-1.14 0.655


c <- glm(AD == 2 ~ HLA_I_num + HLA_II_num+ age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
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

c <- glm(AD == 2 ~ as.factor(HLA_I_num)+as.factor(HLA_II_num) + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
get_HLA_result(HLA_I_num)
get_HLA_result(HLA_II_num)
   Variable Level   OR        CI     P
1 HLA_I_num     1 1.06 0.81-1.37 0.679
2 HLA_I_num     2 1.06 0.84-1.33 0.629
3 HLA_I_num     3 0.98 0.78-1.22 0.836
    Variable Level   OR        CI     P
1 HLA_II_num     1 1.10 0.84-1.44 0.493
2 HLA_II_num     2 1.22 0.98-1.52 0.080
3 HLA_II_num     3 1.14 0.93-1.40 0.208
4 HLA_II_num     4 1.05 0.86-1.29 0.614
5 HLA_II_num     5 1.08 0.89-1.32 0.445

c <- glm(SC == 2 ~ HLA_I_num + HLA_II_num+ age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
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

c <- glm(SC == 2 ~ as.factor(HLA_I_num)+as.factor(HLA_II_num) + age_cat+ gender + smoke_new + source + PCA1 + PCA2 + PCA3 +PCA4 +PCA5, data = hla_data, family = binomial())
get_HLA_result(HLA_I_num)
get_HLA_result(HLA_II_num)


