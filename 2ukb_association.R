
library(data.table)
options(stringsAsFactors=F)
library(reshape)
require(parallel)

outcome<-fread("Outcome_ICD10.cancer.Histology_basket2016276.tab.gz",h=T)
outcome<-as.data.frame(outcome)

lungcancer_code<-c('C33', 'C34')
cancer<-Reduce(function(x,y)cbind(x,y),mclapply(2:23,function(i){
  aaa<-ifelse(substr(outcome[,i],1,3)%in%lungcancer_code,1,0)
  aaa[is.na(aaa)==T]<-0
  return(aaa)
},mc.cores=10))
cancer<-as.data.frame(cancer)
rownames(cancer)<-outcome$f.eid
cancer$status <- rowSums(cancer[,1:22])
cancer$status <- ifelse(cancer$status > 0,1,0)

LC_time<-Reduce(function(x,y)cbind(x,y),mclapply(1:22,function(i){
  aaa<-ifelse(cancer[,i]==1 ,as.character(outcome[,i+23]),NA)
  return(aaa)
},mc.cores=10))
LC_time<-as.data.frame(LC_time)
LC_time$mintime<-apply(LC_time,1,min,na.rm=T)
LC_time$mintime<-as.Date(LC_time$mintime)

ADC_code<-c("8140", "8141", "8143", "8144", "8147", "8154", "8160", "8190", 
  "8210", "8211", "8213", "8215", "8220", "8221", "8250", "8251", 
  "8255", "8260", "8261", "8262", "8263", "8270", "8290", "8310", 
  "8322", "8323", "8330", "8331", "8332", "8333", "8382", "8383", 
  "8384", "8400", "8401", "8408", "8410", "8413", "8420", "8440", 
  "8441", "8450", "8470", "8471", "8480", "8481", "8482", "8500", 
  "8503", "8525", "8570", "8571", "8572", "8573", "8574", "8576"
) #Adenocarcinoma

#ADC_code<-c("8140") #Adenocarcinoma
ADC_time<-Reduce(function(x,y)cbind(x,y),mclapply(1:22,function(i){
  aaa<-ifelse(cancer[,i]==1 & outcome[,i+45]%in%ADC_code,as.character(outcome[,i+23]),NA)
  return(aaa)
},mc.cores=10))
ADC_time<-as.data.frame(ADC_time)
ADC_time$mintime<-apply(ADC_time,1,min,na.rm=T)
ADC_time$mintime<-as.Date(ADC_time$mintime)

SqCC_code<-c("8052", "8053", "8070", "8071", "8072", "8073", "8074", "8075", 
"8076", "8077", "8078", "8083", "8084", "8085", "8086", "8570"
)#Squamous
#SqCC_code<-c("8070")#Squamous
SqCC_time<-Reduce(function(x,y)cbind(x,y),mclapply(1:22,function(i){
  aaa<-ifelse(cancer[,i]==1 & outcome[,i+45]%in%SqCC_code,as.character(outcome[,i+23]),NA)
  return(aaa)
},mc.cores=10))
SqCC_time<-as.data.frame(SqCC_time)
SqCC_time$mintime<-apply(SqCC_time,1,min,na.rm=T)
SqCC_time$mintime<-as.Date(SqCC_time$mintime)#最早患病时间

lung_cancer_outcome<-data.frame(f.eid=outcome$f.eid,LC_time=LC_time$mintime,ADC_time=ADC_time$mintime,SqCC_time=SqCC_time$mintime)
write.table(lung_cancer_outcome,'UKB_lungcancer_time.tab',quote = F,row.names = F,col.names = T)

###############################################################

death_cancer<-fread('Outcome_centre_death_cancer_basket2016276.tab')
death_cancer$cancer.time <- as.Date(apply(death_cancer[,4:25],1,min,na.rm=T))

age<-fread('Outcome_birthMY_entertime_basket2016276.tab',h=T)
lung_cancer_outcome<-fread('UKB_lungcancer_time.tab',h=T)
#------------------------------------------------------------------
outcome<-data.frame(lung_cancer_outcome,centre=death_cancer$f.54.0.0,entertime=age$f.53.0.0,death.date=death_cancer$f.40000.0.0,cancer.time=death_cancer$cancer.time)
age<-subset(age,is.na(age$f.34.0.0)==F) 
age$Age <- as.Date(paste(age$f.34.0.0,age$f.52.0.0,'15',sep = '-'))
age$Age<-as.numeric((as.Date(age$f.53.0.0)-as.Date(age$Age))/365.25)
age<-age[,c(1,5)]
outcome<-merge.data.frame(outcome,age,by='f.eid') #合并年龄

#苏格兰 11005 Edinburgh  11004 Glasgow
#威尔士 11022 Swansea   11023 Wrexham  11003 Cardiff
outcome$censor.time<-as.Date('2020-2-29')
outcome$censor.time[outcome$centre%in%c(11022,11023,11003)]<-as.Date('2018-2-28')
outcome$censor.time[outcome$centre%in%c(11005,11004)]<-as.Date('2021-1-31')

#随访时间
outcome$LC.days<-as.numeric(as.Date(outcome$LC_time)-as.Date(outcome$entertime))
outcome$LC.days[as.Date(outcome$LC_time)>as.Date(outcome$censor.time)]<-NA 
outcome$ADC.days<-as.numeric(as.Date(outcome$ADC_time)-as.Date(outcome$entertime))
outcome$ADC.days[as.Date(outcome$ADC_time)>as.Date(outcome$censor.time)]<-NA
outcome$SqCC.days<-as.numeric(as.Date(outcome$SqCC_time)-as.Date(outcome$entertime))
outcome$SqCC.days[as.Date(outcome$SqCC_time)>as.Date(outcome$censor.time)]<-NA
#生存状态
outcome$LC.status<-0#生存分析状态标注
outcome$LC.status[is.na(outcome$LC.days)==F]<-1
outcome$ADC.status<-0#生存分析状态标注
outcome$ADC.status[is.na(outcome$ADC.days)==F]<-1
outcome$SqCC.status<-0#生存分析状态标注
outcome$SqCC.status[is.na(outcome$SqCC.days)==F]<-1

outcome$censor.time<-apply(outcome[,c(7,10)],1,min,na.rm=T)#死于别的原因,修改对应随访截止日期

outcome$LC.days[outcome$LC.status==0]<-as.numeric(as.Date(outcome$censor.time[outcome$LC.status==0])-as.Date(outcome$entertime[outcome$LC.status==0]))#剩下的人随访到截止日期
outcome$ADC.days[outcome$ADC.status==0]<-as.numeric(as.Date(outcome$censor.time[outcome$ADC.status==0])-as.Date(outcome$entertime[outcome$ADC.status==0]))#剩下的人随访到截止日期
outcome$SqCC.days[outcome$SqCC.status==0]<-as.numeric(as.Date(outcome$censor.time[outcome$SqCC.status==0])-as.Date(outcome$entertime[outcome$SqCC.status==0]))#剩下的人随访到截止日期

#结局发生时间比基线早
outcome$LC_before_enter<-0
outcome$LC_before_enter[outcome$LC.days<0]<-1
table(outcome$LC_before_enter)


outcome$ADC_before_enter<-0
outcome$ADC_before_enter[outcome$ADC.days<0]<-1
table(outcome$ADC_before_enter)


outcome$SqCC_before_enter<-0
outcome$SqCC_before_enter[outcome$SqCC.days<0]<-1
table(outcome$SqCC_before_enter)

write.table(outcome,'UKB_lungcancer_time_processed.tab',quote = F,row.names = F,col.names = T)




###UKB genotype++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
library(data.table)
options(stringsAsFactors=F)#不识别成因子型
library(reshape)
require(parallel)
library(dplyr)
#读取结局数据
outcome<-read.table('UKB_lungcancer_time_processed.tab',h=T)#502408

Healthspan_outcome <- fread('Healthspan_outcome_basket2016276.tab')
Healthspan_outcome <- Healthspan_outcome[,c(1,11)] #基线自我报告癌症
outcome<-merge.data.frame(outcome,Healthspan_outcome,by.x='f.eid',by.y='ID')

#outcome$exclude_self_cancer[outcome$LC.status==1]<-0 #其他癌症自我上报去掉肺癌部分，基线有癌症就删除
outcome$other_cancer[is.na(outcome$cancer.time)==T]<- 0
outcome$other_cancer[is.na(outcome$cancer.time)==F]<- 1
outcome$other_cancer[outcome$LC.status==1]<-0 #其他癌症医院记录去掉肺癌部分

#加载HLA数据
hla_header<-read.table('ukb_hla_v2.txt',h=T)
hla_dosage<-read.csv('ukb_hla_dosage.txt', header = F, sep = ",",dec='.',fill =T)
names(hla_dosage)<-as.character(names(hla_header))

hla_ID<-fread('ukb_ID.txt')
hla_dosage<-data.frame(f.eid=hla_ID$f.eid,hla_dosage)#拼接ID

convert_dosage_fixed <- function(x) {
  # 处理真正的 0 (纯合参考)
  ifelse(x >= 0 & x <= 0.3, 0,
    ifelse(x >= 0.7 & x <= 1.3, 1,
      ifelse(x >= 1.7 & x <= 2, 2, 
        NA) # 处于中间模糊地带的设为缺失
    )
  )
}

hla_dosage[ , 2:ncol(hla_dosage)] <-lapply(hla_dosage[ , 2:ncol(hla_dosage)], convert_dosage_fixed)

##################################################################################################


#co-var
lifestyle<-fread(file = "Healthspan_lifestyle_basket2016276.tab",header = T)
names(lifestyle)<-c("f.eid","smoking_status","drinking_frequency","red_wine_glasses","white_wine_glasses","beer_pints","spirits_measures","fortified_wine_glasses",
                    "red_wine_monthly","white_wine_monthly","beer_monthly","spirits_monthly","fortified_wine_monthly",'alcohol_change','reason.alcohol_change',"walk","moderate","vigorous",'walk.days.week','moderate.days.week',
                    'vigorous.days.week',"BMI","Gender","Genetic_gender","birth_year","birth_month","Enter_date","Townsend.index","Qualifications","ethnic","health_rate") 
covar<-lifestyle[,c(1,2,22:24,28,30)]
covar$smoking_status[is.na(covar$smoking_status)]<-99
covar$smoking_status[covar$smoking_status==-3]<-99

genetic<-fread(file = "Healthspan_PCA_basket2016276.tab.gz",header = T) #488170有遗传数据
colnames(genetic)<-c("f.eid",'PCA1','PCA2','PCA3','PCA4','PCA5','PCA6','PCA7','PCA8','PCA9','PCA10','chip')
covar<-merge.data.frame(covar,genetic,by='f.eid')

hla_dosage<-merge.data.frame(covar,hla_dosage,by='f.eid')#合并
data<-merge.data.frame(outcome,hla_dosage,by='f.eid')
data$ADC.status[data$ADC.status==0 & data$LC.status==1]<-NA #亚型把别的类型标记NA
data$SqCC.status[data$SqCC.status==0 & data$LC.status==1]<-NA #亚型把别的类型标记NA 502408

data<-subset(data,data$ethnic==1001|data$ethnic==1002|data$ethnic==1003) #白人 472042 去除30366人
data<-subset(data,(data$Gender-data$Genetic_gender)==0) #自我上报性别和基因型别不一致  459153 去除12889

#清理样本
data <-subset(data,data$LC_before_enter ==0) #基线肺癌 458857   -296人
data <-subset(data,data$other_cancer ==0) #后续其他癌症的人 351819 -107038人
data <-subset(data,data$exclude_self_cancer ==0) #基线自我上报癌症的人 345588   -6231人 
table(data$LC.status)
#     0      1 
#342001   3587 


data$Townsend_cat <- cut(
  data$Townsend.index,
  breaks = quantile(data$Townsend.index, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  include.lowest = TRUE, # 包含最小值
  labels = c("Low", "Medium", "High")
)
data$Townsend_cat <- addNA(data$Townsend_cat)
levels(data$Townsend_cat)[is.na(levels(data$Townsend_cat))] <- "Missing"

data$BMI_cat<-cut(
  data$BMI,
  breaks = quantile(data$BMI, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  include.lowest = TRUE,
  labels = c("Low", "Medium", "High")
)
data$BMI_cat <- addNA(data$BMI_cat)
levels(data$BMI_cat)[is.na(levels(data$BMI_cat))] <- "Missing"



data <- data %>%
  mutate(HLA_A_hete = ifelse(rowSums(select(., starts_with("A_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_B_hete = ifelse(rowSums(select(., starts_with("B_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_C_hete = ifelse(rowSums(select(., starts_with("C_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DRB1_hete = ifelse(rowSums(select(., starts_with("DRB1_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DQA1_hete = ifelse(rowSums(select(., starts_with("DQA1_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DQB1_hete = ifelse(rowSums(select(., starts_with("DQB1_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DPA1_hete = ifelse(rowSums(select(., starts_with("DPA1_")) == 1, na.rm = TRUE) > 0, 1, 0),
         HLA_DPB1_hete = ifelse(rowSums(select(., starts_with("DPB1_")) == 1, na.rm = TRUE) > 0, 1, 0))

data <- data %>%
  mutate(
    HLA_I_full_hete = ifelse(HLA_A_hete == 1 & HLA_B_hete == 1 & HLA_C_hete == 1, 1, 0),
    HLA_II_full_hete = ifelse(HLA_DRB1_hete == 1 & HLA_DQA1_hete == 1 & HLA_DQB1_hete == 1 & HLA_DPA1_hete == 1 & HLA_DPB1_hete == 1, 1, 0)
  )

#统计杂合率
hets <- c('HLA_I_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
    'HLA_II_full_hete',"HLA_DPA1_hete", "HLA_DPB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DRB1_hete")

hete_table <- do.call(
  rbind,
  lapply(hets, function(x) {
    v <- data[[x]]
    total_n <- sum(!is.na(v))
    hete_n  <- sum(v == 1, na.rm = TRUE)
    hete_r  <- hete_n / total_n
    data.frame(
      Locus = x,Total = total_n,
      Heterozygous = hete_n,HeterozygosityRate = round(hete_r, 4)
    )
  })
)

#save.image('HLA_het_LC.Rdata')
load('HLA_het_LC.Rdata')

library(survival)
library(dplyr)
library(broom)

#主效应
hla_variables <- c('HLA_I_full_hete',"HLA_A_hete", "HLA_B_hete", "HLA_C_hete", 
    'HLA_II_full_hete',"HLA_DPA1_hete", "HLA_DPB1_hete","HLA_DQA1_hete", "HLA_DQB1_hete", "HLA_DRB1_hete", 
    "Mean_HE", "HED_A", "HED_B", "HED_C", 
    'HLA_II_HED',"dpa1_distance", "dpb1_distance", "dqa1_distance", "dqb1_distance", "drb1_distance")


results <- data.frame(Locus = character(),OR = numeric(),CI_lower = numeric(),CI_upper = numeric(),
    P_value = numeric(),Events = integer(),N = integer(),stringsAsFactors = FALSE)

for (i in hla_variables) {
  
  formula <- as.formula(paste("Surv(LC.days, LC.status) ~",i,"+ as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip"))
  cox <- coxph(formula, data = data)
  coef_i <- summary(cox)$coefficients[1, ]
  HR <- exp(coef_i["coef"])
  SE <- coef_i["se(coef)"]
  p_value <- coef_i["Pr(>|z|)"]
  CI_lower <- exp(coef_i["coef"] - 1.96 * SE)
  CI_upper <- exp(coef_i["coef"] + 1.96 * SE)

  N <- cox$n
  Events <- cox$nevent
  results <- rbind(results,data.frame(Locus = i,HR = HR,SE = SE,P_value = p_value,CI_lower = CI_lower,CI_upper = CI_upper,N = N,Events = Events))
}
print(results)

data$HLA_I_num <-as.numeric(as.character(data$HLA_A_hete)) +as.numeric(as.character(data$HLA_B_hete)) +as.numeric(as.character(data$HLA_C_hete))
data$HLA_II_num<-as.numeric(as.character(data$HLA_DPA1_hete))+as.numeric(as.character(data$HLA_DPB1_hete))+as.numeric(as.character(data$HLA_DQA1_hete))+as.numeric(as.character(data$HLA_DQB1_hete))+as.numeric(as.character(data$HLA_DRB1_hete))

cox <- coxph(Surv(LC.days, LC.status) ~ HLA_I_num +  HLA_II_num + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = data)
cox <- coxph(Surv(ADC.days, ADC.status) ~ HLA_I_num +  HLA_II_num + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = data)
cox <- coxph(Surv(SqCC.days, SqCC.status) ~ HLA_I_num +  HLA_II_num + as.factor(smoking_status) + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip, data = data)


##吸烟分层
results <- data.frame(Locus = character(),OR = numeric(),CI_lower = numeric(),CI_upper = numeric(),
    P_value = numeric(),Events = integer(),N = integer(),stringsAsFactors = FALSE)

for (i in hla_variables) {
  
  formula <- as.formula(paste("Surv(LC.days, LC.status) ~",i," + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip"))
  cox <- coxph(formula, data = data,subset=smoking_status==0)
  coef_i <- summary(cox)$coefficients[1, ]
  HR <- exp(coef_i["coef"])
  SE <- coef_i["se(coef)"]
  p_value <- coef_i["Pr(>|z|)"]
  CI_lower <- exp(coef_i["coef"] - 1.96 * SE)
  CI_upper <- exp(coef_i["coef"] + 1.96 * SE)

  N <- cox$n
  Events <- cox$nevent
  results <- rbind(results,data.frame(Locus = i,HR = HR,SE = SE,P_value = p_value,CI_lower = CI_lower,CI_upper = CI_upper,N = N,Events = Events))
}
print(results)


results <- data.frame(Locus = character(),OR = numeric(),CI_lower = numeric(),CI_upper = numeric(),
    P_value = numeric(),Events = integer(),N = integer(),stringsAsFactors = FALSE)

for (i in hla_variables) {
  
  formula <- as.formula(paste("Surv(LC.days, LC.status) ~",i," + as.factor(BMI_cat) + Age + as.factor(Townsend_cat) + as.factor(Gender) +PCA1 + PCA2 + PCA3 + PCA4 + PCA5 + chip"))
  cox <- coxph(formula, data = data,subset=smoking_status%in% c(1,2))
  coef_i <- summary(cox)$coefficients[1, ]
  HR <- exp(coef_i["coef"])
  SE <- coef_i["se(coef)"]
  p_value <- coef_i["Pr(>|z|)"]
  CI_lower <- exp(coef_i["coef"] - 1.96 * SE)
  CI_upper <- exp(coef_i["coef"] + 1.96 * SE)

  N <- cox$n
  Events <- cox$nevent
  results <- rbind(results,data.frame(Locus = i,HR = HR,SE = SE,P_value = p_value,CI_lower = CI_lower,CI_upper = CI_upper,N = N,Events = Events))
}
print(results)
