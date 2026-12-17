
conda activate tapa
R
install.packages('multidplyr')
# install.packages('parallel') #package ‘parallel’ is a base package, and should not be updated

cd /home/Single_Cell_database/sceqtl/ASA/imputation_HLA
/home/fuyating/tools/plink --bfile ASA_sceqtl_226  --chr 6 --from-bp 27000000 --to-bp 34000000 --make-bed --out chr6_27M_34M
# 转化为hg38基因组位置
# 剔除样本（治疗量不好）
keepid=subset(id,mixID_sampleID!='NX1_N2')  #填补质量低+亲缘关系之一
keepid=subset(keepid,mixID_sampleID!='NX2_N4')  #填补质量低
keepid=subset(keepid,mixID_sampleID!='NX10_NJ113') #细胞数少于100
keepid=subset(keepid,mixID_sampleID!='NX11_NJ121') #亲缘关系之一
keepid=keepid[,c("mixID_sampleID","mixID_sampleID")]
write.table(keepid,'remove_samples',col.names=F,row.names=F,quote=F,sep='\t')


/home/fuyating/tools/plink --bfile chr6_27M_34M --remove remove_samples --make-bed --out sceqtl_222_chr6_27M_34M


cd /home/fuyating/tools/HLA_imputation
unzip HLA-TAPAS-master.zip
cd fusion_twas-master
cd /home/fuyating/tools/HLA_imputation
tar -zxvf WGS3020.hg38.4fiqeld.tar.gz


cd /home/Single_Cell_database/sceqtl/ASA/imputation_HLA
unzip WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix.zip


# python -m SNP2HLA \
#     --target /public/home/N202302/chr6/WGS/GRCh38/dataset/HLA_merged_all \
#     --reference ./Myref/WGS6004.HLA.GQ20.miss0.1.norm.hg38.4field \
#     --out ./MyImputation/HLA_merged_all.hg38.WGS6004.4field \
#     --nthreads 64 \
#     --mem 128g




cd /home/fuyating/tools/HLA_imputation/HLA-TAPAS-master #必须在这个路径下
python -m SNP2HLA \
    --target /home/Single_Cell_database/sceqtl/ASA/imputation_HLA/sceqtl_222_chr6_27M_34M \
    --reference /home/Single_Cell_database/sceqtl/ASA/imputation_HLA/WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix \
    --out /home/Single_Cell_database/sceqtl/ASA/imputation_HLA/HLA_merged_all.hg38.WGS3020.4fieldV2 \
    --nthreads 32 \
    --mem 20g

cd /home/Single_Cell_database/sceqtl/ASA/imputation_HLA
# plink --vcf HLA_merged_all.hg38.WGS3020.4fieldV2.bgl.phased.vcf.gz --make-bed --out HLA_merged_all.hg38.WGS3020.4fieldV2.bgl.phased --keep-allele-order

# 从之前填补的vcf中把需要的HLA基因的vcf提取出来
# conda install bioconda::bcftools # 安装软件 bcftools
# pip install cyvcf2 -i https://pypi.tuna.tsinghua.edu.cn/simple # 安装软件 cyvcf2
bcftools index HLA_merged_all.hg38.WGS3020.4fieldV2.bgl.phased.vcf.gz 

bcftools view -i'ID=@WGS3020.HLA.GQ20.miss0.1.norm.hg38.Pgroup_2_4field.noSuffix.HLAmarkers' HLA_merged_all.hg38.WGS3020.4fieldV2.bgl.phased.vcf.gz  -Oz -o HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.vcf.gz

bcftools view -i 'INFO/AR2>=0.3' HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.vcf.gz -Oz -o HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.QC.vcf.gz

#转换成raw
plink --vcf HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.QC.vcf.gz --recodeA --out HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.QC.recode --keep-allele-order



#####提取HLA基因型 
conda activate tapa
cd /home/Single_Cell_database/sceqtl/ASA/imputation_HLA/
python
from cyvcf2 import VCF
# 打开压缩的 VCF 文件
vcf = VCF("HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.QC.vcf.gz")

gene_prefixes = ["HLA_A", "HLA_B", "HLA_C", "HLA_DPA1", "HLA_DPB1", "HLA_DQA1", "HLA_DQB1","HLA_DRB1" ]
variants_by_gene = {gene: [] for gene in gene_prefixes}

for record in vcf:
    vid = record.ID
    if vid is None:
        continue
    for gene in gene_prefixes:
        if vid.startswith(gene):
            variants_by_gene[gene].append(record)
            break

samples = list(vcf.samples)
alleles = {sample: {gene: [None, None] for gene in gene_prefixes} 
           for sample in samples}

def remove_hla_prefix(vid):
    return vid.replace("HLA_", "", 1) 

for gene, varlist in variants_by_gene.items():
    for record in varlist:
        allele_name = remove_hla_prefix(record.ID)
        allele_index = record.ALT.index(record.ALT[0]) + 1  # 确保是正确的 ALT 编码
        for i, sample in enumerate(samples):
            gt = record.genotypes[i]  # [allele1, allele2, phased]
            if gt[0] == allele_index:
                alleles[sample][gene][0] = allele_name
            if gt[1] == allele_index:
                alleles[sample][gene][1] = allele_name


gene_labels = [g.split("_",1)[1] for g in gene_prefixes] 
header = ["Sample"]

for g in gene_labels:
    header.extend([f"{g}_1", f"{g}_2"])
    print("\t".join(header))

with open("scRNA222.hg38.WGS3020.4fieldV2.HLAmarker.tsv", "w") as f:
    f.write("\t".join(header) + "\n")
    for sample in samples:
        row = [sample]
        for gene in gene_prefixes:
            hap1, hap2 = alleles[sample][gene]
            row.append(hap1 if hap1 else "0")
            row.append(hap2 if hap2 else "0")
        f.write("\t".join(row) + "\n")


#git clone https://github.com/WansonChoi/HATK.git
#cd HATK
#conda env create -f HATK_LINUX.yml  
conda activate HATK
cd /home/Single_Cell_database/sceqtl/ASA/imputation_HLA/

awk 'NR==1{next}
{
    printf "%s\t%s\t0\t0\t-9\t0",$1,$1;
    for(i=2;i<=NF;i++) printf "\t%s",$i;
    printf "\n";
}' /public/home/N202302/software/HATK/MyNomenCleaner/scRNA222.hg38.WGS3020.4fieldV2.HLAmarker.tsv \
 > /public/home/N202302/software/HATK/MyNomenCleaner/scRNA222.hg38.WGS3020.4fieldV2.forhatk.HLAmarker.tsv


python -m NomenCleaner --hat /public/home/N202302/software/HATK/IMGT2Seq/data/HLA_ALLELE_TABLE.imgt3600.HIBAG.hat \
    --hped /public/home/N202302/software/HATK/MyNomenCleaner/scRNA222.hg38.WGS3020.4fieldV2.forhatk.HLAmarker.tsv \
    --out /public/home/N202302/software/HATK/MyNomenCleaner/scRNA222.hg38.WGS3020.Pgroup_2_4field.HLAmarker.tsv \
    --2field






###分组
R
library(data.table)
library(tidyverse)
library(ggplot2)
library(ggsci) 
library(dplyr)

#读取评分文件
L858R<-read.table('/public/home/N202302/software/HLA-TAPAS/MyImputation_V2/HLA_L858R.txt',h=T)
L858R$EGFR_score<-ifelse(L858R$MT.Aff_nM<=500 & L858R$Ratio<0.8 & L858R$WT.Aff_nM>500,1,0)

EGFR_scored<-L858R

# 1. 构建查找向量：names = HLA，values = Final_HLA_Score
hla_score_lookup <- setNames(
  EGFR_scored$EGFR_score,
  EGFR_scored$HLA
)
#读取HLA基因型
CHN<-read.table('/home/Single_Cell_database/sceqtl/ASA/imputation_HLA/HLA_merged_all.hg38.WGS3020.Pgroup_2_4field.2field.HLAmarker.tsv',h=T)
CHN<-CHN[,c(1:7)]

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




raw<-fread('HLA_merged_all.hg38.WGS3020.4fieldV2.HLAmarker.bgl.phased.QC.recode.raw',h=T)  
# covar <- fread('/public/home/N202302/chr6/WGS/imputation/combined_6_rpWGS_29053_coded.covar')
names(raw)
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
  )


hla_data1<-merge.data.frame(hla_data,CHN_scored,by='Sample')#合并评分


hla_data1$HLA_I_full_hete<-as.numeric(hla_data1$HLA_I_full_hete)#
hla_data1$HLA_I_full_hete[hla_data1$HLA_I_full_hete==2 & hla_data1$NPP_total>0]<-3 #把杂合 NPP_total>0改成3
table(hla_data1$HLA_I_full_hete)
#1   2  3

hla_data1$HLA_I_full_hete4<-as.numeric(hla_data1$HLA_I_full_hete)#
hla_data1$HLA_I_full_hete4[hla_data1$HLA_I_full_hete4==1 ]<-3 #把杂合改成3
hla_data1$HLA_I_full_hete4[hla_data1$HLA_I_full_hete4==0 & hla_data1$NPP_total>0]<-2 #把纯合 NPP_total>0改成2
hla_data1$HLA_I_full_hete4[hla_data1$HLA_I_full_hete4==3 & hla_data1$NPP_total>0]<-4 #把杂合 NPP_total>0改成4



#把分组信息拿出来写出
hla_data <- hla_data %>% 
    mutate(ID = paste(FID, IID, sep="_")) 
    %>% select(ID,HLA_I_full_hete,HLA_II_full_hete)
write.csv(hla_data,'hla_data1.csv')
###################################################################
conda activate seurat52

cd /home/Single_Cell_database/sceqtl/ASA/imputation_HLA
R
library(data.table)
library(tidyverse)
library(ggplot2)
library(ggsci) 
library(dplyr)
library(Seurat) 
library(ggalluvial)
library(dplyr)
library(ggsci)

lineageorder=c("Myeloid","Mast","TNKcell","Bcell","Epithelial","Stroma","Endothelial")
lineage_color <- c("#DC050C", "#F5BA3E", "#F6C141", "#F7EF5D", "#CAE0AB", "#1965B0", "#882E72")
cellorder21 <- c("MP", "CM", "Mono", "DC", "Neu",
  "Mast",
  "NKT", "CD8T", "CD4T",
  "NaiveB", "Plasma",
  "AT2", "AT1", "Club", "Ciliated", "Basal", 
  "Meso","Fib", "MyoF",
  "VECs", "LECs")
cellorder21_color <- c("#DC050C", "#E33B15", "#E96A1F", "#EF8829", "#F2A233", 
"#F5BA3E", 
"#F6C141", "#F6D047","#F6DF4E", 
"#F7EF5D", "#FFFF99", 
"#CAE0AB", "#A7D295", "#82C480", "#5BB66B", "#43AA4E",
"#0F3D82", "#1965B0", "#A6CEE3", 
"#882E72", "#D6C1DE")

cellorder31 <- c(
  'AM','MoM1','MoM2','CM','MonoC','MonoNC','cDC1','cDC2','mDC','pDC','Neu',
  "Mast",
  "NKT", "CD8T", 'gammadeltaT', "CD4T",'Treg',
  "NaiveB", "Plasma",
  "AT2", "AT1", "Club", "Ciliated", "Basal", 
  "Meso","Fib", "MyoF",
  'AECs','CECs','VECs','LECs')
cellorder31_color<-colorRampPalette(cellorder21_color)(31) #配置自己需要的颜色 



#细胞比例差异
hla_data <- fread('hla_data1.csv')
hla_data = hla_data[,-1]
table(hla_data$HLA_I_full_hete) 
#   0   1 
#  49 173 
table(hla_data$HLA_II_full_hete) 
#   0   1 
# 125  97 

Metadata=fread('/home/Single_Cell_database/sceqtl/scrnaseq/all/scrna_final/Metadata_sceqtl_information.xls')

# subcelltype   cellorder_hla的分类+++++++++++++++++++++++++++++++++
table_cell <- table(Metadata$ID, Metadata$subcelltype)  
head(table_cell)
datp_cell <- prop.table(table_cell, 1)
datp_cell <- as.data.frame.array(datp_cell)
datp_cell$ID =  rownames(datp_cell)
sceqtl_mdata  <- hla_data %>% inner_join(datp_cell) # Joining with `by = join_by(ID)`
sceqtl_mdata = data.frame(sceqtl_mdata)
head(sceqtl_mdata)
#        ID HLA_I_full_hete HLA_II_full_hete          AT1        AT2        Basal
# 1  NX1_N1               1                1 0.0077594568 0.05819593 0.0019398642
# 2 NX2_N18               0                0 0.0037113402 0.13567010 0.0008247423
sceqtl_mdata$ID = paste0("LUNG",1:222)
write.csv(sceqtl_mdata,'subcelltype_HLA_class.csv')

#1. HLA分组细胞比例差异分析+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
cell_cols <- colnames(sceqtl_mdata)[4:ncol(sceqtl_mdata)]
# HLA_I
# t检验#############
t_results <- lapply(cell_cols, function(cell){
  ttest <- t.test(
    sceqtl_mdata[[cell]] ~ sceqtl_mdata$HLA_I_full_hete
  )
  data.frame(
    CellType = cell,
    mean_group1 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete == unique(sceqtl_mdata$HLA_I_full_hete)[1], cell], na.rm = TRUE),
    mean_group2 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete ==
                                   unique(sceqtl_mdata$HLA_I_full_hete)[2], cell], na.rm = TRUE),
    pvalue = ttest$p.value
  )
})

t_results <- do.call(rbind, t_results)
t_results <- t_results[order(factor(t_results$CellType, levels = cellorder21)), ]
t_results
write.csv(t_results,'subcelltype_HLA_I_Tresults.csv')

# wilcox检验#############
unique(sceqtl_mdata$HLA_I_full_hete)[1] # 1

wilcox_results <- lapply(cell_cols, function(cell){
  wtest <- wilcox.test(
    sceqtl_mdata[[cell]] ~ sceqtl_mdata$HLA_I_full_hete
  )
  groups <- unique(sceqtl_mdata$HLA_I_full_hete)
  data.frame(
    CellType = cell,
    mean_group1 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete == groups[1], cell], na.rm = TRUE),
    mean_group2 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete == groups[2], cell], na.rm = TRUE),
    pvalue = wtest$p.value
  )
})

wilcox_results <- do.call(rbind, wilcox_results)
wilcox_results <- wilcox_results[order(factor(wilcox_results$CellType, levels = cellorder21)), ]
wilcox_results
write.csv(wilcox_results,'subcelltype_HLA_I_Wilcox_results.csv')

# HLA-II分组细胞比例
wilcox_results <- lapply(cell_cols, function(cell){
  wtest <- wilcox.test(
    sceqtl_mdata[[cell]] ~ sceqtl_mdata$HLA_II_full_hete
  )
  groups <- unique(sceqtl_mdata$HLA_II_full_hete)
  data.frame(
    CellType = cell,
    mean_group1 = mean(sceqtl_mdata[sceqtl_mdata$HLA_II_full_hete == groups[1], cell], na.rm = TRUE),
    mean_group2 = mean(sceqtl_mdata[sceqtl_mdata$HLA_II_full_hete == groups[2], cell], na.rm = TRUE),
    pvalue = wtest$p.value
  )
})
wilcox_results <- do.call(rbind, wilcox_results)
wilcox_results <- wilcox_results[order(factor(wilcox_results$CellType, levels = cellorder21)), ]
wilcox_results
write.csv(wilcox_results,'subcelltype_HLA_II_Wilcox_results.csv')

# subcelltype1#####################################################################
table_cell <- table(Metadata$ID, Metadata$subcelltype1)
head(table_cell)
datp_cell <- prop.table(table_cell, 1)
datp_cell <- as.data.frame.array(datp_cell)
datp_cell$ID =  rownames(datp_cell)
sceqtl_mdata  <- hla_data %>% inner_join(datp_cell) # Joining with `by = join_by(ID)`
sceqtl_mdata = data.frame(sceqtl_mdata)

sceqtl_mdata$ID = paste0("LUNG",1:222)
write.csv(sceqtl_mdata,'subcelltype1_HLA_class.csv')

# 细胞比例列
cell_cols <- colnames(sceqtl_mdata)[4:ncol(sceqtl_mdata)]
# t检验
t_results <- lapply(cell_cols, function(cell){
  ttest <- t.test(
    sceqtl_mdata[[cell]] ~ sceqtl_mdata$HLA_I_full_hete
  )
  data.frame(
    CellType = cell,
    mean_group1 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete == unique(sceqtl_mdata$HLA_I_full_hete)[1], cell], na.rm = TRUE),
    mean_group2 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete ==
                                   unique(sceqtl_mdata$HLA_I_full_hete)[2], cell], na.rm = TRUE),
    pvalue = ttest$p.value
  )
})

t_results <- do.call(rbind, t_results)
t_results <- t_results[order(factor(t_results$CellType, levels = cellorder31)), ]
write.csv(t_results,'subcelltype1_HLA_I_Tresults.csv')
t_results

# wilcox检验
unique(sceqtl_mdata$HLA_I_full_hete)[1] # 1
wilcox_results <- lapply(cell_cols, function(cell){
  wtest <- wilcox.test(
    sceqtl_mdata[[cell]] ~ sceqtl_mdata$HLA_I_full_hete
  )
  groups <- unique(sceqtl_mdata$HLA_I_full_hete)
  data.frame(
    CellType = cell,
    mean_group1 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete == groups[1], cell], na.rm = TRUE),
    mean_group2 = mean(sceqtl_mdata[sceqtl_mdata$HLA_I_full_hete == groups[2], cell], na.rm = TRUE),
    pvalue = wtest$p.value
  )
})

wilcox_results <- do.call(rbind, wilcox_results)
wilcox_results <- wilcox_results[order(factor(wilcox_results$CellType, levels = cellorder31)), ]
write.csv(wilcox_results,'subcelltype1_HLA_I_Wilcox_results.csv')
wilcox_results

# HLA-II分组细胞比例
wilcox_results <- lapply(cell_cols, function(cell){
  wtest <- wilcox.test(
    sceqtl_mdata[[cell]] ~ sceqtl_mdata$HLA_II_full_hete
  )
  groups <- unique(sceqtl_mdata$HLA_II_full_hete)
  data.frame(
    CellType = cell,
    mean_group1 = mean(sceqtl_mdata[sceqtl_mdata$HLA_II_full_hete == groups[1], cell], na.rm = TRUE),
    mean_group2 = mean(sceqtl_mdata[sceqtl_mdata$HLA_II_full_hete == groups[2], cell], na.rm = TRUE),
    pvalue = wtest$p.value
  )
})
wilcox_results <- do.call(rbind, wilcox_results)
wilcox_results <- wilcox_results[order(factor(wilcox_results$CellType, levels = cellorder31)), ]
write.csv(wilcox_results,'subcelltype1_HLA_II_Wilcox_results.csv')
wilcox_results

#2. HLA-I分组细胞比例图
Metadata=fread('/home/Single_Cell_database/sceqtl/scrnaseq/all/scrna_final/Metadata_sceqtl_information.xls')
Metadata = left_join(Metadata, hla_data)
table(Metadata$subcelltype1)

# subcelltype ++++++++++++++++++++++++++++++++++++++++++++++ cellorder22_hla 分类+++++++++++++++++++++++
test<- data.frame(table(Metadata$subcelltype,Metadata$HLA_I_full_hete))
test_prop <- test %>% group_by(Var2) %>% # 按分组（Var2）计算
  mutate(Prop = Freq / sum(Freq)) %>% # 得到组内比例 (0-1)
  ungroup()
test_prop$Var1 <- factor(test_prop$Var1, levels = cellorder21) 
test_prop$Var2 <- factor(test_prop$Var2, levels = c(0, 1),label = c("Hom",'Het'))

pdf("subcelltype_per_percent_of_groupI.pdf", width = 8, height = 5) # 横向图，建议宽大于高
ggplot(test_prop, aes(x = Var2, y = Prop, stratum = Var1, alluvium = Var1, fill = Var1)) +
  # 2. 这里的 width = 0.4 是“适中”的宽度
  geom_alluvium(width = 0.4, alpha = 0.4, knot.pos = 0.5) + 
  geom_stratum(width = 0.4, color = "white", size = 0.3) +
  # 3. 横向翻转
  coord_flip() +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  scale_fill_manual(values = cellorder22_hla) + 
  labs(x = "", y = "Cell Type Proportion") +
  theme_classic() +
  theme(
    axis.line.y = element_blank(), # 纵向线去掉，更干净
    axis.ticks.y = element_blank(),
    axis.text = element_text(color = "black", size = 14, face = "bold"),
    legend.position = "right" # 横图建议图例放右边
  )
dev.off()

test<- data.frame(table(Metadata$subcelltype,Metadata$HLA_II_full_hete))
test_prop <- test %>% group_by(Var2) %>% # 按分组（Var2）计算
  mutate(Prop = Freq / sum(Freq)) %>% # 得到组内比例 (0-1)
  ungroup()
test_prop$Var1 <- factor(test_prop$Var1, levels = cellorder21) 
test_prop$Var2 <- factor(test_prop$Var2, levels = c(0, 1),label = c("Hom",'Het'))

# 2. 绘图
pdf("subcelltype_per_percent_of_groupII.pdf", width = 8, height = 5)
ggplot(test_prop, aes(x = Var2, y = Prop, stratum = Var1, alluvium = Var1, fill = Var1)) +
  # 2. 这里的 width = 0.4 是“适中”的宽度
  geom_alluvium(width = 0.4, alpha = 0.4, knot.pos = 0.5) + 
  geom_stratum(width = 0.4, color = "white", size = 0.3) +
  # 3. 横向翻转
  coord_flip() +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
  scale_fill_manual(values = cellorder22_hla) + 
  labs(x = "", y = "Cell Type Proportion") +
  theme_classic() +
  theme(
    axis.line.y = element_blank(), # 纵向线去掉，更干净
    axis.ticks.y = element_blank(),
    axis.text = element_text(color = "black", size = 14, face = "bold"),
    legend.position = "right" # 横图建议图例放右边
  )
dev.off()




#3. HLA_I II基因表达UMAP图
conda activate seurat52
R
library(patchwork)
library(scCustomize)
library(ggplot2)
library(RColorBrewer)
source('/data/Single_Cell_database/tools/piepline/cell_anno.R')
sceqtl=qread('/home/Single_Cell_database/sceqtl/scrnaseq/all/scrna_final/plot/sceqtl_562255_anno.qs') #读取
sceqtl
sceqtl@meta.data[sceqtl@meta.data$subcelltype1 %in% "Bcell","subcelltype1"]='NaiveB' 
data.frame(table(sceqtl$subcelltype1))$Var1
setdiff(data.frame(table(sceqtl$subcelltype1))$Var1,cellorder31)

hla_data <- fread('hla_data1.csv')
hla_data=hla_data[,-1]
names(hla_data) = c('ID','HLA_I_class','HLA_II_class')
sceqtl@meta.data$HLA_I_class <- hla_data[sceqtl@meta.data,on = "ID",HLA_I_class]
sceqtl@meta.data$HLA_II_class <- hla_data[sceqtl@meta.data,on = "ID",HLA_II_class]

sceqtl@meta.data$HLA_I_class <- factor(sceqtl@meta.data$HLA_I_class, levels = c(0, 1),label = c("Hom",'Het'))
sceqtl@meta.data$HLA_II_class <- factor(sceqtl@meta.data$HLA_II_class, levels = c(0, 1),label = c("Hom",'Het'))

hla_colors <- list(
  # HLA-I (cool)
  "HLA-A"   = c("lightgray", "#1B9E77"),  # teal
  "HLA-B"   = c("lightgray", "#7570B3"),  # purple-blue
  "HLA-C"   = c("lightgray", "#1F78B4"),  # blue

  # HLA-II (warm)
  "HLA-DQA1" = c("lightgray", "#E6AB02"), # gold
  "HLA-DQB1" = c("lightgray", "#E6550D"), # orange
  "HLA-DPA1" = c("lightgray", "#CB181D"), # red
  "HLA-DPB1" = c("lightgray", "#FB6A4A"), # light red
  "HLA-DRB1" = c("lightgray", "#A50F15")  # dark red
)
plots <- lapply(names(hla_colors), function(gene) {
  Plot_Density_Custom(
    seurat_object = sceqtl,
    features = gene,
    custom_palette = hla_colors[[gene]]
  ) +
    NoLegend() +
    NoAxes() +
    ggtitle(gene)
})

names(plots) <- names(hla_colors)

pdf(file = "HLA_expressionDensity.pdf",width = 12,height = 5,useDingbats = FALSE)
wrap_plots(plots[c("HLA-A", "HLA-B", "HLA-C")],nrow = 1)
dev.off()

pdf(file = "HLA_expressionDensityII.pdf",width = 20,height = 5,useDingbats = FALSE)
wrap_plots(plots[c("HLA-DQA1","HLA-DQB1","HLA-DPA1","HLA-DPB1","HLA-DRB1")],nrow = 1)
Plot_Density_Custom(seurat_object = sceqtl, features = "HLA-A", custom_palette = c("lightgray", "red")) + NoAxes()
dev.off()


#subcelltype1 循环差异表达++++++++++++++++++++++++++++++++++++cellorder22_hla 分类++++++
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

celltypes <- cellorder31
Idents(sceqtl) <- 'subcelltype1'

deg_list <- list()
# 循环做差异分析 HLA-I
for (ct in celltypes) {
  cells <- subset(sceqtl, idents = ct)
  Idents(cells) <- cells$HLA_I_class
  # DEG
  deg <- FindMarkers(cells, ident.1 = "Het", ident.2 = "Hom",group.by='HLA_I_class', logfc.threshold = 0, min.pct = 0.1)
  deg$celltype <- ct
  deg$gene <- rownames(deg)
  deg_list[[ct]] <- deg
}
# 合并结果
deg_all <- bind_rows(deg_list)
write.table(deg_all, file="subcelltype1_HLA_I_DEGs.xls",sep="\t",quote=F,col.names=T,row.names=T) #cellorder22_hla 分类++++++

deg_list <- list()
# 循环做差异分析 HLA-I
for (ct in celltypes) {
  cells <- subset(sceqtl, idents = ct)
  Idents(cells) <- cells$HLA_II_class
  # DEG
  deg <- FindMarkers(cells, ident.1 = "Het", ident.2 = "Hom",group.by='HLA_II_class', logfc.threshold = 0, min.pct = 0.1)
  deg$celltype <- ct
  deg$gene <- rownames(deg)
  deg_list[[ct]] <- deg
}
# 合并结果
deg_all <- bind_rows(deg_list)
write.table(deg_all, file="subcelltype1_HLA_II_DEGs.xls",sep="\t",quote=F,col.names=T,row.names=T)




#5. 巨噬细胞M2极化
M1_features <- list(toupper(c(
  "CCL5", "CCR7", "CD40", "CD86", 
  "CXCL9", "CXCL10", "CXCL11", 
  "IDO1", "IL1A", "IL1B", "IL6", 
  "IRF1", "IRF5", "KYNU"
)))

M2_features <- list(toupper(c(
  "CCL4", "CCL13", "CCL18", "CCL20", "CCL22", 
  "CD276", "CLEC7A", 
  "CTSA", "CTSB", "CTSC", "CTSD", 
  "FN1", "IL4R", "IRF4", "LYVE1", 
  "MMP9", "MMP14", "MMP19", "MSR1", 
  "TGFB1", "TGFB2", "TGFB3", 
  "TNFSF8", "TNFSF12", 
  "VEGFA", "VEGFB", "VEGFC"
)))

# sceqtl1 只看单核来源巨噬细胞M1M2结果##################################################
sceqtl1 <- AddModuleScore(sceqtl1,features = M2_features,ctrl = 100,name = "M2_features")
sceqtl1 <- AddModuleScore(sceqtl1,features = M1_features,ctrl = 100,name = "M1_features")
expr_df <- FetchData(sceqtl1, vars = c('ID',"M1_features1","M2_features1", "HLA_I_class",'HLA_II_class'))
expr_df = expr_df %>% select(M1_features1,M2_features1,HLA_I_class,HLA_II_class)

low_high_df <- expr_df[expr_df$HLA_I_class %in% c("Hom", "Het"), ]
t.test(M2_features1 ~ HLA_I_class, data = low_high_df) 


low_high_df <- expr_df[expr_df$HLA_II_class %in% c("Hom", "Het"), ]
t.test(M2_features1 ~ HLA_II_class, data = low_high_df) 


low_high_df <- expr_df[expr_df$HLA_I_class %in% c("Hom", "Het"), ]
t.test(M1_features1 ~ HLA_I_class, data = low_high_df) 


low_high_df <- expr_df[expr_df$HLA_II_class %in% c("Hom", "Het"), ]
t.test(M1_features1 ~ HLA_II_class, data = low_high_df) 


# 画图
pdf("MoM_markers_violin_M2.pdf", height = 6, width = 5)
ggplot(expr_df, aes(x = HLA_I_class, y = M2_features1, fill = HLA_I_class)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.6) +       # 小提琴图
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9) +    # 叠加箱线图
  scale_fill_npg() +                                              # NPG配色
  theme_classic(base_size = 14) +
  labs(title = "M2 Marker Expression", x = "HLA-I Class", y = "Expression") +
  theme(legend.position = "none")
ggplot(expr_df, aes(x = HLA_II_class, y = M2_features1, fill = HLA_II_class)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.6) +       # 小提琴图
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9) +    # 叠加箱线图
  scale_fill_npg() +                                              # NPG配色
  theme_classic(base_size = 14) +
  labs(title = "M2 Marker Expression", x = "HLA-II Class", y = "Expression") +
  theme(legend.position = "none")
dev.off()

pdf("MoM_markers_violin_M1.pdf", height = 6, width = 5)
ggplot(expr_df, aes(x = HLA_I_class, y = M1_features1, fill = HLA_I_class)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.6) +       # 小提琴图
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9) +    # 叠加箱线图
  scale_fill_npg() +                                              # NPG配色
  theme_classic(base_size = 14) +
  labs(title = "M1 Marker Expression", x = "HLA-I Class", y = "Expression") +
  theme(legend.position = "none")
ggplot(expr_df, aes(x = HLA_II_class, y = M1_features1, fill = HLA_II_class)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.6) +       # 小提琴图
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9) +    # 叠加箱线图
  scale_fill_npg() +                                              # NPG配色
  theme_classic(base_size = 14) +
  labs(title = "M2 Marker Expression", x = "HLA-II Class", y = "Expression") +
  theme(legend.position = "none")
dev.off()

colors <- c(
  up   = "#E68468",
  down = "#BDDAE4"
)
plot_volcano <- function(dat, target_celltype, target_genes = NULL, top_n = 10) {
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  # --- 数据准备 ---
  df <- dat %>% 
    filter(celltype == target_celltype) %>%
    mutate(
      p_val_adj = ifelse(
        p_val_adj == 0,
        min(p_val_adj[p_val_adj > 0]) * 0.1,
        p_val_adj
      )
    )
  # 颜色分类
  df$color_cat <- case_when(
    df$sig == "Up in Het" ~ "up",
    df$sig == "Down in Het" ~ "down",
    TRUE ~ "normal"
  )
  data_bg  <- df %>% filter(color_cat == "normal")
  data_sig <- df %>% filter(color_cat != "normal")
  # =========================

  # =========================
  if (!is.null(target_genes)) {
    # 只保留数据中存在的基因（避免 warning）
    data_label <- df %>%
      filter(gene %in% target_genes)
  } else {
    # 默认：选最显著基因
    data_label <- data_sig %>%
      arrange(desc(avg_log2FC)) %>%
      slice_head(n = top_n)
  }
  # --- 绘图 ---
  p <- ggplot(df, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
    
    geom_point(
      data = data_bg,
      shape = 21,
      fill = "#474747",
      color = "white",
      alpha = 0.5,
      size = 1.4,
      stroke = 0.1
    ) +
    geom_point(
      data = data_sig,
      aes(fill = color_cat),
      shape = 21,
      color = "white",
      size = 4,
      stroke = 0.1
    ) +
    scale_fill_manual(
      values = colors,
      labels = c(up = "Up-regulated", down = "Down-regulated")
    ) +
    
    geom_text_repel(
      data = data_label,
      aes(label = gene),
      size = 5,
      force_pull = 0,
      point.padding = 0.2,
      box.padding = 0.8,
      segment.color = "grey30",
      segment.size = 0.4,
      max.overlaps = Inf,
      seed = 123
    ) +
    
    geom_hline(
      yintercept = -log10(0.05),
      color = "#474747",
      linetype = "dashed",
      linewidth = 0.5
    ) +
    
    geom_vline(
      xintercept = c(-0.3, 0.3),
      color = "#474747",
      linetype = "dashed",
      linewidth = 0.5
    ) +
    
    scale_x_continuous(limits = c(-1.5, 1.5)) +
    
    labs(
      title = paste("Cell Type:", target_celltype),
      x = expression(log[2](Fold~Change)),
      y = expression(-log[10](adj.P.value))
    ) +
    
    theme_classic() +
    theme(
      legend.position = "right",
      legend.title = element_blank(),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    ) +
    NoLegend()
  
  return(p)
}









####多组火山图
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggrepel)
deg_all<-read.csv('EGFRvsHet.csv')
#deg_all <- subset(deg_all,deg_all$celltype %in% c("CD4T", "CD8T", "NaiveB", "Plasma", "NKT",    "Mono", "MP","CM", "DC", "Neu", "Mast"))
deg_all <- deg_all %>%
  mutate(sig = case_when(
    p_val_adj <= 0.05 & avg_log2FC > 0.3 ~ "Up in Het",
    p_val_adj <= 0.05 & avg_log2FC < -0.3 ~ "Down in Het",
    TRUE ~ "NS"
  ))
deg_all<-subset(deg_all,abs(deg_all$avg_log2FC) <=2.5)

celltypes <- as.character(unique(deg_all$celltype))
# 获取每组Top10差异基因
top10_all<-subset(deg_all,deg_all$sig =='Up in Het')
chemokines = c("CXCL1", "CXCL2", "CXCL3", "CXCL5", "CXCL8", "CXCL9", "CXCL10", "CXCL13", "CXCL16",
               "CCL2", "CCL3", "CCL3L1", "CCL4", "CCL4L1", "CCL4L2", "CCL18", "CCL20", "CX3CR1")
interleukins_and_receptors = c("IL1A", "IL1B", "IL1RAP", "IL4R", "IL6R", "IL6ST", "IL10", "IL10RA", "IL15RA", 
                               "IL16", "IL17RA", "IL18R1", "IL27RA", "IL4I1")
immune_activation_genes = c("TNF", "TNFSF10", "TNFSF13", "TNFSF13B", "TNFAIP2", "TNFAIP3", "TNFAIP6", "TNFAIP8",
                            "IFNG", "IFNGR1", "IFNGR2", "IFNAR1", "IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM2", "IFITM3",
                            "GBP1", "GBP2", "GBP4", "GBP5", "ISG15", "ISG20", "IFI6", "IFI27", "IFI35", "IFI44L", "IFIH1",
                            "NLRP3", "IRF1", "IRF2", "IRF7", "NFKBIA", "NFKB2", "CD83", "CD81", "CD69", "ICAM1")
top10_all<-subset(top10_all,top10_all$gene %in% c(chemokines,interleukins_and_receptors,immune_activation_genes))

# 标记Top10基因
deg_all$size <- case_when(
  !(deg_all$gene %in% top10_all$gene) ~ 1,
  deg_all$gene %in% top10_all$gene ~ 2
)

# 提取非Top10基因
dt <- filter(deg_all, size == 1)
dt <- dt[dt$avg_log2FC > 0.25 | dt$avg_log2FC < -0.25 , ]

# 获取每组最大最小logFC
celltype_avg_log2FC_max <- sapply(celltypes, function(x) {
  max(deg_all$avg_log2FC[deg_all$celltype == x])
})
celltype_avg_log2FC_min <- sapply(celltypes, function(x) {
  min(deg_all$avg_log2FC[deg_all$celltype == x])
})
dfbar <- data.frame(x = factor(celltypes, levels = celltypes),y = celltype_avg_log2FC_max)
dfbar1 <- data.frame(x = factor(celltypes, levels = celltypes),y = celltype_avg_log2FC_min)

# 获取颜色
manual_cols <- c(rep('#E18727', 6), rep('#20854E', 5),rep('gray60', 10)) 

# 构建色块数据时，直接把颜色存进 data.frame
dfcol <- data.frame(
  x = factor(celltypes, levels = celltypes),
  y = 0,
  tile_fill = manual_cols # 这一列专门给 geom_tile 用
)
# 绘图

ggplot() + geom_col(data = dfbar, aes(x = x, y = y), fill = "#dcdcdc", alpha = 0.6) +
  geom_col(data = dfbar1, aes(x = x, y = y), fill = "#dcdcdc", alpha = 0.6) +
  geom_jitter(data = dt, aes(x = celltype, y = avg_log2FC, color = sig),size = 1, width = 0.4) +
  geom_jitter(data = top10_all, aes(x = celltype, y = avg_log2FC, color = sig),size = 1.5, width = 0.4) +
  geom_text_repel(
    data = top10_all,
    aes(x = celltype, y = avg_log2FC, label = gene), # 去掉 color 映射，强制统一颜色
    color = "black",
    fontface = "italic", # 基因名强制斜体
    size = 3.5,
    box.padding = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf,
    segment.color = "grey50",
    segment.size = 0.4,
    seed = 1
  ) +
  geom_tile(data = dfcol, aes(x = x, y = y), height = 0.4, color = dfcol$tile_fill, fill = dfcol$tile_fill, alpha = 0.6, show.legend = FALSE) +
  scale_color_manual(values = c(
    "Up in Het" = "#AD002A",     # 经典暗红
    "Down in Het" = "#00468B",   # 经典学术蓝
    "NS" = "gray85"              
  )) + labs(x = NULL, y = "log2FC") +
  geom_text(data = dfcol, aes(x = x, y = y, label = x), size = 4, color = "white") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans"), # 统一无衬线字体
    axis.title = element_text(size = 14, color = "black", face = "bold"),
    axis.line.y = element_line(color = "black", linewidth = 1),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 12, color = "black"),
    panel.grid = element_blank(),
    legend.position = "none"
  )



####中性粒细胞比例， 计算细胞比例
celltype<-read.csv('~/Documents/Reference/测序相关/HLA/manuscript/Fig.4/222/v2/31_HLA_class4.csv')

cell_cols <- names(celltype)[6:36]

# 分组
g0 <- celltype[celltype$HLA_I_full_hete4_2 == 0, ]
g1 <- celltype[celltype$HLA_I_full_hete4_2 == 4, ]

# 逐个细胞类型计算
result <- do.call(rbind, lapply(cell_cols, function(x) {
  
  a <- g0[[x]]
  b <- g1[[x]]
  
  data.frame(
    Cell_type = x,
    
    # 两组样本量
    N_group0 = sum(!is.na(a)),
    N_group1 = sum(!is.na(b)),
    
    # 均值
    Mean_group0 = mean(a, na.rm = TRUE),
    Mean_group1 = mean(b, na.rm = TRUE),
    
    # 中位数
    Median_group0 = median(a, na.rm = TRUE),
    Median_group1 = median(b, na.rm = TRUE),
    
    # 均值差：正值表示组1更高，负值表示组0更高
    Mean_diff = mean(b, na.rm = TRUE) -
      mean(a, na.rm = TRUE),
    
    # t检验
    P_t_test = t.test(a, b)$p.value,
    
    # Wilcoxon秩和检验
    P_wilcox = wilcox.test(a, b)$p.value
  )
}))

# P值保留科学计数法精度
result$P_t_test <- sapply(result$P_t_test, function(x) {
  format.pval(x, digits = 4, eps = 1e-300)
})

result$P_wilcox <- sapply(result$P_wilcox, function(x) {
  format.pval(x, digits = 4, eps = 1e-300)
})

# 查看结果
print(result, row.names = FALSE)



covar<-read.csv('~/Documents/Reference/测序相关/HLA/manuscript/Fig.4/222/v2/cell_anno_HLA_class_num.csv')
covar<-covar[,c(2,5,6,7)]
celltype<-merge.data.frame(covar,celltype,by='ID')

fit <- lm(
  Neu ~ HLA_I_full_hete4 + age + sex + smoke,
  data = celltype
)

# 提取 HLA 分组的回归结果
s <- summary(fit)$coefficients
ci <- confint(fit)
result_Neu <- data.frame(
  Comparison = rownames(s)[2:4],
  Beta = s[2:4, 1],
  CI_lower = ci[2:4, 1],
  CI_upper = ci[2:4, 2],
  P_value = s[2:4, 4]
)

print(result_Neu)


#画箱型图
library(ggplot2)
library(ggpubr)
celltype<-read.csv('~/Documents/Reference/测序相关/HLA/manuscript/Fig.4/222/v2/31_HLA_class4.csv')
celltype$HLA_I_full_hete4_2 <- celltype$HLA_I_full_hete4
celltype$HLA_I_full_hete4_2[celltype$HLA_I_full_hete4_2 ==2] <-4
celltype$HLA_I_full_hete4_2[celltype$HLA_I_full_hete4_2 ==3] <-0

# 设置分组顺序
celltype$HLA_I_full_hete4 <- factor(
  celltype$HLA_I_full_hete4,
  levels = c(0,2,3, 4)
)

# 绘制箱线图
p <- ggplot(celltype, aes(
  x = HLA_I_full_hete4,
  y = Neu,
  fill = HLA_I_full_hete4
)) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.7,linewidth = 0.1
  ) +
  geom_jitter(
    width = 0.15,
    size = 3,
    alpha = 0.6,stroke = 0.2,shape = 21
  ) +
  labs(
    x = "HLA-I full heterozygosity",
    y = "Neu cell proportion"
  ) +
  scale_fill_manual(
    values = c("0" = "#619CFF",
               "2" = "#F5A623",
               "3" = "#35A853",
               "4" = "#2fd")
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 13),
    axis.text = element_text(color = "black")
  )+ stat_compare_means(
    comparisons = list(
      c("0", "2"),
      c("4", "3"),
      c('0' , '4')
    ),
    method = "wilcox.test",
    label = "p.format"
  )

print(p)


##M1/M2箱型图

#画箱型图
library(ggplot2)
library(ggpubr)
celltype<-subset(celltype,celltype$HLA_I_full_hete4 %in%c(3,4))

# 设置分组顺序
celltype$HLA_I_full_hete4 <- factor(
  celltype$HLA_I_full_hete4,
  levels = c(0,2,3, 4)
)

# 绘制箱线图
p <- ggplot(celltype, aes(
  x = HLA_I_full_hete4,
  y = MoM1,
  fill = HLA_I_full_hete4
)) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.7,linewidth = 0.1
  ) +
  geom_jitter(
    width = 0.15,
    size = 3,
    alpha = 0.6,stroke = 0.2,shape = 21
  ) +
  labs(
    x = "HLA-I full heterozygosity",
    y = "M1 cell proportion"
  ) +
  scale_fill_manual(
    values = c("0" = "#619CFF",
               "2" = "#F5A623",
               "3" = "#35A853",
               "4" = "#2fd")
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 13),
    axis.text = element_text(color = "black")
  )+ stat_compare_means(
    comparisons = list(
      c("3", "4")
    ),
    method = "t.test",
    label = "p.format"
  )

 
print(p)
t.test(
     MoM1 ~ HLA_I_full_hete4,
     data = celltype
 )


##镜像火山图
Hom<-read.csv('~/Documents/Reference/测序相关/HLA/manuscript/Fig.4/222/v2/HLA_I_hom_EGFRvshom.csv')
Het<-read.csv('~/Documents/Reference/测序相关/HLA/manuscript/Fig.4/222/v2/EGFRvsHet.csv')

Hom<-subset(Hom,Hom$celltype=='Neu')
Het<-subset(Het,Het$celltype=='Neu')

Hom<-subset(Hom,Hom$p_val<=0.05 & Hom$avg_log2FC>0)
Het<-subset(Het,Het$p_val<=0.05 & Het$avg_log2FC>0)



merge<-subset(Hom,Hom$gene %in% Het$gene)
merge<-subset(merge,merge$avg_log2FC>=1.5)

library(ggplot2)
library(ggrepel)
library(scales)
library(grid)

fc_cutoff <- 1
padj_cutoff <- 0.05
x_limit <- 8.5
y_limit <- 25

prepare_data <- function(dat, name, direction) {
  dat <- as.data.frame(dat)
  dat$avg_log2FC <- as.numeric(dat$avg_log2FC)
  dat$p_val <- as.numeric(dat$p_val)
  
  pval <- dat$p_val
  pval[!is.finite(pval) | pval <= 0] <- .Machine$double.xmin
  
  dat$logP <- -log10(pval)
  dat$plot_x <- pmax(-8.2, pmin(dat$avg_log2FC, 8.2))
  dat$plot_y <- direction * pmin(dat$logP, y_limit - 1)
  dat$point_size_value <- pmin(dat$logP, 30)
  
  dat$group <- ifelse(
    dat$p_val < padj_cutoff & dat$avg_log2FC >= fc_cutoff,
    "Up",
    ifelse(
      dat$p_val < padj_cutoff & dat$avg_log2FC <= -fc_cutoff,
      "Down", "NS"
    )
  )
  
  dat$comparison <- name
  dat
}

d1 <- prepare_data(Hom, "Hom", 1)
d2 <- prepare_data(Het, "Het", -1)
plot_df <- rbind(d1, d2)

gene_list<- c(
  "ISG15", "MX1", "RSAD2", "IFI44", "IFIT3","IFI6","IFIT2",
  "GBP1", "DDX58", "FCGR1A","FCGR1B", "CCL3", "CD74", "IFIT1","SAMD9L", "EPSTI1",
  "HLA-DPA1","HLA-DQB1"
)


label_df <- rbind(
  d1[d1$gene %in% gene_list, , drop = FALSE],
  d2[d2$gene %in% gene_list, , drop = FALSE]
)
# 背景色带
br <- seq(-x_limit, x_limit, length.out = 11)

top_bands <- data.frame(
  xmin = head(br, -1), xmax = tail(br, -1),
  ymin = 1, ymax = y_limit,
  fill = c(
    "#B596C6", "#D7A0CB", "#E7B3CB", "#F0CED3", "#F4E4E5",
    "#F2F0F2", "#E7E8F0", "#D5E3EC", "#B5CFDD", "#94BCD0"
  )
)

bottom_bands <- data.frame(
  xmin = head(br, -1), xmax = tail(br, -1),
  ymin = -y_limit, ymax = -1,
  fill = c(
    "#55B6AF", "#78CABB", "#A8D9A4", "#D0E69E", "#EBEDB8",
    "#E5E8E7", "#CFE3E8", "#E7D2C4", "#DE9B7E", "#C95D5B"
  )
)

bands <- rbind(top_bands, bottom_bands)

p <- ggplot() +
  geom_rect(
    data = bands,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
    alpha = 0.75, inherit.aes = FALSE
  ) +
  scale_fill_identity() +
  
  geom_hline(yintercept = 0, linewidth = 1.4, colour = "white") +
  geom_vline(
    xintercept = 0, linetype = "longdash",
    linewidth = 0.7, colour = "#777777"
  ) +
  
  geom_point(
    data = plot_df,
    aes(x = plot_x, y = plot_y, colour = avg_log2FC, size = point_size_value),
    alpha = 0.85
  ) +
  scale_colour_gradientn(
    name = "log2FC",
    colours = c("#2C7FB8", "#7FCDBB", "#FFFFBF", "#F46D43", "#B2182B"),
    values = scales::rescale(c(-3, -1, 0, 1, 3)),
    limits = c(-3, 3),
    oob = scales::squish
  ) +
  scale_size_continuous(
    name = expression(-log[10] * "(P value)"),
    range = c(0.7, 3.5),
    limits = c(0, 30)
  ) +
  
  geom_point(
    data = label_df,
    aes(x = plot_x, y = plot_y),
    shape = 21, fill = NA, colour = "white",
    size = 3.2, stroke = 0.6,
    inherit.aes = FALSE
  ) +
  
  geom_text_repel(
    data = label_df,
    aes(x = plot_x, y = plot_y, label = gene),
    colour = "black",
    size = 3.2,fontface = "italic",
    box.padding = 0.4,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.size = 0.4,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  
  annotate(
    "text", x = 7.9, y = y_limit * 0.75,
    label = "Hom", fontface = "bold", size = 5
  ) +
  annotate(
    "text", x = 7.9, y = -y_limit * 0.75,
    label = "Het", fontface = "bold", size = 5
  ) +
  
  scale_x_continuous(
    name = "log2 Fold Change",
    breaks = c(-6, -3, 0, 3, 6),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    name = expression(-log[10] * "(P value)"),
    breaks = c(-20, -10, 0, 10, 20),
    labels = c("20", "10", "0", "10", "20"),
    expand = expansion(mult = 0)
  ) +
  
  coord_cartesian(
    xlim = c(-x_limit, x_limit),
    ylim = c(-y_limit, y_limit),
    clip = "off"
  ) +
  theme_classic(base_size = 15) +
  theme(
    axis.line = element_blank(),
    axis.line.y.left = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    plot.margin = margin(12, 18, 12, 18),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.background = element_rect(fill = "white", colour = NA)
  )


print(p)
