
###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
source activate r4

library(dplyr)
library(stringr)
library(readr)
setwd('/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/')

work_dir <- "/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/results_A750" 
extract_first_row <- function(file_path) {
  # 1. 读取整个文件为文本行
  lines <- readLines(file_path, warn = FALSE)
  # 2. 寻找表头位置
  header_idx <- grep("Pos\\s+MHC\\s+Peptide", lines)
  
  if (length(header_idx) == 0) {
    warning(paste("文件跳过（未找到表头）:", basename(file_path)))
    return(NULL)
  }
  target_line_idx <- header_idx[1] + 2
  if (target_line_idx > length(lines)) {
    return(NULL)
  }
  target_line <- lines[target_line_idx]
  parts <- str_split(str_trim(target_line), "\\s+")[[1]]
  if (length(parts) < 16) {
    return(NULL)
  }
  # 构建单行数据框
  df_row <- data.frame(
    FileName = basename(file_path),      # 记录来源文件名
    MHC      = parts[2],                 # MHC基因型
    Peptide  = parts[3],                 # Peptide
    Pct_Rank = parts[13],    # %Rank
    Score_BA = parts[14],    # Score_BA
    Pct_Rank_BA = parts[15], # %Rank_BA
    Aff_nM   = parts[16],    # Aff(nM)
    stringsAsFactors = FALSE
  )
  return(df_row)
}
# ================= 执行批量处理 =================
# 1. 获取所有txt文件
files <- list.files(work_dir, pattern = "\\.txt$", full.names = TRUE)
print(paste("共找到", length(files), "个文件，开始处理..."))

# 2. 循环读取并合并
# 使用 lapply 遍历文件，然后用 bind_rows 合并
result_table <- bind_rows(lapply(files, extract_first_row))
# 4. 保存为 CSV
write.table(result_table, "HLA_A750_part1.txt",quote=F, row.names = FALSE,sep='\t')

warnings() 
#47 geno with no results; find seq manually

###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

for a in A*02:53 A*02:88 A*02:972 A*03:347 A*11:325 A*24:370 \
         A*24:458 A*24:481 A*24:515 A*26:207 A*30:150 A*30:186 \
         A*68:249 B*07:359 B*08:272 B*13:131 B*15:521 B*15:556 \
         B*35:432 B*39:116 B*40:420 B*40:429 B*40:449 B*40:458 \
         B*44:459 B*46:87 B*51:280 B*51:291 B*51:317 B*51:98 \
         B*54:40 B*56:67 C*01:177 C*01:197 C*03:512 C*03:530 \
         C*03:535 C*03:559 C*04:360 C*04:367 C*04:370 C*04:371 \
         C*04:416 C*07:451 C*07:891 C*08:209 C*14:128
do
  tag=$(echo "$a" | sed 's/\*//')
  ../netMHCpan -p p.A750 -s -l 8,9,10,11 -inptype 1 -BA -mode 0 \
    -hlaseq HLA_seq/HLA-$tag.txt \
    > results2_A750/HLA-$tag.txt
done



source activate r4
library(dplyr)
library(stringr)
library(readr)
setwd('/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/')
# ================= 设置部分 =================

work_dir <- "/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/results2_A750" 
# ================= 处理函数 =================
extract_first_row <- function(file_path) {
  # 1. 读取整个文件为文本行
  lines <- readLines(file_path, warn = FALSE)
  # 2. 寻找表头位置
  # 逻辑：找到包含 "Pos" 和 "MHC" 和 "Peptide" 的那一行
  header_idx <- grep("Pos\\s+MHC\\s+Peptide", lines)
  
  if (length(header_idx) == 0) {
    warning(paste("文件跳过（未找到表头）:", basename(file_path)))
    return(NULL)
  }

  target_line_idx <- header_idx[1] + 2
  # 检查行是否存在
  if (target_line_idx > length(lines)) {
    return(NULL)
  }
  target_line <- lines[target_line_idx]

  parts <- str_split(str_trim(target_line), "\\s+")[[1]]

  if (length(parts) < 16) {
    return(NULL)
  }
  # 构建单行数据框
  df_row <- data.frame(
    FileName = basename(file_path),      # 记录来源文件名
    MHC      = parts[2],                 # MHC基因型
    Peptide  = parts[3],                 # Peptide
    Pct_Rank = parts[13],    # %Rank
    Score_BA = parts[14],    # Score_BA
    Pct_Rank_BA = parts[15], # %Rank_BA
    Aff_nM   = parts[16],    # Aff(nM)
    stringsAsFactors = FALSE
  )
  return(df_row)
}
# ================= 执行批量处理 =================
# 1. 获取所有txt文件
files <- list.files(work_dir, pattern = "\\.txt$", full.names = TRUE)
print(paste("共找到", length(files), "个文件，开始处理..."))

# 2. 循环读取并合并
# 使用 lapply 遍历文件，然后用 bind_rows 合并
result_table <- bind_rows(lapply(files, extract_first_row))
# 4. 保存为 CSV
write.table(result_table, "HLA_A750_part2.txt",quote=F, row.names = FALSE,sep='\t')




