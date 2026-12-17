

#../netMHCpan -p p.L858R -s -l 8,9,10,11 -inptype 1 -BA -mode 0 -a HLA-A02:01 > A*02:01.txt
###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
source activate r4

library(dplyr)
library(stringr)
library(readr)
setwd('/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/')
work_dir <- "/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/results" 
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
  # 4. 分割数据并提取
  # 使用空白字符分割字符串，并去除空字符串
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
files <- list.files(work_dir, pattern = "\\.txt$", full.names = TRUE)
print(paste("共找到", length(files), "个文件，开始处理..."))

# 2. 循环读取并合并

result_table <- bind_rows(lapply(files, extract_first_row))
# 4. 保存为 CSV
#合并wt序列
peptide<-read.table('p.L858',h=T)
result_table<-merge.data.frame(result_table,peptide,by.x='Peptide',by.y='L858R',all.x=T)
write.table(result_table, "HLA_L858R_part1.txt",quote=F, row.names = FALSE,sep='\t')
warnings() 
###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#跑对应WT序列
tail -n +2 HLA_L858R_part1.txt | while read -r line; \
do \
    l858=$(echo "$line" | awk '{print $NF}'); \
    file_name=$(echo "$line" | awk '{print $2}'); \
    hla=${file_name%.txt}; \
    echo "$l858" > tmp.pep; \
    echo "Running $hla with sequence $l858..."; \
    ../netMHCpan -p tmp.pep -s -l 8,9,10,11 -inptype 1 -BA -mode 0 -a "$hla" > results_WT/"$hla".txt; \
done; \
rm tmp.pep

library(dplyr)
library(stringr)
library(readr)
setwd('/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/')
# ================= 设置部分 =================
# 请修改为存放 txt 文件的文件夹路径
work_dir <- "/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/results_WT" 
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
  # 3. 定位数据行
  # 根据你的描述，表头下面是一行虚线 "-------"，再下面才是数据
  # 所以数据通常在 header_idx + 2 的位置
  target_line_idx <- header_idx[1] + 2
  # 检查行是否存在
  if (target_line_idx > length(lines)) {
    return(NULL)
  }
  target_line <- lines[target_line_idx]
  # 4. 分割数据并提取
  # 使用空白字符分割字符串，并去除空字符串
  parts <- str_split(str_trim(target_line), "\\s+")[[1]]
  # 5. 根据你的示例数据对应列索引
  # 检查分割后的长度是否足够（防止空行或格式错误）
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
result_table_WT <- bind_rows(lapply(files, extract_first_row))

result_table<-read.table('HLA_L858R_part1.txt',h=T)
result_table<-merge.data.frame(result_table,result_table_WT,by='FileName')

# 4. 保存为 CSV
write.table(result_table, "HLA_L858R_part1_WT.txt",quote=F, row.names = FALSE,sep='\t')
###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

library(dplyr)
library(Peptides)
library(Biostrings)
library(stringr)

# 1. 你的目标基因列表 (2-field 分辨率)
target_genes <- c("A*02:53", "A*02:88", "A*02:972", "A*03:347", "A*11:325", "A*24:370", 
                  "A*24:458", "A*24:481", "A*24:515", "A*26:207", "A*30:150", "A*30:186", 
                  "A*68:249", "B*07:359", "B*08:272", "B*13:131", "B*15:521", "B*15:556", 
                  "B*35:432", "B*39:116", "B*40:420", "B*40:429", "B*40:449", "B*40:458", 
                  "B*44:459", "B*46:87", "B*51:280", "B*51:291", "B*51:317", "B*51:98", 
                  "B*54:40", "B*56:67", "C*01:177", "C*01:197", "C*03:512", "C*03:530", 
                  "C*03:535", "C*03:559", "C*04:360", "C*04:367", "C*04:370", "C*04:371", 
                  "C*04:416", "C*07:451", "C*07:891", "C*08:209", "C*14:128")

# 2. 读取 FASTA 
fasta <- readAAStringSet("/public/home/N202302/database/IMGTHLA/hla_prot.fasta")

# 3. 处理 FASTA 的名称：只保留前两个字段
fasta_names_2field <- str_extract(
  names(fasta),
  "(?<=\\s)[A-Z0-9]+\\*[0-9]+:[0-9]+"
)
# 4. 进行匹配
match_indices <- match(target_genes, fasta_names_2field)

# 5. 提取序列
matched_sequences <- fasta[match_indices]

# 6. 将提取出来的序列名称改回你的目标名称 (可选，为了整洁)
names(matched_sequences) <- target_genes

# --- 检查结果 ---

# 查看是否有没有匹配到的 (NA)
na_indices <- which(is.na(match_indices))
if(length(na_indices) > 0) {
  print("以下基因在数据库中未找到：")
  print(target_genes[na_indices])
} else {
  print("所有基因均已成功找到对应序列！")
}


# 生成每个基因的seq文件
for (i in 1:length(matched_sequences)) {
  
  # --- A. 获取原始名称 ---
  # 例如: "A*02:53"
  original_name <- names(matched_sequences)[i]
  
  # --- B. 处理名称格式 ---
  # 逻辑：将 "*" 替换为空字符，并在开头加上 "HLA-"
  # 结果: "HLA-A02:53"
  clean_name <- paste0("HLA-", gsub("\\*", "", original_name))
  
  # --- C. 定义输出文件名 ---
  # 结果: "HLA_Seq_Files/HLA-A02:53.txt"
  file_path <- file.path('~/', paste0(clean_name, ".txt"))
  
  # --- D. 准备文件内容 ---
  # 第一行: >HLA-A02:53
  # 第二行: 序列内容 (将 AAString 转换为普通字符串)
  header_line <- paste0(">", clean_name)
  sequence_line <- as.character(matched_sequences[[i]])
  
  # --- E. 写入文件 ---
  writeLines(c(header_line, sequence_line), file_path)
}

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
  ../netMHCpan -p p.L858R -s -l 8,9,10,11 -inptype 1 -BA -mode 0 \
    -hlaseq HLA_seq/HLA-$tag.txt \
    > results2/HLA-$tag.txt
done



source activate r4
library(dplyr)
library(stringr)
library(readr)
setwd('/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/')
# ================= 设置部分 =================
# 请修改为存放 txt 文件的文件夹路径
work_dir <- "/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/results2" 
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
  # 3. 定位数据行
  # 根据你的描述，表头下面是一行虚线 "-------"，再下面才是数据
  # 所以数据通常在 header_idx + 2 的位置
  target_line_idx <- header_idx[1] + 2
  # 检查行是否存在
  if (target_line_idx > length(lines)) {
    return(NULL)
  }
  target_line <- lines[target_line_idx]
  # 4. 分割数据并提取
  # 使用空白字符分割字符串，并去除空字符串
  parts <- str_split(str_trim(target_line), "\\s+")[[1]]
  # 5. 根据你的示例数据对应列索引
  # 检查分割后的长度是否足够（防止空行或格式错误）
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
#合并wt序列
peptide<-read.table('p.L858',h=T)
result_table<-merge.data.frame(result_table,peptide,by.x='Peptide',by.y='L858R',all.x=T)
write.table(result_table, "HLA_L858R_part2.txt",quote=F, row.names = FALSE,sep='\t')


#跑对应WT序列
tail -n +2 HLA_L858R_part2.txt | while read -r line; \
do \
    l858=$(echo "$line" | awk '{print $NF}'); \
    file_name=$(echo "$line" | awk '{print $2}'); \
    hla=${file_name%.txt}; \
    echo "$l858" > tmp.pep; \
    echo "Running $hla with sequence $l858..."; \
    ../netMHCpan -p tmp.pep -s -l 8,9,10,11 -inptype 1 -BA -mode 0 -hlaseq HLA_seq/$hla.txt > results2_WT/"$hla".txt; \
done; \
rm tmp.pep




library(dplyr)
library(stringr)
library(readr)
setwd('/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/')
# ================= 设置部分 =================
# 请修改为存放 txt 文件的文件夹路径
work_dir <- "/public/kunshan/Business/liangs/database_software/netMHCpan-4.2/LC_het/results2_WT" 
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
  # 3. 定位数据行
  # 根据你的描述，表头下面是一行虚线 "-------"，再下面才是数据
  # 所以数据通常在 header_idx + 2 的位置
  target_line_idx <- header_idx[1] + 2
  # 检查行是否存在
  if (target_line_idx > length(lines)) {
    return(NULL)
  }
  target_line <- lines[target_line_idx]
  # 4. 分割数据并提取
  # 使用空白字符分割字符串，并去除空字符串
  parts <- str_split(str_trim(target_line), "\\s+")[[1]]
  # 5. 根据你的示例数据对应列索引
  # 检查分割后的长度是否足够（防止空行或格式错误）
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
result_table_WT <- bind_rows(lapply(files, extract_first_row))

result_table<-read.table('HLA_L858R_part2.txt',h=T)
result_table<-merge.data.frame(result_table,result_table_WT,by='FileName')

# 4. 保存为 CSV
write.table(result_table, "HLA_L858R_part2_WT.txt",quote=F, row.names = FALSE,sep='\t')
###+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


