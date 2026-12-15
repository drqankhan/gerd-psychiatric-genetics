library(data.table)

# --- 1. 定义路径 ---
# 输入文件（显著性 P < 0.05 的合并表）
input_file <- "D:/肠道菌群和疾病mr数据/1.肠道菌群和疾病的mr结果/10.合并所有IVW的数据/All_IVW_Significant_0.05.csv"

# 输出路径（Z 盘目标文件夹）
output_dir <- "Z:/cxh/胃食管-菌群-精神类疾病/data/"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

output_file <- paste0(output_dir, "肠道菌群-精神类疾病.csv")

# --- 2. 定义目标疾病 ID 列表 ---
target_ids <- c(
  "DGWAS-104", "DGWAS-113", "DGWAS-120", "DGWAS-1587", "DGWAS-166", 
  "DGWAS-2591", "DGWAS-2627", "DGWAS-3348", "DGWAS-369", "DGWAS-4096", 
  "DGWAS-4100", "DGWAS-546", "DGWAS-5560", "DGWAS-5561", "DGWAS-5562", 
  "DGWAS-6163", "DGWAS-6164", "DGWAS-7100", "DGWAS-7101", "DGWAS-72", "DGWAS-79"
)

# --- 3. 读取并筛选 ---
cat(">>> 正在读取数据...\n")
dt <- fread(input_file)

# 确保列名匹配（处理 id.outcome 中的点号）
# 在 data.table 中可以直接使用 %in% 筛选
cat(">>> 正在针对指定 ID 进行过滤...\n")
dt_filtered <- dt[`id.outcome` %in% target_ids]

# --- 4. 检查与保存 ---
if (nrow(dt_filtered) > 0) {
  fwrite(dt_filtered, output_file)
  cat(">>> 筛选完成！\n")
  cat(">>> 匹配到的行数：", nrow(dt_filtered), "\n")
  cat(">>> 包含的唯一疾病数：", length(unique(dt_filtered$`id.outcome`)), "\n")
  cat(">>> 结果已保存至：", output_file, "\n")
  
  # 打印未匹配到的 ID（如果有的话）
  missing_ids <- setdiff(target_ids, unique(dt_filtered$`id.outcome`))
  if (length(missing_ids) > 0) {
    cat(">>> 注意：以下 ID 在原始显著结果表中未找到（可能 P >= 0.05）：\n")
    print(missing_ids)
  }
} else {
  cat(">>> 错误：未在表中找到任何匹配的目标 ID。请检查原始文件内容。\n")
}