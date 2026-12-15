library(data.table)

# --- 1. 路径定义 ---
# 输入文件路径（显著性结果汇总表）
input_file <- "D:/肠道菌群和疾病mr数据/1.肠道菌群和疾病的mr结果/10.合并所有IVW的数据/All_IVW_Significant_0.05.csv"

# 输出目标路径（服务器目录）
output_dir <- "Z:/cxh/菌群-胃食管-精神类/data/"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

output_file <- paste0(output_dir, "肠道菌群-胃食管疾病.csv")

# --- 2. 读取数据 ---
cat(">>> 正在从 D 盘读取汇总数据...\n")
dt <- fread(input_file)

# --- 3. 筛选目标 ID (DGWAS-5964) ---
# 筛选 id.outcome 为 DGWAS-5964 的行
cat(">>> 正在筛选 id.outcome == 'DGWAS-5964'...\n")
dt_filtered <- dt[`id.outcome` == "DGWAS-5964"]

# --- 4. 检查结果并保存 ---
if (nrow(dt_filtered) > 0) {
  fwrite(dt_filtered, output_file)
  cat(">>> 筛选完成！\n")
  cat(">>> 匹配到的行数（显著关联的菌群数）：", nrow(dt_filtered), "\n")
  cat(">>> 结果已保存至：", output_file, "\n")
} else {
  cat(">>> 警告：未在原始文件中找到 DGWAS-5964 的显著关联结果。\n")
  cat(">>> 请检查该 ID 是否在原始分析中达到 P < 0.05 的标准。\n")
}