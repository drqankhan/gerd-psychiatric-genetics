### 473缺失值
# 设置路径
log_path <- "/data/chexiaohui/nas230/cxh/disease_gut/log_473/"

# 1. 获取目录下所有符合 "run_数字.log" 格式的文件名
files <- list.files(path = log_path, pattern = "^run_[0-9]+\\.log$")

# 2. 提取文件名中的数字部分
# 也就是把 "run_" 和 ".log" 替换为空，然后转为数字
existing_ids <- as.numeric(gsub("run_|\\.log", "", files))

# 3. 定义你期望的完整范围
all_ids <- 1:473

# 4. 找出缺失的编号 (在 all_ids 中，但不在 existing_ids 中)
missing_ids <- setdiff(all_ids, existing_ids)

# 5. 打印结果
if(length(missing_ids) > 0) {
  cat("❌ 共有", length(missing_ids), "个缺失的任务:\n")
  print(missing_ids)
  
  # 如果你想把这些缺失的 ID 直接用来跑循环，可以复制下面这个向量：
  # dput(missing_ids)
} else {
  cat("✅ 所有 1-473 的日志文件都存在。\n")
}