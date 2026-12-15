library(data.table)
library(dplyr)

# --- 1. 设置路径 ---
data_dir <- "Z:/cxh/菌群-胃食管-精神类/data/"
output_dir <- "Z:/cxh/菌群-胃食管-精神类/中介/"

if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# --- 2. 读取 Path a (X: 肠道菌群 -> M: 胃食管疾病) ---
cat(">>> 读取 Path a (肠道菌群 -> 胃食管)...\n")
path_a <- fread(file.path(data_dir, "肠道菌群-胃食管疾病.csv")) %>%
  filter(grepl("Inverse variance weighted", method, ignore.case = TRUE)) %>% 
  select(id.exposure, exposure, id.outcome, outcome, b, se, pval) %>%
  rename(id.X = id.exposure, exposure_X = exposure, 
         id.M = id.outcome, mediator_M = outcome,
         b1 = b, se1 = se, p1 = pval)

# --- 3. 读取 Path b (M: 胃食管疾病 -> Y: 精神类疾病) ---
cat(">>> 读取 Path b (胃食管 -> 精神类)...\n")
path_b <- fread(file.path(data_dir, "胃食管疾病-精神类疾病.csv")) %>%
  filter(grepl("Inverse variance weighted", method, ignore.case = TRUE)) %>% 
  select(id.exposure, exposure, id.outcome, outcome, b, se, pval) %>%
  rename(id.M = id.exposure, mediator_M = exposure, 
         id.Y = id.outcome, outcome_Y = outcome,
         b2 = b, se2 = se, p2 = pval)

# --- 4. 合并 Path a & b (基于胃食管疾病的 ID 和名称) ---
media_chain <- inner_join(path_a, path_b, by = c("id.M", "mediator_M"))

# 计算间接效应 (Indirect Effect = b1 * b2)
media_chain <- media_chain %>% 
  mutate(indirect_effect = b1 * b2)

# --- 5. 读取 Path c (X: 肠道菌群 -> Y: 精神类) 总效应 ---
cat(">>> 读取 Path c (总效应)...\n")
path_c <- fread(file.path(data_dir, "肠道菌群-精神类疾病.csv")) %>% 
  filter(grepl("Inverse variance weighted", method, ignore.case = TRUE)) %>% 
  select(id.exposure, exposure, id.outcome, outcome, b, se, pval) %>%
  rename(id.X = id.exposure, exposure_X = exposure, 
         id.Y = id.outcome, outcome_Y = outcome,
         b_total = b, se_total = se, p_total = pval)

# --- 6. 三表合一 (X, M, Y 的 ID 全部对齐) ---
media_full <- inner_join(media_chain, path_c, by = c("id.X", "exposure_X", "id.Y", "outcome_Y"))

# --- 7. 筛选方向一致性 & 计算比例 ---
# 只有中介效应 (b1*b2) 与总效应 (b_total) 同号时，通常才认为是典型的中介作用
media_filtered <- media_full %>% 
  filter(sign(indirect_effect) == sign(b_total)) %>% 
  mutate(direct_effect = b_total - indirect_effect, 
         mediation_proportion = (indirect_effect / b_total) * 100)

# --- 8. Delta 方法计算显著性 (SE, Z, P) ---
final_result <- media_filtered %>% 
  mutate(se_indirect = sqrt((b2^2 * se1^2) + (b1^2 * se2^2)),
         z_indirect = indirect_effect / se_indirect,
         p_indirect = 2 * pnorm(-abs(z_indirect))) %>%
  distinct()

# --- 9. 保存结果 ---
cat(">>> 正在保存结果...\n")

# 保存 1: 包含所有 ID 的完整计算表
fwrite(final_result, file.path(output_dir, "Mediation_X_Gut_M_GERD_Y_Psych_Full.csv"))

# 保存 2: 显著的中介路径 (P_indirect < 0.05)
final_positive <- final_result %>% 
  filter(p_indirect < 0.05) %>%
  arrange(p_indirect)

fwrite(final_positive, file.path(output_dir, "Mediation_Significant_Gut_GERD_Psych.csv"))

# --- 10. 输出统计 ---
cat("\n========================================")
cat("\n[分析完成]")
cat("\n项目：肠道菌群 -> 胃食管疾病 -> 精神类疾病")
cat("\n初步匹配的中介链条数:", nrow(media_chain))
cat("\n方向一致且显著 (P < 0.05) 的路径数:", nrow(final_positive))
cat("\n结果保存路径:", output_dir)
cat("\n========================================\n")