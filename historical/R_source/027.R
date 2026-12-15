Sys.setenv(LANGUAGE = "en")
library(coloc)
library(susieR)
library(dplyr)
library(GenomicRanges)
library(Matrix)
library(tidyverse)
library(biomaRt)
library(readr)
library(data.table)
library(bigsnpr)

# ==============================================================================
# 1. 基础设置与文件路径
# ==============================================================================

# 暴露 ID (GERD)
exposure_id <- "DGWAS-5964"

# 【新增】Lead SNP (Clump后) 文件路径
lead_snp_file <- "X:/application/dis-dis/SUSIE/DGWAS_exposure/DGWAS-5964/5e8_clump_format.csv"

# 结局 ID 列表
outcome_list <- c(
  "DGWAS-120", "DGWAS-1587", "DGWAS-166", "DGWAS-2591", "DGWAS-3348", 
  "DGWAS-369", "DGWAS-4096", "DGWAS-5560", "DGWAS-5561", "DGWAS-5562", 
  "DGWAS-6163", "DGWAS-6164", "DGWAS-7100", "DGWAS-7101", "DGWAS-79"
)

# 数据所在目录
gwas_dir <- "X:/application/dis-dis/SUSIE/mental_disease/"

# 参考面板路径 (保持不变)
ref_prefix <- "X:/application/dis-dis/SUSIE/1000G_EUR/EUR"
ref_bed    <- paste0(ref_prefix, ".bed")
ref_rds    <- paste0(ref_prefix, ".rds")

# 输出文件路径
# Output folder (local)
out_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"

# Create folder if it doesn't exist
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Output file paths
out_abf_path   <- file.path(out_dir, "DGWAS-5964_coloc_abf_results.csv")
out_susie_path <- file.path(out_dir, "DGWAS-5964_coloc_susie_results.csv")

# ==============================================================================
# 2. 挂载参考面板 (SuSiE 需要)
# ==============================================================================
if (!file.exists(ref_rds)) {
  snp_readBed(ref_bed, backingfile = ref_prefix)
}
obj.big <- snp_attach(ref_rds)
G_ref   <- obj.big$genotypes
map_ref <- obj.big$map
chr_ref  <- map_ref$chromosome
pos_ref  <- map_ref$physical.pos
rsid_ref <- map_ref$marker.ID

# ==============================================================================
# 3. 辅助函数
# ==============================================================================
is_ambig_pair <- function(a1, a2){
  pair <- paste(sort(c(toupper(a1), toupper(a2))), collapse="")
  pair %in% c("AT","TA","CG","GC")
}
comp_base <- function(x){
  x <- toupper(x)
  chartr("ACGT", "TGCA", x)
}

# 统一读取 GWAS 数据的函数
read_gwas_safe <- function(file_path) {
  df <- fread(file_path)
  
  # 统一列名映射
  name_map <- list(
    chr      = c("chr", "chrom", "Chromosome", "CHROM", "Chrom", "#chrom", "CHR"),
    position = c("position", "pos", "bp", "BP", "Position", "POS"),
    SNP      = c("SNP", "rsid", "RSID", "rsID", "marker", "MarkerName"),
    pval     = c("pval", "p", "P", "P_value", "Pval", "p_value")
  )
  
  for(std_name in names(name_map)){
    match_col <- names(df)[tolower(names(df)) %in% tolower(name_map[[std_name]])]
    if(length(match_col) >= 1){
      setnames(df, old = match_col[1], new = std_name) # 取第一个匹配的
    }
  }
  return(df)
}

# ==============================================================================
# 4. 预处理暴露数据
# ==============================================================================
print(paste0("正在加载暴露全基因组数据: ", exposure_id))
exposure_file <- paste0(gwas_dir, exposure_id, ".gz") # 假设是 .gz

if(!file.exists(exposure_file)) {
  stop(paste0("暴露全量统计文件不存在: ", exposure_file))
}

# 1. 读取暴露的 Full Summary Statistics (用于提取区域数据)
exposure_rawdata <- read_gwas_safe(exposure_file)

# 2. 读取用户提供的 Lead SNP 文件 (用于定义 Loci)
print(paste0("正在加载 Lead SNP 文件: ", lead_snp_file))
if(!file.exists(lead_snp_file)) {
  stop(paste0("Lead SNP 文件不存在: ", lead_snp_file))
}
exposure_loci <- fread(lead_snp_file)
name_map_loci <- list(
  chr      = c("chr", "chrom", "Chromosome", "CHROM", "CHR", "chr.exposure"),
  position = c("position", "pos", "bp", "BP", "POS", "pos.exposure"),
  SNP      = c("SNP", "rsid", "RSID", "rsID", "marker", "MarkerName")
)
for(std_name in names(name_map_loci)){
  match_col <- names(exposure_loci)[tolower(names(exposure_loci)) %in% tolower(name_map_loci[[std_name]])]
  if(length(match_col) >= 1){
    setnames(exposure_loci, old = match_col[1], new = std_name)
  }
}

# 检查必要列是否存在
if(!all(c("SNP", "chr", "position") %in% names(exposure_loci))) {
  stop("Lead SNP 文件缺少必要的列: SNP, chr, 或 position (或无法自动识别)。请检查文件表头。")
}

print(paste0("共读取到 ", nrow(exposure_loci), " 个显著独立位点 (Loci) 进行共定位分析。"))

# ==============================================================================
# 5. 主循环 (遍历每一个结局)
# ==============================================================================

coloc_abf_result_all <- list()
coloc_susie_result_all <- list()

for (outcome_id in outcome_list) {
  
  print("===================================================")
  print(paste0("正在运行结局: ", outcome_id))
  print("===================================================")
  
  # 读取结局数据
  outcome_file <- paste0(gwas_dir, outcome_id, ".gz")
  if(!file.exists(outcome_file)) {
    message(paste0("跳过：文件不存在 ", outcome_file))
    next
  }
  outcome_rawdata <- read_gwas_safe(outcome_file)
  
  # 检查结局必要列
  required_cols <- c("chr","position","SNP","effect_allele","other_allele","beta","se","eaf","samplesize")
  missing_cols <- setdiff(required_cols, names(outcome_rawdata))
  if(length(missing_cols) > 0){
    warning(paste0("结局 ", outcome_id, " 缺失列: ", paste(missing_cols, collapse=", ")))
    next
  }
  
  # -------------------------------------------------------------
  # 遍历暴露的每一个显著 Locus (基于提供的 CSV 文件)
  # -------------------------------------------------------------
  for (j in seq_len(nrow(exposure_loci))) {
    
    lead_snp_info <- exposure_loci[j, ]
    lead_snp_rsid <- lead_snp_info$SNP
    lead_snp_chr  <- lead_snp_info$chr
    lead_snp_pos  <- lead_snp_info$position
    
    # 定义窗口 (前后 500kb)
    start_pos <- lead_snp_pos - 500000
    end_pos   <- lead_snp_pos + 500000
    
    # 提取区域数据 (从内存中的全量数据提取)
    exp_data_region <- exposure_rawdata[chr == lead_snp_chr & position >= start_pos & position <= end_pos]
    out_data_region <- outcome_rawdata[chr == lead_snp_chr & position >= start_pos & position <= end_pos]
    
    if(nrow(exp_data_region) == 0 || nrow(out_data_region) == 0) next
    
    # --- Harmonise 数据预处理 (复用原有逻辑) ---
    
    # 处理 Exposure
    exp_gwas <- exp_data_region %>% 
      dplyr::transmute(
        snp = SNP, chr = chr, pos = position,
        a1 = toupper(effect_allele), a2 = toupper(other_allele),
        beta = as.numeric(beta), se = as.numeric(se),
        maf = ifelse(eaf > 0.5, 1-eaf, eaf), # 简化的 MAF 计算
        N = as.integer(samplesize)
      ) %>% 
      mutate(z = beta/se) %>%
      group_by(snp) %>% slice_max(abs(z), n=1, with_ties=F) %>% ungroup()
    
    # 处理 Outcome
    out_gwas <- out_data_region %>% 
      dplyr::transmute(
        snp = SNP, chr = chr, pos = position,
        a1 = toupper(effect_allele), a2 = toupper(other_allele),
        beta = as.numeric(beta), se = as.numeric(se),
        maf = ifelse(eaf > 0.5, 1-eaf, eaf),
        N = as.integer(samplesize)
      ) %>% 
      mutate(z = beta/se) %>%
      group_by(snp) %>% slice_max(abs(z), n=1, with_ties=F) %>% ungroup()
    
    # 合并
    merged <- inner_join(exp_gwas, out_gwas, by = "snp", suffix = c(".exp", ".out"))
    merged <- merged %>% filter(is.finite(beta.exp), is.finite(se.exp), is.finite(beta.out), is.finite(se.out))
    
    if(nrow(merged) < 50) next # SNP 太少跳过
    
    # 对齐方向 (Allele alignment)
    same_dir <- (merged$a1.exp == merged$a1.out) & (merged$a2.exp == merged$a2.out)
    swap_dir <- (merged$a1.exp == merged$a2.out) & (merged$a2.exp == merged$a1.out)
    
    # 简单的 Flip 逻辑
    merged$beta.out[swap_dir] <- -merged$beta.out[swap_dir]
    merged <- merged[same_dir | swap_dir, ] # 只保留能匹配上的
    
    if(nrow(merged) == 0) next
    
    # -------------------------------------------------------------
    # Coloc.ABF
    # -------------------------------------------------------------
    D1 <- list(
      snp = merged$snp, beta = merged$beta.exp, varbeta = merged$se.exp^2,
      type = "cc", # 假设 Exposure GERD 是二分类 (cc)，如果是连续请改为 "quant"
      N = median(merged$N.exp, na.rm=T)
    )
    
    D2 <- list(
      snp = merged$snp, beta = merged$beta.out, varbeta = merged$se.out^2,
      type = "cc", # 假设 Outcome 也是二分类
      N = median(merged$N.out, na.rm=T)
    )
    
    res_abf <- coloc.abf(D1, D2)
    abf_sum <- as.data.frame(t(res_abf$summary))
    abf_sum$Lead_SNP <- lead_snp_rsid
    abf_sum$Exposure <- exposure_id
    abf_sum$Outcome <- outcome_id
    
    coloc_abf_result_all[[paste(outcome_id, lead_snp_rsid)]] <- abf_sum
    
    # -------------------------------------------------------------
    # Coloc.SuSiE (保留原有逻辑框架)
    # -------------------------------------------------------------
    
    sumstats_match <- tibble::tibble(
      chr  = merged$chr.exp,
      pos  = merged$pos.exp,
      a1   = merged$a1.exp,
      a0   = merged$a2.exp,
      beta = merged$beta.exp,
      snp  = merged$snp
    )
    
    info_snp_match <- tryCatch({
      sm <- snp_match(
        sumstats_match,
        info_snp = tibble::tibble(
          chr  = chr_ref,
          pos  = pos_ref,
          a1   = toupper(map_ref$allele1),
          a0   = toupper(map_ref$allele2),
          rsid = rsid_ref
        ),
        strand_flip = TRUE,
        join_by_pos = TRUE,
        match.min.prop = 0,
        return_flip_and_rev = TRUE
      )
      
      # IMPORTANT: snp_match often returns "rsid" not "snp"
      if ("rsid" %in% names(sm) && !"snp" %in% names(sm)) {
        sm <- dplyr::rename(sm, snp = rsid)
      }
      sm
    }, error = function(e) {
      message("[SuSiE] snp_match ERROR | outcome=", outcome_id, " lead=", lead_snp_rsid, " | ", e$message)
      NULL
    })
    
    if (is.null(info_snp_match)) next
    if (nrow(info_snp_match) < 10) {
      message("[SuSiE] too few matched SNPs (", nrow(info_snp_match), ") | outcome=", outcome_id, " lead=", lead_snp_rsid)
      next
    }
    
    merged_susie <- merged %>%
      dplyr::inner_join(
        info_snp_match %>% dplyr::select(snp, beta_exp_ld = beta, `_NUM_ID_`, `_REV_`),
        by = "snp"
      )
    
    if (nrow(merged_susie) < 10) {
      message("[SuSiE] merged_susie too small (", nrow(merged_susie), ") | outcome=", outcome_id, " lead=", lead_snp_rsid)
      next
    }
    
    # Validate reference indices for LD
    ind_ref_use <- merged_susie$`_NUM_ID_`
    ind_ref_use <- ind_ref_use[is.finite(ind_ref_use)]
    ind_ref_use <- unique(as.integer(ind_ref_use))
    
    # Remove out-of-range indices
    ind_ref_use <- ind_ref_use[ind_ref_use >= 1 & ind_ref_use <= ncol(G_ref)]
    
    if (length(ind_ref_use) < 10) {
      message("[SuSiE] too few valid LD indices (", length(ind_ref_use), ") | outcome=", outcome_id, " lead=", lead_snp_rsid)
      next
    }
    
    # Restrict merged_susie to those valid SNP indices
    merged_susie <- merged_susie %>% dplyr::filter(`_NUM_ID_` %in% ind_ref_use)
    
    # Recompute ind_ref_use in the same order as merged_susie rows
    ind_ref_use <- as.integer(merged_susie$`_NUM_ID_`)
    
    # Compute LD
    R_ld <- tryCatch({
      as.matrix(snp_cor(G_ref, ind.col = ind_ref_use, ncores = 1))
    }, error = function(e) {
      message("[SuSiE] snp_cor ERROR | outcome=", outcome_id, " lead=", lead_snp_rsid, " | ", e$message)
      NULL
    })
    if (is.null(R_ld) || nrow(R_ld) < 10) next
    
    rownames(R_ld) <- colnames(R_ld) <- merged_susie$snp
    
    # Make PD
    R_ld <- 0.99 * R_ld + 0.01 * diag(ncol(R_ld))
    
    # Prepare bhat/shat
    bhat1 <- merged_susie$beta_exp_ld
    shat1 <- merged_susie$se.exp
    
    bhat2 <- merged_susie$beta.out
    shat2 <- merged_susie$se.out
    bhat2[merged_susie$`_REV_`] <- -bhat2[merged_susie$`_REV_`]
    
    z1 <- bhat1 / shat1
    z2 <- bhat2 / shat2
    keep <- is.finite(z1) & is.finite(z2) & abs(z1) < 30 & abs(z2) < 30
    
    if (sum(keep) < 10) {
      message("[SuSiE] too few SNPs after QC (", sum(keep), ") | outcome=", outcome_id, " lead=", lead_snp_rsid)
      next
    }
    
    # Run SuSiE
    susie1 <- tryCatch({
      susie_rss(bhat1[keep], shat1[keep], R = R_ld[keep, keep],
                n = median(merged_susie$N.exp, na.rm = TRUE),
                check_prior = FALSE)
    }, error = function(e) {
      message("[SuSiE] susie_rss EXP ERROR | outcome=", outcome_id, " lead=", lead_snp_rsid, " | ", e$message)
      NULL
    })
    if (is.null(susie1)) next
    
    susie2 <- tryCatch({
      susie_rss(bhat2[keep], shat2[keep], R = R_ld[keep, keep],
                n = median(merged_susie$N.out, na.rm = TRUE),
                check_prior = FALSE)
    }, error = function(e) {
      message("[SuSiE] susie_rss OUT ERROR | outcome=", outcome_id, " lead=", lead_snp_rsid, " | ", e$message)
      NULL
    })
    if (is.null(susie2)) next
    
    res_susie <- tryCatch({
      coloc.susie(susie1, susie2)
    }, error = function(e) {
      message("[SuSiE] coloc.susie ERROR | outcome=", outcome_id, " lead=", lead_snp_rsid, " | ", e$message)
      NULL
    })
    
    if (!is.null(res_susie) && !is.null(res_susie$summary) && nrow(res_susie$summary) > 0) {
      susie_sum <- as.data.frame(res_susie$summary)
      susie_sum$Lead_SNP <- lead_snp_rsid
      susie_sum$Exposure <- exposure_id
      susie_sum$Outcome  <- outcome_id
      coloc_susie_result_all[[paste(outcome_id, lead_snp_rsid)]] <- susie_sum
    } else {
      message("[SuSiE] coloc.susie returned empty summary | outcome=", outcome_id, " lead=", lead_snp_rsid)
    }
    
  } # 结束 Loci 循环
} # 结束 Outcome 循环

# ==============================================================================
# 6. Save results (safe writing)
# ==============================================================================

out_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Use your preferred base names (no extension)
abf_base   <- "DGWAS-5964_coloc_abf_results"
susie_base <- "DGWAS-5964_coloc_susie_results"

# Build full paths (adds .csv)
out_abf_path   <- file.path(out_dir, paste0(abf_base, ".csv"))
out_susie_path <- file.path(out_dir, paste0(susie_base, ".csv"))

# If the file is OPEN in Excel, Windows locks it -> write to a timestamped name instead
if (file.exists(out_abf_path)) {
  out_abf_path <- file.path(out_dir, paste0(abf_base, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"))
}
if (file.exists(out_susie_path)) {
  out_susie_path <- file.path(out_dir, paste0(susie_base, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"))
}

if (length(coloc_abf_result_all) > 0) {
  final_abf <- data.table::rbindlist(coloc_abf_result_all, fill = TRUE)
  readr::write_csv(final_abf, out_abf_path)
  message("ABF saved to: ", out_abf_path)
}

if (length(coloc_susie_result_all) > 0) {
  final_susie <- data.table::rbindlist(coloc_susie_result_all, fill = TRUE)
  readr::write_csv(final_susie, out_susie_path)
  message("SuSiE saved to: ", out_susie_path)
}

head(exposure_rawdata[, .(chr, position, SNP)])
sum(chr_ref == exposure_loci$chr[1] & pos_ref >= (exposure_loci$position[1]-5e5) & pos_ref <= (exposure_loci$position[1]+5e5))


names(map_ref)
head(map_ref)

