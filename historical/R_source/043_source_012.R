##### helan buchong ###
#####mr-raps
# install.packages("devtools")  # 如果你没有安装devtools
# devtools::install_github("MRCIEU/mr.raps")


#  MR 分析 终极版11


# 在一个任务里循环 7次  

args <- commandArgs(trailingOnly = TRUE)

i <- as.numeric(args[1])
# task_id = 2

#write.csv(file, row.names = F, file = '/public/home/zhengxiao/lib/GWAS_all_终极版.csv')

params <- read.csv('/data/chexiaohui/nas232/cxh/gut_mr/mr_data/GWAS_all_终极版6640.csv', header = TRUE)
# finished = list.files('/public/home/chexiaohui/MR_result/gut-dis/1e5ivw/')
# finished2 = gsub('.csv','',finished)

params$file = gsub('/public/home/zhengxiao/','/data/chexiaohui/nas232/zx/upload/',params$file)
# 从150开始
#params = params[!params$id %in% finished2,]
#params=head(params,10)



print('------------start--------------')
#file = gsub("\"","",file)
#print(file)




#  gwas 5846 2 gwas 1695
#library(vroom)
library(data.table)
library(TwoSampleMR)
#library(MungeSumstats)
library(foreach)
library(doParallel)
library(RadialMR)
library(ggplot2)
library(MRPRESSO)
library(mr.raps)

##run-----------------------------------

#namematch2 = read.csv('/public/home/zhengxiao/bingxingfiles/IEUID2.csv',header = T)

##run-----------------------------------

#namematch2 = read.csv('/public/home/zhengxiao/bingxingfiles/IEUID2.csv',header = T)

namematch <- read.csv('/data/chexiaohui/nas232/cxh/gut_mr/mr_data/去除低质量file_改trait24-10-14.csv',header = T)
namematch2 = namematch


# --- 修改开始：指定特定 exposure 文件 ---

# 指定具体的文件路径
target_file_path <- '/data/chexiaohui/nas230/cxh/gut_disease/data/helan-GCST90027536_clumped.csv'

# 读取数据
specific_data <- data.table::fread(target_file_path)

# 提取文件名作为 ID (去掉路径和后缀)
file_name <- basename(target_file_path)
exposure_id <- gsub('.csv', '', file_name)

# 赋值 id.exposure
specific_data$id.exposure <- exposure_id

# 构建列表 (为了兼容后续的 mclapply 代码，必须是一个 list)
exposure_files_list <- list()
exposure_files_list[[exposure_id]] <- specific_data

print(paste0("已加载指定暴露文件: ", exposure_id))

# --- 修改结束 ---


# 原有的批量读取代码已注释掉，防止冲突：
# address1 = '/data/chexiaohui/MR/gut_DGWAS/mr_data/有eaf肠道菌群merge/' 
# exposure_file = list.files(address1)
# 
# exposure_files_list <- lapply(exposure_file, function(file_name) {
#   full_path <- paste0(address1, file_name)
#   data <- data.table::fread(full_path)
#   exposure_id <- gsub('.csv','', file_name)
#   data$id.exposure <- exposure_id
#   return(data)
# })
# names(exposure_files_list) <- gsub('.csv', '', exposure_file)


# ... 下面保持 blank_plot 和 plotall 函数不变 ...

#exposure_file = exposure_file[1]

blank_plot <- function(text) {
  # 创建一个空白的图
  plot <- ggplot() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    geom_text(aes(x = 0.5, y = 0.5, label = text), size = 6, hjust = 0.5, vjust = 0.5)+
    theme_bw()
  
  # 返回图形对象
  return(plot)
}

#file = rslt
plotall = function(file,mr_results,dat){
  
  
  # mr_results = read.csv(paste0(file,"/mr_result.csv"))
  # dat = read.csv(paste0(file,"/dat.csv"))
  # 
  # 改名字------------
  # dat$outcome = mr_results$outcome[1]
  # dat$id.outcome = mr_results$id.outcome[1]
  # dat$exposure = mr_results$exposure[1]
  # dat$id.exposure = mr_results$id.exposure[1]
  # write.csv(dat, row.names = F, file = paste0(file, '/dat.csv'))
  # 
  
  # 1 MR结果 详细-----------
  #mr_result2<-generate_odds_ratios(mr_results)
  
  #write.csv(mr_result2, row.names = F, file = paste0(one, 'mr_result2.csv'))
  #write.csv(mr_result2, row.names = F, file = paste0(file, '/mr_result2.csv'))
  
  #
  # 提取 截距-----------------
  # A2<-function (mr_results, dat) 
  # {
  #   requireNamespace("ggplot2", quietly = TRUE)
  #   requireNamespace("plyr", quietly = TRUE)
  #   mrres <- plyr::dlply(dat, c("id.exposure", "id.outcome"), 
  #                        function(d) {
  #                          d <- plyr::mutate(d)
  #                          if (nrow(d) < 2 | sum(d$mr_keep) == 0) {
  #                            return(blank_plot("Insufficient number of SNPs"))
  #                          }
  #                          
  #                          d <- subset(d, mr_keep)
  #                          index <- d$beta.exposure < 0
  #                          d$beta.exposure[index] <- d$beta.exposure[index] * 
  #                            -1
  #                          d$beta.outcome[index] <- d$beta.outcome[index] * 
  #                            -1
  #                          mrres <- subset(mr_results, id.exposure == d$id.exposure[1] & 
  #                                            id.outcome == d$id.outcome[1])
  #                          mrres$a <- 0
  #                          if ("MR Egger" %in% mrres$method) {
  #                            temp <- mr_egger_regression(d$beta.exposure, 
  #                                                        d$beta.outcome, d$se.exposure, d$se.outcome, 
  #                                                        default_parameters())
  #                            mrres$a[mrres$method == "MR Egger"] <- temp$b_i
  #                          }
  #                          if ("MR Egger (bootstrap)" %in% mrres$method) {
  #                            temp <- mr_egger_regression_bootstrap(d$beta.exposure, 
  #                                                                  d$beta.outcome, d$se.exposure, d$se.outcome, 
  #                                                                  default_parameters())
  #                            mrres$a[mrres$method == "MR Egger (bootstrap)"] <- temp$b_i
  #                          }
  #                          intercept_data <- mrres[!is.na(mrres$a), c("id.exposure", "id.outcome", "a")]
  #                          return(intercept_data)
  #                        })
  #   mrres
  # }
  # p <- A2(mr_results, dat)
  # intercept = p[[1]]
  # mr_result2$intercept = intercept$a
  #---------------
  
  #多效性检验------------
  ple <- mr_pleiotropy_test(dat)
  write.csv(ple,paste0(file, '/ple.csv'), row.names = FALSE)
  
  # 2 散点图-------------
  # p1 <- mr_scatter_plot(mr_results, dat)
  # p1[[1]]
  
  A<-function (mr_results, dat) 
  {
    #requireNamespace("ggplot2", quietly = TRUE)
    requireNamespace("plyr", quietly = TRUE)
    mrres <- plyr::dlply(dat, c("id.exposure", "id.outcome"), 
                         function(d) {
                           d <- plyr::mutate(d)
                           # if (nrow(d) < 2 | sum(d$mr_keep) == 0) {
                           #   #return(blank_plot("Insufficient number of SNPs"))
                           # }
                           # 
                           d <- subset(d, mr_keep)
                           index <- d$beta.exposure < 0
                           d$beta.exposure[index] <- d$beta.exposure[index] * 
                             -1
                           d$beta.outcome[index] <- d$beta.outcome[index] * 
                             -1
                           mrres <- subset(mr_results, id.exposure == d$id.exposure[1] & 
                                             id.outcome == d$id.outcome[1])
                           
                           
                           mrres$a <- 0
                           if ("MR Egger" %in% mrres$method) {
                             temp <- mr_egger_regression(d$beta.exposure, 
                                                         d$beta.outcome, d$se.exposure, d$se.outcome, 
                                                         default_parameters())
                             mrres$a[mrres$method == "MR Egger"] <- temp$b_i
                           }
                           if ("MR Egger (bootstrap)" %in% mrres$method) {
                             temp <- mr_egger_regression_bootstrap(d$beta.exposure, 
                                                                   d$beta.outcome, d$se.exposure, d$se.outcome, 
                                                                   default_parameters())
                             mrres$a[mrres$method == "MR Egger (bootstrap)"] <- temp$b_i
                           }
                           
                           
                           ggplot2::ggplot(data = d, ggplot2::aes(x = beta.exposure, 
                                                                  y = beta.outcome)) + ggplot2::geom_errorbar(ggplot2::aes(ymin = beta.outcome - 
                                                                                                                             se.outcome, ymax = beta.outcome + se.outcome), 
                                                                                                              colour = "grey", width = 0) + ggplot2::geom_errorbarh(ggplot2::aes(xmin = beta.exposure - 
                                                                                                                                                                                   se.exposure, xmax = beta.exposure + se.exposure), 
                                                                                                                                                                    colour = "grey", height = 0) + ggplot2::geom_point() + 
                             ggplot2::geom_abline(data = mrres, ggplot2::aes(intercept = a, 
                                                                             slope = b, colour = method), show.legend = TRUE) + 
                             ggplot2::scale_colour_manual(values = c("#a6cee3", 
                                                                     "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", 
                                                                     "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", 
                                                                     "#6a3d9a", "#ffff99", "#b15928")) + ggplot2::labs(colour = "MR Test", 
                                                                                                                       x = paste("SNP effect on", d$exposure[1]), y = paste("SNP effect on", 
                                                                                                                                                                            d$outcome[1])) + ggplot2::theme(legend.position = "right", 
                                                                                                                                                                                                            legend.direction = "vertical") + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1))+
                             theme_bw() 
                         })
    mrres
  }
  p <- A(mr_results, dat)
  
  
  pdf(paste0(file, "/scatter.pdf"), width = 8, height = 6 )
  print(p[[1]])
  dev.off()
  
  #ggsave('/public/home/zhengxiao/MR_详情页面plot/scatter.jpg', width = 12, height = 8 )
  
  
  # 5 森林图-----------
  mr_outcome_single <- mr_singlesnp(dat)
  
  A5 = function (singlesnp_results, exponentiate = FALSE) 
  {
    res <- plyr::dlply(singlesnp_results, c("id.exposure", "id.outcome"), 
                       function(d) {
                         d <- plyr::mutate(d)
                         if (sum(!grepl("All", d$SNP)) < 2) {
                           return(blank_plot("Insufficient number of SNPs"))
                         }
                         levels(d$SNP)[levels(d$SNP) == "All - Inverse variance weighted"] <- "All - IVW"
                         levels(d$SNP)[levels(d$SNP) == "All - MR Egger"] <- "All - Egger"
                         am <- grep("All", d$SNP, value = TRUE)
                         d$up <- d$b + 1.96 * d$se
                         d$lo <- d$b - 1.96 * d$se
                         d$tot <- 0.01
                         d$tot[d$SNP %in% am] <- 1
                         d$SNP <- as.character(d$SNP)
                         nom <- d$SNP[!d$SNP %in% am]
                         nom <- nom[order(d$b)]
                         d <- rbind(d, d[nrow(d), ])
                         d$SNP[nrow(d) - 1] <- ""
                         d$b[nrow(d) - 1] <- NA
                         d$up[nrow(d) - 1] <- NA
                         d$lo[nrow(d) - 1] <- NA
                         d$SNP <- ordered(d$SNP, levels = c(am, "", nom))
                         xint <- 0
                         if (exponentiate) {
                           d$b <- exp(d$b)
                           d$up <- exp(d$up)
                           d$lo <- exp(d$lo)
                           xint <- 1
                         }
                         ggplot2::ggplot(d, ggplot2::aes(y = SNP, x = b)) + 
                           ggplot2::geom_vline(xintercept = xint, linetype = "dotted") + 
                           ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, 
                                                                xmax = up, size = as.factor(tot), colour = as.factor(tot)), 
                                                   height = 0) + ggplot2::geom_point(ggplot2::aes(colour = as.factor(tot))) + 
                           ggplot2::geom_hline(ggplot2::aes(yintercept = which(levels(SNP) %in% 
                                                                                 "")), colour = "grey") + ggplot2::scale_colour_manual(values = c("black", 
                                                                                                                                                  "red")) + ggplot2::scale_size_manual(values = c(0.3, 
                                                                                                                                                                                                  1)) + ggplot2::theme(legend.position = "none", 
                                                                                                                                                                                                                       axis.text.y = ggplot2::element_text(size = 8), 
                                                                                                                                                                                                                       axis.ticks.y = ggplot2::element_line(size = 0), 
                                                                                                                                                                                                                       axis.title.x = ggplot2::element_text(size = 8)) + 
                           ggplot2::labs(y = "", x = paste0("MR effect size for\n'", 
                                                            d$exposure[1], "' on '", d$outcome[1], "'"))+
                           theme_bw()
                       })
    res
  }
  
  p5 <- A5(mr_outcome_single)
  #p5[[1]]
  
  
  pdf(paste0(file,"/single_forest.pdf"), width = 8, height = 6)
  print(p5[[1]])
  dev.off()
  
  # p22 = p2[["ieu-a-2.ukb-b-14486"]][["data"]]
  # write.csv(p22, "森林图.csv", na="", row.names = FALSE)
  
  
  # 6 漏斗图------------------
  #mr_outcome_single <- mr_singlesnp(dat)
  #p6 <- mr_funnel_plot(mr_outcome_single)
  
  A6 = function (singlesnp_results) 
  {
    res <- plyr::dlply(singlesnp_results, c("id.exposure", "id.outcome"), 
                       function(d) {
                         d <- plyr::mutate(d)
                         if (sum(!grepl("All", d$SNP)) < 2) {
                           return(blank_plot("Insufficient number of SNPs"))
                         }
                         am <- grep("All", d$SNP, value = TRUE)
                         d$SNP <- gsub("All - ", "", d$SNP)
                         am <- gsub("All - ", "", am)
                         ggplot2::ggplot(subset(d, !SNP %in% am), ggplot2::aes(y = 1/se, 
                                                                               x = b)) + ggplot2::geom_point() + ggplot2::geom_vline(data = subset(d, 
                                                                                                                                                   SNP %in% am), ggplot2::aes(xintercept = b, colour = SNP)) + 
                           ggplot2::scale_colour_manual(values = c("#a6cee3", 
                                                                   "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", 
                                                                   "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", 
                                                                   "#6a3d9a", "#ffff99", "#b15928")) + ggplot2::labs(y = expression(1/SE[IV]), 
                                                                                                                     x = expression(beta[IV]), colour = "MR Method") + 
                           ggplot2::theme(legend.position = "top", legend.direction = "vertical")+
                           
                           theme_bw()
                       })
    res
  }
  p6 <- A6(mr_outcome_single)
  
  #dev.off()
  pdf(paste0(file,"/funnel.pdf"), width = 8, height = 6 )
  print(p6[[1]])
  dev.off()
  
  
  
  # ----------------
  # mrres <- plyr::dlply(dat, c("id.exposure", "id.outcome"), 
  #                      function(d) {
  #                        d <- plyr::mutate(d)
  #                        if (nrow(d) < 2 | sum(d$mr_keep) == 0) {
  #                          return(blank_plot("Insufficient number of SNPs"))
  #                        }
  #                        d <- subset(d, mr_keep)
  #                        index <- d$beta.exposure < 0
  #                        d$beta.exposure[index] <- d$beta.exposure[index] * 
  #                          -1
  #                        d$beta.outcome[index] <- d$beta.outcome[index] * 
  #                          -1
  #                        mrres <- subset(mr_results, id.exposure == d$id.exposure[1] & 
  #                                          id.outcome == d$id.outcome[1])
  #                        }
  # )
  
  
  
  
  # A3<-function (mr_results, dat) 
  # {
  #   #requireNamespace("ggplot2", quietly = TRUE)
  #   requireNamespace("plyr", quietly = TRUE)
  #   mrres <- plyr::dlply(dat, c("id.exposure", "id.outcome"), 
  #                        function(d) {
  #                          d <- plyr::mutate(d)
  #                          if (nrow(d) < 2 | sum(d$mr_keep) == 0) {
  #                            return(blank_plot("Insufficient number of SNPs"))
  #                          }
  #                          
  #                          d <- subset(d, mr_keep)
  #                          index <- d$beta.exposure < 0
  #                          d$beta.exposure[index] <- d$beta.exposure[index] * 
  #                            -1
  #                          d$beta.outcome[index] <- d$beta.outcome[index] * 
  #                            -1
  #                        })
  #   #mrres
  #   return(mrres)
  # }
  # 
  # mrres <- plyr::dlply(dat, c("id.exposure", "id.outcome"), 
  #                      function(d) {
  #                        d <- plyr::mutate(d)
  #                        if (nrow(d) < 2 | sum(d$mr_keep) == 0) {
  #                          return(blank_plot("Insufficient number of SNPs"))
  #                        }
  #                        
  #                        d <- subset(d, mr_keep)
  #                        index <- d$beta.exposure < 0
  #                        d$beta.exposure[index] <- d$beta.exposure[index] * 
  #                          -1
  #                        d$beta.outcome[index] <- d$beta.outcome[index] * 
  #                          -1
  #                      })
  # 
  # p <- A3(mr_results, dat)
  # scatter = p[[1]]
  
  
  # 3 敏感性分析Leave-one-out plot----------------------
  mr_outcome_loo <- mr_leaveoneout(dat)
  A2 = function (leaveoneout_results) 
  {
    res <- plyr::dlply(leaveoneout_results, c("id.exposure", 
                                              "id.outcome"), function(d) {
                                                d <- plyr::mutate(d)
                                                if (sum(!grepl("All", d$SNP)) < 3) {
                                                  return(blank_plot("Insufficient number of SNPs"))
                                                }
                                                d$up <- d$b + 1.96 * d$se
                                                d$lo <- d$b - 1.96 * d$se
                                                d$tot <- 1
                                                d$tot[d$SNP != "All"] <- 0.01
                                                d$SNP <- as.character(d$SNP)
                                                nom <- d$SNP[d$SNP != "All"]
                                                nom <- nom[order(d$b)]
                                                d <- rbind(d, d[nrow(d), ])
                                                d$SNP[nrow(d) - 1] <- ""
                                                d$b[nrow(d) - 1] <- NA
                                                d$up[nrow(d) - 1] <- NA
                                                d$lo[nrow(d) - 1] <- NA
                                                d$SNP <- ordered(d$SNP, levels = c("All", "", nom))
                                                print(
                                                  
                                                  ggplot2::ggplot(d, ggplot2::aes(y = SNP, x = b)) + ggplot2::geom_vline(xintercept = 0, 
                                                                                                                         linetype = "dotted") + ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, 
                                                                                                                                                                                     xmax = up, size = as.factor(tot), colour = as.factor(tot)), 
                                                                                                                                                                        height = 0) + ggplot2::geom_point(ggplot2::aes(colour = as.factor(tot))) + 
                                                    ggplot2::geom_hline(ggplot2::aes(yintercept = which(levels(SNP) %in% 
                                                                                                          "")), colour = "grey") + ggplot2::scale_colour_manual(values = c("black", 
                                                                                                                                                                           "red")) + ggplot2::scale_size_manual(values = c(0.3, 
                                                                                                                                                                                                                           1)) + ggplot2::theme(legend.position = "none", axis.text.y = ggplot2::element_text(size = 8), 
                                                                                                                                                                                                                                                axis.ticks.y = ggplot2::element_line(size = 0), 
                                                                                                                                                                                                                                                axis.title.x = ggplot2::element_text(size = 8)) + 
                                                    ggplot2::labs(y = "", x = paste0("MR leave-one-out sensitivity analysis for\n'", 
                                                                                     d$exposure[1], "' on '", d$outcome[1], "'"))+
                                                    
                                                    theme_bw()
                                                  
                                                  
                                                )
                                                
                                              })
    res
  }
  
  p2 <- A2(mr_outcome_loo)
  # p3[[1]]
  #print(p3[[1]])
  #p3 = p3[[1]]
  
  
  pdf(paste0(file,"/leave-one-out.pdf"), width = 8, height = 6 )
  print(p2[[1]])
  dev.off()
  
  
  # ggsave('/public/home/zhengxiao/MR_详情页面plot/leave-one-out.jpg', width = 12, height = 8 )
  # 
  # ggsave("/public/home/zhengxiao/MR_详情页面plot/previous_plot.png",plot = p3, width = 6, height = 4)
  # 
  # png("/public/home/zhengxiao/MR_详情页面plot/previous_plot.png", width = 8, height = 6)
  # p3[[1]]
  # dev.off()
  # 
  # ggsave(p,filename = "iris_box_ggpubr.png")
  
  
  # 4 异质性检验-------------------
  H<-mr_heterogeneity(dat)
  #H
  write.csv(H, paste0(file,'/H.csv'), row.names = FALSE)
  
  
  #3 
  
  if(F){
    tryCatch({
      RadialMR_r <- ivw_radial(r_input = dat, alpha = 0.05,
                               weights = 1, tol = 0.0001, summary = TRUE)
    }, error = function(e) {
      cat("An error has occurred in ivw_radial: ", e$message, "\n")
    })
    
    tryCatch({
      RadialMR_r1 <- egger_radial(r_input = dat, alpha = 0.05,
                                  weights = 1, summary = TRUE)
    }, error = function(e) {
      cat("An error has occurred in egger_radial: ", e$message, "\n")
    })
    
    # 开始PDF设备
    pdf(paste0(file,"/radial.pdf"), width = 12, height = 8 )
    
    # 根据变量存在与否决定绘图逻辑
    if (exists("RadialMR_r") && exists("RadialMR_r1")) {
      
      
      plot_radial(c(RadialMR_r, RadialMR_r1))
      
    } else if (exists("RadialMR_r")) {
      plot_radial(RadialMR_r)
    } else if (exists("RadialMR_r1")) {
      plot_radial(RadialMR_r1)
    } else {
      cat("Neither RadialMR_r nor RadialMR_r1 exists, skipping plot.\n")
    }
    
    # 关闭PDF设备
    dev.off()
    
    
  }
  
  
  if(T){
    tryCatch({
      RadialMR_r <- ivw_radial(r_input = dat, alpha = 0.05,
                               weights = 1, tol = 0.0001, summary = TRUE)
    }, error = function(e) {
      cat("An error has occurred in ivw_radial: ", e$message, "\n")
    })
    
    tryCatch({
      RadialMR_r1 <- egger_radial(r_input = dat, alpha = 0.05,
                                  weights = 1, summary = TRUE)
    }, error = function(e) {
      cat("An error has occurred in egger_radial: ", e$message, "\n")
    })
    
    # 根据变量存在与否决定绘图逻辑
    if (exists("RadialMR_r") && exists("RadialMR_r1")) {
      
      result <- try({
        pdf(paste0(file,"/radial.pdf"), width = 12, height = 8)
        on.exit(dev.off())
        plot_radial(c(RadialMR_r, RadialMR_r1))
      }, silent = TRUE)
      
      if (inherits(result, "try-error")) {
        cat("An error occurred in plotting RadialMR_r and RadialMR_r1: ", result, "\nSkipping plot.\n")
      }
      
    } else if (exists("RadialMR_r")) {
      
      result <- try({
        pdf(paste0(file,"/radial.pdf"), width = 12, height = 8)
        on.exit(dev.off())
        plot_radial(RadialMR_r)
      }, silent = TRUE)
      
      if (inherits(result, "try-error")) {
        cat("An error occurred in plotting RadialMR_r: ", result, "\nSkipping plot.\n")
      }
      
    } else if (exists("RadialMR_r1")) {
      
      result <- try({
        pdf(paste0(file,"/radial.pdf"), width = 12, height = 8)
        on.exit(dev.off())
        plot_radial(RadialMR_r1)
      }, silent = TRUE)
      
      if (inherits(result, "try-error")) {
        cat("An error occurred in plotting RadialMR_r1: ", result, "\nSkipping plot.\n")
      }
      
    } else {
      cat("Neither RadialMR_r nor RadialMR_r1 exists, skipping plot.\n")
    }
    
  }
  
  print('-------before presso------')
  
  #2
  
  #Not enough intrumental variables
  #BetaExposure=dat$beta.exposure   
  #nrow(dat) > length(BetaExposure) + 2# nrow(dat) > length(BetaExposure) + 2
  if (F) {
    
    tryCatch({
      presso_result <- mr_presso(BetaOutcome ="beta.outcome", 
                                 BetaExposure = "beta.exposure", 
                                 SdOutcome ="se.outcome", 
                                 SdExposure = "se.exposure", 
                                 OUTLIERtest = TRUE, 
                                 DISTORTIONtest = TRUE, 
                                 data = dat, 
                                 NbDistribution = 1000, 
                                 SignifThreshold = 0.05)
      
      
      
      
      # presso_result <- mr_presso(BetaOutcome ="beta.outcome", 
      #                            BetaExposure = "beta.exposure", SdOutcome ="se.outcome", 
      #                            SdExposure = "se.exposure", OUTLIERtest =TRUE,DISTORTIONtest = TRUE, 
      #                            data =dat, NbDistribution = 1000, SignifThreshold = 0.05)
      
      
      #capture.output(presso_result, file = "presso_result.csv")
      
      # 整理
      vector3 = c(43, 20, 12)
      
      #1
      index = presso_result[["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]]
      vector <- rep(0, length(dat$SNP))
      #for(i in index){vector[index] <- 1}
      for(i in index){vector[i] <- 1}
      
      
      SNP <- dat$SNP
      RSSobs <- presso_result[["MR-PRESSO results"]][["Outlier Test"]]$RSSobs
      if(length(RSSobs) == 0) {
        RSSobs <- rep(NA, length(SNP))
      }
      
      Pval <- presso_result[["MR-PRESSO results"]][["Outlier Test"]]$Pvalue
      if(length(Pval) == 0) {
        Pval <- rep(NA, length(SNP))
      }
      # 现在RSSobs和Pval都有与SNP相同的长度（13），可以创建数据框
      summary  <- data.frame(SNP = SNP, RSSobs = RSSobs, Pval = Pval)
      #2
      # summary = data.frame(SNP=dat$SNP, RSSobs=presso_result[["MR-PRESSO results"]][["Outlier Test"]]$RSSobs, Pval =presso_result[["MR-PRESSO results"]][["Outlier Test"]]$Pvalue )
      summary$Outliers = vector
      
      
      # 3. 
      globalRSSobs = presso_result[["MR-PRESSO results"]][["Global Test"]][["RSSobs"]]
      # if(length(globalRSSobs ) == 0) {
      #   globalRSSobs  <- rep(NA, length(SNP))
      # }
      # 
      global = presso_result[["MR-PRESSO results"]][["Global Test"]][["Pvalue"]]
      # if(length(global  ) == 0) {
      #   global  <- rep(NA, length(SNP))
      # 
      
      distortion_test_pval= presso_result[["MR-PRESSO results"]][["Distortion Test"]][["Pvalue"]]
      
      # 使用tibble创建数据框
      all <- dplyr::tibble(
        SNP = "All",
        RSSobs = globalRSSobs,
        Pval = global,
        Outliers = NA,
        Distortion_Test_Pval = if(length(distortion_test_pval) == 0) NA else distortion_test_pval
      )
      
      
      
      # all = data.frame(SNP='All', RSSobs=globalRSSobs ,Pval=global, Outliers=NA,"Distortion_Test_Pval"=distortion_test_pval)
      
      # 4.
      vector2 <- rep(NA, length(dat$SNP))
      Distortion_Test = data.frame("Distortion_Test_Pval"=vector2)
      
      #5
      summary = cbind(summary,Distortion_Test)
      all = rbind(all, summary)
      write.csv(all, paste0(file,'/mrpresso.csv'), row.names = FALSE,na = "")
      
      
    }, error = function(e) {
      cat("An error has occurred: ", e$message, "\n")
      # 在这里你可以定义当错误发生时要执行的操作
      # 如果你只是想打印一个消息然后继续，你不需要做更多的事情
    })
    
  }
  
}

# exposure_file = exposure_file[10]
# 并行处理-----------------------------


#exposure_dat= read.csv(paste0('/public/home/zhengxiao/mqtl/goDMC/cgfiles-add-rsid3-5e8-format-clump/',exposure_file[1]))
# 预先读取所有 exposure_file 到一个列表中
# exposure_files_list <- lapply(exposure_file, function(file_name) {
#   full_path <- paste0(address1, file_name)
#   data <- data.table::fread(full_path)
#   exposure_id <- gsub('.csv','', file_name)
#   data$id.exposure <- exposure_id
#   return(data)
# })
# 
# # 将文件名（不包含扩展名）作为列表的名称，方便后续访问
# names(exposure_files_list) <- gsub('.csv', '', exposure_file)


#实验
#exposure_dat = read.csv('/public/home/chexiaohui/有eaf肠道菌群merge/finland-GCST90032206.csv')


MR_function = function(exposure_dat, outcome_id, df_batch, namematch, namematch2, address1){
  # exposure_id  <- gsub('.csv','',exposure_file)
  # address = paste0(address1, exposure_file) # 修改
  # exposure_dat = data.table::fread(address)
  #exposure_dat$id.exposure =  exposure_id
  exposure_id = exposure_dat$id.exposure[1]
  
  # if(length(which(namematch2$id==exposure_id))>0){
  #   exposure_dat$exposure =  namematch2$trait[which(namematch2$id==exposure_id)]
  # }else{
  #   exposure_dat$exposure =exposure_id
  # }
  
  
  # id_sample = namematch2$sample_size[which(namematch2$id==exposure_id)]
  
  id_sample = exposure_dat$samplesize.exposure[1]
  
  if(!is.na(exposure_dat$eaf.exposure[1])){
    if(length(id_sample)!=0 && !is.na(id_sample)[1] && id_sample[1]>0){
      #计算F统计值---
      exposure_dat$R2<- 2*(1-exposure_dat$eaf.exposure)*exposure_dat$eaf.exposure*(exposure_dat$beta.exposure)^2
      exposure_dat$F<- (exposure_dat$R2)/(1-exposure_dat$R2)*(id_sample-2)
      
      #保证F大于10
      exposure_dat <- exposure_dat[exposure_dat$F > 10,]
      #exposure_dat<- subset(exposure_dat,F>10)
    }
  }
  
  
  if(nrow(exposure_dat) > 1){
    # dat <- df_batch[SNP %in% exposure_dat$SNP]
    #将 outcome 数据按 exposure SNP 做匹配
    dat <- df_batch[df_batch$SNP %in% exposure_dat$SNP,]
    
    dat = as.data.frame(dat)
    
    if(nrow(dat)>1){
      
      dat$id = outcome_id
      dat$trait = trait
      
      outcome_dat <- TwoSampleMR::format_data(
        dat,
        snps = exposure_dat$SNP,
        #phenotype_col = dat$trait[1],
        type = "outcome",
        snp_col = "SNP",
        beta_col = "beta",
        se_col = "se",
        eaf_col = "eaf",
        effect_allele_col = "effect_allele",
        other_allele_col = "other_allele",
        pval_col = "pval",
        samplesize_col = "samplesize",
        
      )
      
      outcome_dat$outcome = trait
      outcome_dat$id.outcome = outcome_id
      
      dat <- TwoSampleMR::harmonise_data(exposure_dat = exposure_dat,
                                         outcome_dat = outcome_dat
                                         
      )
      
      
      #dat<- subset(dat,pval.outcome>=1e-05) #修改的地方
      #剔除在结局中显著关联（P < 1e-5）的 SNP，保留不显著的。
      dat = dat[dat$pval.outcome>=1e-02,]
      #对mr——keeep进行筛选（raps方法独有）
      dat <- subset(dat, mr_keep %in% TRUE)   
      
      # result1 <- TwoSampleMR::mr(dat, method_list = 'mr_ivw')
      
      if(nrow(dat)>1){
        
        result = TwoSampleMR::mr(dat, method_list = c('mr_raps','mr_wald_ratio','mr_ivw','mr_ivw_mre','mr_ivw_fe','mr_simple_mode'
                                                      ,'mr_egger_regression','mr_simple_median'))
        #回到源代码
        if(nrow(result)>0){
          
          #测试为data2
          dat$outcome = result$outcome[1]
          dat$id.outcome = result$id.outcome[1]
          dat$exposure = result$exposure[1]
          dat$id.exposure = result$id.exposure[1]
          
          
          
          
          rslt <- '/data/chexiaohui/nas230/cxh/gut_disease/result_20250908/helan/1e5/'#修改的地方---------!----------------
          if(!dir.exists(paste0(rslt,outcome_id))){dir.create(paste0(rslt, outcome_id))}
          rslt <- paste0(rslt,outcome_id)
          if(!dir.exists(paste0(rslt, '/',exposure_id))){dir.create(paste0(rslt, '/',exposure_id))}
          rslt <- paste0(rslt,'/',exposure_id)
          
          # data.table::fwrite(result, file = paste0(rslt, '/mr_result.csv'))
          #data.table::fwrite(dat, file = paste0(rslt, '/dat.csv'))
          
          #data.table::fwrite(result1, file = paste0(rslt, '/mr_result_ivw.csv'),row.names = F)
          
          # result<-TwoSampleMR::generate_odds_ratios(result)
          result$b = as.numeric(result$b)
          result$lo_ci <- result$b - 1.96 * result$se
          result$up_ci <- result$b + 1.96 * result$se
          for(i in 1:nrow(result)){
            if(!is.na(result$b[i]) && !is.nan(result$b[i]) && result$b[i]>20){
              result$b[i]=20
            }
          }
          result$or <- exp(result$b)
          
          
          # result <- result[, c(1:2, 4, 3, 5:9, 12)]
          
          data.table::fwrite(result, file = paste0(rslt, '/mr_result.csv'),row.names = F)
          data.table::fwrite(dat, file = paste0(rslt, '/dat.csv'),row.names = F)
          
          
          plotall(rslt, result, dat)
          
          
          print('-------finish-------')
          return(result)
          
        }
      }
    }
  }
  
}





# for( i in start:end){
#   print(paste0("-------------------",i,"-------------------"))
#   outcome_file <- params[i,]$file  # R中的索引从1开始
#   outcome_id = params[i,]$id
#   df_batch <- data.table::fread( outcome_file, select =  c("SNP", "beta", "eaf","se","pval","effect_allele","other_allele"))
#   parallel::mclapply(exposure_file, function(x) MR_function(x, outcome_id, df_batch, namematch, namematch2, address1), mc.cores= 13)
#   
# }


#i = start----------------------
# if(start < end){
#   for(i in start:end){
#     ivw = data.frame()
#     print(paste0("-------------------",i,"-------------------"))
#     outcome_file <- params[i,]$file  # R中的索引从1开始
#     outcome_id = params[i,]$id
#     
#     trait = 'trait'
#     #outcome_id = "DGWAS-1005"
#     
#     if(grepl('DGWAS', outcome_id)){
#       trait = namematch$phenotype[which(namematch$GWASID==outcome_id)]
#     }else{
#       trait = namematch$phenotype[which(namematch$phenocode==outcome_id)]
#     }
#     
#     
#     # 读取数据表
#     df_batch <- data.table::fread(outcome_file,nrows=2)
#     
#     # 检查是否存在指定列
#     required_columns <- c("SNP", "beta", "eaf", "se", "pval", "effect_allele", "other_allele")
#     if(all(required_columns %in% colnames(df_batch))) {
#       df_batch <- data.table::fread(outcome_file, select =  c("SNP", "beta", "eaf","se","pval","effect_allele","other_allele"))
#       
#       
#       results_list <- parallel::mclapply(exposure_files_list, function(x) MR_function(x, outcome_id, df_batch, namematch, namematch2, address1), mc.cores= 7)
#       results_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, results_list)
#       ivw <- do.call(rbind, results_list)
#       
#       data.table::fwrite(ivw,row.names=F, file = paste0('/public/home/zhengxiao/MR_result_new3/eqtl-dis/5e8ivw/', i,'.csv'))
#     }
#   }
# }

# da = data.frame(time=timeall)
# da$id = c(1:nrow(da))
# -----------------------

#for(i in task_id){
#i=task_id
print(paste0("-------------------",i,"-------------------"))
#i=1
outcome_file <- params[i,]$file  # R中的索引从1开始
outcome_id = params[i,]$id



trait = 'trait'
#outcome_id = "DGWAS-1005"

if(grepl('DGWAS', outcome_id)){
  trait = namematch$phenotype[which(namematch$GWASID==outcome_id)]
}else{
  trait = namematch$phenotype[which(namematch$phenocode==outcome_id)]
}

# 读取数据表
#df_batch <- data.table::fread(outcome_file, nrows=5)

# 检查是否存在指定列
#required_columns <- c("SNP", "beta", "eaf", "se", "pval", "effect_allele", "other_allele")
# all(required_columns %in% colnames(df_batch))
if(T) {
  
  df_batch <- data.table::fread(outcome_file, select =  c("SNP", "beta", "eaf","se","pval","effect_allele","other_allele"))
  
  # timeall = c()
  results_list = data.frame()
  results_list = parallel::mclapply(exposure_files_list, function(x) MR_function(x, outcome_id, df_batch, namematch, namematch2), mc.cores= 1)
  
  # for(x in exposure_file3){
  #   tmp = MR_function(x, outcome_id, df_batch, namematch, trait)
  #   results_list = rbind(results_list, tmp)
  # }
  results_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, results_list)
  ivw <- do.call(rbind, results_list)
  
  if (!is.null(ivw) && nrow(ivw) > 0) {}
  # data.table::fwrite(ivw,row.names=F, file = paste0('/public/home/zhengxiao/MR_result_new3/mqtldis/5e8ivw/', outcome_id,'.csv'))
  # 文件路径
  file_path <- paste0('/data/chexiaohui/nas230/cxh/gut_disease/result_20250908/helan/1e5ivw/', outcome_id, '.csv')
  
  # 检查文件是否存在
  if (file.exists(file_path)) {
    # 读取旧数据
    old_data <- fread(file_path)
    # 追加新数据
    new_data <- rbind(old_data, ivw)
  } else {
    # 如果文件不存在，直接使用新数据
    new_data <- ivw
  }
  
  # 保存数据
  fwrite(new_data, file = file_path, row.names = FALSE)
  
  
}
#}


# 加载ggplot2包----------------------
# library(ggplot2)
# 
# # 使用ggplot2绘制折线图
# ggplot(da, aes(x=id, y=time)) + geom_line() + geom_point() +
#   xlab("ID") + ylab("Time") + ggtitle("ID vs Time")

# t1 = Sys.time()
# for(i in 1:5){
#   print(i)
#   MR_function(exposure_file[i], outcome_id, df_batch,namematch, namematch2, address1)
# }
# t2 = Sys.time()
# print(paste0('time:', t2-t1)) 
