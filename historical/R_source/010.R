library(ggplot2)

# 构造数据：
min <- round(runif(28, -1, 0.7), 2)
sd <- round(runif(28, 0.2, 0.3), 2)
max <- min+sd
med <- (min+max)/2

x = c('Acidobactenia', 'Actinobacteria', 'Bacteroidetes', 'Chlamydiae', 'Chloroflexi', 'Firmicutes', 'Gemmatimonadetes', 'Nitrospirae', 'Planctomycetes', 'a-Proteobacteria', 'B-Proteobacteria', 'y-Proteobacteria', '6-Proteobacteria', 'Verrucomicrobia', 'Ascomycota', 'Basidiomycota', 'Mortierellomycota', 'AMF', 'Plant pathogen', 'Saprotroph', 'Cercozoa', 'Ciliophora', 'Conosa', 'Lobosa', 'Ochrophyta', 'Consumer', 'Phototroph', 'Parasite')


data <- as.data.frame(cbind(min, med, max))

data$x <- factor(data$x,levels = rev(data$x))

data$group <- paste0("group", c(rep(1, 14), rep(2, 3),
                                rep(3, 3), rep(4, 5),
                                rep(5, 3)))
data$group_col <- c(rep("#e7a40e", 14), rep("#78bee5", 3),
                    rep("#1c6891", 3), rep("#a59d70", 5),
                    rep("#4f4a30", 3))

data$p <- c(rep("", 5), rep("*", 8),
            rep("**", 9), rep("***", 6))[sample(1:28)]

data$p_col[which(data$p != "" & data$med > 0)] <- "Postive effect(P<0.05)"
data$p_col[which(data$p == "" & data$med > 0)] <- "Postive effect(P>=0.05)"
data$p_col[which(data$p != "" & data$med <= 0)] <- "Negtive effect(P<0.05)"
data$p_col[which(data$p == "" & data$med <= 0)] <- "Negtive effect(P>=0.05)"

head(data)
#     min    med   max              x  group group_col   p                   p_col
# 1  0.17  0.320  0.47  Acidobacteria group1   #e7a40e   *  Postive effect(P<0.05)
# 2  0.33  0.430  0.53 Actinobacteria group1   #e7a40e     Postive effect(P>=0.05)
# 3 -0.75 -0.645 -0.54  Bacteroidetes group1   #e7a40e  **  Negtive effect(P<0.05)
# 4 -0.81 -0.695 -0.58     Chlamydiae group1   #e7a40e  **  Negtive effect(P<0.05)
# 5 -0.73 -0.625 -0.52    Chloroflexi group1   #e7a40e ***  Negtive effect(P<0.05)
# 6  0.03  0.150  0.27     Firmicutes group1   #e7a40e   *  Postive effect(P<0.05)


ggplot(data)+
  # 0轴竖线：
  geom_hline(yintercept = 1, linewidth = 0.3)+
  # 线条：
  geom_linerange(aes(x, ymin = min, ymax = max, color = p), show.legend = F)+
  # 散点：
  geom_point(aes(x, med, color = p)) +
  # 显著性：
  geom_text(aes(x, y = max + 0.05, label = p, color = p), show.legend = F)+
  # 颜色：
  # scale_color_manual(name = "",
  #                    values = c("****" = "#d55e00",
  #                               "***" = "#ffbd88",
  #                               "**" = "#0072b2",
  #                               "*" = "#7acfff"))+
  # 背景色：
  annotate("rect",
           xmin = c(0,  3.5, 8.5, 14.5, 20.5, 29.5, 31.5),
           xmax = c(3.5,8.5, 14.5,20.5, 29.5, 31.5, 33.5),
           ymin = 1, ymax = 2, alpha = 0.2, fill = rev(unique(data$group_col))) +
  # 调整x轴拓宽：
  scale_y_continuous(expand = c(0,0))+
  xlab("")+
  ylab("OR")+
  theme_bw()+
  theme(axis.text.y = element_text(color = rev(data$group_col)))+
  coord_flip()

ggsave("plots.pdf", height = 6, width = 6)




