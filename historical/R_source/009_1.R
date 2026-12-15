# 输入数据
data = read.csv('X:/application/dis-dis/gasto-vascular/1101-34row-bar.csv')
data = TwoSampleMR::generate_odds_ratios(data)

for(i in 1:nrow(data)){
  if(data$FDR2[i]>0.01 & data$FDR2[i]<0.05){
    data$p[i] = '*'
  }else if( data$FDR2[i]<0.01 & data$FDR2[i]>0.001){
    data$p[i] = '**'
  }else if( data$FDR2[i]<0.001 & data$FDR2[i]>0.0001){
    data$p[i] = '***'
  }else if( data$FDR2[i]<0.0001){
    data$p[i] = '****'
  }
}



write.csv(data, row.names = F, file='X:/application/dis-dis/gasto-vascular/1101-34row-bar.csv')

data = read.csv('X:/application/dis-dis/gasto-vascular/1101-34row-bar.csv')


color = c("#e7a40e", "#EDC949","#78bee5", '#7C96E2',"#1c6891", "#a59d70","#4f4a30")

num = data.frame(table(data$group))
num$group_col = color[1:nrow(num)]
colnames(num)[1] = 'group'

data2 = left_join(data, num , by='group')

data = data2
colnames(data)[12] = 'med'


#添加背景复刻
setwd('此处设置你的工作目录以读取文件和导出图片')
data<-read.csv("Phylogenetic diversity.csv")
library(ggplot2)
data$id.outcome<-factor(data$id.outcome, levels = rev(data$id.outcome)) #将类别转换为因子类型，由于R语音默认为按首字母进行排序，因此我们手动设置顺序，即可自定义Y轴顺序
#rev()为倒置函数，因为绘图默认从下往上绘制，而我们的数据是从上往下的，因此需要倒置一下。

#此处绘制左侧的图
p.left<-ggplot(data,aes(color = FDR2,x = or , xmin = or_lci95, xmax = or_uci95 , y = id.outcome))+
  geom_pointrange(size=0,fatten = 0)+ #代码中有两处geom_pointrange，此处的代码参数设置为0，是为了避免报错和使背景色块位于误差棒下面
  scale_color_manual(values = c("#95c9e5", "#0767a9", "#ce5f06", "#febc84"))+ #设置颜色
  theme_bw()+ #设置经典主题
  coord_cartesian(xlim = c(0, 2))+ #控制显示范围
  xlab("Warming effect size")+ #X轴标题
  ylab("")+ #Y轴标题，此处设置为空值
  ggtitle("Phylogenetic diversity") + #主标题
theme(
  legend.position = "none", #删除图例，由于分类信息中的大于等于号/小于等于号符号无法识别，因此后面手动画图例。或者你可以修改分类信息，后面通过AI调整
  axis.text.y = element_text(color = rev(data$trait)), #设置Y轴字体颜色
  axis.ticks.x = element_blank(), # 删除X轴刻度
  axis.ticks.y = element_blank(), # 删除Y轴刻度
  plot.title = element_text(size = 10 , face = "bold") #设置标题大小
)+
  #添加背景颜色
  annotate("rect", xmin = -2, xmax = 1, ymin = 0, ymax = 3.5, alpha = .6, fill = "#dddcc7")+ #添加背景色块
  annotate("rect", xmin = -2, xmax = 1, ymin = 3.5, ymax = 8.5, alpha = .6, fill = "#eceddf")+ #添加背景色块
  annotate("rect", xmin = -2, xmax = 1, ymin = 8.5, ymax = 11.5, alpha = .6, fill = "#bae7fa")+ #添加背景色块
  annotate("rect", xmin = -2, xmax = 1, ymin = 11.5, ymax = 14.5, alpha = .6, fill = "#e8f5fd")+ #添加背景色块
  annotate("rect", xmin = -2, xmax = 1, ymin = 14.5, ymax = 28.5, alpha = .6, fill = "#fef4e8")+ #添加背景色块
  geom_text(aes(label = Sign.left,y = ID, x = L95Cl-0.15), vjust = 0.7, color = "#0767a9")+ #添加左侧置信度星号
  geom_text(aes(label = Sign.right,y = ID, x = H95Cl+0.15), vjust = 0.7, color = "#0767a9")+ #添加右侧置信度星号
  scale_x_continuous(breaks = c(-1.5,-1,-0.5,0,0.5))+ #设置X轴刻度
  geom_pointrange(
    size=1, # 控制线的宽度
    fatten = 0.6)+  #此处为真正的绘制森林图代码！！！！！！！！！！！！！！！！！
  geom_vline(xintercept = 0, color = "black",size = 0.4) #添加直线

p.left

# 手动绘制图例，创建颜色向量和分类名向量
colors <- c("#ce5f06", "#febc84", "#0767a9", "#95c9e5")
names <- c("Positive effect (P<0.05)", "Positive effect (P≥0.05)", "Negative effect (P<0.05)", "Negative effect (P≥0.05)")


# 绘制图例
pdf("plot.legend.pdf",width = 6.5,height = 6.0)
plot.new()
legend("top",legend = names, col = colors, pch = 19, horiz = F, pt.cex = 2,  box.lwd = 0, box.col = "transparent")
dev.off()
#不清楚为什么R语言预览可以显示大于等于号/小于等于号，绘制后却不显示，不过问题不大，在AI中修改




#拼图，此处我们直接使用两次左侧的图(为了偷懒)，如果应用于项目，您需要自己复制并需改代码，相信你可以的！
library(gridExtra) #拼图R包
pdf("plot.result.pdf",width = 6.5,height = 6.0)
grid.arrange(p.left, p.left, ncol = 2,widths = c(1, 1))
dev.off()