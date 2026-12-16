rm(list=ls()) # X:/application/dis-dis/UKBbank/25-1-21final/森林图—ukb结果合并.R
gc()

result1 = read.csv('X:/application/dis-dis/UKBbank/25-1-21final/25-1-22-合并.csv',header = FALSE)
df = TwoSampleMR::generate_odds_ratios(df)
df$P.adjust = p.adjust(df$p.value, method = 'bonferroni')
write.csv(df, row.names = F, file ='X:/application/dis-dis/UKBbank/25-1-21final/25-1-22-合并.csv' )

change = function(i){
  i = as.numeric(i)
  if(is.numeric(i)){
    if(i < 0.001){
      i = '< 0.001'
    }else{
      i = round(i, 3)
    }
  }
  return(i)
}

# 构造数据
# install.packages('forestplot')
library(forestplot)
# result1 = read.csv('X:/application/dis-dis/file/241126gas-metal/MR result forest plot.csv', header = FALSE)


V12=unlist(lapply(result1$V12[2:6], change))
V12 = c('P.adjust', V12)
result1$V13 = V12

CI<- sprintf("%.2f [%.2f - %.2f]",as.numeric(result1$V9[2:6]), as.numeric(result1$V10[2:6]), as.numeric(result1$V11[2:6]))
CI = c('OR (95% CI)', CI)
result1$V14 = CI

result1$V9[2:6] = round(as.numeric(result1$V9[2:6]), 2)
result1$V10[2:6] = round(as.numeric(result1$V10[2:6]), 2)
result1$V11[2:6] = round(as.numeric(result1$V11[2:6]), 2)




#创建森林图(forestplot)并存储在fig3_1变量中
fig<-forestplot(
  result1[,c( 2, 13,14 )],#需要显示在森林图中的列
  mean=result1[,9],#均值列（HR），它将显示为森林图的小方块或其他形状
  lower=result1[,10],#95%置信区间的下限数据列
  upper=result1[,11],#95%置信区间的上限数据列
  zero=1,#均值为1时的参考线，也就是零线
  boxsize=0.15,#方框的大小
  graph.pos="right",#森林图在右侧显示
  hrzl_lines=list(#水平线样式的设置
    "1"=gpar(lty=1,lwd=2),#均值线
    "2"=gpar(lty=2),#下限和上限之间的虚线
    "7"=gpar(lwd=2,lty=1)#下限和上限线 ,columns=c(1:4) 
  ),
  graphwidth=unit(.25,"npc"),#森林图的宽度
  #  xlab="\n 插播一条广告！\n 要知道出品，必属精品！",#x轴标签
  xticks=c(1,2.5),#x轴刻度
  #判断是否为汇总行，汇总行就是连续变量或者分类变量名所在的行，可以加粗让它显眼一点，好看的！
  is.summary=c(T,F,F,F,F,F,F),
  txt_gp=fpTxtGp(#文本样式的设置http://127.0.0.1:14757/graphics/plot_zoom_png?width=897&height=900
    label=gpar(cex=0.8),#标签的大小
    ticks=gpar(cex=1),#刻度标记的大小
    xlab=gpar(cex=0.9),#x轴标签的大小
    title=gpar(cex=1.2)#标题的大小
  ),
  lwd.zero=2,#均值线的宽度
  lwd.ci=1.5,#置信区间线的宽度
  lwd.xaxis=2,#x轴线的宽度
  lty.ci=1.5,#置信区间线的样式
  ci.vertices=T,#是否显示置信区间的顶点
  ci.vertices.height=0.2,#置信区间顶点的高度
  clip=c(0.1,16),#x轴的截断范围 here!
  ineheight=unit(18,'mm'),#森林图内线的高度
  line.margin=unit(18,'mm'),#森林图线的边距
  colgap=unit(10,'mm'),#森林图中方框的间距
  fn.ci_norm="fpDrawDiamondCI",#置信区间的形状（这里是钻石形）
  title="Multivariable regression analysis results",#森林图的标题
  col=fpColors(#颜色设置
    box="blue4",#方框颜色
    lines="blue4",#线条颜色
    zero="black"#均值为0时的颜色
  )
)

fig

#创建森林图(forestplot)并存储在fig3_1变量中
fig<-forestplot(
  result1[,c(5, 2, 18,19)],#需要显示在森林图中的列
  mean=result1[,14],#均值列（HR），它将显示为森林图的小方块或其他形状
  lower=result1[,15],#95%置信区间的下限数据列
  upper=result1[,16],#95%置信区间的上限数据列
  zero=1,#均值为1时的参考线，也就是零线
  boxsize=0.3,#方框的大小
  graph.pos="right",#森林图在右侧显示
  hrzl_lines=list(#水平线样式的设置
    "1"=gpar(lty=1,lwd=2),#均值线
    "2"=gpar(lty=2),#下限和上限之间的虚线
    "14"=gpar(lwd=2,lty=1,columns=c(1:4))#下限和上限线
  ),
  graphwidth=unit(.25,"npc"),#森林图的宽度
  xlab="\n 插播一条广告！\n 要知道出品，必属精品！",#x轴标签
  xticks=c(-0.5,1,3,5,7,9),#x轴刻度
  #判断是否为汇总行，汇总行就是连续变量或者分类变量名所在的行，可以加粗让它显眼一点，好看的！
  is.summary=c(T,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F,F),
  txt_gp=fpTxtGp(#文本样式的设置
    label=gpar(cex=0.8),#标签的大小
    ticks=gpar(cex=1),#刻度标记的大小
    xlab=gpar(cex=0.9),#x轴标签的大小
    title=gpar(cex=1.2)#标题的大小
  ),
  lwd.zero=1,#均值线的宽度
  lwd.ci=1.5,#置信区间线的宽度
  lwd.xaxis=2,#x轴线的宽度
  lty.ci=1.5,#置信区间线的样式
  ci.vertices=T,#是否显示置信区间的顶点
  ci.vertices.height=0.2,#置信区间顶点的高度
  clip=c(0.1,8),#x轴的截断范围
  ineheight=unit(8,'mm'),#森林图内线的高度
  line.margin=unit(8,'mm'),#森林图线的边距
  colgap=unit(6,'mm'),#森林图中方框的间距
  fn.ci_norm="fpDrawDiamondCI",#置信区间的形状（这里是钻石形）
  title="多因素Cox回归森林图",#森林图的标题
  col=fpColors(#颜色设置
    box="blue4",#方框颜色
    lines="blue4",#线条颜色
    zero="black"#均值为0时的颜色
  )
)
fig
