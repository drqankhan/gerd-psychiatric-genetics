# gpt cox prospective study---------
# X:/application/dis-dis/UKBbank/analysiscode.R
rm(list=ls())
gc()


all_data = data.frame()
# 1  preprepare data-----
library(dplyr)
## prepare depression phq-9 2020------
dep = read.csv('X:/application/dis-dis/UKBbank/raw_files/depression.csv')
rownames(dep) = dep$Participant.ID
dep = dep[,-1]

dep <- dep %>%
  mutate(across(everything(), ~ case_when(
    . == -818 ~ NA_real_,
    . == -524 ~ 3,
    . == -523 ~ 2,
    . == -522 ~ 1,
    . == -521 ~ 0,
    TRUE ~ .
  )))

# dep = na.omit(dep)
# dep = -dep-521
dep$score = rowSums(dep)


# dep2 = -dep[!is.na(dep$Little.interest.or.pleasure.in.doing.things.over.the.last.two.weeks),]-521
# dep2$Participant.ID = -dep2$Participant.ID
# dep2$phq_9 = apply(dep2[-1],1, sum)

#value = dep2$phq_9

dep$dep2020 <- cut(
  dep$score,
  breaks = c(-Inf, 4, 9, 14, 19, Inf),
  labels = c("normal",
             "Minimal Symptoms", 
             "Minor depression/Dysthymia/Major Depression, mild", 
             "Major depression, moderately severe", 
             "Major Depression, severe")
)
## 1
dep <- dep %>%
  mutate(dep2020_binary = ifelse(dep2020 == "normal", 0, 1))
## 2 
# dep <- dep %>%
#   mutate(dep2020_binary = ifelse(dep2020 == "normal" | dep2020 =='Minimal Symptoms', 0, 1))

dep$ID = as.numeric(rownames(dep))
dep = dep[,c(12,13)]
colnames(dep)[1] = 'dep2020'
write.csv(dep2, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/depression2_phq-9.csv')

# dep2 = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-31_dep2022_noncode.csv')


##prepare depression 2022------
df = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-31_dep2022_noncode.csv')
rownames(df)= df$Participant.ID
df = df[,-1]
df$dep2022 = ifelse(df$Mental.health.conditions.ever.diagnosed.by.a.professional!='', ifelse(grepl('Depression',df$Mental.health.conditions.ever.diagnosed.by.a.professional), 1, 0), NA)
df$ID = as.numeric(rownames(df))
dep2022 =df[,c(4,5)]

write.csv(df, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/depression_2012_phq-4.csv')


#  merge dep2020 + 2022-----

all = merge(dep, df, by='ID')
all2 = merge(all, dep2012, by='ID')
colnames(all2)[2:4] = c('dep2020', 'dep2022','dep2012')


all = merge(dep, dep2022, by='ID')


#  merge dep2020 + 2012------
# df2 = df2[,c(8:11)]
# dep2$ID = rownames(dep2)
# df2$ID = rownames(df2)
# dep_merge = merge(dep2, df2, by='ID')
# 


## GRED----------
df2  = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-30 GRED.csv')
# df2 = GRED_all 
# df2 = na.omit(df)
head(df)
library(dplyr)
library(tidyr)
# 使用 separate 函数拆分日期
df3 <- df2 %>%
  separate(Date.K21.first.reported..gastro.oesophageal.reflux.disease., into = c("Year", "Month", "Day"), sep = "-")

# df4 = df3[df3$Year<2012,]
# write.csv(df4, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/GRED_less 2012.csv')

# get GRED
df3$Year = as.numeric(df3$Year)

# 1 
df4 <- df3 %>%
  mutate(GRED = ifelse(!is.na(Year), ifelse(Year<2020 & Year>2014,1,0), NA))

# 2 
# df4 <- df3 %>%
#   mutate(GRED = ifelse(!is.na(Year), ifelse(Year<2012 & Year>2008,1, 0 ), NA))

# 3
df4 <- df3 %>%
  mutate(GRED = case_when(
    is.na(Year) ~ 0,
    Year > 2014 & Year < 2020 ~ 1,
    Year <= 2014 ~ -1,
    Year >= 2020 ~ 2,
    TRUE ~ 0
  ))

df4 = df4[,c(1, 6)]
colnames(df4)[1] = 'ID'

## merge + GRED----------
all = all2
all$ID = as.numeric(all$ID)
df4$ID = as.numeric(df4$ID)

merge_all = merge(df4, all, by='ID')

merge_all = left_join(df4, dep_merge, by='ID')
write.csv(merge_all, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/merge_3_allID_250603.csv',na='')

# 直接读
rm(list=ls())
gc()
merge_all = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/merge_3_allID_250603.csv')

## merge dep2012 + GRED-----------
dep_2012 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/depression_2012_phq-4.csv')
dep_2012 = dep_2012[,c(1, 9:11)]
GRED = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/GRED_less 2012.csv')
GRED2 = data.frame(GRED$Participant.ID, GRED=1)
colnames(GRED2)[1] = 'Participant.ID' 
GRED2 =  merge(GRED, df2, by='Participant.ID')


# both = intersect(GRED$Participant.ID, df2$Participant.ID)
# 
# both = data.frame(GRED_all$Participant.ID, df2$Participant.ID)


together = left_join(dep_2012, GRED2, by='Participant.ID')
together[is.na(together)] = 0

together2 = together[together$depression==0 | together$depression.anxiety.disorders==0 ,]
write.csv(together2, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/merge_GRED+dep2012.csv')

## + dep2020-----------
df1 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/merge_GRED+dep2012.csv')
dep2020 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/depression2_phq-9.csv')
dep2020 = dep2020[,c(1,12)]
colnames(dep2020)[2] = 'depression2020'

df2 = merge(df1, dep2020, by='Participant.ID')

both = intersect(df1$Participant.ID, dep2020$Participant.ID)

both2 = intersect(dep$Participant.ID, df1$Participant.ID)

example = merge(df1, dep, by='Participant.ID')


# 2 analysis ------------

library(survival)
data = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/merge_3_allID.csv')
covar = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-26-data_participant-cor-basic.csv')


# prepare psysical--------- 
co_psy = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-31_cor_psysical activity.csv')
rownames(co_psy)= co_psy$Participant.ID
co_psy = co_psy[,-1]
co_psy$times = rowSums(co_psy)
co_psy$Physical_activity = ifelse(co_psy$times<0, NA, co_psy$times)
co_psy$ID = as.numeric(rownames(co_psy))
co_phy = co_psy[,c(4,5)]


# both = intersect(data5$ID, covar$Participant.ID)

data = merge_all



# 准备数据
# 502131--156326
data2 <- data %>%
  filter(!is.na(GRED) & !is.na(dep2022) & !is.na(dep2020))
# 22665
data3 <- data2 %>%
  filter(dep2020==0 & (GRED==1 | GRED == 0))

# 合并协变量
covar2 = covar[,c(1:8)]
colnames(covar2) = c('ID','Age','Gender','TDI','BMI','Smoking','Alcohol','Ethnic')
covar3 = merge(covar2, co_phy, by = 'ID')


data6 = merge(data3, covar3)

# 19355
data7 <- data6 %>%
  filter(Ethnic==1001)

# 
# 第一步：将-3替换为NA
data7[data7 == -3] <- NA

# 第二步：删除含有NA的行
df7_clean <- na.omit(data7)


# 使用逻辑回归模型-------------


model <- glm(dep2022 ~ GRED, data = data7, family = binomial)

model <- glm(dep2022 ~ GRED + Age + Gender +TDI+ BMI + Smoking + Alcohol+Physical_activity, 
             data = df7_clean, 
             family = binomial)

# 查看模型结果
summary(model)

install.packages("broom")
library(broom)

model_summary <- tidy(model)
write.csv(model_summary, row.names = F,file='X:/application/dis-dis/UKBbank/25-1-1_cohortStudy.csv')



write.csv(data7, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/24-12-31_data7.csv')



# 计算发生率-----------
sum(is.na(data7$dep2022))


rate <- data7 %>%
  group_by(GRED) %>%
  summarize(dep2022_rate = mean(dep2022))

print(rate)



# ox回归分析-----------------
install.packages("survival")
library(survival)

# 准备数据
# 筛选出没有心理疾病的GERD患者
filtered_data <- data %>%
  filter(GERD == 1 & PsychDisorder == 0)

# Cox回归分析
cox_model <- coxph(Surv(TimeToEvent, PsychDisorder) ~ GERD + Age + Gender + BMI + Smoking + Alcohol + Diabetes + Hypertension + SocioEconomicStatus,
                   data = filtered_data)

# 输出结果
summary(cox_model)


# 基线表---------
library(gtsummary)

data77 =df7_clean[,c(2,5:10,12)]

# 第一步：将-3替换为NA
data7[data7 == -3] <- NA

# 第二步：删除含有NA的行
df7_clean <- na.omit(data7)



data8 = 
  ggsave('X:/application/dis-dis/UKBbank/baseline.png',width=8, height=12)

data77 %>%tbl_summary(
  
  by=GRED, #分组
  
  statistic = list(all_continuous()~"{mean}({sd})",
                   
                   all_categorical()~"{n}/{N}({p}%)"),
  
  digits = all_continuous()~ 2, #小数点位数
  
)%>%add_p()

library(gtsummary)
library(gt)
library(webshot2)  # 需要安装 webshot2 包

# install.packages('webshot2')

# 假设 data77 是你的数据框
table <- data77 %>% 
  tbl_summary(
    by = GRED, # 分组
    statistic = list(
      all_continuous() ~ "{mean}({sd})",
      all_categorical() ~ "{n}/{N}({p}%)"
    ),
    digits = all_continuous() ~ 2 # 小数点位数
  ) %>% 
  add_p()

# 保存为 PNG
table %>%
  as_gt() %>%
  gt::gtsave(filename = "summary_table.png", path = "X:/application/dis-dis/UKBbank/")  # 保存到当前目录

# 保存为 PDF
table %>%
  as_gt() %>%
  gt::gtsave(filename = "summary_table.pdf", path = "X:/application/dis-dis/UKBbank/")  # 保存到当前目录

