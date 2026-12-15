# 测试基线 X:/application/dis-dis/UKBbank/25-1-21_smoking dependence.R
rm(list=ls())
gc()
library(dplyr)
library(tidyr)
# gpt cox prospective study---------

# all_data = data.frame()
# 1  preprepare data-----


##prepare other diseases  sleep disorders-----
# df = read.csv('X:/application/dis-dis/UKBbank/raw_files/25-1-14_other diseases.csv')

df = read.csv('X:/application/dis-dis/UKBbank/raw_files/25-1-20_smoking_dependence_code.csv')

rownames(df)= df$Participant.ID
df = df[,-1]

# df = df[,c(2,4)]
colSums(!is.na(df))


# 1. How soon after you wake up do you have your first cigarette?
# A. Within 5 minutes (3)
# B. 6-30 minutes (2)
# C. 31-60 minutes (1)
# D. After 60 minutes (0)

df = df %>% mutate(
  Time.from.waking.to.first.cigarette = case_when(
    Time.from.waking.to.first.cigarette...Instance.0 == 1 ~ 3,
    Time.from.waking.to.first.cigarette...Instance.0 == 2 ~ 2,
    Time.from.waking.to.first.cigarette...Instance.0 == 3 ~ 1,
    Time.from.waking.to.first.cigarette...Instance.0 == 4 | Time.from.waking.to.first.cigarette...Instance.0 == 5 ~ 0,
    Time.from.waking.to.first.cigarette...Instance.0 ==  -3 | Time.from.waking.to.first.cigarette...Instance.0 == -1 ~ NA,
    TRUE ~ Time.from.waking.to.first.cigarette...Instance.0
  )
)

# 4. How many cigarettes do you smoke per day?
#   A. 10 or fewer (0)
# B. 11-20 (1)
# C. 21-30 (2)
# D. 31 or more (3)


df = df %>% mutate(
    Number.of.cigarettes.currently = case_when(
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 <= 10 & Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 > 0 | Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 == -10 ~ 0,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 <= 20 & Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 > 10 ~ 1,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 <= 30 & Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 > 20 ~ 2,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 > 30  ~ 3,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 ==  -3 | Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0 == -1 ~ NA,
    TRUE ~ Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.0
  )
)

df$smoking_dependence = df$Time.from.waking.to.first.cigarette + df$Number.of.cigarettes.currently



# instance 2
df = df %>% mutate(
  Time.from.waking.to.first.cigarette2 = case_when(
    Time.from.waking.to.first.cigarette...Instance.2 == 1 ~ 3,
    Time.from.waking.to.first.cigarette...Instance.2 == 2 ~ 2,
    Time.from.waking.to.first.cigarette...Instance.2 == 3 ~ 1,
    Time.from.waking.to.first.cigarette...Instance.2 == 4 | Time.from.waking.to.first.cigarette...Instance.2 == 5 ~ 0,
    Time.from.waking.to.first.cigarette...Instance.2 ==  -3 | Time.from.waking.to.first.cigarette...Instance.2 == -1 ~ NA,
    TRUE ~ Time.from.waking.to.first.cigarette...Instance.2
  )
)

# 4. How many cigarettes do you smoke per day?
#   A. 10 or fewer (0)
# B. 11-20 (1)
# C. 21-30 (2)
# D. 31 or more (3)


df = df %>% mutate(
  Number.of.cigarettes.currently2 = case_when(
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 <= 10 & Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 > 0 | Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 == -10 ~ 0,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 <= 20 & Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 > 10 ~ 1,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 <= 30 & Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 > 20 ~ 2,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 > 30  ~ 3,
    Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 ==  -3 | Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2 == -1 ~ NA,
    TRUE ~ Number.of.cigarettes.currently.smoked.daily..current.cigarette.smokers....Instance.2
  )
)

df$smoking_dependence2 = df$Time.from.waking.to.first.cigarette2 + df$Number.of.cigarettes.currently2





df$ID = as.numeric(rownames(df))
smoking_dependence = df[,c(7, 10,11)]

write.csv(df, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/depression_2012_phq-4.csv')



# Instance 0 : Initial assessment visit (2006-2010) at which participants were recruited and consent given

## GRED----------
df2  = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-30 GRED.csv')
# df2 = GRED_all 
# df2 = na.omit(df)
# head(df)
# library(dplyr)
# library(tidyr)
# 使用 separate 函数拆分日期
df3 <- df2 %>%
  separate(Date.K21.first.reported..gastro.oesophageal.reflux.disease., into = c("Year", "Month", "Day"), sep = "-")

# df4 = df3[df3$Year<2012,]
# write.csv(df4, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/GRED_less 2012.csv')

# get GRED
df3$Year = as.numeric(df3$Year)

# 1 
# df4 <- df3 %>%
#   mutate(GRED = ifelse(!is.na(Year), ifelse(Year<2020 & Year>2014,1,0), NA))
# 
# # 2 
# df4 <- df3 %>%
#   mutate(GRED = ifelse(!is.na(Year), ifelse(Year<2012 & Year>2008,1, 0 ), NA))

# 3
df4 <- df3 %>%
  mutate(GRED = case_when(
    is.na(Year) ~ 0,
    Year > 2006 & Year < 2010 ~ 1,
    Year <= 2006 ~ -1,
    Year >= 2010 ~ 2,
    TRUE ~ Year 
  ))

GRED2012 = df4[,c(1, 6)]
colnames(GRED2012)[1] = 'ID'

rm(df2,df3,df4)

## merge + GRED dep2020 + 2022---------------

GRED2012 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-21_GRED.csv')

all = merge(smoking_dependence, GRED2012, by='ID')

# colnames(all2)[2:4] = c('dep2020', 'dep2022','dep2012')


rm(list = setdiff(ls(), "all"))



# merge_all = left_join(df4, dep_merge, by='ID')
# write.csv(merge_all, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/merge_3_allID.csv',na='')
# 

# 2 协变量 ------------

covar3 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-15_covar3.csv')

# 合并全部变量--------------
data = merge(GRED2012 ,covar3, by = 'ID')





# 3 analysis ------------


# 准备数据
# 502131--156326
# data2 <- data %>%
#   filter(!is.na(GRED) & !is.na(depression) & !is.na(dep2020_binary))
# 22665
data3 <- data %>%
  filter(( smoking_dependence == 0) & (GRED==1 | GRED == 0))



# 19355
data4 <- data3 %>%
  filter(Ethnic==1001)

# 
data5 <- data3 %>%
  filter(if_all(1:19, ~ !is.na(.)))


data3$smoking_dependence2 = ifelse(data3$smoking_dependence2>0, 1, 0)

# 使用逻辑回归模型


model <- glm(dep2022 ~ GRED, data = data7, family = binomial)


#'Smoking status','Alcohol.intake.frequency'

# outcome ----- anxiety
model <- glm(smoking_dependence2 ~ GRED + Age + Gender +TDI+ BMI + Smoking.status + Alcohol.intake.frequency+vigorous.physical.activity+moderate.physical.activity + College_or_university_degrees
             + vegetable_intake+ fruit_intake + red_meat_intake + Processed.meat.intake+health_condition, 
             data = data3, 
             family = binomial)





# 查看模型结果
summary(model)

install.packages("broom")
library(broom)

model_summary <- tidy(model)
write.csv(model_summary, row.names = F,file='X:/application/dis-dis/UKBbank/25-1-1_cohortStudy.csv')
write.csv(data5, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-21_smoking_dependence_smallsample.csv')



# 计算发生率
sum(is.na(data5$smoking_dependence))


rate <- data5 %>%
  group_by(GRED) %>%
  summarize(smoking_dependence_rate = mean(smoking_dependence))

print(rate)







# 安装并加载必要的包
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


## from NC

dep<-fread('X:/application/dis-dis/UKBbank/raw_files/depression2_phq-9.csv')
GRED = fread('X:/application/dis-dis/UKBbank/raw_files/24-12-24-data_participant.csv')
covar = fread('X:/application/dis-dis/UKBbank/raw_files/24-12-25-GRED-cor-basic.csv')

#prs logistic regression excluded baseline ca
input_dat<-function(file_name){
  dt1<-fread(file_name) %>%
    dplyr::rename(ca_date = time)
  prs<-fread('~/data/PSO/cox/prs.csv') %>%
    left_join(covar,by='ID') %>%
    filter(!is.na(attend.0)) %>%
    left_join(dt1,by='ID') %>%
    mutate('time' = round(as.numeric(
      difftime(ca_date,attend.0,units = 'days')/365),2)) %>%
    filter(time > 0 | is.na(time)) %>%
    mutate('ca_outcome' = ifelse(is.na(time),0,1)) %>%
    data.frame
  for (i in 19:29){prs[,i]<-factor(prs[,i])}
  return(prs)
}

plan(multisession,workers = 64)

outcome_case<-future_lapply(list.files(),FUN=function(x){
  dt1<-input_dat(x)
  dt2<-data.frame('disease' = x,
                  'case_ca' = length(which(dt1$ca_outcome == 1)),
                  'case_ca_male' = length(which(dt1$ca_outcome == 1 & dt1$sex == 1)),
                  'case_ca_female' = length(which(dt1$ca_outcome == 1 & dt1$sex == 0)))
  return(dt2)
}) %>% ldply(data.frame)
fwrite(outcome_case,
       "~/data/PSO/cox/outcome_case_prs_lr.csv",
       row.names = F)

colorectum<-paste0("C",18:20,".csv")
skin<-paste0("C",43:44,".csv")
female_genital<-paste0("C",51:57,".csv")
male_genital<-paste0("C",60:62,".csv")
outcome1<-setdiff(list.files(),
                  c(outcome_case$disease[outcome_case$case_ca < 50],
                    colorectum,
                    skin,
                    female_genital,
                    male_genital))

lr_reg<-function(fml,dat){
  fit<-glm(fml,family = 'binomial',data = dat)
  beta<-summary(fit)$coefficients[2,1]
  se<-summary(fit)$coefficients[2,2]
  p<-summary(fit)$coefficients[2,4]
  dt1<-data.frame('OR' = exp(beta),
                  'OR_lower' = exp(beta - 1.96*se),
                  'OR_upper' = exp(beta + 1.96*se),
                  'pvalue' = p)
  for (i in 1:3){dt1[,i]<-sprintf("%.2f",dt1[,i])}
  dt1<-dt1 %>% mutate('OR_CI' = paste0(OR,"(",OR_lower,",",OR_upper,")"))
  return(dt1)
}

process_data <- function(file_list, formula, sex_filter = NULL) {
  future_lapply(file_list, FUN = function(x) {
    dat <- input_dat(x) %>%
      filter(Ethnic == 1) %>% # Filter for specific ethnicity
      { if (!is.null(sex_filter)) filter(., sex == sex_filter) else . } # Optional sex filter
    tb <- lr_reg(formula, dat) %>%
      mutate(
        disease = substring(x, 1, (nchar(x) - 4)),
        case_total = paste0(length(which(dat$ca_outcome == 1)), "/", nrow(dat))
      )
    return(tb)
  }) %>% ldply(data.frame)
}

res <- function(i) {
  # All cases
  res1 <- process_data(outcome1, fml1)
  res2 <- process_data(colorectum, fml2)
  res3 <- process_data(skin, fml3)
  
  # Female cases
  res4 <- process_data(outcome1, fml4, sex_filter = 0)
  res5 <- process_data(colorectum, fml5, sex_filter = 0)
  res6 <- process_data(skin, fml6, sex_filter = 0)
  res7 <- process_data(female_genital, fml7, sex_filter = 0)
  
  # Male cases
  res8 <- process_data(c(outcome1, male_genital), fml4, sex_filter = 1)
  res9 <- process_data(colorectum, fml5, sex_filter = 1)
  res10 <- process_data(skin, fml6, sex_filter = 1)
  
  # Combine and arrange results
  tb1 <- rbind(res1, res2, res3) %>% arrange(disease)
  tb2 <- rbind(res4, res5, res6, res7) %>% arrange(disease)
  tb3 <- rbind(res8, res9, res10) %>% arrange(disease)
  
  return(list(tb1, tb2, tb3))
}

# Define logistic regression formulas for different models

# Formula 1: Includes prs, age, sex, smoking_status, alcohol_frequency, physical_activity,
# BMI, GC, methotrexate, cyclosporin, and principal components 1 to 10.
fml1 <- as.formula("ca_outcome ~ prs + age + sex + 
                    smoking_status + alcohol_frequency + 
                    physical_activity + BMI + GC + methotrexate + cyclosporin + 
                    pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

# Formula 2: Similar to fml1 but adds dietary variables red_meat and fiber.
fml2 <- as.formula("ca_outcome ~ prs + age + sex + 
                    smoking_status + alcohol_frequency + physical_activity + 
                    BMI + GC + methotrexate + cyclosporin + red_meat + fiber + 
                    pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

# Formula 3: Similar to fml1 but adds a variable for time spent outdoors.
fml3 <- as.formula("ca_outcome ~ prs + age + sex + 
                    smoking_status + alcohol_frequency + physical_activity + 
                    BMI + GC + methotrexate + cyclosporin + time_outdoors + 
                    pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

# Formula 4: Similar to fml1 but excludes the sex variable.
fml4 <- as.formula("ca_outcome ~ prs + age + 
                    smoking_status + alcohol_frequency + physical_activity + 
                    BMI + GC + methotrexate + cyclosporin + pc1 + pc2 + pc3 + 
                    pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

# Formula 5: Similar to fml4 but adds dietary variables red_meat and fiber.
fml5 <- as.formula("ca_outcome ~ prs + age + 
                    smoking_status + alcohol_frequency + physical_activity + 
                    BMI + GC + methotrexate + cyclosporin + red_meat + fiber + 
                    pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

# Formula 6: Similar to fml4 but adds a variable for time spent outdoors.
fml6 <- as.formula("ca_outcome ~ prs + age + 
                    smoking_status + alcohol_frequency + physical_activity + 
                    BMI + GC + methotrexate + cyclosporin + time_outdoors + 
                    pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

# Formula 7: Specifically tailored for female-related outcomes, includes menarche_age,
# menopause, and live_births_number.
fml7 <- as.formula("ca_outcome ~ prs + age +  
                    smoking_status + alcohol_frequency + physical_activity + 
                    BMI + GC + methotrexate + cyclosporin + menarche_age + 
                    menopause + live_births_number + pc1 + pc2 + pc3 + pc4 + 
                    pc5 + pc6 + pc7 + pc8 + pc9 + pc10")

lr_reg_res<-res()

fwrite(lr_reg_res[[1]][,c(6,7,5,4)],
       "~/data/PSO/cox/res/prs_lr_all.csv",
       row.names = F)
fwrite(lr_reg_res[[2]][,c(6,7,5,4)],
       "~/data/PSO/cox/res/prs_lr_female.csv",
       row.names = F)
fwrite(lr_reg_res[[3]][,c(6,7,5,4)],
       "~/data/PSO/cox/res/prs_lr_male.csv",
       row.names = F)




