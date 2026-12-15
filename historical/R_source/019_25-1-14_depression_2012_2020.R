# 测试基线 X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-14_depression_2012_2020.R
rm(list=ls())
gc()


# gpt cox prospective study---------

# all_data = data.frame()
# 1  preprepare data-----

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
# dep <- dep %>%
#   mutate(dep2020_binary = ifelse(dep2020 == "normal", 0, 1))
## 2 
dep <- dep %>%
  mutate(dep2020_binary = ifelse(dep2020 == "normal" | dep2020 =='Minimal Symptoms', 0, 1))

dep$ID = as.numeric(rownames(dep))
dep2020 = dep[,c(12,13)]

# dep2020 = dep
write.csv(dep2, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/depression2_phq-9.csv')



##prepare depression phq-4  2012-------
df = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-30_depression_2012_phq-4.csv')
rownames(df)= df$Participant.ID
df = df[,-1]

df2 = df %>% 
  mutate(across(
    everything(), ~ case_when(
      . == 1 ~ 0,
      . == 2 ~ 1,
      . == 3 ~ 2,
      . == 4 ~ 3,
      . == -1 ~ NA_real_,
      . == -3 ~ NA_real_,
      TRUE ~ .
    )
  ))

# df = df-1
# df[df == -2] <- NA
# df2 <- na.omit(df)
# df2 = df
colnames(df2) = c(2050,2060, 2070,2080)
#  The total scores ranged from 0 to 12, and a score of ≥6 was considered positive for depression/anxiety disorders.
# A total score of ≥3 for items 1 and 2 was considered as positive for depression, 
# and a total score of ≥3 for items 3 and 4 was considered as positive for anxiety.

df2$total_score = rowSums(df2)
df2$depression_score = df2$`2050`+df2$`2060`
df2$anxiety_score = df2$`2070`+df2$`2080`


df2$`depression/anxiety disorders`= ifelse(df2$total_score >= 6, 1, 0)
df2$`depression` = ifelse(df2$depression_score >= 3, 1, 0)
df2$`anxiety` = ifelse(df2$anxiety_score >= 3, 1, 0)

table(df2$`depression/anxiety disorders`)
table(df2$depression)

df2$ID = as.numeric(rownames(df2))
dep2012 = df2[,c(8:11)]

write.csv(df2, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/depression_2012_phq-4.csv')

##prepare depression 2022------
df = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-31_dep2022_noncode.csv')
rownames(df)= df$Participant.ID
df = df[,-1]
df$dep2022 = ifelse(df$Mental.health.conditions.ever.diagnosed.by.a.professional!='', ifelse(grepl('Depression',df$Mental.health.conditions.ever.diagnosed.by.a.professional), 1, 0), NA)
df$ID = as.numeric(rownames(df))
dep2022 =df[,c(4,5)]

write.csv(df, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/depression_2012_phq-4.csv')




## GRED----------
df2  = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-30 GRED.csv')
# df2 = GRED_all 
# df2 = na.omit(df)
head(df)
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
    Year > 2008 & Year < 2012 ~ 1,
    Year <= 2008 ~ -1,
    Year >= 2012 ~ 2,
    TRUE ~ 0
  ))

GRED2012 = df4[,c(1, 6)]
colnames(GRED2012)[1] = 'ID'

rm(df2,df3,df4)

GRED2012 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-21_GRED.csv')



## merge + GRED dep2020 + 2022---------------


all = merge(dep2012, dep2020, by='ID')
all2 = merge(all, GRED2012, by='ID')

# colnames(all2)[2:4] = c('dep2020', 'dep2022','dep2012')
rm(list=setdiff(ls(),'all2'))



# merge_all = left_join(df4, dep_merge, by='ID')
# write.csv(merge_all, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/merge_3_allID.csv',na='')
# 

# 2 协变量 ------------

data = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/merge_3_allID.csv')
covar = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-26-data_participant-cor-basic.csv')
colnames(covar)[1] = 'ID'

covar = covar %>%
  mutate(Smoking = case_when(
    Smoking.status...Instance.0 == 0 | Smoking.status...Instance.0 == 1 ~ 0,
    Smoking.status...Instance.0 == -3  ~ NA,
    Smoking.status...Instance.0 == 2  ~ 1,
    TRUE ~ Smoking.status...Instance.0
  ))


covar = covar %>%
  mutate(Alcohol.intake.frequency = case_when(
    Alcohol.intake.frequency....Instance.0 == 6 ~ 0,
    Alcohol.intake.frequency....Instance.0 == 5 ~ 1,
    Alcohol.intake.frequency....Instance.0 == 4 ~ 2,
    Alcohol.intake.frequency....Instance.0 == 3 ~ 3,
    Alcohol.intake.frequency....Instance.0 == 2 ~ 4,
    Alcohol.intake.frequency....Instance.0 == 1 ~ 5,
    Alcohol.intake.frequency....Instance.0 == -3  ~ NA,
    TRUE ~ Smoking.status...Instance.0
  ))

# prepare psysical activity--------- 
co_psy = read.csv('X:/application/dis-dis/UKBbank/raw_files/24-12-31_cor_psysical activity.csv')
rownames(co_psy)= co_psy$Participant.ID
co_psy = co_psy[,-1]

co_psy = co_psy %>% mutate(
  vigorous.physical.activity = case_when(
    Number.of.days.week.of.vigorous.physical.activity.10..minutes...Instance.0 == -3| Number.of.days.week.of.vigorous.physical.activity.10..minutes...Instance.0== -1 ~ NA,
    TRUE ~ Number.of.days.week.of.vigorous.physical.activity.10..minutes...Instance.0
  )
)


co_psy = co_psy %>% mutate(
  moderate.physical.activity = case_when(
    Number.of.days.week.of.moderate.physical.activity.10..minutes...Instance.0 == -3 | Number.of.days.week.of.moderate.physical.activity.10..minutes...Instance.0== -1 ~ NA,
    TRUE ~ Number.of.days.week.of.moderate.physical.activity.10..minutes...Instance.0
  )
)

# co_psy$times = rowSums(co_psy)
# co_psy$Physical_activity = ifelse(co_psy$times<0, NA, co_psy$times)
co_psy$ID = as.numeric(rownames(co_psy))
co_phy = co_psy[,c(3,4,5)]
rm(co_psy)




# prepare food education matrial status---------
covar_food = read.csv('X:/application/dis-dis/UKBbank/raw_files/25-1-13_married_education_food intake.csv')
rownames(covar_food)= covar_food$Participant.ID
covar_food = covar_food[,-1]

## education ---
covar_food = covar_food %>% mutate(College_or_university_degrees = ifelse(grepl('1', Qualifications...Instance.0),1,
                                                                          ifelse(Qualifications...Instance.0=='-3', NA, 0)))

## vegetable_intake---
covar_food = covar_food %>% mutate(
  Cooked.vegetable.intake = case_when(
    Cooked.vegetable.intake...Instance.0 == -10 ~ 0.5,
    Cooked.vegetable.intake...Instance.0 ==  -3 | Cooked.vegetable.intake...Instance.0 == -1 ~ NA,
    TRUE ~ Cooked.vegetable.intake...Instance.0
  )
)

covar_food = covar_food %>% mutate(
  raw.vegetable.intake = case_when(
    Salad...raw.vegetable.intake...Instance.0 == -10 ~ 0.5,
    Salad...raw.vegetable.intake...Instance.0 ==  -3 |  Salad...raw.vegetable.intake...Instance.0 == -1 ~ NA,
    TRUE ~  Salad...raw.vegetable.intake...Instance.0
  )
)

covar_food$vegetable_intake = covar_food$Cooked.vegetable.intake + covar_food$raw.vegetable.intake


## fruit intake--
covar_food = covar_food %>% mutate(
  Fresh.fruit.intake = case_when(
    Fresh.fruit.intake...Instance.0 == -10 ~ 0.5,
    Fresh.fruit.intake...Instance.0 ==  -3 | Fresh.fruit.intake...Instance.0 == -1 ~ NA,
    TRUE ~ Fresh.fruit.intake...Instance.0
  )
)

covar_food = covar_food %>% mutate(
  Dried.fruit.intake = case_when(
    Dried.fruit.intake...Instance.0 == -10 ~ 0.5,
    Dried.fruit.intake...Instance.0 ==  -3 |  Dried.fruit.intake...Instance.0 == -1 ~ NA,
    TRUE ~  Dried.fruit.intake...Instance.0
  )
)

covar_food$fruit_intake = covar_food$Fresh.fruit.intake + covar_food$Dried.fruit.intake


## red meat intake--

covar_food = covar_food %>% mutate(
  Beef.intake = case_when(
    Beef.intake...Instance.0 ==  -3 |  Beef.intake...Instance.0 == -1 ~ NA,
    TRUE ~  Beef.intake...Instance.0
  )
)

covar_food = covar_food %>% mutate(
  Lamb.mutton.intake = case_when(
    Lamb.mutton.intake...Instance.0 ==  -3 |  Lamb.mutton.intake...Instance.0 == -1 ~ NA,
    TRUE ~  Lamb.mutton.intake...Instance.0
  )
)

covar_food = covar_food %>% mutate(
  Pork.intake = case_when(
    Pork.intake...Instance.0 ==  -3 |  Pork.intake...Instance.0 == -1 ~ NA,
    TRUE ~  Pork.intake...Instance.0
  )
)

covar_food$red_meat_intake = covar_food$Beef.intake + covar_food$Lamb.mutton.intake + covar_food$Pork.intake

table(covar_food$red_meat_intake)

## processed meat intake--

covar_food = covar_food %>% mutate(
  Processed.meat.intake = case_when(
    Processed.meat.intake...Instance.0 ==  -3 |  Processed.meat.intake...Instance.0== -1 ~ NA,
    TRUE ~  Processed.meat.intake...Instance.0
  )
)

covar_food$ID = as.numeric(rownames(covar_food))

covar_food_edu = covar_food[,c(11,14,17,21,22,23)]



# prepare health condition---------
# Reported by participants at baseline that they have ever diagnosed by a doctor with following conditions:
#   hypertension. diabetes. cancers. lung diseases. heart problems and arthritis.

# paper: Effects of Depression and Cognitive Impairment on Increased Risks of Incident Dementia: A Prospective Study from three Elderly Cohorts


health = read.csv('X:/application/dis-dis/UKBbank/raw_files/25-1-13_health_condition.csv')
rownames(health)= health$Participant.ID
health = health[,-1]

## colnum 1
health = health %>% mutate(
  Vascular.heart.problems = case_when(
    Vascular.heart.problems.diagnosed.by.doctor...Instance.0 == 'Prefer not to answer' ~ NA,
    Vascular.heart.problems.diagnosed.by.doctor...Instance.0 ==  'None of the above' ~ 1,
    TRUE ~ 0
  )
)

## diabetes
health = health %>% mutate(
  diabetes = case_when(
    Diabetes.diagnosed.by.doctor...Instance.0 == 'Prefer not to answer' | Diabetes.diagnosed.by.doctor...Instance.0 == 'Do not know' ~ NA,
    Diabetes.diagnosed.by.doctor...Instance.0 ==  'Yes' ~ 1,
    TRUE ~ 0
  )
)

## cancer
health = health %>% mutate(
  cancers = case_when(
    Cancer.diagnosed.by.doctor...Instance.0 == 'Prefer not to answer' | Diabetes.diagnosed.by.doctor...Instance.0 == 'Do not know' ~ NA,
    Cancer.diagnosed.by.doctor...Instance.0 ==  'Yes - you will be asked about this later by an interviewer' ~ 1,
    TRUE ~ 0
  )
)

health = health %>% mutate(health_condition= ifelse(Vascular.heart.problems+diabetes+cancers>0, 1, 0))
  

health$ID = as.numeric(rownames(health))

health = health[,c(12,13)]
# rm(co_psy)



# 合并协变量----------


covar2 = covar[,c(1:5,8,11,12)]
colnames(covar2) = c('ID','Age','Gender','TDI','BMI','Ethnic','Smoking.status','Alcohol.intake.frequency')
covar3 = merge(covar2, co_phy, by = 'ID')

covar3 = merge(covar3 , covar_food_edu , by = 'ID')

covar3 = merge(covar3 , health  , by = 'ID')


# 合并全部变量--------------

covar3 = read.csv('X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-15_covar3.csv')


data = merge(all2 ,covar3, by = 'ID')





# 3 analysis ------------


# 准备数据
# 502131--156326
data2 <- data %>%
  filter(!is.na(GRED) & !is.na(depression) & !is.na(dep2020_binary))
# 22665
data3 <- data2 %>%
  filter(depression==0 & (GRED==1 | GRED == 0))



# 19355
data4 <- data3 %>%
  filter(Ethnic==1001)

# 
data5 <- data4 %>%
  filter(if_all(7:21, ~ !is.na(.)))



# 使用逻辑回归模型


model <- glm(dep2022 ~ GRED, data = data7, family = binomial)


# outcome ----- depression 
# model <- glm(dep2020_binary ~ GRED + Age + Gender +TDI+ BMI + Smoking + Alcohol+Physical_activity + College_or_university_degrees
#              + vegetable_intake+ fruit_intake + red_meat_intake + Processed.meat.intake+health_condition, 
#              data = data5, 
#              family = binomial)


model <- glm(dep2020_binary ~ GRED + Age + Gender +TDI+ BMI + Smoking.status + Alcohol.intake.frequency+vigorous.physical.activity+moderate.physical.activity + College_or_university_degrees
             + vegetable_intake+ fruit_intake + red_meat_intake + Processed.meat.intake+health_condition, 
             data = data5, 
             family = binomial)

# 查看模型结果
summary(model)

install.packages("broom")
library(broom)

model_summary <- tidy(model)
# write.csv(model_summary, row.names = F,file='X:/application/dis-dis/UKBbank/25-1-1_cohortStudy.csv')
# write.csv(data5, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-14_depression_2012_2020.csv')

write.csv(model_summary, row.names = F,file='X:/application/dis-dis/UKBbank/25-1-21final/result_table/25-1-21_depression.csv')
write.csv(data5, row.names = F,file='X:/application/dis-dis/UKBbank/25-1-21final/file/25-1-21_depression.csv')


# 计算发生率
sum(is.na(data7$dep2022))


rate <- data4 %>%
  group_by(GRED) %>%
  summarize(dep2020_rate = mean(dep2020_binary))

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




