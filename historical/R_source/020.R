# 斜变量处理
# X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-15_covar3.R


library(survival)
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

# table(covar_food$red_meat_intake)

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




# 合并协变量----------
covar2 = covar[,c(1:5,8,11,12)]
colnames(covar2) = c('ID','Age','Gender','TDI','BMI','Ethnic','Smoking.status','Alcohol.intake.frequency')
covar3 = merge(covar2, co_phy, by = 'ID')

covar3 = merge(covar3 , covar_food_edu , by = 'ID')

covar3 = merge(covar3 , health  , by = 'ID')

write.csv(covar3, row.names = F,file='X:/application/dis-dis/UKBbank/raw_files/post-data/25-1-15_covar3.csv',na='')
