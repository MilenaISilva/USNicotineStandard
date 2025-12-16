#library(table1)
library(tableone)
#library(gt)
library(dplyr)
library(ggplot2)
#library(Hmisc)
library(survey)

cleanmiss<-read.csv("H:/Joint Work/Milena/Clean/cleanmiss.csv")
cleanmiss <- cleanmiss %>% filter(BaseCPD >= 5)
cleanmiss <- cleanmiss %>% filter(study != "CENIC2 p1")
cleanmiss$X3<-cleanmiss$BaseCPD<-ifelse(cleanmiss$BaseCPD>=200, cleanmiss$BaseCPD/20, cleanmiss$BaseCPD)
#cleanmiss$X3<-cleanmiss$BaseCPD <- round(cleanmiss$BaseCPD, 0)
cleanmiss$Ind<-ifelse(cleanmiss$BaseCPD<=10,1,0)
#denominator for standardizing target weights
denom<-ifelse(cleanmiss$R==0, cleanmiss$R07_A_C07WGT, NA) %>% mean(, na.rm=T)
cleanmiss$stdWeights  <- ifelse(cleanmiss$R==0, cleanmiss$R07_A_C07WGT/denom, cleanmiss$R07_A_C07WGT)


weighted.mean(x=cleanmiss[cleanmiss$R==1,]$SexMale,
              w=cleanmiss[cleanmiss$R==1,]$stdWeights, na.rm=T) %>%round(digits=3)
weighted.mean(x=cleanmiss[cleanmiss$R==0,]$SexMale,
              w=cleanmiss[cleanmiss$R==0,]$stdWeights, na.rm=T) %>%round(digits=3)


###### current best version ####
cleanmiss <-cleanmiss%>%mutate(Race = case_when(RaceBlack == 1 ~ "Black",
                                              RaceAsianMultiOther ==1 ~ "Asian, Multiracial, or Other",
                                              RaceBlack==0 & RaceAsianMultiOther==0 ~ "White",
                                              is.na(RaceBlack)&is.na(RaceAsianMultiOther) ~ NA
),
Sex = if_else(SexMale==1, "Male", "Female"),
Education = if_else(EducSomeCollege==1, "Some College", "No College"),
Employment= if_else(EmployYes==1, "Employed", "Unemployed or Disability"),
Menthol= if_else(MentholYes==1, "Menthol", "Non-menthol"),
Schizophrenia= if_else(SchizophreniaYes==1, "Yes", "No"),
BaselineCPDcat = if_else(Ind==1, "<=10", ">10"),
Population = if_else(R==0, "PATH", "Trials"))
svd1 <- svydesign(id = ~uniqueID, weights = ~stdWeights, type="Fay", rho=.3,
                  data=cleanmiss)
tab1<-svyCreateTableOne(vars = c("Age","Sex", "Race", "Education", "Employment",
                                 "Menthol","Schizophrenia","BaseCPD", "BaselineCPDcat"),
                        strata = "Population", data=svd1,includeNA = T, test=F)
print(tab1, contDigits=3)
table<- print(tab1, contDigits=3, showAllLevels=T, quote=F,noSpaces=T, printToggle=F)
write.csv(table, "H:/Joint Work/Milena/Clean/Table1.csv")


#unweighted
tab1u<-CreateTableOne(vars = c("Age","Sex", "Race", "Education", "Employment",
                               "Menthol","Schizophrenia","BaseCPD", "BaselineCPDcat"),
                      strata = "Population", data=cleanmiss,includeNA = T, test=F)
print(tab1u, contDigits=3)
tableu<- print(tab1u, contDigits=3, showAllLevels=T, quote=F,noSpaces=T, printToggle=F)
write.csv(tableu, "H:/Joint Work/Milena/Clean/Table1-unweighted.csv")

