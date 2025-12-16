#Draft 1 for actual analysis
library(dplyr)
library(ggplot2)
#library(truncnorm) #only needed for sims
library(haven)
#library(table1)
#library(gt)
library(survey)
setwd("H:/Joint Work/Milena/Clean")
#source("functionsFinal.R")
####### w7w7 ##########
#Read in trials data, create uniqueIDs, visit order and visit times
studyData <- read.csv("H:/Joint Work/Milena/Clean/combined_data_all_20251020.csv")
studyData$uniqueID <- paste(studyData$study, studyData$ID)
studyData$VisitOrder<-ifelse(studyData$visit==1|(studyData$visit==2 & studyData$study=="CENIC1 p3"), "First", "Final") #visit, but grouped by usage
studyData$FinalVisitTime <- ifelse(studyData$study=="CENIC1 p2", 8, 6) 
studyData$FinalVisitTime <- ifelse(studyData$study=="TEENNIC", 3, studyData$FinalVisitTime)
studyData$race <- ifelse(studyData$race=="", NA, studyData$race) 
#flatten and rescale variables
studyData<-dplyr::filter(studyData, !is.na(studyData$treatment) )
#Create a wide version of the dataset (one row per individual, now)
#eliminated "quit_interest" "CEMA","HPMA"
baselineCovar <- c("age","sex","race","hispanic","employ_status","educ_attainment",
                   "menthol","daily_smok_init_age","CPD","CO","TNE",
                   "NNAL", "urinary_cotinine","FTND", "time_to_1st_cig",
                   "WISDM_total", "WISDM_affat", "WISDM_aut", "WISDM_loc","WISDM_ce" ,
                   "WISDM_crav", "WISDM_ceap","WISDM_seg","WISDM_taste","WISDM_tol",
                   "WISDM_wc","WISDM_ae", "WISDM_pdm" ,"WISDM_sdm","MNWS_total","QSU_total",
                   "QSU_f1","QSU_f2","PANAS_pos","PANAS_neg","CESD_total")
#eliminated "CEMA_out","HPMA_out"
outVar <-c("CPD_out", "study_CPD_out","non_study_cpd_out","CO_out","TNE_out","urinary_cotinine_out")
dropVar <- c("X","visit")
studyDataWide <- reshape(studyData, idvar="uniqueID",timevar="VisitOrder", v.names =outVar, direction="wide", drop=dropVar)
#Log the final values for TNE and cotinine, exclude values where cotinine is missing or where final cigarettes per day (Y) is missing
studyDataWide$lCot <- log(studyDataWide$urinary_cotinine_out.Final)
studyDataWide$lTNE <- log(studyDataWide$TNE_out.Final)
studyDataWide <- studyDataWide[which(!(is.na( studyDataWide$lCot))) ,] #2001 - drop TEENIC + others
studyDataWide<-dplyr::filter(studyDataWide, !is.na(studyDataWide$CPD_out.Final)) #1998
#Create binary indicators for assigned treatment Z and sex
studyDataWide$Z <- ifelse(studyDataWide$treatment=="VLNC", 1, 0) #assigned treatment

#### Align Data for Analysis ######
setwd("H:/original data")
w7dat<-haven::read_sav("da36231-7001_REST.sav")
weights<-haven::read_sav("da36231-7331_REST.sav")

#select out core variables
path0<-select(w7dat,PERSONID, R07R_A_EDY_CIGS, #indicator: daily smoker of cigs, 100+lifetime cigs, ever smoked a cig
              R07R_A_AGE, R07R_A_SEX_IMP, R07R_A_PERDAY_EDY_CIGS, #avg CPD, among adult everyday smokers
              R07R_A_EDUC4_IMP, R07R_A_RACE_IMP, R07_AM0014, #employment status
              R07_AC1050, R07_AX0756_12M) #menthol


#filter to daily smokers - 4028 left
path1 <- filter(path0, R07R_A_EDY_CIGS==1)
path1 %>% summarize_all(function(x) round((sum(is.na(x)))/length(x),3)) #check % missingness
path1 %>% summarize_all(function(x) (sum(is.na(x)))) #check # missing

#format variables to look as we'd like them
path2<- data.frame(R=0, study="Path", uniqueID=path1$PERSONID, Age=path1$R07R_A_AGE, 
                   SexMale=ifelse(path1$R07R_A_SEX_IMP==1,1,0),
                   BaseCPD=path1$R07R_A_PERDAY_EDY_CIGS,
                   RaceBlack=ifelse(path1$R07R_A_RACE_IMP==2, 1, 0), 
                   RaceAsianMultiOther=ifelse(path1$R07R_A_RACE_IMP==3 |path1$R07R_A_RACE_IMP==4, 1, 0),
                   EducSomeCollege=ifelse(path1$R07R_A_EDUC4_IMP==3|path1$R07R_A_EDUC4_IMP==4, 1,0),
                   EmployYes=ifelse(path1$R07_AM0014!=4, 1,0),
                   MentholYes=ifelse(path1$R07_AC1050==1, 1,0),
                   SchizophreniaYes = ifelse(path1$R07_AX0756_12M==1,1,0),
                   cotinine=NA, TNE=NA, Z=NA, Y=NA)

#merge weights and covariate data - 3865 left
path3 <- merge(x=path2, y=weights, by.x="uniqueID", by.y="PERSONID") #both weights and covariates in a single dataset

#use Path Combo up through lines 64 and then this
#format trials variables to look as we'd like them
trialweights0<-matrix(data=1, nrow=nrow(studyDataWide), ncol=101, 
                      dimnames = list(rep(NA, nrow(studyDataWide)), colnames( weights[,5:105])))
studyDataWide <- data.frame(R=1, study=studyDataWide$study,
                            uniqueID=studyDataWide$uniqueID, Age=studyDataWide$age, 
                            SexMale=ifelse(studyDataWide$sex=="M",1,0),
                            BaseCPD=studyDataWide$CPD,
                            RaceBlack=ifelse(studyDataWide$race=="Black", 1, 0), 
                            RaceAsianMultiOther=ifelse(studyDataWide$race=="Other", 1, 0),
                            EducSomeCollege=ifelse(studyDataWide$educ_attainment==2, 1,0),
                            EmployYes=ifelse(studyDataWide$employ_status==1, 1,0),
                            MentholYes=studyDataWide$menthol, 
                            SchizophreniaYes = ifelse(studyDataWide$study=="CENIC1 p3", 1, 0),
                            cotinine=studyDataWide$lCot, TNE=studyDataWide$lTNE, 
                            Z=ifelse(studyDataWide$treatment=="VLNC", 1,0),
                            Y=studyDataWide$CPD_out.Final,
                            CASEID=NA, VARSTRAT=NA, VARPSU=NA, trialweights0)
#Main Dataset for Analysis
data<-rbind(path3, studyDataWide)
data <- data %>% mutate( X1=Age, X2=SexMale, X3=BaseCPD, X4=RaceBlack, X5=RaceAsianMultiOther,
                         X6=EducSomeCollege, X7=EmployYes, X8=MentholYes, X9=SchizophreniaYes)
cleanmissing<-data[,c(1:15)]%>% group_by(R)%>% summarize_all(function(x) (sum(is.na(x))))
write.csv(cleanmissing, file="H:/Joint Work/Milena/Clean/cleanmissing.csv", row.names = F)
write.csv(data, file="H:/Joint Work/Milena/Clean/cleanmiss.csv", row.names = F)
