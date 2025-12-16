
# Libraries ---------------------------------------------------------------
library(mice)
library("SuperLearner")
library("glmnet")
library("randomForest")
library("ggplot2")
library(ranger)
library("plyr")
library("dplyr")
library("polspline")
library("cobalt")
library("nloptr")
#library(doParallel)
library(brglm2)
library(mgcv)
numBoot<-500
source("H:/Joint Work/Milena/Clean/functions.R")
m<-20

# Mice --------------------------------------------------------------------
seed<-343
set.seed(seed)
cleanmiss<-read.csv("H:/Joint Work/Milena/Clean/cleanmiss.csv")
cleanmiss<-filter(cleanmiss, study != "CENIC2 p1")
cleanmiss$X3<-cleanmiss$BaseCPD<-ifelse(cleanmiss$BaseCPD>=200, cleanmiss$BaseCPD/20, cleanmiss$BaseCPD)
covar    <-cleanmiss%>%select(uniqueID, R, X1,X2,X3,X4,X5,X6,X7,X8, X9)
otherData<-cleanmiss%>%select(-R, -X1,-X2,-X3,-X4,-X5,-X6,-X7,-X8, -X9)
covar.imp<-mice(covar[,-1], m=m, method='pmm')


#create m datasets with imputed covariates
for(i in 1:m){
  data.mouse <- data.frame(otherData, complete(covar.imp,i))#, by="uniqueID")
  write.csv(data.mouse, paste0("H:/Joint Work/Milena/Clean/mice/mouse_", i, ".csv"),row.names = F)
}


# Run Code ----------------------------------------------------------------

for(i in 10:m){
  data.mouse<-read.csv(paste0("H:/Joint Work/Milena/Clean/mice/mouse_", i, ".csv"))
  allMice<-runMethods5(data = data.mouse,mouse=i,wName = "R07_A_C07WGT", numBoot =500)
  write.csv(allMice,file=paste0("H:/Joint Work/Milena/Clean/final/allMice_", i,".csv"))
}





# Combine Mice ----------------------------------------------------------------
m<-20
results<-read.csv(paste0("H:/Joint Work/Milena/Clean/final/results_", 1, ".csv"))
for(i in 2:m){
  new<-read.csv(paste0("H:/Joint Work/Milena/Clean/final/results_", i, ".csv"))
  results<-rbind(results, new)
}


allMice<-results
Estimate<-mean(allMice[,2])
Vw <-mean(allMice[,3]^2)
Vb <-sum((allMice[,2]-Estimate)^2)/(m-1)
Variance<-Vw+Vb+Vb/m
SD<-sqrt(Variance)
LCI<-Estimate-qnorm(.975)*sqrt(SD)
UCI<-Estimate+qnorm(.975)*sqrt(SD)
Results<-data.frame(Estimate=Estimate, SD=SD, LCI=LCI, UCI=UCI, Variance=Variance, 
                    numBoot=mean(allMice[,7]), numMice=m,
                    VarWithin=Vw, VarBetween=Vb, totalSS=mean(allMice[,8]), time=sum(allMice[,9]),
                    numNA=sum(allMice[,6]))
write.csv(Results, "H:/Joint Work/Milena/Clean/Results.csv")




#Check data writing ability
write.csv(data.mouse, "//icpsr-vde/vdeprofiles$/milensi/Documents/Clean/test.csv")
#Error in file(file, ifelse(append, "a", "w")) :  cannot open the connection
#In addition: Warning message: In file(file, ifelse(append, "a", "w")) :
#  cannot open file '//icpsr-vde/vdeprofiles$/milensi/Documents/Clean/test.csv':
#No space left on device
write.csv(data.mouse, "H:/Joint Work/Milena/Clean/test.csv")




