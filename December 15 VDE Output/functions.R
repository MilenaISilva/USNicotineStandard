#Functions for final analysis
#######Data Creation Functions########
#This function takes in collection of probabilities (columns are probability of a given site, rows correspond to individuals) and a row/individual i; it returns a site for this ith individual.
#helper function for createData()
multi <- function(prob=pInit, i){
  a<-prob[i,]
  site0 <- rmultinom(1, size = 1, prob = a)
  site1 <- t(site0)[,1]*0 +t(site0)[,2]*1 +t(site0)[,3]*2 +t(site0)[,4]*3 +t(site0)[,5]*4 +t(site0)[,6]*5 +t(site0)[,7]*6 +t(site0)[,8]*7 
  return(as.numeric(site1))
}
#This function creates a simulated dataset; used for simulations
createData <- function(totalSS = 2000, covarImpact=1, scalar =1, Beta0 = 1.006528,
                       probabilityOfAdherence=.5, phi1=.2, phi2=-.2,  phi3=.2, phi4=-.2,
                       bcg0v0=75,  bcg1v0=55,  bc1=3,  bc2=4,  bc3=3,  bc4=4,
                       btg0v0=245, btg1v0=185, bt1=-2, bt2=10, bt3=-2, bt4=10,
                       sdc=15, sdos=50, studyEffect=0, ySD=4, nmt=3){
  uniqueID <- 1:totalSS
  #Covariates
  X1 <- rtruncnorm(totalSS, a=-3, b=3, mean=0, sd=1)#std normal
  X2 <- rtruncnorm(totalSS, a=-3, b=3, mean=0, sd=1)#std normal
  X3 <- rbinom(totalSS,1,.5)   #binary
  X4 <- rbinom(totalSS,1,.5)   #binary
  
  beta0<- Beta0
  #Setup for multinomial logistic regression
  pi0 <- exp(beta0  +scalar*(1*X1  +1*X2  +1*X3  +1*X4)) #target population
  pi1 <- rep(1, totalSS)
  pi2 <- exp(0   -.3*X1   +.5*X2     +0*X3    +.1*X4)
  pi3 <- exp(0   -.1*X1   +.3*X2    -.1*X3   +.1*X4)
  pi4 <- exp(0   +.2*X1   -.1*X2    +.4*X3   -.2*X4)
  pi5 <- exp(0   -.2*X1   +.5*X2    +.1*X3   +.1*X4)
  pi6 <- exp(0   -.1*X1   -.2*X2    +0*X3    -.1*X4)
  pi7 <- exp(0   +.2*X1   -.1*X2    +.1*X3   -.2*X4)
  allPi <- rowSums(data.frame(pi0, pi1, pi2, pi3, pi4, pi5, pi6, pi7))
  p0<-pi0/allPi
  p1<-pi1/allPi
  p2<-pi2/allPi
  p3<-pi3/allPi
  p4<-pi4/allPi
  p5<-pi5/allPi
  p6<-pi6/allPi
  p7<-pi7/allPi
  pInit <- cbind(p0, p1,p2,p3,p4,p5,p6,p7)
  #using helper function 'multi'
  site1 <- unlist(lapply(X=1:totalSS, FUN = multi, prob = pInit))
  R <- if_else(site1==0, 0, 1)#set R=0 if site1=0, else set R to be 1
  #checks 
  #colMeans(pInit)
  #table(site1)/length(site1)
  #table(site1)
  #mean(1-R)
  
  targetSS<- totalSS-sum(R)
  studySS <- sum(R)
  #studySS/7
  
  #create assignments iff in study pop; NA if in target
  Z <-  if_else(R==1, rbinom(totalSS,1,.5),NA)
  
  adEta<-log(probabilityOfAdherence/(1-probabilityOfAdherence))+phi1*X1+phi2*X2+phi3*X3+phi4*X4
  #move it back to the probability scale
  indivProb <- 1/(1+exp(-1*adEta))
  C <- rbinom(totalSS,1,indivProb) #indicator of compliance
  #Treatment Received
  D <- Z*C #They only receive the treatment if they are both assigned it and are compliers
  
  cotinine  <- rnorm(totalSS, bcg1v0, sdc)*D+rnorm(totalSS, bcg0v0,sdc)*(1-D)+bc1*X1+bc2*X2+bc3*X3+bc4*X4
  otherStuff<- rnorm(totalSS, btg1v0-bcg1v0,sdos)*D+rnorm(totalSS, btg0v0-bcg0v0, sdos)*(1-D)+(bt1-bc1)*X1+(bt2-bc2)*X2+(bt3-bc3)*X3+(bt4-bc4)*X4
  fullTNE <- cotinine+otherStuff #actual tne
  
  #missingness - MCAR
  whichMiss <- sample(1:7, nmt, replace=F)
  TNE <- fullTNE*ifelse(site1 %in% whichMiss, NA, 1) #observed TNE
  
  #Study effect rtruncnorm(totalSS, a=-3, b=3, mean=0, sd=1)
  studyEffects   <- rtruncnorm(n=8, a=-4*studyEffect-1, b=4*studyEffect+1, mean=0, sd=studyEffect)  #each site assigned a study effect
  indStudyEffect <- studyEffects[site1+1] #each individual assigned the study effect for their site
  
  #outcomes
  Ydiff <- covarImpact*(1*X1 -1*X2+1*X3 -1*X4) -5 + indStudyEffect                    #Y1-Y0
  Y    <- rnorm(totalSS, 20, sd=ySD) +(.5*X1+1*X2+.5*X3-.5*X4) +D*(Ydiff)#only exists in studies, ow NA
  allCovarY <- (.5*X1+1*X2+.5*X3-.5*X4) +D*(Ydiff)                     #all the portions of Y that depend on covariates
  CPD_out.Final  <- Y
  
  known<-data.frame(uniqueID,site=site1, R, Z, C, D, fullTNE, TNE, cotinine, Ydiff, Y,  CPD_out.Final, X1, X2, X3, X4, allCovarY)
  return(known)
}


#####Functions for EM Algorithm #######
## common between versions
#helper function for EMdiffTMiss()
logIncLike <- function(X, phi, biomarkers, betasCot0, betasCot1, betasTNE0, betasTNE1, Sig0, Sig1){
  biomarkers <- as.matrix(biomarkers)
  p<- findingp(X=X, phi=phi)
  f1<- findingf(biomarkers = biomarkers,  X=X, betasCot=betasCot1, betasTNE=betasTNE1, Sig=Sig1)
  f0<- findingf(biomarkers = biomarkers,  X=X, betasCot=betasCot0, betasTNE=betasTNE0, Sig=Sig0)
  ll <- log(p*f1 +(1- p)*f0)
  loglike<- sum(ll, na.rm = T)
  return(loglike)
} 
#helper functions for EStepTMiss()
findingp <- function(X, phi){
  X<- as.matrix(X)
  p<-1/(1+exp(-X%*%phi))
  return(p)
}
findingf <- function(biomarkers, X, betasCot, betasTNE, Sig){
  #pull out biomarker information
  Ti <- 1-is.na(biomarkers[,2])
  b1 <- biomarkers[,1]
  b2<-ifelse(Ti==0,0,biomarkers[,2])
  #pull out variance/covariance info
  sigma1 <-Sig[1]
  sigma2 <-Sig[2]
  sigma12<-Sig[3]
  #find new params
  mu1 <- X[,,drop=F]%*%betasCot    #beta10+beta11*X[,2] + beta12*X[,3]
  mu2 <- X[,,drop=F]%*%betasTNE    #beta20+beta21*X[,2] + beta22*X[,3]
  mu2condb1 <- (mu2+ (sigma12/sigma1)*(b1 - mu1))
  sigma2condb1 <- sqrt(sigma2^2 - sigma12^2 / sigma1^2)
  #lnf<- Ti*log( dnorm(x= b2, mean = mu2condb1, sd= sigma2condb1))+log(dnorm(x = b1, mean = mu1, sd = sigma1))
  f<-(dnorm(x= b2, mean = mu2condb1, sd= sigma2condb1)^Ti)*dnorm(x = b1, mean = mu1, sd = sigma1)
  return( f )
}
#L0, L1 functions for optim() - intercept, y,  covariates
#helper functions for MStepBeta()
L0 <- function(k, Di, Ti, b1, b2, X) {
  nv <- ncol(X) #total number of variables in X mat, including Y and intercept
  
  k1 <- k[1:nv]             #cotinine betas
  k2 <- k[(nv+1):(2*nv)]    #tne betas
  
  sigma1     <- k[2*(nv)+1] #sigma_1
  sigma2     <- k[2*(nv)+2] #sigma_2
  sigma12    <- k[2*(nv)+3] #sigma_12
  
  mu1 <- X[,,drop=F]%*%k1
  mu2 <- X[,,drop=F]%*%k2
  
  mu2condb1 <- (mu2+ (sigma12/sigma1)*(b1 - mu1))
  sigma2condb1 <- sqrt(sigma2^2 - sigma12^2 / sigma1^2)
  
  return(-sum( (1-Di)*Ti*log( dnorm(x= b2, mean = mu2condb1, sd= sigma2condb1))
               +(1-Di)*log(dnorm(x = b1, mean = mu1, sd = sigma1))))
}#likelihood to optimize for group 0
L1 <- function(k, Di, Ti, b1, b2, X) {
  nv <- ncol(X) #total number of variables in X mat, including Y and intercept
  
  k1 <- k[1:nv]             #cotinine betas
  k2 <- k[(nv+1):(2*nv)]    #tne betas
  
  sigma1     <- k[2*(nv)+1] #sigma_1
  sigma2     <- k[2*(nv)+2] #sigma_2
  sigma12    <- k[2*(nv)+3] #sigma_12
  
  mu1 <- X[,,drop=F]%*%k1
  mu2 <- X[,,drop=F]%*%k2
  
  mu2condb1 <- (mu2+ (sigma12/sigma1)*(b1 - mu1))
  sigma2condb1 <- sqrt(sigma2^2 - sigma12^2 / sigma1^2)
  
  return(-sum(Di*Ti*log( dnorm(x= b2, mean = mu2condb1, sd= sigma2condb1))
              +Di*log(dnorm(x = b1, mean = mu1, sd = sigma1))))
  
}#likelihood to optimize for group 1
#E & M steps
EStepTMiss <- function(X, phi, biomarkers, betasCot1, betasTNE1, Sig1, betasCot0, betasTNE0, Sig0){
  X<-as.matrix(X)
  #pull out biomarker information
  Ti <- 1-is.na(biomarkers[,2])
  b1 <- biomarkers[,1]
  b2<-ifelse(Ti==0,0,biomarkers[,2])
  #find p and f
  p <- findingp(X=X, phi=phi)#should be the same
  f1<- findingf(biomarkers = biomarkers,  X=X, betasCot=betasCot1, betasTNE=betasTNE1, Sig=Sig1)
  f0<- findingf(biomarkers = biomarkers,  X=X, betasCot=betasCot0, betasTNE=betasTNE0, Sig=Sig0)
  num   <- p*f1
  denom_orig <- p*f1 +(1- p)*f0 #or here
  denom_bounded <- pmax(denom_orig, 10^(-250))
  expectedd <- num/denom_bounded
  out<- list(expectedd=expectedd)
  return(out)
}
MStepBeta <- function(X, biomarkers, D, betasCot1, betasTNE1, Sig1, betasCot0, betasTNE0, Sig0){
  Di <- as.vector(D)
  #pull out biomarker information
  Ti <- 1-is.na(biomarkers[,2])
  b1 <- biomarkers[,1]
  b2<-ifelse(Ti==0,0,biomarkers[,2])
  #find phi
  phi <- coef(glm(as.vector(D) ~ as.matrix(X)-1, family="binomial"))
  #run optimizations
  nv <- ncol(X) #total number of variables in X mat, including Y and intercept
  tz <- rep(0, nv-1) #trailing zeros, for when we want to just set the intercept
  
  draws_group1 <- optim(par = c(betasCot1, betasTNE1, Sig1), fn = L1, method="BFGS", control = list(reltol = 1e-7), Di=Di, Ti=Ti, b1=b1, b2=b2, X=X)$par
  draws_group0 <- optim(par = c(betasCot0, betasTNE0, Sig0), fn = L0, method="BFGS", control = list(reltol = 1e-7), Di=Di, Ti=Ti, b1=b1, b2=b2, X=X)$par
  
  #group 1
  betasCot1 <- draws_group1[1:nv]
  betasTNE1 <- draws_group1[(nv+1):(2*nv)]
  Sig1      <- draws_group1[(2*nv+1):(2*(nv)+3)]
  #group 0
  betasCot0 <- draws_group0[1:nv]
  betasTNE0 <- draws_group0[(nv+1):(2*nv)]
  Sig0      <- draws_group0[(2*nv+1):(2*(nv)+3)]
  param  <- list(phi=phi, betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0)
  return(param)
}
#combinations for longer runs
#single combination of E and M steps
bothStepsTMiss <- function(X, phi, biomarkers, betasCot1, betasTNE1, Sig1, betasCot0, betasTNE0, Sig0){
  newED     <- EStepTMiss(X=X, phi=phi, biomarkers=biomarkers,  betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0)
  newParam  <- MStepBeta(X=X, biomarkers=biomarkers, D=newED$expectedd, betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0)
  newValues <- list(newED=newED$expectedd, phi=newParam$phi, betasCot0=newParam$betasCot0, betasCot1=newParam$betasCot1, betasTNE0=newParam$betasTNE0, betasTNE1=newParam$betasTNE1, Sig0=newParam$Sig0, Sig1=newParam$Sig1)
  return(newValues)
}
#EM algorithm for nIter total steps - useful for debugging
EMTMiss <-  function(X, phi, biomarkers, betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0, nIter){
  currVals <- list(phi=phi, betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0)
  for(i in 1:nIter){
    currVals <- bothStepsTMiss(X=X, phi=currVals$phi,biomarkers = biomarkers, betasCot0=currVals$betasCot0, betasCot1=currVals$betasCot1, betasTNE0=currVals$betasTNE0, betasTNE1=currVals$betasTNE1, Sig0=currVals$Sig0, Sig1=currVals$Sig1)
  }
  return(currVals)
}
#Primary function for running an EM algorithm - runs until convergence (defined using logIncLike)
EMdiffTMiss <-  function(X, phi, biomarkers, betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0, tol=0.001){
  currVals <- list(phi=phi, betasCot1=betasCot1, betasTNE1=betasTNE1, Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0)
  diffLL<-tol+1
  numIter<-0
  monotone <- 1
  while(diffLL >= tol){
    newVals <- bothStepsTMiss(X=X, phi=currVals$phi,biomarkers = biomarkers, betasCot0=currVals$betasCot0, betasCot1=currVals$betasCot1, betasTNE0=currVals$betasTNE0, betasTNE1=currVals$betasTNE1, Sig0=currVals$Sig0, Sig1=currVals$Sig1)
    newLL <- logIncLike(X=X, phi=newVals$phi, biomarkers=biomarkers, betasCot0=newVals$betasCot0, betasCot1=newVals$betasCot1, betasTNE0=newVals$betasTNE0, betasTNE1=newVals$betasTNE1, Sig0=newVals$Sig0, Sig1=newVals$Sig1)
    currLL<-logIncLike(X=X, phi=currVals$phi, biomarkers=biomarkers, betasCot0=currVals$betasCot0, betasCot1=currVals$betasCot1, betasTNE0=currVals$betasTNE0, betasTNE1=currVals$betasTNE1, Sig0=currVals$Sig0, Sig1=currVals$Sig1)
    diffLL <- abs(newLL-currLL)
    monotone <-1*(currLL<=newLL)
    currVals<-newVals
    numIter<- numIter+1
  }
  #deal with switching
  #currVals <- list(newED=results$newED, phi=results$phi, betasCot0=results$betasCot0,betasCot1=results$betasCot1,  betasTNE0=results$betasTNE0, betasTNE1=results$betasTNE1, Sig0=results$Sig0, Sig1=results$Sig1)
  
  switched0 <- (mean(X%*%currVals$betasCot1) >= mean(X%*%currVals$betasCot0))&(mean(X%*%currVals$betasTNE1) >= mean(X%*%currVals$betasTNE0))
  switched  <- switched0 #switch will be altered, switched0 is retained indicator
  while(switched){
    currVals <- list(newED=1-currVals$newED, phi=-currVals$phi, betasCot0=currVals$betasCot1,betasCot1=currVals$betasCot0, 
                     betasTNE0=currVals$betasTNE1, betasTNE1=currVals$betasTNE0, Sig0=currVals$Sig1, Sig1=currVals$Sig0)
    switched=FALSE #to end the while loop
  }
  out <- c(currVals,  diffLL=diffLL, numIter=numIter, switched= switched0, monotone=monotone)
  
  return(out)
}
####### Running Functions ######


####### Code for Final Analysis with survey weights +superlearners -for MICE imputation #####
#with pre-specified treatment assignment and adherence weights, obtain IOW point estimate
#helper function for runMethods5()
estimate5 <- function(wData, trun=10, wName=wName){
  wData$weights  <- wData[,wName]#wData%>%select(wName)
  denom<-ifelse(wData$R==0, wData$weights, NA) %>% mean(, na.rm=T)#denominator for standardizing target weights
  wData$stdWeights  <- ifelse(wData$R==0, wData$weights/denom, wData$weights)
  
  studyDataWideS <- dplyr::filter(wData,wData$R==1)#studies
  studyDataWideT <- dplyr::filter(wData,wData$R==0)#target
  studyDataWide  <- wData
  
  #Weight construction 
  #1/P(R=0)
  probR0<-(nrow(studyDataWideT))/nrow(studyDataWide)
  invprobR0<- 1/probR0
  #R <- as.numeric(studyDataWide$R)
  wrModel <-   wrModel<-glm(R ~ (X1+X2+X3+X6+X7+X8)^2+X4+X5+X9 +I(X3<=10), data=studyDataWide, 
                            family="binomial", weights=stdWeights, method=brglmFit)
                            
  studyDataWideS$wr  <- predict(wrModel,newdata = studyDataWideS, type="response")

  #weights for mu0 - correct wz usage
  studyDataWideS$w0<- invprobR0 * ((1-studyDataWideS$wr)/studyDataWideS$wr) * (1/1) * (1/(1-studyDataWideS$wz)) * (1-studyDataWideS$Z)#weights for mu(0)
  studyDataWideS$w0norm<-studyDataWideS$w0/sum(studyDataWideS$w0, na.rm=T)#normalized weights for mu(0)
  studyDataWideS$w0norm<-ifelse(studyDataWideS$w0norm >=trun, trun, studyDataWideS$w0norm)#truncate norm weights
  mu0norm<-sum(studyDataWideS$w0norm*studyDataWideS$Y, na.rm=T)#mu(0)
  
  #Proposed Method
  studyDataWideS$w1<-invprobR0 * ((1-studyDataWideS$wr)/studyDataWideS$wr) * (studyDataWideS$ED/studyDataWideS$wd2) * (1/studyDataWideS$wz) * studyDataWideS$Z#weights for mu(1)
  studyDataWideS$w1main<- studyDataWideS$w1/sum(studyDataWideS$w1, na.rm=T)#normalized weights for mu(1)
  studyDataWideS$w1main<-ifelse(studyDataWideS$w1main>=trun, trun, studyDataWideS$w1main)
  mu1main<-sum(studyDataWideS$w1main*studyDataWideS$Y, na.rm = T)
  tateNorm<-mu1main-mu0norm
  
  estimates <- tateNorm
  return(estimates)
}

#Function for running the analysis; point estimates and variance info from bootstrapping
#Default for Fay's constant (c=0.020408) from pg 76 of https://www.icpsr.umich.edu/files/NAHDAP/documentation/ug36231-all_REST.pdf
runMethods5 <- function(data, InitC0=8, InitC1=4, InitT0=4, InitT1=0, InitSig0=c(1,2,1), InitSig1=c(1,2,1), numBoot =1000, wName="R07_A_C07WGT",  c=0.020408, mouse=0){
  start.time <- Sys.time()
  totalSS <- nrow(data)
  print("write test")
  write.csv(data, "H:/Joint Work/Milena/Clean/test.csv")
  studyDataWide <- data #do not delete
  #subset to necessary datasets
  studyDataWideS<-dplyr::filter(studyDataWide,studyDataWide$R==1)#studies
  data1 <- studyDataWideS1 <-dplyr::filter(studyDataWideS,studyDataWideS$Z==1)#studies, assigned to VLNC
  studyDataWideT <-dplyr::filter(studyDataWide,studyDataWide$R==0)#target
  
  #prep for EM algorithm
  n <- nrow(data1)
  X <- as.matrix(data.frame(X0=rep(1,n), X1=data1$X1, X2=data1$X2, X3=data1$X3, X4=data1$X4,
                            X5=data1$X5, X6=data1$X6, X7=data1$X7, X8=data1$X8, X9=data1$X9, Y=data1$Y))
  biomarkers <- data1 %>% select(cotinine, TNE)
  
  #set initializations
  nv <- ncol(X) #total number of variables in X mat, including Y and intercept
  tz <- rep(0, nv-1) #trailing zeros, for when we want to just set the intercept
  phi       <- rep(0, nv) #c(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0)
  betasCot0 <-c(InitC0,tz)#should be higher group
  betasCot1 <-c(InitC1,tz)
  betasTNE0 <-c(InitT0,tz)#have to be different, or end up with identical groups and model collapses
  betasTNE1 <-c(InitT1,tz)
  Sig0 <- InitSig0
  Sig1 <- InitSig1
  
  #Weight construction for mu1
  #Adherence estimation
  #Finding P(D=1|R=1, Z=1, B, Y, X) via EM algorithm
  print("before ED")
  studyDataWideS$ED <- tryCatch({
    EMdiffOut<- EMdiffTMiss(X=X, phi=phi, biomarkers=biomarkers, betasCot1=betasCot1, betasTNE1=betasTNE1,
                            Sig1=Sig1, betasCot0=betasCot0, betasTNE0=betasTNE0, Sig0=Sig0, tol=0.001)
    studyDataWideS1$ED<-as.numeric(EMdiffOut$newED) #E[D|Y,Z=1,R=1,B, X]
    #Merge
    studyDataWideS1ED <- studyDataWideS1[, c("uniqueID", "ED")] #subset columns we want to merge
    studyDataWideS<- merge(studyDataWideS, studyDataWideS1ED, by = "uniqueID", all =T)
    studyDataWideS$ED <- ifelse(is.na(studyDataWideS$ED), 0, studyDataWideS$ED)#one-sided
    studyDataWideS$ED
  }, error=function(cond) {return(NA)})
  print("after ED")
  
  #Propensity Score = P(Z=1|R=1,X)
  Z <- as.numeric(studyDataWideS$Z)
  Xz <- data.frame(X1=studyDataWideS$X1, X2=studyDataWideS$X2, X3=studyDataWideS$X3, X4=studyDataWideS$X4,
                   X5=studyDataWideS$X5, X6=studyDataWideS$X6, X7=studyDataWideS$X7, X8=studyDataWideS$X8,
                   X9=studyDataWideS$X9)
  slz<-CV.SuperLearner(Y=Z, X=Xz, family=binomial(), V=5,
                       SL.library = c("SL.mean", "SL.glm", "SL.glmnet", 
                                      "SL.ranger"),
                       method="method.CC_nloglik")
  studyDataWideS$wz <- slz$SL.predict
  #Probability of adherence P(D=1|R=1, Z=1, X)
  ED <- as.numeric(studyDataWideS$ED)
  Xd <- Xz
  sld<-CV.SuperLearner(Y=ED, X=Xz, family=binomial(), V=5,
                       SL.library = c("SL.mean", "SL.glm", "SL.glm.interaction"),
                       method="method.CC_nloglik")
  studyDataWideS$wd2 <- sld$SL.predict
  
  EDdata <- studyDataWideS[, c("uniqueID", "wz", "ED", "wd2")] #subset columns we want to merge
  wData  <- merge(studyDataWide, EDdata, by = "uniqueID", all =T)
  
  print("before estimate5")
  print(colnames(wData))
  #Using the data with weights (created above), obtain final estimates
  estimates <- estimate5(wData = wData, wName=wName)
  if(numBoot==0){return(estimates)}
  print(estimates)
  #Use bootstrapping to obtain CI's and SD
  varRep           <- matrix(nrow = numBoot, ncol = 1)
  meanRep          <- matrix(nrow = numBoot, ncol = 1)
  names <- c("Proposed")
  colnames(varRep) <- names
  colnames(meanRep) <- names
  dat0<-dplyr::filter(wData, wData$study=="Path")
  dat1<-dplyr::filter(wData, wData$study=="Affective disordersTCORS")
  dat2<-dplyr::filter(wData, wData$study=="CENIC1 p1s1")
  dat3<-dplyr::filter(wData, wData$study=="CENIC1 p1s2")
  dat4<-dplyr::filter(wData, wData$study=="CENIC1 p2")
  dat5<-dplyr::filter(wData, wData$study=="Opioid use disorderTCORS")
  dat6<-dplyr::filter(wData, wData$study=="Women with disadvantageTCORS")
  dat7<-dplyr::filter(wData, wData$study=="CENIC1 p3")
  #Ndata <- nrow(data)
  for(i in 1:numBoot){
    print(paste0("Bootstrap number ", i))
    #resample each of the studies separately
    dat0.boot <- dat0[sample(1:nrow(dat0), nrow(dat0), replace = TRUE), ]
    dat1.boot <- dat1[sample(1:nrow(dat1), nrow(dat1), replace = TRUE), ]
    dat2.boot <- dat2[sample(1:nrow(dat2), nrow(dat2), replace = TRUE), ]
    dat3.boot <- dat3[sample(1:nrow(dat3), nrow(dat3), replace = TRUE), ]
    dat4.boot <- dat4[sample(1:nrow(dat4), nrow(dat4), replace = TRUE), ]
    dat5.boot <- dat5[sample(1:nrow(dat5), nrow(dat5), replace = TRUE), ]
    dat6.boot <- dat6[sample(1:nrow(dat6), nrow(dat6), replace = TRUE), ]
    dat7.boot <- dat7[sample(1:nrow(dat7), nrow(dat7), replace = TRUE), ]
    data.boot <- rbind(dat0.boot,dat1.boot,dat2.boot,dat3.boot,dat4.boot,dat5.boot,dat6.boot, dat7.boot)
    
    #estimate for a given bootstrap
    #wDataB  <- merge(data.boot, baseWeights, by = "uniqueID", all =T)
    tauB <- estimate5(wData = data.boot, wName=wName)
    
    tau           <- matrix(nrow = 100, ncol = 1)
    sdiff         <- matrix(nrow = 100, ncol = 1)
    for(r in 1:100){
      wNameR=paste0(wName, r)
      tau[r,] <- estimate5(wData = data.boot, wName=wNameR)
      sdiff[r,] <- (tau[r,]-tauB)^2
    }
    varRep[i,] <- c*colSums(sdiff)
    meanRep[i,] <- colMeans(tau, na.rm=T)
    #if(i%%100==0){write.csv(varRep, file=paste0("//icpsr-vde/vdeprofiles$/milensi/Documents//results/varRep_",i,"_", mouse,".csv"))} 
    #if(i%%100==0){write.csv(meanRep,file=paste0("//icpsr-vde/vdeprofiles$/milensi/Documents//results/meanRep_",i,"_", mouse,".csv"))}
  }
  Vars <- colMeans(varRep) + apply(meanRep,2,var, na.rm=T)
  SDs <- sqrt(Vars) #should give me a vector out, but check just in case
  LCIs <- estimates -qnorm(.975)*SDs
  UCIs <- estimates +qnorm(.975)*SDs
  numNA <- apply(meanRep,2,is.na) %>% colSums() 
  #tally NA's
  end.time <- Sys.time()
  minutes <- difftime(end.time, start.time, units = "mins")
  together <- cbind(estimates=estimates, SD=SDs, LCI=LCIs, UCI=UCIs, 
                    numNA=numNA, numBoot=numBoot, 
                    totalSS=totalSS, minutes=minutes, mouse=mouse)
  write.csv(together,file=paste0("H:/Joint Work/Milena/Clean/final/results_", mouse,".csv"))
  return(together)
}




