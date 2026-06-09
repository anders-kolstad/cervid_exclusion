### LIBRARY  #############
library(car)
library(lmerTest)
#library(lsmeans)
library(predictmeans)
library(lattice)
library(MASS)
##### IMPORT + PREP  ##############
DF_soil <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/DF_soil.csv", sep=";")
productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
precipitation <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/Precipitation TB and PRS sums.csv", sep=";")


head(DF_soil[,c(1,3,4,5)],8)
tail(DF_soil[,1:8])
DF_soil <- DF_soil[-91,]
levels(DF_soil$treatment)
DF_soil$treatment <- droplevels(DF_soil$treatment)
DF_soil$REC_type <- droplevels(DF_soil$REC_type)
levels(DF_soil$treatment)[1] <- "Control"  # space was causing problems
#head(DF_soil)
DF_soil$totN <- DF_soil$NO3.N+DF_soil$NH4.N
DF_soil$relNit <- DF_soil$NO3.N/DF_soil$totN
DF_soil$standTempSum <- DF_soil$TB_tempSum-mean(DF_soil$TB_tempSum, na.rm=T)


# adding productivity and precipitation
DF_soil <- within(DF_soil, PI <- productivity$PI[match(DF_soil$localityID, productivity$lokalitetid)])
DF_soil <- within(DF_soil, PRS_precip <- precipitation$PRS_precipitation[match(DF_soil$localityID, precipitation$locationID)])


#### FILTER ############
DF_sub <- DF_soil[DF_soil$thinned=="no",]

# PLOT ID
DF_sub$plot <- interaction(DF_sub$localityID, DF_sub$treatment, sep="")
### NO3 Investigation ######
hist(DF_sub$PRS.retrieval.Jdate)
hist(DF_sub$PRS.deplyment.length, breaks = 20)

summary(DF_sub$NO3.N)
plot(DF_sub$NO3.N)
plot(DF_soil$NO3.N~DF_soil$locationTrondelag, pch=ifelse(DF_sub$treatment == "Control", 21, 24), 
         cex=1.3, lwd=2,
          xlab="Site number", ylab="NO3")
legend("topright", c("Browsed", "Exclosure"), pch=c(21,24), bty="o", cex=1)

plot(DF_soil$REC_type, log(DF_soil$NO3.N+1)) # could PP reduce NO3?
plot(DF_soil$PRS.deployment.Jdate, log(DF_soil$NO3.N+1)) # 
plot(DF_soil$PRS.deplyment.length, log(DF_soil$NO3.N+1)) # as expected - cannot compare between sites

dotchart(DF_sub$NO3.N, groups=DF_sub$treatment, main="")


# NH4
summary(DF_sub$NH4.N)
plot(DF_sub$NH4.N)
plot(DF_soil$NH4.N~DF_soil$locationTrondelag, pch=ifelse(DF_sub$treatment == "Control", 21, 24), 
     cex=1.3, lwd=2,
     xlab="Site number", ylab="NH4")
legend("topright", c("Browsed", "Exclosure"), pch=c(21,24), bty="o", cex=1)

plot(DF_soil$REC_type, DF_soil$NH4.N) # could PP reduce NO3?
plot(DF_soil$PRS.deployment.Jdate, DF_soil$NH4.N) # 
plot(DF_soil$PRS.deplyment.length, DF_soil$NH4.N) # 

dotchart(DF_soil$NH4.N, groups=DF_soil$treatment, main="")


#  Interaction plots ###########

Nagg <- aggregate(cbind(PI=DF_sub$PI, NO3=DF_sub$NO3.N, NH4=DF_sub$NH4.N, totN= DF_sub$totN, relN=DF_sub$relNit),
               by=list(locationID = DF_sub$localityID, site = DF_sub$localityName, 
                       TRT= DF_sub$treatment, REC = DF_sub$REC_type), FUN=mean, na.rm=T)
interaction.plot(x.factor = Nagg$PI, trace.factor = Nagg$TRT, response = Nagg$NO3)
interaction.plot(x.factor = Nagg$PI, trace.factor = Nagg$TRT, response = Nagg$NH4)
interaction.plot(x.factor = Nagg$PI, trace.factor = Nagg$TRT, response = Nagg$totN)
interaction.plot(x.factor = Nagg$PI, trace.factor = Nagg$TRT, response = Nagg$relN)

#**********************##########
# NO3 ############
mNO3 <- lmer(NO3.N~treatment*PI+(1|localityID), data=DF_sub) 
mNO3.1 <- lmer(NO3.N~treatment*PI+(1|localityID)+(1|REC_type), data=DF_sub)
mNO3.2 <- lmer(NO3.N~treatment*PI+(1|localityID)+(1|PRS.deployment.Jdate), data=DF_sub)
mNO3.3 <- lmer(NO3.N~treatment*PI+(1|localityID)+(1|PRS.deplyment.length), data=DF_sub)

AIC(mNO3, mNO3.1, mNO3.2, mNO3.3)
# EverythinG OK?
plot(mNO3) 
#NO!

mNO3 <- lmer(log(NO3.N+1)~treatment*PI+(1|localityID/plot), data=DF_sub)

plot(mNO3)
qqnorm(resid(mNO3)) #no
qqline(resid(mNO3))

# the variance is not due to any of the other variables.
# The 'best' option is GLMM
# another solution is to avgerage out some variation:

d <- aggregate(cbind(PI=DF_sub$PI, NO3=DF_sub$NO3.N, NH4=DF_sub$NH4.N, totN=DF_sub$totN, relNit=DF_sub$relNit,
                     temp=DF_sub$PRS_tempSum, 
                     prec=DF_sub$PRS_precip, burial_length = DF_sub$PRS.deplyment.length, 
                     start = DF_sub$PRS.deployment.Jdate, rec=DF_sub$REC_type),
               by=list(locationID = DF_sub$localityID, site = DF_sub$localityName, TRT= DF_sub$treatment), 
               FUN=mean, na.rm=T)

d$lNO3 <- log(d$NO3+1)
mNO3_full <- lmer(lNO3~TRT*PI+(1|locationID), data=d)
plot(mNO3_full) #better...
RmNO3 <- resid(mNO3_full) 
qqnorm(RmNO3) #kinda
plot(d$TRT, RmNO3) #OK
plot(d$PI, RmNO3) #OK

CookD(mNO3) #OK 0.25

mNO3_both <- update(mNO3_full, .~. -TRT:PI)
anova(mNO3_full, mNO3_both)
Anova(mNO3_both)
mNO3_pi <- update(mNO3_both, .~. -TRT)
anova(mNO3_pi, mNO3_both)
mNO3_ <- update(mNO3_pi, .~. -PI)
anova(mNO3_pi, mNO3_) # PI : 1.2493      1     0.2637
mNO3_trt <- update(mNO3_, .~. +TRT)
anova(mNO3_trt, mNO3_) # TRT:0.0033      1     0.9545


#intraclass correlation  ##############
summary(mNO3_) # n=24

0.9444^2/(0.9444^2+0.3675^2) #0.8684877

# Correlations#########
hist(d$lNO3)
plot(d$prec, d$lNO3)
cor.test(d$prec, d$lNO3, method = "spearman")
plot(d$temp, d$lNO3)
cor.test(d$temp, d$lNO3, method = "spearman")
plot(d$burial_length, d$lNO3)
abline(lm(d$lNO3~ d$burial_length))
cor.test(d$burial_length, d$lNO3, method = "spearman")
cor.test(DF_sub$PRS.deplyment.length, DF_sub$NO3.N, method = "spearman")
cor.test(DF_sub$PRS_tempSum, DF_sub$NO3.N, method = "spearman")
cor.test(DF_sub$PRS_precip, DF_sub$NO3.N, method = "spearman")
cor.test(DF_sub$PRS_precip, DF_sub$PRS.deplyment.length, method = "spearman")
cor.test(DF_sub$PRS_tempSum, DF_sub$PRS.deplyment.length, method = "spearman")



# table of means
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(d$NO3, d$TRT, mean, na.rm=T)
tapply(d$NO3, d$TRT, std)


#****************############
# NH4 ###################
mNH <- lmer(NH4.N~treatment*PI+(1|localityID), data=DF_sub)
mNHrec <- lmer(NH4.N~treatment*PI+(1|localityID)+(1|REC_type), data=DF_sub)
#mNHdep <- lmer(NH4.N~treatment*PI+(1|localityID)+(1|PRS.deployment.Jdate), data=DF_sub)
mNHdep <- lmer(NH4.N~treatment*PI+(1|localityID)+(1|DF_sub$PRS.deplyment.length), data=DF_sub)

AIC(mNH, mNHrec, mNHdep)
# just locality

# Everything OK?  ########
plot(mNH)
# NO. Funnel shape

# Transform ##############
DF_sub$lNH <- log(DF_sub$NH4.N+1)
mNH_full <- lmer(lNH~treatment*PI+(1|localityID), data=DF_sub) 
plot(mNH_full)


#d$lNH4 <- log(d$NH4)
#mNH_full <- lmer(lNH4~TRT*PI+(1|locationID), data=d)
#plot(mNH_full)
# OK
RmNH <- resid(mNH_full) 
qqnorm(RmNH) #OK
plot(DF_sub$treatment, RmNH) #OK
plot(DF_sub$PI, RmNH) #OK

CookD(mNH_full) #OK
xyplot(RmNH ~ fitted(mNH_full)|DF_sub$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       })
# OK
summary(mNH_full) 

# Fixed str ###########
mNH_both <- update(mNH_full, .~. -treatment:PI)
anova(mNH_full, mNH_both)
Anova(mNH_both)
mNHpi <- update(mNH_both, .~. -treatment)
anova(mNH_both, mNHpi)
mNH_ <- update(mNHpi, .~. -PI)
anova(mNHpi, mNH_) # PI : 0.2487      1      0.618
mNH_trt <- update(mNH_, .~. +treatment)
anova(mNH_, mNH_trt) # TRT: 4e-04      1     0.9832
#drop all


# Everything still OK? #######
plot(mNH_)
RmNH <- resid(mNH_) 
qqnorm(RmNH) #OK
plot(DF_sub$treatment, RmNH) #OK
plot(DF_sub$PI, RmNH) #OK

#CookD(mNH4)
xyplot(RmNH ~ fitted(mNH_)|DF_sub$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       }) #OK



#intraclass correlation  ##############
summary(mNH_) # n=72

0.4979^2/(0.4979^2+0.5656 ^2) #0.4365992

# Correlations #########

cor.test(DF_sub$PRS.deplyment.length, DF_sub$NH4.N, method="spearman")   
cor.test(DF_sub$PRS_tempSum, DF_sub$NH4.N,method="spearman")
cor.test(DF_sub$PRS_precip, DF_sub$NH4.N,method="spearman")

# table of means
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(DF_sub$NH4.N, DF_sub$treatment, mean, na.rm=T)
tapply(DF_sub$NH4.N, DF_sub$treatment, std)

# *****************####
## total N#############
DF_sub$lN <- log(DF_sub$totN+1)
mtN_tot <- lmer(lN~treatment*PI+(1|localityID), data=DF_sub)
mtN_tot2 <- lmer(totN~TRT*PI+(1|locationID)+(1|burial_length), data=d)
mtN_tot3 <- lmer(totN~TRT*PI+(1|locationID)+(1|rec), data=d)
AIC(mtN_tot, mtN_tot2, mtN_tot3)
#just location

plot(mtN_tot)
RmN <- resid(mtN_tot) 
qqnorm(RmN) #OK
plot(DF_sub$treatment, RmN) #OK
plot(DF_sub$PI, RmN) #OK

#CookD(mNH4)
xyplot(RmN ~ fitted(mtN_tot)|DF_sub$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       }) #OK, not perfect but ok
summary(mtN_tot) # N=72
# Fixed str###########
mN_both <- update(mN_tot, .~. -treatment:PI)
anova(mN_tot, mN_both)
Anova(mN_both)
mN_trt <- update(mN_both, .~. -PI)
anova(mN_both, mN_trt)
mN_ <- update(mN_trt, .~. -treatment)
anova(mN_trt, mN_) # TRT: 0.5241      1     0.4691
mN_pi <- update(mN_, .~. +PI)
anova(mN_, mN_pi) # PI: 0.0639      1     0.8004

#drop all

plot(mN_)
RmN <- resid(mN_) 
qqnorm(RmN) #OK
plot(d$TRT, RmN) #OK
plot(d$PI, RmN) #OK


## IC  ########
summary(mN_) #N=72
9.087^2/(9.087^2+15.226^2) #0.2626347


## table of means ########
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(d$totN, d$TRT, mean, na.rm=T)
tapply(d$totN, d$TRT, std)

# Correlations ####
hist(DF_sub$totN)
plot(DF_sub$PRS_tempSum, DF_sub$lN)
cor.test(DF_sub$PRS_tempSum, DF_sub$lN)  #p-value = 0.07396, R=-0.2133984 
plot(DF_sub$PRS_precip, DF_sub$lN)

cor.test(DF_sub$PRS.deplyment.length, DF_sub$totN, method = "spearman") 
cor.test(DF_sub$PRS_precip, DF_sub$totN, method = "spearman")
cor.test(DF_sub$PRS_tempSum, DF_sub$totN, method = "spearman")

cor.test(DF_sub$PRS_tempSum, DF_sub$PRS_precip, method = "spearman")


#***************************#######
## rel nit  #######################


mNIT <- lmer(relNit~TRT*PI+(1|locationID), data=d)
mNIT2 <- lmer(relNit~TRT*PI+(1|locationID)+(1|burial_length), data=d)
mNIT3 <- lmer(relNit~TRT*PI+(1|locationID)+(1|rec), data=d)
AIC(mNIT, mNIT2, mNIT3)
# just loc
plot(mNIT)




#mNIT <- lmer(tNIT~TRT*PI+(1|locationID), data=d)
plot(mNIT)
RmNIT <- resid(mNIT) 
qqnorm(RmNIT) #kinda
qqline(RmNIT)
plot(d$TRT, RmNIT) #OK
plot(d$PI, RmNIT) #OK

CookD(mNIT)
xyplot(RmNIT ~ fitted(mNIT)|d$TRT,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       }) #decent w arcsine sqrt


mNIT_both <- lmer(relNit~TRT+PI+(1|locationID), data=d)
anova(mNIT, mNIT_both)
Anova(mNIT_both)
mNIT_trt <- lmer(relNit~TRT+(1|locationID), data=d)
anova(mNIT_both, mNIT_trt)
mNIT_ <- lmer(relNit~1+(1|locationID), data=d)
anova(mNIT_trt, mNIT_) #TRT:3.2997      1    0.06929 .
mNIT_pi <- lmer(relNit~PI+(1|locationID), data=d)
anova(mNIT_pi, mNIT_) #PI : 0.6134      1     0.4335

summary(mNIT_)
0.17949^2/(0.17949^2+0.05944^2) #0.901171

d3 <- melt(d2, id.vars = c("locationID", "TRT"))
d4 <- dcast(d3, locationID    ~ TRT+variable,
            value.var = "value", fun.aggregate = sum )
d4$NITdiff <- d4$Exclosure_NIT-d4$Control_NIT
boxplot(d4$NITdiff, horizontal = T, main="", 
        xlab="Difference in Relative Nitrification (Excl. - Control)", 
        axes=F, col="gray95", boxlwd =2, lwd=2, outpch=NA)
stripchart(d4$NITdiff, vertical = F, method="jitter", pch=21, 
           col="black",
           cex=2, bg="yellow", add=T)
axis(1, lwd=2)
abline(v=0, lwd=2)

## Correlations ########
cor.test(DF_sub$PRS.deplyment.length, DF_sub$relNit, method = "spearman") 
cor.test(DF_sub$PRS_precip, DF_sub$relNit, method = "spearman")
cor.test(DF_sub$PRS_tempSum, DF_sub$relNit, method = "spearman")


## table of means ########
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(d$relNit, d$TRT, mean, na.rm=T)
tapply(d$relNit, d$TRT, std)




