### LIBRARY  #############
library(car)
library(MASS)
##### IMPORT + PREP  ##############
.pardefault <- par(no.readonly = T)

DF_soil <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/DF_soil.csv", sep=";")
productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")



head(DF_soil[,c(1,3,4,5)],8)
tail(DF_soil[,1:8])
DF_soil <- DF_soil[-91,]
levels(DF_soil$treatment)
DF_soil$treatment <- droplevels(DF_soil$treatment)
levels(DF_soil$treatment)[1] <- "Control"  # space was causing problems
#head(DF_soil)
DF_soil$totN <- DF_soil$NO3.N+DF_soil$NH4.N
DF_soil$relNit <- DF_soil$NO3.N/DF_soil$totN
DF_soil$standTempSum <- DF_soil$TB_tempSum-mean(DF_soil$TB_tempSum, na.rm=T)


# adding productivity
DF_soil <- within(DF_soil, PI <- productivity$PI[match(DF_soil$localityID, productivity$lokalitetid)])

# adding metabolic biomass - tried it - abselutely do signal
#flater <- read.csv("M:/Anders L Kolstad/systherb data/site info/flater.csv", sep=";")
#flater$ungulates <- flater$Moose+flater$Red.deer*flater$Roe.deer
#DF_soil <- within(DF_soil, metBiomass <- flater$ungulates[match(DF_soil$localityID, flater$LokalitetID)])

# add mean soil temperature from control sites
temp <- aggregate(cbind(JuneTemp = DF_soil$avg_June_temp),  
                  by=list(locationID=DF_soil$localityID), FUN = mean, na.rm=T)
DF_soil <- within(DF_soil, avgJuneSoilTempControl <- temp$JuneTemp[match(DF_soil$localityID, temp$locationID)])

# add precipitation
precipitation <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/Precipitation TB and PRS sums.csv", sep=";")
DF_soil <- within(DF_soil, TB_precip <- precipitation$TB_precipitation[match(DF_soil$localityID, precipitation$locationID)])
DF_soil <- within(DF_soil, PRS_precip <- precipitation$PRS_precipitation[match(DF_soil$localityID, precipitation$locationID)])


#plot(DF_soil$avg_June_temp~DF_soil$locationTrondelag, pch=ifelse(DF_soil$thinned == "no", 21, 24), 
#     cex=1.3, lwd=2,
#     xlab="Site number", ylab=expression("avg June soil temp"~italic("k")))
#legend("topright", c("Browsed", "Thinned"), pch=c(21,24), bty="o", cex=1)



#### FILTER ############
DF_sub <- DF_soil[DF_soil$thinned=="no",]
#DF_sub$L.k <- log(DF_sub$k)


# ************* ###########
# BASIC STATS ############
#summary(DF_sub$tea_bag_deployment_length)
#plot(DF_sub$tea_bag_deployment_date, las=2)

#length(na.omit(DF_sub$hole_in.TB)) # 6 in DF_sub
#length(na.omit(DF_soil$hole_in.TB)) # 8 in total data set

# *************** ##########
# Investigate k and S #######
##  k  ##
#plot(DF_sub$k)
#plot(DF_sub$k~DF_sub$locationTrondelag, pch=ifelse(DF_sub$treatment == "Control", 21, 24), 
#     cex=1.3, lwd=2,
#     xlab="Site number", ylab=expression("Decomposition rate"~italic("k")))
#legend("topright", c("Browsed", "Exclosure", "Thinned"), pch=c(1,2,16), bty="o", cex=1)


#DF_soil[14,]                               # outlier? Tea bags re-weighed, without changing the results.
#hist(DF_soil$k)
#identify(DF_soil$k~DF_soil$locationTrondelag, plot = T) 
#((DF_soil$k[14]-mean(DF_soil$k, na.rm=T))/sd(DF_soil$k, na.rm=T))    # SD unit 5.7 (for the total , but note that the variation at location ID 13 is greater than the average)

# I will not!!! remove the datapoint because:
# - there's reason to believe soil heterogeniety is large
# - location also has very high NO3 and temperature
# - there were no holes in the tea bags


#par(mfrow=c(2,2))
#dotchart(DF_sub$k, groups=DF_sub$treatment, main="k")
#dotchart(DF_sub$S, groups=DF_sub$treatment, main="S")
#dotchart(DF_sub$tea_bag_deployment_length, groups=DF_sub$treatment, main="deploy length")
#dotchart(DF_sub$TB_tempSum, groups=DF_sub$treatment, main="tempSum")
#par(.pardefault)

#DF_sub$L.k <- log(DF_sub$k)

#colnames(DF_sub)
#pairs(DF_sub[,c(4,11,21,37,38, 52)],
#      lower.panel=panel.smooth, upper.panel=panel.cor,diag.panel=panel.hist)  # run scipt 'correlation matrix'

### INTERACTION PLOT ###############

d <- aggregate(cbind(PI=DF_sub$PI, k=DF_sub$k, S=DF_sub$S, 
                     temp=DF_sub$TB_tempSum, prec=DF_sub$TB_precip,
                     deployment_length=DF_sub$tea_bag_deployment_length,
                     start=DF_sub$tea_bag_deployment_Jdate),
               by=list(locationID = DF_sub$localityID, site = DF_sub$localityName, TRT= DF_sub$treatment), FUN=mean, na.rm=T)
#d <- within(d, siteTemp <- temp$JuneTemp[match(d$locationID, temp$locationID)])

#par(mfrow=c(2,2))
interaction.plot(x.factor = d$PI, trace.factor = d$TRT, response = d$k)
interaction.plot(x.factor = d$PI, trace.factor = d$TRT, response = d$S)   # clear PI effect, but no trt or interaction effect visible
#interaction.plot(x.factor = d$siteTemp, trace.factor = d$TRT, response = d$k)
#interaction.plot(x.factor = d$siteTemp, trace.factor = d$TRT, response = d$S)
#par(.pardefault)



##  S  ##
#plot(DF_soil$S~DF_soil$locationTrondelag, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
#     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="Site number", ylab=expression("Stabilisation factor"~italic("S")),
#     ylim=c(0.18, 0.60))

#legend("topright", c("Browsed", "Exclosure", "Thinned"), pch=c(1,2,16), bty="o", cex=1)

#dotchart(DF_sub$S, groups=DF_sub$treatment)
#colnames(DF_sub)
#pairs(DF_sub[,c(4,53,11,20,38)],
#      lower.panel=panel.smooth, upper.panel=panel.cor,diag.panel=panel.hist) # run scipt 'correlation matrix'




# ********************* ############
# First plots  #####################
# compare productivity, totN, and temperture


#head(DF_sub[,c(1:4,49)])
#tail(DF_sub[,c(1:4,51)])

#plot(DF_soil$S~DF_soil$annInc_kg_m2, pch=ifelse(DF_soil$treatment == "Control", 21, 24), cex=1.3, lwd=2,
#     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="Site Productivity", ylab=expression("Stabilisation factor"~italic("S")),
#     ylim=c(0.18, 0.60))


#plot(DF_soil$k~DF_soil$annInc_kg_m2, pch=ifelse(DF_soil$treatment == "Control", 21, 24), cex=1.3, lwd=2,
#     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="Site Productivity", ylab=expression("Decomposition rate"~italic("k")))


##### plot against burial length ################
#plot(DF_soil$S~DF_soil$tea_bag_deployment_length, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), 
#     cex=1.3, lwd=2,
#     bg= ifelse(DF_soil$thinned == "no", "white", "black"), 
#     xlab="Burial length", ylab=expression("Stabilisation factor"~italic("S")),
#     ylim=c(0.18, 0.60))
      ## no pattern - good
      ## range 85 - 97 days
#plot(DF_soil$k~DF_soil$tea_bag_deployment_length, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), 
#     cex=1.3, lwd=2,
#     bg= ifelse(DF_soil$thinned == "no", "white", "black"), 
#     xlab="Burial length", ylab=expression("Decomposition rate"~italic("k")))
      # no pattern

#plot(DF_sub$tea_bag_deployment_length, DF_sub$TB_tempSum)


## ******************* ##############
######## lmer   ####################

#some frequnetly used packages
library(car)
#library(influence.ME)
#library(multcomp)
#library(multcompView)
#library(lsmeans)
require(lmerTest) 
library(lme4)
library(nlme) #GLS
library(MASS)
library(lattice) # xyplot
library(predictmeans) # CookD
require(lsmeans)
######### where to put temperature ############
# as a random intercept...
# if a variable is measured, and not selected a priori, and it has large sampling error compared to the range 
# (and I think in this case soil temperature does)
# then it cannot be said to be deterministic and should NOT be treated as a fixed effect
# (see Zuur etal 2009 p 21)

#making a reduced df without NAs:
#this makes it possible to do work with residuals for each of the groups...
colnames(DF_sub)
D1 <- na.omit(DF_sub[,c(1,4,9,11,20,21,37,38,51,52,53,54)]) #obs! one subplot has NA for temperature !!!
head(D1, 8)


####***************#####
####    S          ######
###########################

summary(aov(S~TRT*PI+Error(locationID/plot), data=d))
summary(aov(S~treatment*PI+Error(localityID:treatment), data=DF_sub))

#start with all fixed effects
M1 <- gls(S~treatment*PI, data = D1)  #nlme
M2 <- lmer(S~treatment*PI+ (1|localityID), data = DF_sub)
M3 <- lmer(S~treatment*PI + (1|localityID)+(1|tea_bag_deployment_length),data = D1)
head(D1)
version
AIC(M1, M2, M3)
# Keep location only. Deplyment length (only) has lowest AIC, but I want to keep location a priori.

# EverythinG OK?
EM2 <- resid(M2) 
plot(M2) #OK
qqnorm(EM2) #OK
plot(D1$treatment, EM2) #OK
plot(D1$PI, EM2) #OK
#plot(D1$metBiomass, EM2) #OK
CookD(M2) #OK

library(lattice)
xyplot(EM2 ~ fitted(M2)|D1$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       })
# some slope, but not problematic


###############################
# find optimal fixed structure
# METHOD 1
# Using step to reduce model, then adding single (non-significnt) terms to report stats on them as well
#M2AIC <- lme(S~treatment*annInc_kg_m2+metBiomass*treatment, random = ~1|localityID, method="ML", data = D1)
#stepAIC(M2AIC)  # strange that AIC want to keep annInc even thoug its far from significant
#M2AIC <- lmer(S~annInc_kg_m2+ (1|localityID),data = D1)
#Anova(M2AIC)
M2_full <- lmer(S~treatment*PI+(1|localityID), data = DF_sub, REML=T)
plot(M2_full)
M2_both <- lmer(S~treatment+PI+(1|localityID), data = DF_sub, REML=T)
anova(M2_full, M2_both)
Anova(M2_both)
M2_pi <- lmer(S~PI+(1|localityID), data = DF_sub, REML=T)
anova(M2_pi, M2_both)
M2_ <- lmer(S~1+(1|localityID), data = DF_sub, REML=T)
anova(M2_pi, M2_) # PI : 3.6761      1     0.0552 .
M2_trt <- lmer(S~treatment+(1|localityID), data = DF_sub, REML=T)
anova(M2_trt, M2_) # TRT : 0.9481      1     0.3302


plot(d$S, d$PI)


#########################
# EverythinG still OK? #############
###########################
# OPS, validation need to hold both for minimal adequate model and when single terms are added

RmodS <- resid(M2_) 
plot(RmodS) #OK
qqnorm(RmodS) #OK
plot(D1$treatment, RmodS) #OK
plot(D1$PI, RmodS) #OK
CookD(modS) #OK
xyplot(RmodS ~ fitted(modS)|D1$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       })
# Good enough



#intraclass correlation  ##############
summary(M2_)
0.03990^2/(0.03990^2+0.05561^2) # 0.3398476


# table of means ##################
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(d$S, d$TRT, mean, na.rm=T)
tapply(d$S, d$TRT, std)

# sig effects plotted ########
plot(D1$PI, D1$S, xlab="Productivity Index", ylab=expression("Stabilisation factor"~italic("S")))
require(plotrix)
ablineclip(0.33301, 0.04121, x1 = min(D1$PI), x2 = max(D1$PI))

interaction.plot(x.factor = round(d$PI, 2), trace.factor = d$TRT, response = d$S, xlab="Productivity Index", 
                 ylab=expression("Stabilisation factor"~italic("S")),
                 trace.label = "Treatment",
                 las=2, xtick = F   )


# correlations ##################
plot(DF_soil$TB_tempSum, DF_soil$S)
hist(d_sites$S)
cor.test(DF_soil$S, DF_soil$TB_tempSum, method="spearman")
cor.test(DF_soil$S, DF_soil$tea_bag_deployment_length, method="spearman")
cor.test(DF_soil$S, DF_soil$TB_precip, method="spearman")


cor.test(DF_soil$tea_bag_deployment_length, DF_soil$TB_tempSum, method="spearman")
cor.test(DF_soil$tea_bag_deployment_length, DF_soil$TB_precip,method="spearman")
cor.test(DF_soil$TB_tempSum, DF_soil$TB_precip, method="spearman")


plot(DF_soil$TB_precip, DF_soil$S)
cor.test(DF_soil$S, DF_soil$TB_precip)

step_reg <- lm(S~deployment_length+temp+prec, data=d)
plot(step_reg)
stepAIC(step_reg)
step_reg <- lm(formula = S ~ temp, data = d)
summary(step_reg)
plot(d$S, d$start)
plot(d$start, d$deployment_length)
cor.te(d$start, d$deployment_length)
# Question: should I use every data point in theis correlation, or should I aggregate to site level. Doing this increases the correlation
# coefficient, but decreses the p-value. I think its OK to analyse all data points.
#d_sites <- aggregate(cbind(annInc=DF_soil$annInc_kg_m2, k=DF_soil$k, S=DF_soil$S, TB_precip = DF_soil$TB_precip),
#               by=list(locationID = DF_soil$localityID, site = DF_soil$localityName), FUN=mean, na.rm=T)
#plot(d_sites$TB_precip, d_sites$S)
#cor.test(d_sites$S, d_sites$TB_precip)

#plot(DF_soil$k, DF_soil$S)
#cor.test(DF_soil$S, DF_soil$k)
# high decomposition rate is assisiated with less complete decomposition, as is expected (see Berg papers and "litter book")

######**************############
#####      k       ##############
################################
D1$logK <- log(D1$k)
#start with all fixed effects
M1k <- glm(logK~treatment*PI, data = D1)  #nlme
M2k <- lmer(logK~treatment*PI+ (1|localityID), data = D1)
M3k <- lmer(logK~treatment*PI + (1|localityID)+(1|tea_bag_deployment_length),data = D1)
M4k <- lmer(logK~treatment*PI + (1|localityID)+(1|tea_bag_deployment_Jdate),data = D1)

AIC(M1k, M2k, M3k, M4k)
# the GLS has the lowest AIC, but I chose to keep site as a random effect non the less.


# EverythinG OK  ..  after log tranformation ?
RmodK <- resid(M2k) 
plot(M2k) # OK
qqnorm(RmodK) # OK(ish)
plot(D1$treatment, RmodK) # OK
plot(D1$PI, RmodK) # OK
CookD(M2k) # max ~0.09

library(lattice)
# THins inly works of XXX is categorical
xyplot(RmodK ~ fitted(M2k)|D1$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       })
# OK

###############################
# find optimal fixed structure

drop1(M2k)
M2k2 <- update(M2k, .~. -treatment:PI)
drop1(M2k2)
M2k3 <- update(M2k2, .~. -treatment)
drop1(M2k3)
modK <- M2k3
# keep PI

#########################
# EverythinG still OK?...
RmodK2 <- resid(M2k3) 
plot(M2k3) # OK
qqnorm(RmodK2) # OK(ish)
plot(D1$treatment, RmodK2) # OK
plot(D1$PI, RmodK2) # OK
CookD(M2k2) # max ~0.13

library(lattice)
# THins inly works of XXX is categorical
xyplot(RmodK2 ~ fitted(M2k3)|D1$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       })
# OK





# main effects:  ###########
###############################
modK_trt <- update(modK, .~. +treatment)
modK_pi <- update(modK, .~. -PI)
anova(modK, modK_trt)   # X=0.2162      df1     P= 0.642
anova(modK, modK_pi)    # X=3.1221      df1    P=0.07724


#intraclass correlation #######
summary(modK)
0.1169^2/(0.1169^2+0.3193^2) # 0.1181961

#table of means ################################
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(D1$k, D1$treatment, mean, na.rm=T)
tapply(D1$k, D1$treatment, std)

# correlations ######
plot(log(DF_soil$k), DF_soil$TB_tempSum)
hist(log(DF_soil$k))
cor.test(log(DF_soil$k), DF_soil$TB_tempSum)
cor.test(log(DF_soil$k), DF_soil$TB_precip)

cor.test(DF_sub$k, DF_sub$TB_tempSum, method="spearman")
cor.test(DF_sub$k, DF_sub$TB_precip, method="spearman")
cor.test(DF_sub$k, DF_sub$tea_bag_deployment_length, method="spearman")


# **************************########
# END ##############################
# **************************########

# plots S  ###########
library(dplyr)
head(D1, 8)
D1a <- aggregate(cbind(k = D1$k, S = D1$S),  
                      list(loc=D1$localityID, 
                           trt=D1$treatment,
                           prod_class =D1$prod_class), FUN = mean, na.rm=T)
head(D1a)

library(reshape2)
dat_long <- melt(D1a, id.vars = c("loc","trt"))
dat_wide <- dcast(dat_long, loc~trt+variable, value.var = "value")
dat_wide$k_diff <- dat_wide$Exclosure_k - dat_wide$`Control_k`
dat_wide$S_diff <- dat_wide$Exclosure_S - dat_wide$`Control_S`


# get sample size
summary(D1a$prod_class)

par(mfrow=c(1,2))
boxplot(S~trt+prod_class, data = D1a, axes = F, ylim = c(0.1,0.55), col = "gray",
        at=c(1,2,4,5,7,8), ylab = "S")
axis(1, at=c(1,2,4,5,7,8), labels = F); axis(2, las=2); 
mtext(rep(c("B","UB"), times=3), side=1, line=0.8, at=c(1,2,4,5,7,8))
mtext(c("12","13", "14"), side=1, line=1.2, at=c(1.5, 4.5, 7.5))
text(x=c(1.5, 4.5, 7.5), 0.11, c("n=3","n=6", "n=3"))
box()


boxplot(dat_wide$S_diff,  axes = F, ylim = c(-0.08,0.08), xlim=c(0.7,1.5), 
        horizontal = T, col="gray", notch = T, xlab="Change in S\n(exclosure-control)", cex.lab = 1.2)
abline(v=0, lwd=2, lty =2); axis(1, lwd = 2)
text(-0.04, 1.4, "slope= -0.014\nse= 0.014\nn = 12\nsig.= ns.")



#library(car)
#Anova(mFull)  
# also gives p-values. Give slightly different result than using anova() on lmerTest output,
# for example prod_class is now only sig in interation with treatment. 
# For both methods, treatment is sig even though F<2


#cld(lsmeans(mFull, ~treatment+as.factor(prod_class)+TB_tempSum, "tukey", REML=F))
# I don't think I'll do any pairwise comparisons... just contrast, though this is tricky with so many variables



###### compare having site as random variable or analyse differences and change in intercept #####

mLmer <- lmer(S~treatment+(1|localityID), data=DF_sub)


library(dplyr)
df_diff <- select(DF_sub, localityID, treatment, thinned, k, S, TB_tempSum, prod_class)
head(df_diff)
tail(df_diff)


dat_mean <- aggregate(cbind(k = df_diff$k, S = df_diff$S,tb_temp_sum = df_diff$TB_tempSum, prod=df_diff$prod_class),  
                      list(loc=df_diff$localityID, 
                           trt=df_diff$treatment), FUN = mean, na.rm=T)
head(dat_mean)

library(reshape2)
dat_long <- melt(dat_mean, id.vars = c("loc","trt"))
dat_wide <- dcast(dat_long, loc~trt+variable, value.var = "value")
dat_wide$k_diff <- dat_wide$Exclosure_k - dat_wide$`Control_k`
dat_wide$S_diff <- dat_wide$Exclosure_S - dat_wide$`Control_S`
dat_wide$TB_tempSum_diff <- dat_wide$Exclosure_tb_temp_sum - dat_wide$`Control_tb_temp_sum`

mLm <- lm(S_diff~1, data=dat_wide)

summary(mLmer)
summary(mLm)
# not equal (-0.01316 vs -0.009505)


# going forward with lmer ...


# S an k correlation #######################
plot(DF_sub$S, DF_sub$k, pch=ifelse(DF_sub$treatment == "Control", 1, 16),
     xlab="Stabilisation factor"~italic("S"), ylab="Decomposition rate"~italic("k"))
cor.test(DF_sub$k, DF_sub$S, method = "spearman")
legend("topleft", c("Control", "Exlosure"), pch=c(1,16), bty="o", cex=1)
text(0.35, 0.025, "Rho=0.37\nP=0.002")
# positive relationship cor 0.374 
# as expected (berg et al 1991):
# Low S is the same as having a high asymptope of accumulated mass loss, 
# which is assisiated with low initial decomposition rate.
# However, Berg at al compared different litter types, and I use the same all over. So litter N and ligning concentration
# cannot be the explenation. Insted, the microclimate and/or the microbial community composition determines k and S.When decomposition is
# fast (high k), it is also less complete (high S). 
# Explenation 1: High initial decomposition may produce recalcitrant compounds
# Explenation 2: High initial decomposition is assosiated with the migration of fungal hyphae.

# Look for correlation between S (and k) and precipitation... (leaching)

# S and temp #########################
plot(DF_sub$TB_tempSum,DF_sub$S, pch=ifelse(DF_sub$treatment == "Control", 1, 16),
     ylab="Stabilisation factor"~italic("S"), xlab="Soil temperature sum")
cor.test(DF_sub$S, DF_sub$TB_tempSum, method = "spearman")
library(lme4)
DF_sub$sTBtempSum <- DF_sub$TB_tempSum-mean(DF_sub$TB_tempSum, na.rm=T)
summary(DF_sub$sTBtempSum)
Ms_t <- lmer(S~sTBtempSum+(treatment|localityID), data=DF_sub)
Ms_t2 <- lmer(S~sTBtempSum+(1|localityID), data=DF_sub)
Ms_t3 <- lmer(S~sTBtempSum+(1|treatment), data=DF_sub)
Ms_t4 <- lmer(S~sTBtempSum+(1+treatment|prod_class), data=DF_sub)
Ms_t5 <- lmer(S~sTBtempSum+(1+sTBtempSum|localityID), data=DF_sub)
Ms_t6 <- lmer(S~sTBtempSum+(1|localityID)+(1|treatment), data=DF_sub)
Ms_t7 <- lmer(S~sTBtempSum+(1|tea_bag_deployment_length)+(1|localityID), data=DF_sub)


AIC(Ms_t, Ms_t2, Ms_t3, Ms_t4, Ms_t5, Ms_t6, Ms_t7)
summary(Ms_t2)
plot(Ms_t2)
hist(resid(Ms_t2))

# remember TBtemp sum includes the variation in burial length. But burial length in included in locationiD
# I could also use average June temp. For now I only have data from Control plots...:
plot(DF_sub$avg_June_temp,DF_sub$S, pch=ifelse(DF_sub$treatment == "Control", 1, 16),
     ylab="Stabilisation factor"~italic("S"), xlab="Soil temperature sum")


#totN
plot(DF_soil$k~DF_soil$totN, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="N availability", ylab=expression("Decomposition rate"~italic("k")))
plot(DF_soil$S~DF_soil$totN, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="N availability", ylab=expression("Stabilisation factor"~italic("S")),
     ylim=c(0.18, 0.60))

#NO3
plot(DF_soil$k~DF_soil$NO3.N, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="NO3 availability", ylab=expression("Decomposition rate"~italic("k")))
plot(DF_soil$S~DF_soil$NO3.N, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="NO3 availability", ylab=expression("Stabilisation factor"~italic("S")),
     ylim=c(0.18, 0.60))

#relNit
plot(DF_soil$k~DF_soil$relNit, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="Relative Nitrification", ylab=expression("Decomposition rate"~italic("k")))
plot(DF_soil$S~DF_soil$relNit, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="Relative Nitrification", ylab=expression("Stabilisation factor"~italic("S")),
     ylim=c(0.18, 0.60))

#temp_sum
plot(DF_soil$S~DF_soil$TB_tempSum, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="temperature sum", ylab=expression("Stabilisation factor"~italic("S")),
     ylim=c(0.18, 0.60))

plot(DF_soil$k~DF_soil$TB_tempSum, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="temperature sum", ylab=expression("Decomposition rate"~italic("k")))

#avg temp
plot(DF_soil$S~DF_soil$TB_avgTemp, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="avg temperature", ylab=expression("Stabilisation factor"~italic("S")),
     ylim=c(0.18, 0.60))

plot(DF_soil$k~DF_soil$TB_avgTemp, pch=ifelse(DF_soil$treatment == "Browsed Control", 21, 24), cex=1.3, lwd=2,
     bg= ifelse(DF_soil$thinned == "no", "white", "black"), xlab="avg temperature", ylab=expression("Decomposition rate"~italic("k")))


