### LIBRARY  #############
library(car)
library(lmerTest)
library(lsmeans)
library(predictmeans)
library(lattice)
require(dplyr)
#require(ggplot2)
require(reshape2)
#require(multcompView)
require(plotrix) # ablineclip
require(sjPlot) # interaction plot
library(ggplot2)
library(directlabels)
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))

# DATA
dat <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/standing biomass con-dec.csv")

productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
dat <- within(dat, PI <- productivity$PI[match(dat$locationID, productivity$lokalitetid)])


Boxplot(dat$DC_ratio~dat$Treatment)
# remove thinned sites
dat <- dat[!(dat$locationID==19)  &   !(dat$locationID==20) &  !(dat$locationID==21), ]
tapply(dat$DC_ratio, dat$Treatment, FUN=mean, na.rm=T)
tapply(dat$DC_ratio, dat$Treatment, FUN= std)

dat$lR <- log(dat$DC_ratio)
# new varaible - decidiousness - a ratio between 0-1 which means it can be arcsine-sqrt transformed
# results of transformartion attempt - no change
#dat$D <- dat$dec_biomass_kg_m2/(dat$dec_biomass_kg_m2+dat$con_biomass_kg_m2)
#dat$tD <- asin(sqrt(dat$D))

#MODEL
M_full <- lmer(lR~Treatment*PI+(1|locationID),data=dat)
plot(M_full)
qqnorm(resid(M_full))
qqline(resid(M_full))
plot(dat$Treatment, resid(M_full))
plot(dat$PI, resid(M_full))
CookD(M_full)
xyplot(resid(M_full) ~ fitted(M_full)|dat$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK
M_both <- lmer(lR~Treatment+PI+(1|locationID),data=dat)
anova(M_full, M_both) # rm interaction
Anova(M_both)
M_trt <- lmer(lR~Treatment+(1|locationID),data=dat)
anova(M_trt, M_both) #OK to rm pi # PI: 0.3582      1     0.5495
M_ <- lmer(lR~1+(1|locationID),data=dat)
anova(M_trt, M_) # TRT: 4.9083      1    0.02673 *

plot(M_trt)
qqnorm(resid(M_trt))
qqline(resid(M_trt))
plot(dat$Treatment, resid(M_trt))
plot(dat$PI, resid(M_trt))
CookD(M_trt)
xyplot(resid(M_trt) ~ fitted(M_trt)|dat$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

summary(M_trt) #N=24
0.9907^2/(0.9907^2+1.0618^2) #0.4654008

# PLOT ###########
D_diff <- dcast(dat, locationID+PI~Treatment, value.var = "DC_ratio")
D_diff$diff <- D_diff$unbrowsed-D_diff$browsed
summary(D_diff$diff)
plot(D_diff$diff)
# site 5 and 7 have the largest ratio, both very low productive sites
tapply(dat$DC_ratio, dat$Treatment, FUN=mean)
tapply(dat$DC_ratio, dat$Treatment, FUN=std)
tapply(dat$DC_ratio, dat$Treatment, FUN=median)

dat2 <- dat[-which(dat$DC_ratio>10),]
tapply(dat2$DC_ratio, dat2$Treatment, FUN=mean)
tapply(dat2$DC_ratio, dat2$Treatment, FUN=median)

tapply(dat2$DC_ratio, dat2$Treatment, FUN=std)


D_diff$lD <- log(D_diff$diff)
summary(D_diff$lD)
plot(D_diff$lD)

dat$D <- dat$dec_biomass_kg_m2/(dat$dec_biomass_kg_m2+dat$con_biomass_kg_m2)
D_diff<- dcast(dat, locationID+PI~Treatment, value.var = "D")
D_diff$diff <- D_diff$unbrowsed-D_diff$browsed
plot(D_diff$diff)
write.csv(D_diff, file = "M:\\Anders L Kolstad\\veusz\\DCdiff.csv", row.names = F)

plot(D_diff$PI, D_diff$diff)
abline(h=0)
boxplot(D_diff$diff, horizontal = T, main="", 
        xlab=expression(paste("Difference in D:C ratio\n (Excl. - Control)")), 
        axes=F, col="gray95", boxlwd =2, lwd=2, outpch=NA)
stripchart(D_diff$diff, vertical = F, method="jitter", pch=21, col="black",
           cex=3, lwd=1.5, add=T)
axis(1, lwd=2)
abline(v=0, lwd=2)
# removing site 16 would probably change conclusions, but 

# model-D##

MD_full <- lmer(tD~Treatment*PI+(1|locationID), data=dat)
plot(MD_full)
qqnorm(resid(MD_full))
qqline(resid(MD_full))
plot(dat$Treatment, resid(MD_full))
plot(dat$PI, resid(MD_full))
CookD(MD_full)
xyplot(resid(MD_full) ~ fitted(MD_full)|dat$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK
# no better