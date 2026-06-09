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
library(readr)
######  IMPORT  ######
CanopyCover <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/CanopyCover.csv", sep=";")
cc <- CanopyCover[CanopyCover$Plot!="Experiment area",]


ID_trans <- read.csv("M:/Anders L Kolstad/systherb data/site info/ID_trans.xlsx", sep=";")
cc <- within(cc, locationID <- ID_trans$LokalitetID[match(cc$LocalityCode, ID_trans$SommerBeiteKode)])
cc$id <- interaction(cc$Treatment, cc$locationID, sep="")
head(cc)


productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
cc <- within(cc, PI <- productivity$PI[match(cc$locationID, productivity$lokalitetid)])
ann_bio_inc <- read_csv("M:/Anders L Kolstad/systherb data/exported cvs/ann_bio_inc.csv")
cc <- within(cc, ann_prod <- ann_bio_inc$annInc_kg_m2[match(cc$locationID, ann_bio_inc$locationID)])
cc$uPlot <- interaction(cc$Treatment, cc$Plot, sep="")



hist(cc$CanopyCoverIndex, breaks = 20)
colnames(cc)

# remove thinned sites
cc <- cc[!(cc$locationID==19)  &   !(cc$locationID==20) &  !(cc$locationID==21), ]
#tapply(cc$CanopyCoverIndex,cc$locationID, FUN = mean, na.rm=T)
#tapply(ccx$CanopyCoverIndex,ccx$locationID, FUN = mean, na.rm=T)

#MODEL#############

M_full <- lmer(CanopyCoverIndex~Treatment*PI+(1|locationID/uPlot), data=cc) # uPlot is "unique plot"
# same as : 
# M_full <- lmer(CanopyCoverIndex~Treatment*PI+(1|locationID)+(1|id:Plot), data=cc)
plot(M_full)
qqnorm(resid(M_full))
qqline(resid(M_full))
# perhaps I should avergae out some zeros:

cc2 <- aggregate(cbind(CanopyCoverIndex = cc$CanopyCoverIndex, PI = cc$PI, ann_prod = cc$ann_prod), by=list(Treatment = cc$Treatment, locationID = cc$locationID, Plot=cc$Plot, id = cc$id), FUN = mean, na.rm=T)
hist(cc2$CanopyCoverIndex, breaks = 20)
cc3 <- aggregate(cbind(CanopyCoverIndex = cc2$CanopyCoverIndex, PI = cc2$PI, ann_prod = cc2$ann_prod), 
                 by=list(Treatment = cc2$Treatment, locationID = cc2$locationID, id = cc2$id), FUN = mean, na.rm=T)
hist(cc3$CanopyCoverIndex, breaks = 30) # zeros removed...


M_full <- lmer(CanopyCoverIndex~Treatment*PI+(1|locationID), data=cc3) 

plot(cc3$Treatment, resid(M_full)) # slighltu more variation in the Browsed treatment, but still OK I think
plot(cc3$PI, resid(M_full))
CookD(M_full)
xyplot(resid(M_full) ~ fitted(M_full)|cc3$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

M_both <- lmer(CanopyCoverIndex~Treatment+PI+(1|locationID), data=cc3) 
anova(M_full, M_both) # 9.4012      1   0.002168 **
Anova(M_, type=3)
sjp.int(M_full, show.ci = T,  title = "", axis.title = "Productivity Index", type = "eff")
summary(M_full) # N=24
3.19^2/(3.19^2+8.59^2) #0.1211957


# One could argue the evidence is circular and that PI should not be included:
M_trt <- lmer(CanopyCoverIndex~Treatment+(1|locationID), data=cc3) 
plot(cc3$Treatment, resid(M_trt)) 
plot(cc3$PI, resid(M_trt))
CookD(M_trt)
xyplot(resid(M_trt) ~ fitted(M_trt)|cc3$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  not perfect. 
M_trt <- lmer(sqrt(CanopyCoverIndex)~Treatment+(1|locationID), data=cc3) 
qqnorm(resid(M_trt))
M_ <- lmer(sqrt(CanopyCoverIndex)~1+(1|locationID), data=cc3) 
anova(M_, M_trt)

head(cc3)
cc4 <- dcast(cc3, locationID+PI+ann_prod~Treatment, value.var = "CanopyCoverIndex")
cc4$diff <- cc4$UB-cc4$B

svg(file="M:/Anders L Kolstad/R/plots/CCI_PI.svg")
par(fig=c(0,0.85,0,1), mar=c(5,5,3,0))
plot(cc4$PI, cc4$diff, axes=F, xlab="Productivity Index", ylab="Difference in CCI (%)\n (Excl.-Open)",
     pch=21, cex=2, col="black", bg="gray", lwd=2, xlim=c(0,2), ylim=c(-10,50))
axis(1, lwd = 2, at = seq(0, 2, 0.5))
axis(2, lwd=2)
ablineclip(h=0, x1=0, x2=2, lty =2, lwd=2)
ablineclip(lm(cc4$diff~cc4$PI), x1=min(cc4$PI), x2=max(cc4$PI), lty =1, lwd=2)

par(fig=c(0.85,1,0,1), mar=c(5,0,3,2), new=TRUE)
boxplot(cc4$diff, ylim=c(-10,50), axes=F, lwd=2, outer=F)
axis(1, labels="Total", at=c(1), line=2)
ablineclip(h=0, x1=0, x2=2, lty =2, lwd=2)
dev.off()

tapply(cc3$CanopyCoverIndex, cc3$Treatment, FUN=mean, na.rm=T)
tapply(cc3$CanopyCoverIndex, cc3$Treatment, FUN= std)

mean(cc4$diff)
std(cc4$diff)


# Simplified PI ############
M2_full <- lmer(CanopyCoverIndex~Treatment*ann_prod+(1|locationID), data=cc3) 

plot(cc3$Treatment, resid(M2_full)) # slighltu more variation in the Browsed treatment, but still OK I think
plot(cc3$ann_prod, resid(M2_full))
CookD(M2_full)
xyplot(resid(M2_full) ~ fitted(M2_full)|cc3$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

M2_both <- lmer(CanopyCoverIndex~Treatment+ann_prod+(1|locationID), data=cc3) 
anova(M2_full, M2_both) # 6.1764      1    0.01295 *
sjp.int(M2_full, show.ci = T,  title = "", axis.title = "Annual Aboveground Tree Biomass Production", 
        type = "eff", xlim=c(0,0.18))

summary(M2_full) # N=24
5.565^2/(5.565^2+9.546^2) #0.2536479

summary(cc4$ann_prod)

par(fig=c(0,0.85,0,1), mar=c(5,5,3,0))
svg(file="M:/Anders L Kolstad/R/plots/CaCO_and_annual_production.svg")
plot(cc4$ann_prod, cc4$diff, axes=F, 
     xlab=expression(paste("Annual Aboveground Tree\nBiomass Production (kg m"^"-2"*"y"^"-1"*")")), 
          #  expression(paste("Difference in soil carbon (kg m"^"-2"*") (Excl. - Control)")), 
     ylab="Difference in CCI (%)\n (Excl.-Open)",
     pch=21, cex=2, col="black", bg="gray", lwd=2, xlim=c(0,0.16), ylim=c(-10,50))
axis(1, lwd = 2, at = seq(0, 0.16, 0.04))
axis(2, lwd=2)
ablineclip(h=0, x1=0, x2=0.16, lty =2, lwd=2)
ablineclip(lm(cc4$diff~cc4$ann_prod), x1=min(cc4$ann_prod), x2=max(cc4$ann_prod), lty =1, lwd=2)

par(fig=c(0.85,1,0,1), mar=c(5,1,3,2), new=TRUE)
boxplot(cc4$diff, ylim=c(-10,50), axes=F, lwd=2, outer=F)
axis(1, labels="Total", at=c(1), line=2)
ablineclip(h=0, x1=0, x2=2, lty =2, lwd=2)
dev.off()
