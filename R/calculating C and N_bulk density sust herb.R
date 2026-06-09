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
require(readr)
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))

######  IMPORT  ######
dat <- read_delim("M:/Anders L Kolstad/systherb data/datasets/C_and_N_data_no_computations.csv", 
                                           ";", escape_double = FALSE, trim_ws = TRUE)
productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
dat$PI <- productivity$PI[match(dat$locationID, productivity$lokalitetid)]

summary(dat$root_weight_g)
dat$root_weight_g[is.na(dat$root_weight_g)] <- 0

summary(dat$stone_weight_g)
dat$stone_weight_g[is.na(dat$stone_weight_g)] <- 0

summary(dat$total_depth_m) # NA's for live biomass
datx <- dat[!(dat$Horizon=="Litter"|dat$Horizon=="Organic"|dat$Horizon=="Live biomass"),]
datL <- dat[dat$Horizon=="Litter",]
datO <- dat[dat$Horizon=="Organic",]


datx$vol <- (pi*(0.01^2)*datx$total_depth_m)-((datx$root_volume_ml+datx$stone_volume_ml)/1000000) # in m^-3
datx$soil_dry_weigth_g <- datx$dry_weight_g-datx$stone_weight_g-datx$root_weight_g
datx$bd <- (datx$soil_dry_weigth_g/1000)/datx$vol
datx$totalC <- (datx$C_percent/100)*(1*1*0.1)*datx$bd 
datx$totalN <-  (datx$N_percent/100)*(1*1*0.1)*datx$bd    # fixed volume og 0.1 m-3
#               (fraction of C or N)*(volume of soil layer)*bd


datL$vol <- (pi*(0.05^2)*datL$total_depth_m) # in m^-3
datL$soil_dry_weigth_g <- datL$dry_weight_g
datL$bd <- (datL$soil_dry_weigth_g/1000)/datL$vol
datL$totalC <- (datL$C_percent/100)*(1*1*datL$total_depth_m/3)*datL$bd 
datL$totalN <- (datL$N_percent/100)*(1*1*datL$total_depth_m/3)*datL$bd 
#                                      avg depth

datO$vol <- (pi*(0.01^2)*datO$total_depth_m)-((datO$root_volume_ml+datO$stone_volume_ml)/1000000) # in m^-3
datO$soil_dry_weigth_g <- datO$dry_weight_g-datO$stone_weight_g-datO$root_weight_g
datO$bd <- (datO$soil_dry_weigth_g/1000)/datO$vol                                 
datO$totalC <- (datO$C_percent/100)*(1*1*datO$total_depth_m/3)*datO$bd 
datO$totalN <- (datO$N_percent/100)*(1*1*datO$total_depth_m/3)*datO$bd 
head(datO)

dat <- rbind(datx, datL, datO)

summary(dat$vol)
summary(dat$bd)
head(dat)
#tail(dat) #litter vulume calculated from 10 diameter cylinder
Boxplot(dat$bd~dat$Horizon, ylab="Bulk density (kg m-3)") # 
colnames(dat)
export <- select(dat,
                 -N_OLD,
                 -C_OLD)
                 
head(export)
# dont rewrite CSV (I've changed column names in the output file)
#write.csv(export, file="M:/Anders L Kolstad/systherb data/exported cvs/soilCore_data_calculatedXXX.csv", row.names = F)
dat <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/soilCore_data_calculated.csv")


bd_O <- dat[dat$Horizon=="Organic",]
tapply(bd_O$bd, bd_O$Treatment, FUN = mean, na.rm=T)
tapply(bd_O$bd, bd_O$Treatment, FUN = std)
length(bd_O$bd)
hist(bd_O$totalC)
Boxplot(bd_O$bd~bd_O$Treatment)




#MODEL
M_O_full <- lmer(bd~Treatment*PI+(1|locationID), data=bd_O)
plot(M_O_full)
Anova(M_O_full)

r <- resid(M_O_full)
qqnorm(r)
qqline(r)
plot(bd_O$Treatment, r) # slighltu more variation in the Browsed treatment, but still OK I think
plot(bd_O$PI, r)
CookD(M_O_full)
xyplot(r ~ fitted(M_O_full)|bd_O$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK


M_O_both <- lmer(bd~Treatment+PI+(1|locationID), data=bd_O)
anova(M_O_full, M_O_both)
Anova(M_O_both)
M_O_trt <- lmer(bd~Treatment+(1|locationID), data=bd_O)
anova(M_O_trt, M_O_both) # PI: 1.3629      1      0.243
M_O_ <- lmer(bd~1+(1|locationID), data=bd_O)
anova(M_O_trt, M_O_) # TRT: 4.1789      1    0.04093 *
r <- resid(M_O_trt)
summary(M_O_trt) #N=30
54.57^2/(54.57^2+17.47^2) #0.9070384


#plt ##########
BD_diff <- dcast(bd_O, locationID+PI~Treatment, value.var = "bd")
BD_diff$diff <- BD_diff$Unbrowsed-BD_diff$Browsed

colnames(bd_O)
bd_O2 <- bd_O
bd_O2$depth <- bd_O2$total.depth..m./3
depth_diff <- dcast(bd_O2, locationID+PI~Treatment, value.var =  "depth")
depth_diff$diff <- depth_diff$Unbrowsed-depth_diff$Browsed

setwd("M:/Anders L Kolstad/R/plots")
svg("depth_bd_corr.svg")
par(mar=c(7,7,3,3))
plot(BD_diff$diff, depth_diff$diff, ann=F, pch=21, cex=2, col="black", bg="gray", lwd=2) 
title(ylab= "Change in\nOrganic soil depth\n(cm) (Excl.-Open)", line = 3)     
title(xlab= expression(atop("            Change in\n organic soil bulk density", "(kg m"^"-3"*") (Excl.-Open)")),line = 5)     
abline(h=0)
abline(v=0)
dev.off()
getwd()
cor.test(BD_diff$diff, depth_diff$diff) # very supprising



###### BD down to 10 cm depth
###### (less sensitive to org-min spereation)

#dat2 <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/CN_Dataset_full.csv", sep=";")
colnames(dat)
dat2 <- dat[dat$Horizon=="Organic"|dat$Horizon=="0-10 cm",]
head(dat2)
dat3 <- aggregate(cbind(DW = dat2$soil_dry_weigth_g,
                        vol= dat2$vol), by=list(
                          locationID = dat2$locationID,
                          Treatment=dat2$Treatment,
                          PI = dat2$PI), FUN = sum)
dat3$db_o_m1 <- (dat3$DW/1000)/dat3$vol
Boxplot(dat3$db_o_m1~dat3$Treatment)

M2_full <- lmer(db_o_m1~Treatment+PI+(1|locationID), data=dat3)
plot(M2_full)
Anova(M2_full, type=2)
