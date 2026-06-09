# C and C consentrations

### LIBRARY  #############
library(car)
library(lmerTest)
library(lsmeans)
library(predictmeans)
library(lattice)
require(dplyr)
require(ggplot2)
require(reshape2)
require(multcompView)
library(directlabels)
require(plotrix) # ablineclip
require(sjPlot) # interaction plot
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))

##### IMPORT + PREP  ##############
CN_data <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/soilCore_data_calculated.csv")

# adding covariates
productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
CN_data <- within(CN_data, PI <- productivity$PI[match(CN_data$locationID, productivity$lokalitetid)])

head(CN_data)
#removing 20-30 depth due to lacking data
CN <- filter(CN_data,
             Horizon != "Live biomass" &
               Horizon != "20-30 cm" )
CN$Horizon <- droplevels(CN$Horizon)

CN <- CN[!(CN$samlpe.ID==41 |CN$samlpe.ID==47),]  # Removing NAs due to lacking depth. Taking out corresponding value in other trt

#Organic layer ##############
org <- CN[CN$Horizon=="Organic",]

Boxplot(org$X.N~org$Treatment, ylab="N cons (kg kg-1)")
Boxplot(org$X.C~org$Treatment, ylab="C cons (kg kg-1)")


orgN_full <- lmer(X.N~Treatment*PI+(1|locationID), data = org)
orgN_both <- update(orgN_full, .~. -Treatment:PI)
anova(orgN_full, orgN_both) #drop
Anova(orgN_both)
orgN_pi <- lmer(X.N~PI+(1|locationID), data = org)
anova(orgN_both, orgN_pi) # ok to rm trt
orgN_ <- lmer(X.N~1+(1|locationID), data = org)
anova(orgN_pi, orgN_) # PI: 0.5953      1     0.4404

orgN_trt <- lmer(X.N~Treatment+(1|locationID), data = org)
anova(orgN_, orgN_trt) # Trt : 0.1478      1     0.7006

CookD(orgN_pi)

plot(orgN_) #OK
r_orgN <- resid(orgN_)
qqnorm(r_orgN) #OK


summary(orgN_)
0.2902^2/(0.2902^2+0.1457^2) #0.7986762


#carbon...
orgC_full <- lmer(X.C~Treatment*PI+(1|locationID), data = org)
orgC_both <- update(orgC_full, .~. -Treatment:PI)
anova(orgC_full, orgC_both) #drop
Anova(orgC_both)
orgC_pi <- lmer(X.C~PI+(1|locationID), data = org)
anova(orgC_both, orgC_pi) # ok to rm trt
orgC_ <- lmer(X.C~1+(1|locationID), data = org)
anova(orgC_pi, orgC_) # PI: 2.2269      1     0.1356

orgC_trt <- lmer(X.C~Treatment+(1|locationID), data = org)
anova(orgC_, orgC_trt) # Trt : 1.2479      1     0.2639

CookD(orgC_pi)

plot(orgC_) #OK, but not perfect
r_orgC <- resid(orgC_)
qqnorm(r_orgC) # accepted
qqline(r_orgC)

summary(orgC_)
9.109^2/(9.109^2+4.269^2) #0.8199143

# Litter N
levels(CN$Horizon)
litter <- CN[CN$Horizon=="Litter",]

litterN_full <- lmer(X.N~Treatment*PI+(1|locationID), data = litter)
litterN_both <- update(litterN_full, .~. -Treatment:PI)
anova(litterN_full, litterN_both) #drop
Anova(litterN_both)
litterN_pi <- lmer(X.N~PI+(1|locationID), data = litter)
anova(litterN_both, litterN_pi) # TRT: 0.0544      1     0.8156
litterN_ <- lmer(X.N~1+(1|locationID), data = litter)
anova(litterN_pi, litterN_) # PI: 4.3208      1    0.03765 *

CookD(litterN_pi)

plot(litterN_) #OK
r_litterN <- resid(litterN_pi)
qqnorm(r_litterN) # accepted
plot(litter$PI, r_litterN) #OK

summary(litterN_pi)
0.2110^2/(0.2110^2+0.2053^2) #0.5136895

#
