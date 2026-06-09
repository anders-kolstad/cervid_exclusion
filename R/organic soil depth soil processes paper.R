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

dat <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/soilCore_data_calculated.csv")
# PI is included already

dat2 <- dat[dat$Horizon=="Organic",]
dat2$depth <- dat2$total.depth..m./3

summary(dat2$total.depth..m.) # no NAs

plot(dat2$depth)
Boxplot(dat2$depth, dat2$locationID)
Boxplot(dat2$depth, dat2$Treatment)

M_int <- lmer(depth~Treatment*PI+(1|locationID), data=dat2)
plot(M_int)
qqnorm(resid(M_int))
CookD(M_int)
M_both <- lmer(depth~Treatment+PI+(1|locationID), data=dat2)
anova(M_int, M_both)
#drop interaction
Anova(M_both, type=2) # drop pi first
M_trt <- lmer(depth~Treatment+(1|locationID), data=dat2)
anova(M_both, M_trt) # OK to rm PI  # 0.2425      1     0.6224
M_ <- lmer(depth~1+(1|locationID), data=dat2)
anova(M_trt, M_) # 8.0271      1   0.004608 **
plot(M_trt) #OK
summary(M_trt)
0.011803^2/(0.011803^2+0.009706^2) #0.5965761


depth_diff <- dcast(dat2, locationID+PI~Treatment, value.var =  "depth")
depth_diff$diff <- depth_diff$Unbrowsed-depth_diff$Browsed
depth_diff$diff <- depth_diff$diff*100
Boxplot(depth_diff$diff)
