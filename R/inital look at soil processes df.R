DF_soil <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/DF_soil.csv", sep=";")
View(DF_soil)
str(DF_soil)



## K and S inspect  ###########
plot(DF_soil$k)
identify(DF_soil$k, plot=T)
DF_soil[86,]                               # bad outlier. Tea bags re-weighed, without changing the results. Assuming typo
hist(DF_soil$k)
DF_soil$k[86]  <- NA
DF_soil$S[86]  <- NA                        # taking out the corresponding S value as well

plot(DF_soil$S)   # looks good


library(dplyr)
dat <- select(DF_soil, localityID, treatment, thinned, k, S, NO3.N, NH4.N, TB_tempSum)

dat
dat <- dat[-91,]
levels(dat$treatment)
dat$treatment <- droplevels(dat$treatment)

dat$totN <- dat$NO3.N+dat$NH4.N
dat$relNit <- dat$NO3.N/dat$totN
  
dat_mean <- aggregate(cbind(thinned = dat$thinned, k = dat$k, S = dat$S, tb_temp_sum = dat$TB_tempSum, NO3 = dat$NO3.N, NH4 = dat$NH4.N, 
                            totN = dat$totN, relNit = dat$relNit), list(loc=dat$localityID, trt=dat$treatment), FUN=mean, na.rm=T)
dat_mean$N_control <- rep(dat_mean$totN[dat_mean$trt == "Browsed Control"], times = 2)


dat_sub <- dat_mean[dat_mean$thinned != 3,]

#colnames(dat_mean)[colnames(dat_mean) == 'x'] <- 'k'
#colnames(dat_mean) <- c("loc", "trt", "k", "S")


##  INTERACTION PLOTS ############
##  generic ###############
par(mfrow=c(1,1))
interaction.plot(x.factor = dat_mean$trt,
                 trace.factor = dat_mean$loc,
                 response = dat_mean$k)
interaction.plot(x.factor = dat_mean$trt,
                 trace.factor = dat_mean$loc,
                 response = dat_mean$S)


##   GG interaction plots ###################


library(ggplot2)
library(directlabels)

mytheme <- theme_classic() %+replace% 
  theme(axis.title.x = element_blank(), 
        axis.title.y = element_text(face="bold",angle=90))  

######N and C   ###################
p_totN_test <- ggplot(data = dat_mean, aes(x = trt, y = totN, group = loc, colour = thinned)) +
  mytheme +
  coord_trans() +
  labs(list(title = "total N", y = "micro grams/10cm2/burial length")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))
  #scale_colour_gradient(low = "gray", high = "black")
p_totN_test

p_totN <- ggplot(data = dat_sub, aes(x = trt, y = totN, group = loc, colour = N_control)) +
  mytheme +
  coord_trans() +
  labs(list(title = "total N", y = "micro grams/10cm2/burial length")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))+
  scale_colour_gradient(low = "gray", high = "black")
p_totN

p_NO3 <- ggplot(data = dat_mean, aes(x = trt, y = NO3, group = loc, colour = thinned)) +
  mytheme +
  coord_trans() +
  labs(list(title = "NO3", y = "micro grams/10cm2/burial length")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))
p_NO3

p_NH4 <- ggplot(data = dat_mean, aes(x = trt, y = NH4, group = loc, colour = thinned)) +
  mytheme +
  coord_trans() +
  labs(list(title = "NH4", y = "micro grams/10cm2/burial length")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))
p_NH4

p_relNit <- ggplot(data = dat_mean, aes(x = trt, y = relNit, group = loc, colour = thinned)) +
  mytheme +
  coord_trans() +
  labs(list(title = "relative nitrification", y = "NO3/total N")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))
p_relNit


p_relNit2 <- ggplot(data = dat_sub, aes(x = trt, y = relNit, group = loc, colour = N_control)) +
  mytheme +
  coord_trans() +
  labs(list(title = "relative nitrification", y = "NO3/total N")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))
p_relNit2


## k and S   ########################
pk <- ggplot(data = dat_sub, aes(x = trt, y = k, group = loc, colour = N_control)) +
  mytheme +
  coord_trans() +
  labs(list(title = "k - decomposition rate", y = "k")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))+
  scale_colour_gradient(low = "gray", high = "black")
pk

pS <- ggplot(data = dat_sub, aes(x = trt, y = S, group = loc, colour = N_control)) +
  mytheme +
  coord_trans(limy=c(0.25, 0.5)) +
  labs(list(title = "S - Stabilization factor", y = "S")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))+
  scale_colour_gradient(low = "gray", high = "black")
pS



## temp sum ####################
p_tb_tempSum <- ggplot(data = dat_sub, aes(x = trt, y = tb_temp_sum, group = loc, colour = N_control)) +
  mytheme +
  coord_trans() +
  labs(list(title = "tb_temp_sum", y = "degrees C")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = loc), method = list(dl.combine("first.points", "last.points"), cex = 0.8))+
  scale_colour_gradient(low = "gray", high = "black")
p_tb_tempSum





require(gridExtra)
grid_interactionPlots <- grid.arrange(p_totN, p_NO3, p_NH4, pk, pS, p_tb_tempSum, ncol = 2)
# grayscale plots use subsetted dataset coloured by total N in control plots, and blue-hue plots use the full dataset 
# including the thinned sites and is coloured by thinning yes/no.



## DIFFERENCES ###############
library(car)
par(mfrow=c(3,2))
Boxplot(dat_sub$totN~dat_sub$trt)
Boxplot(dat_sub$k~dat_sub$trt)
Boxplot(dat_sub$S~dat_sub$trt)
Boxplot(log(dat_sub$NO3+1)~dat_sub$trt)
Boxplot(dat_sub$NH4~dat_sub$trt)
Boxplot(dat_sub$tb_temp_sum~dat_sub$trt)
Boxplot(dat_sub$relNit~dat_sub$trt)


library(reshape2)
dat_long <- melt(dat_mean, id.vars = c("loc","trt"))
dat_wide <- dcast(dat_long, loc~trt+variable, value.var = "value")
dat_wide$k_diff <- dat_wide$Exclosure_k - dat_wide$`Browsed Control_k`
dat_wide$S_diff <- dat_wide$Exclosure_S - dat_wide$`Browsed Control_S`
dat_wide$totN_diff <- dat_wide$Exclosure_totN - dat_wide$`Browsed Control_totN`
dat_wide$TB_tempSum_diff <- dat_wide$Exclosure_tb_temp_sum - dat_wide$`Browsed Control_tb_temp_sum`
dat_wide$NO3_diff <- dat_wide$Exclosure_NO3 - dat_wide$`Browsed Control_NO3`
dat_wide$NH4_diff <- dat_wide$Exclosure_NH4- dat_wide$`Browsed Control_NH4`
dat_wide$relNit_diff <- dat_wide$Exclosure_relNit- dat_wide$`Browsed Control_relNit`


dat_wide_sub <- dat_wide[dat_wide$Exclosure_thinned !=3,]

par(mfrow=c(2,2), mar=c(7,7,3,3))

plot(dat_wide_sub$k_diff, dat_wide_sub$S_diff, xlab = "decomposition rate k\n(exclosure-control)", 
     ylab = "Stabilisation factor S\n(exclosure-control)", pch=4, cex = 3, lwd = 3)
abline(h=0, v=0, lwd=2)

Boxplot(dat_wide_sub$k_diff, ylab= "decomposition rate k\n(excl-cont)")
abline(h=0,lwd=2)

Boxplot(dat_wide_sub$S_diff, ylab = "Stabilisation factor S\n(exclosure-control)")
abline(h=0, lwd=2)

plot(dat_wide_sub$NO3_diff, dat_wide_sub$NH4_diff, xlab = "NO3 supply\nmicro grams/10cm2/burial length\n(exclosure-control)", 
     ylab = "NH4 supply\nmicro grams/10cm2/burial length\n(exclosure-control)", pch=4, cex = 3, lwd = 3, mgp=c(4,1,0),
     xlim=c(-15, 10), ylim= c(-20,15))
abline(h=0, v=0, lwd=2)

Boxplot(dat_wide_sub$NH4_diff, ylab= "NH4 supply\nmicro grams/10cm2/burial length\n(exclosure-control)",
        ylim= c(-20,15))
abline(h=0, lwd=2)

Boxplot(dat_wide_sub$NO3_diff, ylab = "NO3 supply\nmicro grams/10cm2/burial length\n(exclosure-control)", 
        horizontal=T, ylim= c(-15,10))
abline(v=0, lwd=2)
#points(mean(dat_wide_sub$NO3_diff), pch = 4, lwd = 3, cex = 3)

Boxplot(dat_wide_sub$totN_diff, ylab = "Total N supply\nmicro grams/10cm2/burial length\n(exclosure-control)")
abline(h=0, lwd=2)

Boxplot(dat_wide_sub$relNit_diff, ylab= "relative nitrification\n(excl-cont)")
abline(h=0,lwd=2)

par(mfrow=c(1,1), mar=c(7,7,3,3))
Boxplot(dat_wide_sub$TB_tempSum_diff, ylab = "Difference in temperature sum for\nduration of TB experiment\n(exclosure-control)"
        , ylim=c(-100,20))
abline(h=0, lwd=2)

# just some notes on getting summary data....
dat_long2 <- melt(dat_wide, id.vars = "loc")
library(Rmisc)
class(dat_long2$variable)
stat = summarySE(dat_long2, measurevar = "value", groupvars = "variable")



## Simple boxplots of S and k #################
par(mfrow=c(1,2))
boxplot(dat_wide$k_diff, main = "change in mean decomposition rate k \nwhen going from outside to inside exclosures",
        ylab="k")
abline(h=0, lwd=2)

boxplot(dat_wide$S_diff, main = "change in mean stabilization rate S \nwhen going from outside to inside exclosures",
        ylab="S")
abline(h=0, lwd=2)




### three variables ###################
plot(dat$TB_tempSum, dat$k)
plot(dat$TB_tempSum, dat$S)
fit_S <- (lm(dat$S~dat$TB_tempSum))
fit_k <- (lm(dat$k~dat$TB_tempSum))

with(dat, symbols(x=TB_tempSum, y=S, circles=totN, inches=1/3,
                  ann=F, bg="steelblue2", fg=NULL))

par(mfrow = c(1,2), mar=c(5,5,3,3))
with(dat, symbols(x=TB_tempSum, y=k, circles=totN, inches=1/3,
                  ann=T, bg="steelblue2", fg=NULL, xlab="temperature sum", ylab = "k"))
text(900,0.025,"size of points\nindicate N availability")

with(dat, symbols(x=TB_tempSum, y=S, circles=totN, inches=1/3,
                  ann=T, bg="steelblue2", fg=NULL, xlab="temperature sum", ylab = "S"))
predS <- predict(fit_S, newdata=data.frame(x=dat$TB_tempSum))
plot(x,y)
lines(x=dat$TB_tempSum, y=predS, lwd = 3)
