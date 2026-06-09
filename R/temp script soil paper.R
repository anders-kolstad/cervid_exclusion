### LIBRARY  #############
library(car)
library(lmerTest)
#library(lsmeans)
library(predictmeans)
library(lattice)

##### IMPORT + PREP  ##############
dat <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/soil_processes_w_temp.csv")
productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")

head(dat[,c(1,3,4,5)],8)
tail(dat[,1:8])

levels(dat$treatment)

# adding productivity 
dat <- within(dat, PI <- productivity$PI[match(dat$localityID, productivity$lokalitetid)])

#### FILTER ############
dat <- dat[dat$thinned=="no",]
colnames(dat)
dat <- na.omit(dat[,c(1,4,52,51)]) 
head(dat)
###  Investigation ######
colnames(dat)[4] <- "temp"
plot(dat$temp)
hist(dat$temp)
summary(dat$temp)
dotchart(dat$temp, groups=dat$treatment, main="")
plot(dat$temp, dat$days_with_gap_filling)

# MODEL ######
mod <- lmer(temp~treatment*PI+(1|localityID), data=dat)
plot(mod)
res <- resid(mod) 
qqnorm(res) #OK
plot(dat$treatment, res) #OK
plot(dat$PI, res) #OK

CookD(mod) #OK
xyplot(res ~ fitted(mod)|dat$treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.75)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       })
#OK


mod2 <- update(mod, .~. -treatment:PI)
anova(mod, mod2)
Anova(mod2)

mod_trt <- update(mod2, .~. -PI)
anova(mod2, mod_trt) #ok to drop PI
mod_ <- update(mod_trt, .~. -treatment)
anova(mod_trt, mod_)  #TRT: 12.547      1  0.0003967 ***
mod_pi <- update(mod_, .~. +PI)
anova(mod_, mod_pi) #PI: 2.1967      1     0.1383
#TRT (old): 11.908      1  0.0005589 ***
# PI:(old) X=2.4985      df1      p=0.114
# IC #
summary(mod_trt) # N= 71
0.5466^2/(0.5466^2+0.6312^2) # 0.4285399

#OLD: 0.4912^2/(0.4912^2+0.6013^2) # 0.4002352

# table of means
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))
tapply(dat$temp, dat$treatment, mean, na.rm=T)
tapply(dat$temp, dat$treatment, std)

#plot
dat2 <- aggregate(cbind(t=dat$temp, PI = dat$PI),
                by=list(locationID = dat$localityID, TRT= dat$treatment), 
                FUN=mean, na.rm=T)
require(reshape2)
dat3 <- dcast(dat2, locationID+PI~TRT, value.var = "t")
dat3$diff <- dat3$UB-dat3$B
boxplot(dat3$diff, horizontal = T, main="", xlab="Relative difference in mean soil temperature (degrees C)", 
        axes=F, col="gray95", boxlwd =2, lwd=2, outpch=NA, ylim=c(-1.2, 0.2))
stripchart(dat3$diff, vertical = F, method="jitter", pch=21, col="black",cex=2, bg="yellow", add=T)
axis(1)
abline(v=0, lwd=2)

mean(dat3$diff) #[1] -0.5637333
std(dat3$diff) # [1] 0.0987338

plot(dat3$PI, dat3$diff)
cor.test(dat3$PI, dat3$diff, method="spearman")
as.data.frame(dat3$diff)
