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
std <- function(x) sd(x, na.rm=T)/sqrt(length(x))

##### IMPORT + PREP  ##############
CN_data <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/CN_data.csv", sep=";")

# adding covariates
productivity  <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
CN_data <- within(CN_data, PI <- productivity$PI[match(CN_data$locationID, productivity$lokalitetid)])

#removing 20-30 depth due to lacking data
df <- filter(CN_data,
             Horizon != "Live biomass" &
               Horizon != "20-30 cm" )
df$Horizon <- droplevels(df$Horizon)

# INVESTIGATION
Boxplot(df$soil_pH~df$locationID)
Boxplot(df$soil_pH~df$PI)
Boxplot(df$soil_pH~df$Treatment)
Boxplot(df$soil_pH~df$Treatment+df$Horizon)

# MODELS ###########
# LITTER ###########
dfL <- df[df$Horizon=="Litter",]
M_l_full <- lmer(soil_pH~Treatment*PI+(1|locationID), data=dfL)
plot(M_l_full)
r1 <- resid(M_l_full)
xyplot(r1 ~ fitted(M_l_full)|dfL$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r1)
qqline(r1) #OK
plot(r1~dfL$Treatment) #OK
plot(r1~dfL$PI) #OK
CookD(M_l_full)
M_l_both <- lmer(soil_pH~Treatment+PI+(1|locationID), data=dfL)
anova(M_l_full, M_l_both) # drop interaction
Anova(M_l_both) # drop trt first
M_l_pi <- lmer(soil_pH~PI+(1|locationID), data=dfL)
anova(M_l_both, M_l_pi) # OK to drop trt ## TRT: 1.0834      1     0.2979
M_l_ <- lmer(soil_pH~1+(1|locationID), data=dfL)
anova(M_l_, M_l_pi) # PI: 4.0724      1    0.04359 *

plot(M_l_pi)
r1 <- resid(M_l_pi)
xyplot(r1 ~ fitted(M_l_full)|dfL$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r1)
qqline(r1) #OK
plot(r1~dfL$Treatment) #OK
plot(r1~dfL$PI) #OK
CookD(M_l_full)

plot(dfL$soil_pH~dfL$PI, pch=ifelse(dfL$Treatment=="Browsed", 21, 16))
ablineclip(lm(dfL$soil_pH~dfL$PI), x1=min(dfL$PI), x2=max(dfL$PI))

summary(M_l_pi) # N=30
0.2465^2/(0.2465^2+0.1893^2) #0.62903

# ORGANIC ###########
dfO <- df[df$Horizon=="Organic",]
M_O_full <- lmer(soil_pH~Treatment*PI+(1|locationID), data=dfO)
plot(M_O_full)
r2 <- resid(M_O_full)
xyplot(r2 ~ fitted(M_O_full)|dfO$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r2)
qqline(r2) #OK
plot(r2~dfO$Treatment) #OK
plot(r2~dfO$PI) #OK
CookD(M_O_full) #OK

M_O_both <- lmer(soil_pH~Treatment+PI+(1|locationID), data=dfO)
anova(M_O_full, M_O_both) # drop interaction
Anova(M_O_both) # drop trt first
M_O_pi <- lmer(soil_pH~PI+(1|locationID), data=dfO)
anova(M_O_both, M_O_pi) # OK to drop trt ## 0.017      1     0.8964
M_O_ <- lmer(soil_pH~1+(1|locationID), data=dfO)
anova(M_O_, M_O_pi) # PI: 1.6974      1     0.1926
M_O_trt <- lmer(soil_pH~Treatment+(1|locationID), data=dfO)
anova(M_O_, M_O_trt) # TRT: 0.017      1     0.8964

plot(M_O_)
r2 <- resid(M_O_)
xyplot(r2 ~ fitted(M_O_)|dfO$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r2)
qqline(r2) #OK


summary(M_O_) # N=30
0.2360^2/(0.2360^2+0.2174^2) #0.5409545

# 0-10 cm ###########
dfm1 <- df[df$Horizon=="0-10 cm",]
M_m1_full <- lmer(soil_pH~Treatment*PI+(1|locationID), data=dfm1)
plot(M_m1_full)
r3 <- resid(M_m1_full)
xyplot(r3 ~ fitted(M_m1_full)|dfm1$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r3)
qqline(r3) #OK
plot(r3~dfm1$Treatment) #OK
plot(r3~dfm1$PI) #OK
CookD(M_m1_full) #OK

M_m1_both <- lmer(soil_pH~Treatment+PI+(1|locationID), data=dfm1)
anova(M_m1_full, M_m1_both) # drop interaction
Anova(M_m1_both) # drop PI first
M_m1_trt <- lmer(soil_pH~Treatment+(1|locationID), data=dfm1)
anova(M_m1_both, M_m1_trt) # OK to drop pi 
M_m1_ <- lmer(soil_pH~1+(1|locationID), data=dfm1)
anova(M_m1_, M_m1_trt) # TRT: 1.2261      1     0.2682
M_m1_pi <- lmer(soil_pH~PI+(1|locationID), data=dfm1)
anova(M_m1_, M_m1_pi) # PI: 0.017      1     0.2116      1     0.6455

plot(M_m1_)
r3 <- resid(M_m1_)
xyplot(r3 ~ fitted(M_m1_)|dfm1$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r3)
qqline(r3) #OK

summary(M_m1_) # N=30
0.1715^2/(0.1715^2+0.1994^2) #0.4252008

# 10-20 cm ###########
dfm2 <- df[df$Horizon=="10-20 cm",]
dfm2[3,] # location 12 not complete at 10-20 cm
dfm2 <- dfm2[dfm2$locationID!=12,]
M_m2_full <- lmer(soil_pH~Treatment*PI+(1|locationID), data=dfm2)
plot(M_m2_full)
r4 <- resid(M_m2_full)
xyplot(r4 ~ fitted(M_m2_full)|dfm2$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r4)
qqline(r4) #OK
plot(r4~dfm2$Treatment) #OK
plot(r4~dfm2$PI) #OK
CookD(M_m2_full) #OK

M_m2_both <- lmer(soil_pH~Treatment+PI+(1|locationID), data=dfm2)
anova(M_m2_full, M_m2_both) # drop interaction
Anova(M_m2_both) # drop PI first
M_m2_trt <- lmer(soil_pH~Treatment+(1|locationID), data=dfm2)
anova(M_m2_both, M_m2_trt) # OK to drop pi 
M_m2_ <- lmer(soil_pH~1+(1|locationID), data=dfm2)
anova(M_m2_, M_m2_trt) # TRT: 1.8842      1     0.1699
M_m2_pi <- lmer(soil_pH~PI+(1|locationID), data=dfm2)
anova(M_m2_, M_m2_pi) # PI: 0.0727      1     0.7874

plot(M_m2_)
r4 <- resid(M_m2_)
xyplot(r4 ~ fitted(M_m2_)|dfm2$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # OK
qqnorm(r4)
qqline(r4) #OK

summary(M_m2_) # N=28
0.2059^2/(0.2059^2+0.1615^2) #0.6191097

# PLOT of DIFFs ################
df$Horizon <- factor(df$Horizon, levels(df$Horizon)[c(2,1,4,3)])

df2 <- aggregate(cbind(pH=df$soil_pH), list(Depth=df$Horizon, Treatment=df$Treatment), FUN=mean, na.rm=T)
df2$SE <- aggregate(cbind(pH=df$soil_pH), list(Depth=df$Horizon, Treatment=df$Treatment), FUN=std)[,3]

df_phW <- dcast(df, locationID+Horizon~Treatment, value.var = "soil_pH")
df_phW$pH_change <- df_phW$Unbrowsed - df_phW$Browsed


boxplot(df_phW$pH_change~df_phW$Horizon, axes=F, col="gray95", 
        boxlwd =2, lwd=2,horizontal=T, las=2, boxwex=0.7,
        xlab="pH change (Excl-Contr)")
axis(1, lwd=2)
axis(2, labels=df_phW$Horizon, at = df_phW$Horizon, las=2, lty='blank')
abline(v=0, lwd=3)


# Supplementary PLOT ########
df2$Depth <- factor(df2$Depth, levels(df2$Depth)[c(2,1,4,3)])


gp <- ggplot(df2, aes(x=Depth, y=pH, colour=Treatment, group=Treatment))

pd <- position_dodge(width=0.2)

plt <- gp + geom_line(aes(linetype=Treatment), size=2, position=pd) + 
  geom_point(aes(shape=Treatment), size=3, position=pd) + 
  geom_errorbar(aes(ymax=pH+SE, ymin=pH-SE), width=.1, size=1.1, position=pd) +
  theme_bw() +
  theme(plot.background = element_blank()
        #,panel.grid.major = element_blank()
        ,panel.grid.minor = element_blank()
        ,panel.border = element_blank()
        ,panel.grid.major.x = element_line( size=.05, color="gray" )
        ,panel.grid.major.y = element_blank() ) +
  theme(axis.line = element_line(color = 'black'))+
  coord_flip()+
  scale_y_continuous(position = "top")+
  ylab("pH")+
  theme(legend.position = "bottom")
plt

df2 <- df2[c(7,3,8,4,5,1,6,2),]
df2$n <- c(15,15,15,15,15,15,14,14)


require(gridExtra)
tt <- ttheme_default(colhead=list(fg_params = list(parse=TRUE)))
# http://www.magesblog.com/2015/04/plotting-tables-alsongside-charts-in-r.html

tbl <- tableGrob(df2, rows=NULL, theme=tt)
svg("ph_depth_profile.svg", width= 10, height = 4)
grid.arrange(plt, tbl, ncol=2, as.table=T)
dev.off()
getwd()
