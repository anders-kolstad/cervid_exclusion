# previous name: CN2 LME
# dataset comes from "calculating C and N_bulk density sust herb.R"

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
CN_data <- within(CN_data, TID <- productivity$TID[match(CN_data$locationID, productivity$lokalitetid)])



#removing 20-30 depth due to lacking data
CN <- filter(CN_data,
             Horizon != "Live biomass" &
               Horizon != "20-30 cm" )
rm(CN_data)
rm(productivity)
CN$Horizon <- droplevels(CN$Horizon)
CN <- CN[!(CN$soil_sample_ID==41 |CN$soil_sample_ID==47),]  # Removing NAs due to lacking depth. Taking out corresponding value in other trt
colnames(CN)[colnames(CN)=="totalN"] <- "N"
colnames(CN)[colnames(CN)=="totalC"] <- "C"

Boxplot(CN$C~CN$Treatment+CN$Horizon, ylab="C stock (kg m-2)", las=2)
CN[c(18),] #loc 22, Klesetmarka
CN[18,"C"]/sd(CN$C[CN$Horizon=="10-20 cm"]) # SD Units: 5.363582
## taking it as an outlier. Only one out of three sub-replicated was obtained for this plot,
## which could explain the deviance. Need to remove both points from that site for analysis of that horizon
# and also the total C. Aslo justifying this is the fact that C% was lower in the horizon aboe this sample.

# the soil sample IDs are 59 and 53
CN2 <- CN[CN$soil_sample_ID!=59 &
            CN$soil_sample_ID!=53 ,]
CN <- CN2
rm(CN2)

Boxplot(CN$C~CN$Treatment+CN$Horizon, ylab="C stock (kg m-2)", las=2) # good

Boxplot(CN$N~CN$Treatment+CN$Horizon, ylab="N stock (kg m-2)", las=2) # good
CN[22,] #loc 21 FLUB, 10-20cm
CN[22,"N"]/sd(CN$N[CN$Horizon=="10-20 cm"]) #SD units: 5.027499
# soil sample ID 77
  # full depth. C decreased from the layer above it, but N increase. 
  # No good reason to remove this point. The whole plot had high N in general.

# DATASETS ##############
# DF1 : TOTALS #########
# C1 is recreated below, under DF4...

C1 <- dcast(CN, TID+Treatment+PI ~  Horizon,
             value.var = "C")
C1$TOTAL <- rowSums(C1[,c("0-10 cm","10-20 cm", "Organic")] , na.rm=T)   # not including litter
C1 <- melt(C1, id.vars = c("TID", "Treatment", "PI"))
colnames(C1) <- c( "TID", "Treatment" , "PI"   ,      "Horizon" ,  "C"    )
C1$link <- interaction(C1$TID, C1$Treatment, C1$Horizon, sep="_")

C1_N <- dcast(CN, TID+Treatment+PI ~  Horizon,
              value.var = "N")
C1_N$TOTAL <- rowSums(C1_N[,c("0-10 cm","10-20 cm", "Organic", "Litter")] , na.rm=T)   #  including litter
C1_N <- melt(C1_N, id.vars = c("TID", "Treatment", "PI"))
colnames(C1_N) <- c( "TID", "Treatment" , "PI"   , "Horizon" ,  "N")
C1_N$link <- interaction(C1_N$TID, C1_N$Treatment, C1_N$Horizon, sep="_")


CN_stocks <- merge(C1_N, C1, by="link")
CN_stocks <- select(CN_stocks,
                    -link,
                    -TID.y,
                    -Treatment.y,
                    -PI.y,
                    -Horizon.y)
colnames(CN_stocks) <- c("TID", 
                         "Treatment",
                         "PI",
                         "Horizon",
                         "N" ,"C")
rm(C1);rm(C1_N);rm(CN)

C_t <- CN_stocks[CN_stocks$Horizon=="TOTAL",]
Boxplot(C_t$C~C_t$Treatment, ylab="C stock (kg m-2)")
C_t[7,"C"]/sd(C_t$C, na.rm=T) # 6.817938 FLUB
C_t[7,]
# Quite big, but here I need to be careful. Soil is naturally heterogenous. Could be a piece of charcoal say.
# Only obviously juistifiable conserns can justify removing this outlier.
# location is 21, FLUB. Soil weight is low and %C is very high for both 0-10 and 10-20cm.
#View(CN_data[CN_data$TID==12,])
# I find no good reason for kicking this value


mytheme <- theme_classic() %+replace% 
  theme(axis.title.x = element_blank(), 
        axis.title.y = element_text(face="bold",angle=90))  

C_totGG <- ggplot(data = C_t, aes(x = Treatment, y = C, group = TID)) +
  mytheme +
  coord_trans() +
  labs(list(title = "", y = 
              expression(paste("C stocks (kg m"^" -2", ")")))) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = TID), method = list(dl.combine("first.points", "last.points"), cex = 0.8))





# create df for differences
C_td <- dcast(C_t, TID+PI+Horizon~Treatment, value.var = "C")
C_td$diff <- C_td$Unbrowsed-C_td$Browsed
Boxplot(C_td$diff)
abline(h=0)

# OLD #########
## DF2  :  Horizons 
C2 <- CN_stocks[CN_stocks$Horizon!="0-10 cm",]
colnames(C2)
C2 <- C2[,c(1,3,9,4,11)]
C2d <- dcast(C2, TID+PI+Horizon~Treatment, value.var = "C")
C2d$diff <- C2d$Unbrowsed-C2d$Browsed


# DF3  : 0-10 cm ###
C3 <- CN_stocks[CN_stocks$Horizon=="0-10 cm",]
Boxplot(C3$C~C3$Treatment, main = "0-10 cm")

#C3 <- C3[,c(1,3,9,4,11)]

C3d <- dcast(C3, TID+PI+Horizon~Treatment, value.var = "C")
C3d$diff <- C3d$Unbrowsed-C3d$Browsed

## DF4 : : Combine#
head(C1)
head(C2)
head(C3)
DFT <- rbind(C1, C2, C3)

#DFT <- dcast(DFT, locationID+Treatment+PI ~  Horizon,
#            value.var = "C")
#DFT$TOTAL <- rowSums(DFT[,c(4,5,7)], na.rm=T)
#DFT <- melt(DFT, id.vars = c("locationID", "Treatment", "PI"))
#colnames(DFT) <- c( "locationID", "Treatment" , "PI"   ,      "Horizon" ,  "C"    )

#C1 <- DFT[DFT$Horizon=="TOTAL",]
# this dataset is used for analysing totals
#C1d <- dcast(C1, locationID+PI+Horizon~Treatment, value.var = "C")
#C1d$diff <- C1d$Unbrowsed-C1d$Browsed


#DF <- rbind(C1, C2, C3)
DFd <- dcast(DFT, locationID+PI+Horizon~Treatment, value.var = "C")
DFd$diff <- DFd$Unbrowsed-DFd$Browsed


# colour gradient for PI
rbPal <- colorRampPalette(c(rgb(0,1,0),rgb(0,0,0)))
DFd$col <- rbPal(3)[as.numeric(cut(DFd$PI,breaks = 3))]
C1d$col <- rbPal(3)[as.numeric(cut(C1d$PI,breaks = 3))]
C2d$col <- rbPal(3)[as.numeric(cut(C2d$PI,breaks = 3))]
C3d$col <- rbPal(3)[as.numeric(cut(C3d$PI,breaks = 3))]

# OLD END ########


# TOTAL #########
####################
# tried first a model with total C included as just another 'depth',
# but this really sqewed the data...

# Should I keep Litter in the total????
# No I dont think so. This fraction is very temporary and will vary during the season

C_t$lC <- log(C_t$C+1)

M_t_full <- lmer(lC~Treatment*PI+(1|TID), data = C_t)
M_t_both <- update(M_t_full, .~. -Treatment:PI)
anova(M_t_full, M_t_both)
Anova(M_t_both)
M_t_trt <- lmer(lC~Treatment+(1|TID), data = C_t)
anova(M_t_both, M_t_trt) # ok to rm pi
M_t_ <- lmer(lC~1+(1|TID), data = C_t)
anova(M_t_, M_t_trt) # TRT: 2.5964      1     0.1071

M_t_pi <- lmer(lC~PI+(1|TID), data = C_t)
anova(M_t_, M_t_pi) # PI : 1.7571      1      0.185

CookD(M_t_trt)

plot(M_t_)
rM_t <- resid(M_t_)
xyplot(rM_t ~ fitted(M_t_)|C_t$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) # 
qqnorm(rM_t)
qqline(rM_t)  #OK, but not great
#plot(C1$Treatment, rM_t) 
#plot(C1$PI, rM_t) #



summary(M_t_)
0.1344^2/(0.1344^2+0.1873^2) #0.3398905

mean(C_t$C)
std(C_t$C)
mean(C_t$N)
std(C_t$N)

# PLT TOT ##############
# create boxplot w stripchart for difference in C stocks

boxplot(C1d$diff[C1d$Horizon=="TOTAL"], horizontal = T, main="", 
        xlab=expression(paste("Difference in soil carbon (kg m"^"-2"*") (Excl. - Control)")), 
        axes=F, col="gray95", boxlwd =2, lwd=2, outpch=NA)
stripchart(C1d$diff[C1d$Horizon=="TOTAL"], vertical = F, method="jitter", pch=21, col="black",
           cex=2, lwd=1.5, add=T)
#stripchart(C1d$diff[C1d$Horizon=="TOTAL"], vertical = F, method="jitter", pch=21, col="black",
#           cex=2, bg=C1d$col, add=T)
#legend("topleft",title="Productivity Index",legend=c("Low", "Medium", "High"),col = rbPal(3), pch = 20, cex=0.8, pt.cex = 1.4)
axis(1, lwd=2)
abline(v=0, lwd=2)
# removing site 16 would probably change conclusions, but 

# Full plot ##########
DFd2 <- DFd[DFd$Horizon!="Litter",]
DFd2$Horizon <- droplevels(DFd2$Horizon)
DFd2$Horizon <- factor(DFd2$Horizon, levels=c("TOTAL",
                                        "10-20 cm",
                                        "0-10 cm",
                                        "Organic"))

boxplot(DFd2$diff~DFd2$Horizon, axes=F, col="gray95", 
        boxlwd =2, lwd=2,horizontal=T, las=2, boxwex=0.7,
        xlab=expression(paste("Difference in Carbon Stock (kg m"^"-2"*") (Excl. - Control)")))
axis(1, lwd=2)
axis(2, labels=DFd2$Horizon, at = DFd2$Horizon, las=2, lty='blank')
abline(v=0, lwd=3)
#stripchart(CN_dif$diff~CN_dif$Horizon, method="jitter", pch=21, add=T, 
#           vertical = F, col="black", cex=1.2, bg=CN_dif$col,
#          at=c(1.3, 2.3, 3.3, 4.3, 5.3), jitter=0.1)
#legend("topleft",title="Productivity Index",legend=c("Low", "Medium", "High"),col = rbPal(3), pch = 20, cex=1, pt.cex = 1.4)

# LITTER ####################
#Not analysed separately

# ORGANIC ####################
C_org <- CN_stocks[CN_stocks$Horizon=="Organic",]
C_org$lC <- log(C_org$C)
M_org_full <- lmer(C~Treatment*PI+(1|TID), data=C_org)
plot(M_org_full)
M_org_both <- lmer(C~Treatment+PI+(1|TID), data=C_org)
anova(M_org_full, M_org_both)
Anova(M_org_both)
M_org_trt <- lmer(C~Treatment+(1|TID), data=C_org)
anova(M_org_trt, M_org_both) # OK to rm pi
M_org_ <- lmer(C~1+(1|TID), data=C_org)
anova(M_org_trt, M_org_) # TRT: 3.3581      1    0.06688 .
M_org_pi <- lmer(C~PI+(1|TID), data=C_org)
anova(M_org_pi, M_org_) # PI: 0.8891      1     0.3457

plot(M_org_)
rM_org <- resid(M_org_)
qqnorm(rM_org)
qqline(rM_org)
plot(C_org$Treatment, rM_org) #OK
#plot(C_org$PI, rM_org) #OK

xyplot(rM_org ~ fitted(M_org_)|C_org$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  # Least squares broken line
       }) # not the best. should be flat. However qqplot is good. 

summary(M_org_)
#IC
0.3600^2/(0.3600^2+0.6129^2) #0.2565085

#correlations with soil temp is not interesting as soil t is responding to short term disturbance,
#and soil C is an effect of centuries of accumulation
# Correlations with annual air t, elevation, and annual precipitation, could be interesting,
# but other studies have looked at this using much more suitable datasets.

# for veusz
View(C2d[C2d$Horizon=="Organic",])
# veuscz figure updated 7 sept 2017

# 0-10cm #################
C3 <- CN_stocks[CN_stocks$Horizon=="0-10 cm",]
C3$lC <- log(C3$C+1)

Boxplot(C3$C~C3$Treatment)
tapply(C3$C, C3$Treatment, FUN = mean, na.rm=T)
M_m1 <- lmer(lC~Treatment*PI+(1|TID), data=C3)
CookD(M_m1) # within the limits
plot(M_m1)
rM_m1 <- resid(M_m1)
xyplot(rM_m1 ~ fitted(M_m1)|C3$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) 

M_m1_full <- lmer(lC~Treatment*PI+(1|TID), data=C3)
qqnorm(rM_m1)

M_m1_both <- lmer(lC~Treatment+PI+(1|TID), data=C3)
anova(M_m1_full, M_m1_both) # ok to rm interaction
Anova(M_m1_both)
M_m1_trt <- lmer(lC~Treatment+(1|TID), data=C3)
anova(M_m1_trt, M_m1_both) # ok to rm pi
M_m1_ <- lmer(lC~1+(1|TID), data=C3)
anova(M_m1_trt, M_m1_) # TRT: 1.8564      1      0.173
M_m1_pi <- lmer(lC~PI+(1|TID), data=C3)
anova(M_m1_pi, M_m1_) # PI: 0.0471      1     0.8283


summary(M_m1_)
0.1999^2/(0.1999^2+0.2147^2) #0.5154688


# 10-20 cm #################
C_m2 <- CN_stocks[CN_stocks$Horizon=="10-20 cm",]
#C_m2$sqrt_C <- sqrt(C_m2$C)

M_m2_full <- lmer(C~Treatment*PI+(1|TID), data=C_m2)
plot(M_m2_full)

M_m2_both <- update(M_m2_full, .~. -Treatment:PI)
anova(M_m2_both, M_m2_full) # INT: 4.435      1    0.03521 *
Anova(M_m2_full, type=3) #  PI 3.5409  1    0.05987 ; Treatment     5.1880  1    0.02274 *
sjp.int(M_m2_full, show.ci = T) # artifact of multiple testing...


rMm2 <- resid(M_m2_full)
qqnorm(rMm2)
qqline(rMm2) # go back and log transform
CookD(M_m2_full) # 0.6, next is 0.3. I say its OK
plot(C_m2$Treatment, rMm2)
plot(C_m2$PI, rMm2)
xyplot(rMm2 ~ fitted(M_m2_full)|C_m2$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #ok
Boxplot(C_m2$C, C_m2$Treatment) # 

summary(M_m2_full) # N=28
6.549e-11^2/(6.549e-11^2+1.270e+00^2) #0.2099464

plot(C_m2$C~C_m2$PI, pch=ifelse(C_m2$Treatment=="Browsed", 21, 16))
ablineclip(lm(C_m2$C~C_m2$PI), x1=min(C_m2$PI), x2=max(C_m2$PI))


## DEPTH PROFILES ######################
head(CN_stocks)
CN2 <- aggregate(cbind(C_stock=CN_stocks$C), list(Depth=CN_stocks$Horizon, Treatment=CN_stocks$Treatment), FUN=mean, na.rm=T)
CN2$std <- aggregate(cbind(C_stock=CN_stocks$C), list(Depth=CN_stocks$Horizon, Treatment=CN_stocks$Treatment), FUN=std)[,3]
CN2x <- CN2[CN2$Depth!="TOTAL",]
CN2x$Depth <- droplevels((CN2x$Depth))
levels(CN2x$Depth)
CN2x$Depth <- factor(CN2x$Depth, levels(CN2x$Depth)[c(2,1,4,3)])

gp <- ggplot(CN2x, aes(x=Depth, y=C_stock, colour=Treatment, group=Treatment))

pd <- position_dodge(width=0.2)

plt <- gp + geom_line(aes(linetype=Treatment), size=2, position=pd) + 
  geom_point(aes(shape=Treatment), size=3, position=pd) + 
  geom_errorbar(aes(ymax=C_stock+std, ymin=C_stock-std), width=.1, size=1.1, position=pd) +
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
  ylab(expression(paste("Carbon (kg m"^"-2"*")")))+
  theme(legend.position = "bottom")



CN2
CN2t <- CN2[c(8,3,9,4,6,1,7,2,10,5),]
colnames(CN2t)[3] <- "Carbon kg/m2"
colnames(CN2t)[4] <- "SE"

CN2t$n <- c(15,15,15,15,15,15,13,13,15,15)


require(gridExtra)
tt <- ttheme_default(colhead=list(fg_params = list(parse=TRUE)))
# http://www.magesblog.com/2015/04/plotting-tables-alsongside-charts-in-r.html

tbl <- tableGrob(CN2t, rows=NULL, theme=tt)
grid.arrange(plt, tbl, ncol=2, as.table=T)

# Values similar to Callesen et al 2003, but lower than Strand et al 2016

# Mean and se for all: ##################
head(CN_stocks)

t <- aggregate(cbind(C = C_t$C), by= list(id = C_t$TID), FUN = mean)
mean(t$C)
std(t$C)


# Carbon concentrations: ##################

head(CN)
CC <- CN

CC2 <- aggregate(cbind(C_consenatration=CN$C_percent), list(Depth=CN$Horizon, Treatment=CN$Treatment), FUN=mean, na.rm=T)
CC2$SE <- aggregate(cbind(CCSE=CN$C_percent), list(hor=CN$Horizon, trt=CN$Treatment), FUN=std)[,3]

CC2$Depth <- factor(CC2$Depth, levels(CC2$Depth)[c(2,1,4,3)])

gp2 <- ggplot(CC2, aes(x=Depth, y=C_consenatration, colour=Treatment, group=Treatment))

pd <- position_dodge(width=0.2)
plt2 <- gp2 + geom_line(aes(linetype=Treatment), size=2, position=pd) + 
  geom_point(aes(shape=Treatment), size=3, position=pd) + 
  geom_errorbar(aes(ymax=C_consenatration+SE, ymin=C_consenatration-SE), width=.1, size=1.1, position=pd) +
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
  ylab(expression(paste("Carbon (kg kg"^"-1"*")")))+
  theme(legend.position = "bottom")


CC2_tab <- CC2[c(7,3,8,4,5,1,6,2),]
colnames(CC2_tab)[3] <- "Carbon kg/kg"

tapply(CN$C_percent, CN$Horizon, FUN = length)

CC2_tab$n <- c(15,15,15,15,15,15,13,13)

require(gridExtra)
tt <- ttheme_default(colhead=list(fg_params = list(parse=TRUE)))
# http://www.magesblog.com/2015/04/plotting-tables-alsongside-charts-in-r.html

tbl2 <- tableGrob(CC2_tab, rows=NULL, theme=tt)
grid.arrange(plt2, tbl2, ncol=2, as.table=T)


# NITROGEN ##########
N_t <- CN_stocks[CN_stocks$Horizon=="TOTAL",]
Boxplot(N_t$N~N_t$Treatment, ylab="N stock (kg m-2)")
plot(N_t$PI, N_t$N )
N_t[7,"N"]/sd(N_t$N, na.rm=T) # 6.555221 FLUB
N_t[7,]
# keeping this, see comment about C

# LITTER DF #
N_litter <- CN_stocks[CN_stocks$Horizon=="Litter",]
#N_litter$lN <- log(N_litter$N+1)

# ORGANIC DF #
N_org <- CN_stocks[CN_stocks$Horizon=="Organic",]

# 0-10 cm DF #
N_min1 <- CN_stocks[CN_stocks$Horizon=="0-10 cm",]

# 10-20 cm #
N_min2 <- CN_stocks[CN_stocks$Horizon=="10-20 cm",]

# NITROGEN TOTAL ##############################
N_t$lN <- log(N_t$N+1)

M_tot_full <- lmer(lN~Treatment*PI+(1|TID), data=N_t)
plot(M_tot_full)
qqnorm(resid(M_tot_full))
qqline(resid(M_tot_full))
plot(N_t$Treatment, resid(M_tot_full))
plot(N_t$PI, resid(M_tot_full))
CookD(M_tot_full)
xyplot(resid(M_tot_full) ~ fitted(M_tot_full)|N_t$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

M_tot_full_fig <- lmer(N~Treatment*PI+(1|TID), data=N_t)
sjp_fig <- sjp.int(M_tot_full_fig, show.ci = T, 
        axis.title = "Productivity Index",
        legend.labels = c("Open Plots", "Exclosures"),
        ylim=c(0,0.6), title = "")

M_tot_both <- lmer(lN~Treatment+PI+(1|TID), data=N_t)
anova(M_tot_full, M_tot_both) # Interaction effect: 6.4679      1    0.01098 *

# NOTE. Chi-sqrt difference test (test statistic is the difference in deviance).
# Deviance is -2*(log.likelihood)


#MAM = M_tot_
summary(M_tot_full) # N=30
0.04655^2/(0.04655^2+0.04982^2) #0.4661073

#***********************##
# LITTER #################
#***********************##

M_litter_full <- lmer(N~Treatment*PI+(1|TID), data=N_litter)

plot(M_litter_full)
qqnorm(resid(M_litter_full))
qqline(resid(M_litter_full)) # good
plot(N_litter$Treatment, resid(M_litter_full)) #OK
plot(N_litter$PI, resid(M_litter_full)) #OK
CookD(M_litter_full) # it does have a couple, but OK
xyplot(resid(M_litter_full) ~ fitted(M_litter_full)|N_litter$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

sjp.int(M_litter_full, show.ci = T, ylim = c(-0.02,0.05))
M_litter_both <- lmer(N~Treatment+PI+(1|TID), data=N_litter)
anova(M_litter_full, M_litter_both) # 0.7512      1     0.3861
# remove interaction

Anova(M_litter_both, type=2) # rm trt:
M_litter_pi <- lmer(N~PI+(1|TID), data=N_litter)
anova(M_litter_both, M_litter_pi) # TRT: 0.5804      1     0.4462

M_litter_ <- lmer(N~1+(1|TID), data=N_litter)
anova(M_litter_, M_litter_pi) # PI: 6.2769      1    0.01223 *

plot(M_litter_pi) # slight funnel...
qqnorm(resid(M_litter_pi))
qqline(resid(M_litter_pi)) # good
plot(N_litter$Treatment, resid(M_litter_pi)) #OK
plot(N_litter$PI, resid(M_litter_pi)) #slight funnel...
CookD(M_litter_pi) # it does have a couple, but OK
xyplot(resid(M_litter_pi) ~ fitted(M_litter_pi)|N_litter$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

summary(M_litter_pi) #N=30
0.00645^2/(0.00645^2+0.01190^2) #0.2270724


# ORGANIC ###################
M_org_full <- lmer(N~Treatment*PI+(1|TID), data=N_org)

plot(M_org_full)
qqnorm(resid(M_org_full))
qqline(resid(M_org_full)) # good
plot(N_org$Treatment, resid(M_org_full)) #OK
plot(N_org$PI, resid(M_org_full)) #OK
CookD(M_org_full) # OK
xyplot(resid(M_org_full) ~ fitted(M_org_full)|N_org$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

sjp.int(M_org_full, show.ci = T)
M_org_both <- lmer(N~Treatment+PI+(1|TID), data=N_org)
anova(M_org_full, M_org_both) # 
# remove interaction

Anova(M_org_both) #rm pi
M_org_trt <- lmer(N~Treatment+(1|TID), data=N_org)
anova(M_org_both, M_org_trt) #  1.0475      1     0.3061 #

M_org_ <- lmer(N~1+(1|TID), data=N_org)
anova(M_org_, M_org_trt) # TRT: 1.7298      1     0.1884

M_org_pi <- lmer(N~PI+(1|TID), data=N_org)
anova(M_org_, M_org_pi)  # PI: 1.0296      1     0.3102
# NOTE: exact same values when rm pi from trt or adding from intercept-model (LAM)...

plot(M_org_)
qqnorm(resid(M_org_))
qqline(resid(M_org_)) # good...
plot(N_org$Treatment, resid(M_org_)) #OK
plot(N_org$PI, resid(M_org_)) #OK
CookD(M_org_) # it does have a couple, but OK
xyplot(resid(M_org_) ~ fitted(M_org_)|N_org$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK
summary(M_org_)
0.01682^2/(0.01682^2+0.01820^2) #0.460655



# 0-10 cm ################
#M_min1 <- lmer(N~Treatment*PI+(1|locationID), data=N_min1)
#plot(M_min1)
M_min1_full <- lmer(N~Treatment*PI+(1|TID), data=N_min1)
plot(M_min1_full)
qqnorm(resid(M_min1_full))
qqline(resid(M_min1_full)) # ...

#M_min1 <- lmer(lN~Treatment*PI+(1|locationID), data=N_min1x)
#plot(M_min1)
#qqnorm(resid(M_min1))
#qqline(resid(M_min1)) # no better

plot(N_min1$Treatment, resid(M_min1_full)) #OK
plot(N_min1$PI, resid(M_min1_full)) #OK
CookD(M_min1_full) # OK
xyplot(resid(M_min1_full) ~ fitted(M_min1_full)|N_min1x$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

M_min1_both <- lmer(N~Treatment+PI+(1|TID), data=N_min1)
anova(M_min1_full, M_min1_both)
#sjp.int(M_min1_full, show.ci = T, ylim=c(0,0.1))

Anova(M_min1_both, type=2)
M_min1_trt <- lmer(N~Treatment+(1|TID), data=N_min1)
anova(M_min1_trt, type=2)
M_min1_ <- lmer(N~1+(1|TID), data=N_min1)
M_min1_pi <- lmer(N~PI+(1|TID), data=N_min1)

plot(N_min1x$Treatment, resid(M_min1_)) #OK
plot(N_min1x$PI, resid(M_min1_)) #OK
xyplot(resid(M_min1_) ~ fitted(M_min1_)|N_min1x$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  not perfect. Tried log and asin-sqrt. Keeping it as is.
anova(M_min1_, M_min1_trt) # TRT: 1.2519      1     0.2632
anova(M_min1_, M_min1_pi)  # PI: 1.1406      1     0.2855
summary(M_min1_)
0.03076^2/(0.03076^2+0.02862^2) #0.5359923


# 10-20 cm ##################
N_min2 <- na.omit(N_min2)
M_min2_full <- lmer(N~Treatment*PI+(1|TID), data=N_min2)
plot(M_min2_full)
plot(N_min2$Treatment, resid(M_min2_full)) #OK
plot(N_min2$PI, resid(M_min2_full)) #OK
xyplot(resid(M_min2_full) ~ fitted(M_min2_full)|N_min2$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) 
CookD(M_min2_full) # OK

M_min2_both <- lmer(N~Treatment+PI+(1|TID), data=N_min2)
anova(M_min2_full, M_min2_both) # 
sjp.int(M_min2_full, show.ci = T, ylim=c(-0.1,0.3))
# Interaction effect: 5.0861      1    0.02412 *

summary(M_min2_full) # N=26
0.01070^2/(0.01070^2+0.06649^2) #0.02524358

# DEPTH PROFILE #####################
DPa <- aggregate(cbind(N_stock=CN_stocks$N), list(Depth=CN_stocks$Horizon, Treatment=CN_stocks$Treatment), FUN=mean, na.rm=T)
DPa$std <- aggregate(cbind(N=CN_stocks$N), list(hor=CN_stocks$Horizon, trt=CN_stocks$Treatment), FUN=std)[,3]

DPa2 <- DPa[DPa$Depth!="TOTAL",]
DPa2$Depth <- droplevels(DPa2$Depth)
DPa2$Depth <- factor(DPa2$Depth, levels(DPa2$Depth)[c(2,1,4,3)])

gp <- ggplot(DPa2, aes(x=Depth, y=N_stock, colour=Treatment, group=Treatment))

pd <- position_dodge(width=0.2)
plt <- gp + geom_line(aes(linetype=Treatment), size=2, position=pd) + 
  geom_point(aes(shape=Treatment), size=3, position=pd) + 
  geom_errorbar(aes(ymax=N_stock+std, ymin=N_stock-std), width=.1, size=1.1, position=pd) +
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
  ylab(expression(paste("Nitrogen (kg m"^"-2"*")")))+
  theme(legend.position = "bottom")


DF_tab <- DPa[c(8,3,9,4,6,1,7,2,10,5),]
colnames(DF_tab)[3] <- "Nitrogen kg/m2"
colnames(DF_tab)[4] <- "SE"

DF_tab$n <- c(15,15,15,15,15,15,13,13,15,15)

require(gridExtra)
tt <- ttheme_default(colhead=list(fg_params = list(parse=TRUE)))
# http://www.magesblog.com/2015/04/plotting-tables-alsongside-charts-in-r.html

tbl <- tableGrob(DF_tab, rows=NULL, theme=tt)
grid.arrange(plt, tbl, ncol=2, as.table=T)

# Total N is lower to that found in Strand et al 2016 for self drained podzols 58cm deep


# consentrations ######
DPa <- aggregate(cbind(N=CN$N_percent), list(Depth=CN$Horizon, Treatment=CN$Treatment), FUN=mean, na.rm=T)
DPa$std <- aggregate(cbind(N=CN$N_percent), list(hor=CN$Horizon, trt=CN$Treatment), FUN=std)[,3]

DPa2 <- DPa
DPa2$Depth <- droplevels(DPa2$Depth)
DPa2$Depth <- factor(DPa2$Depth, levels(DPa2$Depth)[c(2,1,4,3)])

gp <- ggplot(DPa2, aes(x=Depth, y=N, colour=Treatment, group=Treatment))

pd <- position_dodge(width=0.2)
plt <- gp + geom_line(aes(linetype=Treatment), size=2, position=pd) + 
  geom_point(aes(shape=Treatment), size=3, position=pd) + 
  geom_errorbar(aes(ymax=N+std, ymin=N-std), width=.1, size=1.1, position=pd) +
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
  ylab(expression(paste("Nitrogen (kg kg"^"-1"*")")))+
  theme(legend.position = "bottom")


DF_tab <- DPa2[c(7,3,8,4,5,1,6,2),]
colnames(DF_tab)[3] <- "Nitrogen kg/kg"
colnames(DF_tab)[4] <- "SE"

DF_tab$n <- c(15,15,15,15,15,15,13,13)

require(gridExtra)
tt <- ttheme_default(colhead=list(fg_params = list(parse=TRUE)))
# http://www.magesblog.com/2015/04/plotting-tables-alsongside-charts-in-r.html

tbl <- tableGrob(DF_tab, rows=NULL, theme=tt)
grid.arrange(plt, tbl, ncol=2, as.table=T)

# Total N is lower to that found in Strand et al 2016 for self drained podzols 58cm deep

# CN Ratio #########
CN$CNratio <- CN$C/CN$N
Boxplot(CN$CNratio~CN$Treatment+CN$Horizon)
CN[30,] # TID 14 Tydal SL 10-20
CN[30,"CNratio"]/sd(CN$CNratio[CN$Horizon=="10-20 cm"]) #5.562867

mytheme <- theme_classic() %+replace% 
  theme(axis.title.x = element_blank(), 
        axis.title.y = element_text(face="bold",angle=90))  

row32 <- ggplot(data = CN[CN$Horizon=="10-20 cm",], aes(x = Treatment, y = CNratio, group = locationID)) +
  mytheme +
  coord_trans() +
  labs(list(title = "N", y = "...")) + 
  geom_line(size=1) + theme(legend.position="none")+
  geom_dl(aes(label = locationID), method = list(dl.combine("first.points", "last.points"), cex = 0.8))
# looks extreme

CNx <- CN[!(CN$locationID==25 & CN$Horizon=="10-20 cm"),]
CN[30,"CNratio"]/sd(CNx$CNratio[CNx$Horizon=="10-20 cm"]) #21.50189 !!!
Boxplot(CNx$CNratio~CNx$Treatment+CNx$Horizon)

CN_litter <- CNx[CNx$Horizon=="Litter",]
Boxplot(CN_litter$CNratio~CN_litter$Treatment)

CN_org <- CNx[CNx$Horizon=="Organic",]
Boxplot(CN_org$CNratio~CN_org$Treatment)

CN_m1 <- CNx[CNx$Horizon=="0-10 cm",]
Boxplot(CN_m1$CNratio~CN_m1$Treatment)
plot(CN_m1$CNratio~CN_m1$PI, pch=ifelse(CN_m1$Treatment=="Browsed", 21, 16))
ablineclip(lm(CN_m1$CNratio~CN_m1$PI), x1=min(CN_m1$PI), x2=max(CN_m1$PI))

CN_m2 <- CNx[CNx$Horizon=="10-20 cm",]
Boxplot(CN_m2$CNratio~CN_m2$Treatment)
plot(CN_m2$CNratio~CN_m2$PI, pch=ifelse(CN_m2$Treatment=="Browsed", 21, 16))
ablineclip(lm(CN_m2$CNratio~CN_m2$PI), x1=min(CN_m2$PI), x2=max(CN_m2$PI))

#VEUSZ ####
veusz <- dcast(CN_org, TID    ~ Treatment,
               value.var = "CNratio", fun.aggregate = sum )
veusz$diff <- veusz$Unbrowsed-veusz$Browsed

# LITTER #############
M_litter_full <- lmer(CNratio~Treatment*PI+(1|TID), data=CN_litter)

plot(M_litter_full)
qqnorm(resid(M_litter_full))
qqline(resid(M_litter_full)) #OK
plot(CN_litter$Treatment, resid(M_litter_full))
plot(CN_litter$PI, resid(M_litter_full))
CookD(M_litter_full)
xyplot(resid(M_litter_full) ~ fitted(M_litter_full)|CN_litter$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

sjp.int(M_litter_full, show.ci = T)
M_litter_both <- lmer(CNratio~Treatment+PI+(1|TID), data=CN_litter)
anova(M_litter_full, M_litter_both) # remove interaction

Anova(M_litter_both)
M_litter_pi <- lmer(CNratio~PI+(1|TID), data=CN_litter)
anova(M_litter_pi, M_litter_both) # TRT:  0.6291      1     0.4277

M_litter_ <- lmer(CNratio~1+(1|TID), data=CN_litter)
anova(M_litter_pi, M_litter_) #PI: 5.1033      1    0.02388 *
summary(M_litter_pi) #N=30
11.161^2/(11.161^2+5.777^2) #0.7886958



# ORGANIC #############
M_org_full <- lmer(CNratio~Treatment*PI+(1|TID), data=CN_org)

plot(M_org_full)
qqnorm(resid(M_org_full))
qqline(resid(M_org_full)) #OK
plot(CN_org$Treatment, resid(M_org_full))
plot(CN_org$PI, resid(M_org_full))
CookD(M_org_full)
xyplot(resid(M_org_full) ~ fitted(M_org_full)|CN_org$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK

M_org_both <- lmer(CNratio~Treatment+PI+(1|TID), data=CN_org)
anova(M_org_full, M_org_both)
Anova(M_org_both)
M_org_pi <- lmer(CNratio~PI+(1|TID), data=CN_org)
M_org_ <- lmer(CNratio~1+(1|TID), data=CN_org)
anova(M_org_pi, M_org_) # PI: 13.575      1  0.0002293 ***
anova(M_org_pi, M_org_both) # TRT : 2.6992      1     0.1004

plot(M_org_pi)
qqnorm(resid(M_org_pi))
qqline(resid(M_org_pi)) #OK
plot(CN_org$Treatment, resid(M_org_pi))
plot(CN_org$PI, resid(M_org_pi))
CookD(M_org_pi)
xyplot(resid(M_org_pi) ~ fitted(M_org_pi)|CN_org$Treatment,
       panel=function(x, y){
         panel.xyplot(x, y)
         panel.loess(x, y, span = 0.9)
         panel.lmline(x, y, lty = 2)  
       }) #  OK
summary(M_org_pi)
3.338^2/(3.338^2+3.503^2) #0.4758947

# Depth profile ######
head(CNx)
CNx2 <- aggregate(cbind(CN_ratio=CNx$CNratio), list(Depth=CNx$Horizon, Treatment=CNx$Treatment), FUN=mean, na.rm=T)
CNx2$std <- aggregate(cbind(CN_ratio=CNx$CNratio), list(Depth=CNx$Horizon, Treatment=CNx$Treatment), FUN=std)[,3]
CNx2
CNx3 <- CNx2

CNx3$Depth <- factor(CNx3$Depth, levels(CNx3$Depth)[c(2,1,4,3)])


gp_cn <- ggplot(CNx3, aes(x=Depth, y=CN_ratio, colour=Treatment, group=Treatment))

pd <- position_dodge(width=0.2)

plt <- gp_cn + geom_line(aes(linetype=Treatment), size=2, position=pd) + 
  geom_point(aes(shape=Treatment), size=3, position=pd) + 
  geom_errorbar(aes(ymax=CN_ratio+std, ymin=CN_ratio-std), width=.1, size=1.1, position=pd) +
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
  ylab(expression(paste("C:N ratio")))+
  theme(legend.position = "bottom")

CNx3
CNx3t <- CNx3[c(7,3,8,4,5,1,6,2),]
colnames(CNx3t)[3] <- "C:N ratio"
colnames(CNx3t)[4] <- "SE"

tapply(CNx$CNratio, list(CNx$Treatment, CNx$Horizon), FUN=length)
CNx3t$n <- c(15,15,15,15,15,15,12,12)


require(gridExtra)
tt <- ttheme_default(colhead=list(fg_params = list(parse=TRUE)))
# http://www.magesblog.com/2015/04/plotting-tables-alsongside-charts-in-r.html

tbl <- tableGrob(CNx3t, rows=NULL, theme=tt)
grid.arrange(plt, tbl, ncol=2, as.table=T)


# Consentrations#####
#Organic layer ##############
org <- CN[CN$Horizon=="Organic",]

Boxplot(org$N_percent~org$Treatment, ylab="N cons (kg kg-1)")
Boxplot(org$C_percent~org$Treatment, ylab="C cons (kg kg-1)")


orgN_full <- lmer(N_percent~Treatment*PI+(1|TID), data = org)
orgN_both <- update(orgN_full, .~. -Treatment:PI)
anova(orgN_full, orgN_both) #drop
Anova(orgN_both)
orgN_pi <- lmer(N_percent~PI+(1|TID), data = org)
anova(orgN_both, orgN_pi) # ok to rm trt
orgN_ <- lmer(N_percent~1+(1|TID), data = org)
anova(orgN_pi, orgN_) # PI: 0.5949      1     0.4405

orgN_trt <- lmer(N_percent~Treatment+(1|TID), data = org)
anova(orgN_, orgN_trt) # Trt : 0.1465      1     0.7019

CookD(orgN_pi)

plot(orgN_) #OK
r_orgN <- resid(orgN_)
qqnorm(r_orgN) #OK


summary(orgN_)
0.2902^2/(0.2902^2+0.1456^2) #0.7988969


#carbon...
orgC_full <- lmer(C_percent~Treatment*PI+(1|TID), data = org)
orgC_both <- update(orgC_full, .~. -Treatment:PI)
anova(orgC_full, orgC_both) #drop
Anova(orgC_both)
orgC_pi <- lmer(C_percent~PI+(1|TID), data = org)
anova(orgC_both, orgC_pi) # ok to rm trt
orgC_ <- lmer(C_percent~1+(1|TID), data = org)
anova(orgC_pi, orgC_) # PI: 2.2266      1     0.1357

orgC_trt <- lmer(C_percent~Treatment+(1|TID), data = org)
anova(orgC_, orgC_trt) # Trt : 1.2475      1      0.264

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

litterN_full <- lmer(N_percent~Treatment*PI+(1|TID), data = litter)
litterN_both <- update(litterN_full, .~. -Treatment:PI)
anova(litterN_full, litterN_both) #drop
Anova(litterN_both)
litterN_pi <- lmer(N_percent~PI+(1|TID), data = litter)
anova(litterN_both, litterN_pi) # TRT: 0.1408      1     0.7074
litterN_ <- lmer(N_percent~1+(1|TID), data = litter)
anova(litterN_pi, litterN_) # PI: 3.759      1    0.05253 .

CookD(litterN_pi)

plot(litterN_) #OK
r_litterN <- resid(litterN_pi)
qqnorm(r_litterN) # accepted
plot(litter$PI, r_litterN) #OK

summary(litterN_pi)
0.2163^2/(0.2163^2+0.2029^2) #0.531933
