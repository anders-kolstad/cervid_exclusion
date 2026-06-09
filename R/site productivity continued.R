# continuing from SITE PRODUCTIVITY FROM ANNUAL PERCENT BIOMASS INCREMENTS script

require(dplyr)




dat <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/biomass_trondelag_UB_sites.csv")
dat

library(readr)
flaterIDs <- read_delim("M:/Anders L Kolstad/systherb data/exported cvs/flaterIDs.csv", 
                        ";", escape_double = FALSE, trim_ws = TRUE)

# checking that the numbers are calculated correlctly:
#dat[1,]
#a <- 51121.52-32748.45
#b <- (51121.52-32677.31)/2
#c <- (51121.52-16180.82)/3
#d <- (51121.52-9654.906)/4
#e <- (51121.52-10599.54)/5
#f <- (51121.52-3318.618)/6
#g <- (51121.52-5675.931)/7

#sum <- a+b+c+d+e+f+g
#sum/7
#OK
dat <- merge(dat, flaterIDs, by.x = "locationID", by.y = "LokalitetID")

#dat <- within(dat, TID <- flaterIDs$Trondelag_only_site_numbers[match(flaterIDs$LokalitetID, dat$locationID)])
#dat$TID <- flaterIDs$Trondelag_only_site_numbers[match(flaterIDs$LokalitetID, dat$locationID)]
dat <- arrange(dat, dat$"annInc_kg_m2")
#par(mar=c(5,5,3,3))
barplot(dat$annInc_kg_m2, names.arg = dat$Trondelag_only_site_numbers, las=1, ylab=expression(paste("Biomass (kg m"^"-2"*")")), main= "Average Annual Biomass Increments")
summary(dat$annInc_kg_m2) #min max

#svg("biomass_inc.svg")
#dev.off()

#colnames(dat)
#ann_bio_inc <- select(dat, locationID, Trondelag_only_site_numbers, annInc_kg_m2)
#write.csv(ann_bio_inc, file = "M:/Anders L Kolstad/systherb data/exported cvs/ann_bio_inc.csv")
# *************************######
require(reshape2)
head(dat)
Dlong <- melt(dat, id.vars = c("lokalitetid", "arskogbon", "region", "site","annInc_g_all_circles", "annInc_g_m2"), variable_name  = "year", value.name = "bm")
colnames(Dlong)[8] <- "bm"
head(Dlong)

plot(as.numeric(Dlong$year[Dlong$lokalitetid == 11]), Dlong$bm[Dlong$lokalitetid == 11], main="Kalddalbekken") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 12]), Dlong$bm[Dlong$lokalitetid == 12], main="Svarthovdveien") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 13]), Dlong$bm[Dlong$lokalitetid == 13], main="Borgsetran") # n
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 14]), Dlong$bm[Dlong$lokalitetid == 14], main="Bjøllåa") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 15]), Dlong$bm[Dlong$lokalitetid == 15], main="Borgan") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 16]), Dlong$bm[Dlong$lokalitetid == 16], main="Skjørholskogen") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 17]), Dlong$bm[Dlong$lokalitetid == 17], main="Vålåvatnet") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 18]), Dlong$bm[Dlong$lokalitetid == 18], main="Bratsberg") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 19]), Dlong$bm[Dlong$lokalitetid == 19], main="Hilmo") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 20]), Dlong$bm[Dlong$lokalitetid == 20], main="Malvik") #TAKE OUT YEAR 7 2014
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 21]), Dlong$bm[Dlong$lokalitetid == 21], main="Fløneset") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 22]), Dlong$bm[Dlong$lokalitetid == 22], main="Klesetmarka") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 23]), Dlong$bm[Dlong$lokalitetid == 23], main="Slindsvannet") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 24]), Dlong$bm[Dlong$lokalitetid == 24], main="Singsås") # 
plot(as.numeric(Dlong$year[Dlong$lokalitetid == 25]), Dlong$bm[Dlong$lokalitetid == 25], main="Sæterdalsveien") # 
# ****************************###############

dat$std_ann <- dat$annInc_kg_m2/max(dat$annInc_kg_m2)
par(mfrow=c(2,1))
barplot(dat$annInc_kg_m2, names.arg = dat$Trondelag_only_site_numbers, las=1, ylab=expression(paste("Biomass (kg m"^"-2"*")")), main= "Average Annual Biomass Increments")
#barplot(dat$std_ann, names.arg = dat$TID, las=1, ylab=expression(paste("Biomass (kg m"^"-2"*")")), main= "Average Annual Biomass Increments")

head(dat)

# Import CaCo dataset
CanopyCover <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/CanopyCover.csv", sep=";")
ID_trans <- read.csv("M:/Anders L Kolstad/systherb data/site info/ID_trans.xlsx", sep=";")

CanopyCover$locationID <- ID_trans$LokalitetID[match(CanopyCover$LocalityCode, ID_trans$SommerBeiteKode)]
#CanopyCover$TID <- flaterIDs$Trondelag_only_site_numbers[match(flaterIDs$LokalitetID, CanopyCover$locationID)]

#cc <- within(cc, locationID <- ID_trans$LokalitetID[match(cc$LocalityCode, ID_trans$SommerBeiteKode)])

cc <- CanopyCover[CanopyCover$Plot!= "Experiment area",]
cc_plot <- aggregate(cbind(CaCOindex = cc$CanopyCoverIndex), 
                     by=list(plot = cc$Plot, 
                             trt = cc$Treatment, 
                             locationID = cc$locationID), 
                                FUN = mean, na.rm=T)

cc_trt <- aggregate(cbind(CaCOindex = cc_plot$CaCOindex), 
                    by=list(trt = cc_plot$trt,  locationID = cc_plot$locationID), FUN = mean, na.rm=T)

cc_trt <- merge(x=cc_trt, y=flaterIDs, by.x = "locationID",
              by.y = "LokalitetID")


# give locIDs
#ID_trans <- read.csv("M:/Anders L Kolstad/systherb data/site info/ID_trans.xlsx", sep=";")
#cc_trt <- within(cc_trt, locationID <- ID_trans$LokalitetID[match(cc_trt$localityCode, ID_trans$SommerBeiteKode)])

# STANDARDIZE
cc_trt2 <- cc_trt[cc_trt$trt=="UB",]
#cc_trt2$TID <- flaterIDs$Trondelag_only_site_numbers[match(flaterIDs$LokalitetID, cc_trt2$locationID)]
cc_trt2 <- arrange(cc_trt2, cc_trt2$'CaCOindex')

#par(mar=c(10,5,3,3))
barplot(cc_trt2$CaCOindex, names.arg = cc_trt2$locationID, las=1, ylab="CaCO Index")

cc_trt2$std_cc <- cc_trt2$CaCOindex/max(cc_trt2$CaCOindex)
barplot(cc_trt2$std_cc, names.arg = cc_trt2$locationID, las=1, ylab="CaCO Index")


# combine into one productivity index per site
dat2 <- dat
dat2 <- within(dat2, std_CaCO <- cc_trt2$std_cc[match(dat2$locationID, cc_trt2$locationID)])
dat2 <- within(dat2, CaCO <- cc_trt2$CaCOindex[match(dat2$locationID, cc_trt2$locationID)])

dat2$PI <- dat2$std_ann+dat2$std_CaCO
dat2 <- arrange(dat2, dat2$'PI')

#barplot(dat2$PI, names.arg = dat2$TID, las=1, ylab="Productivity Index")

setwd("M:/Anders L Kolstad/R/plots")
svg("PI_four_barplots.svg", width=5, height=10)
par(mfrow=c(4,1), mar=c(5,8,3,3))
barplot(dat2$X2016, names.arg = dat2$Trondelag_only_site_numbers, las=1, ylab=expression(atop("Standing Biomass 2016", "(kg m"^"-2"*")")))
text(1,0.85,"A)", cex=2)
barplot(dat2$annInc_kg_m2, names.arg = dat2$Trondelag_only_site_numbers, las=1, ylab=expression(atop("Avgerage Annual\nBiomass Production", "(kg m"^"-2"*")")))
text(1,0.12,"B)", cex=2)
barplot(dat2$CaCO, names.arg = dat2$Trondelag_only_site_numbers, las=1, ylab="CaCO Index (%)")
text(1,50,"C)", cex=2)
barplot(dat2$PI, names.arg = dat2$Trondelag_only_site_numbers, las=1, ylab="Productivity Index", xlab = "Site Number")
text(1,1.3,"D)", cex=2)
dev.off()

# subset and export
colnames(dat2)
dat3 <- dat2[,c(1,11,15,18)]
#write.csv(dat3, file="M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv", row.names=F)
