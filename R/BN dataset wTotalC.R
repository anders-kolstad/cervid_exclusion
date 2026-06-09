# creating the dataset for Bays nets analysis


# CaCO and Prod ######

CanopyCover <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/CanopyCover.csv", sep=";")
cc <- CanopyCover[CanopyCover$Plot!="Experiment area",]
cc_trt <- aggregate(cbind(CaCOindex = cc$CanopyCoverIndex), by=list(trt = cc$Treatment, localityCode = cc$LocalityCode), FUN = mean, na.rm=T)
ID_trans <- read.csv("M:/Anders L Kolstad/systherb data/site info/ID_trans.xlsx", sep=";")
cc_trt <- within(cc_trt, locationID <- ID_trans$LokalitetID[match(cc_trt$localityCode, ID_trans$SommerBeiteKode)])
cc_trt$id <- interaction(cc_trt$trt, cc_trt$locationID, sep="")
cc_trt <- cc_trt[,c(4,5,2,1,3)]

BN<- cc_trt
rm(CanopyCover);rm(cc);rm(cc_trt);rm(ID_trans)

productivity_index_sustherbSites <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/productivity_index_sustherbSites.csv")
BN <- within(BN, PI <- productivity_index_sustherbSites$PI[match(BN$locationID, productivity_index_sustherbSites$lokalitetid)])
rm(productivity_index_sustherbSites)

# PRS DATA ##########
DF_soil <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/DF_soil.csv", sep=";") # same as soi prcesses excel-file
DF_soil$Nitrogen <- DF_soil$NO3.N+DF_soil$NH4.N
DF_soil$relNit <- DF_soil$NO3.N/DF_soil$Nitrogen

soil <- aggregate(cbind(thinned = DF_soil$thinned, S = DF_soil$S, k = DF_soil$k,
                        Nitrogen = DF_soil$Nitrogen, relNit = DF_soil$relNit),
                  by=list(localityID=DF_soil$localityID, trt=DF_soil$treatment), FUN=mean, na.rm=T)
soil$trt <- droplevels(soil$trt)
levels(soil$trt)[1] <- "B"  
levels(soil$trt)[2] <- "UB"  
soil$id <- interaction(soil$trt, soil$localityID, sep="")

BN <- within(BN, thinned <- soil$thinned[match(BN$id, soil$id)])
BN <- within(BN, S <- soil$S[match(BN$id, soil$id)])
BN <- within(BN, k <- soil$k[match(BN$id, soil$id)])
BN <- within(BN, nitrogen <- soil$Nitrogen[match(BN$id, soil$id)])
BN <- within(BN, relNit <- soil$relNit[match(BN$id, soil$id)])

rm(DF_soil);rm(soil)

# SOIL CORE DATA #######
CN_data <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/soilCore_data_calculated.csv") # from the script: calculating C and N_bulk density sust herb
soil_core <- CN_data[CN_data$Horizon=="Organic",]
levels(soil_core$Treatment)[1] <- "B"  
levels(soil_core$Treatment)[2] <- "UB"  
soil_core$id <- interaction(soil_core$Treatment, soil_core$locationID, sep="")
soil_core$depth <- soil_core$total_depth_m/3
soil_core$cn <- soil_core$totalC/soil_core$totalN

BN <- within(BN, pH_org <- soil_core$mean_pH[match(BN$id, soil_core$id)])
BN <- within(BN, BD <- soil_core$bd[match(BN$id, soil_core$id)])
BN <- within(BN, totN <- soil_core$totalN[match(BN$id, soil_core$id)])
BN <- within(BN, totC <- soil_core$totalC[match(BN$id, soil_core$id)])
BN <- within(BN, orgDepth <- soil_core$depth[match(BN$id, soil_core$id)])
BN <- within(BN, percent_C <- soil_core$C_percent[match(BN$id, soil_core$id)])
BN <- within(BN, percent_N <- soil_core$N_percent[match(BN$id, soil_core$id)])
BN <- within(BN, CN <- soil_core$cn[match(BN$id, soil_core$id)])

rm(CN_data);rm(soil_core)

# DONT USE #########
###### Copy from cn LME 2 - adding total C for the entire soil core - DONT USE#
CN_data <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/soilCore_data_calculated.csv")
library(dplyr)
CN <- filter(CN_data,
             Horizon != "Live biomass" &
               Horizon != "20-30 cm" )
CN$Horizon <- droplevels(CN$Horizon)
CN <- CN[!(CN$samlpe.ID==41 |CN$samlpe.ID==47),]  # Removing NAs due to lacking depth. Taking out corresponding value in other trt
colnames(CN)[12] <- "N"
colnames(CN)[11] <- "C"
C1 <- dcast(CN, locationID+Treatment+PI ~  Horizon,
            value.var = "C")
C1$TOTAL <- rowSums(C1[,c(4,6,7)], na.rm=T)   # including site 12, but only to 10cm depth

C1 <- melt(C1, id.vars = c("locationID", "Treatment", "PI"))
colnames(C1) <- c( "locationID", "Treatment" , "PI"   ,      "Horizon" ,  "C"    )
C1 <- C1[C1$Horizon=="TOTAL",]
Boxplot(C1$C~C1$Treatment, ylab="C stock (kg m-2)")
levels(C1$Treatment)[1] <- "B"  
levels(C1$Treatment)[2] <- "UB" 
C1$id <- interaction(C1$Treatment, C1$locationID, sep="")

BN <- within(BN, total_C <- C1$C[match(BN$id, C1$id)])
########


# DC ratio####
standing.biomass.con.dec <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/standing biomass con-dec.csv")
standing.biomass.con.dec$dec_con <- standing.biomass.con.dec$dec_biomass_kg_m2/standing.biomass.con.dec$con_biomass_kg_m2
levels(standing.biomass.con.dec$Treatment)[1] <- "B"  
levels(standing.biomass.con.dec$Treatment)[2] <- "UB"  
standing.biomass.con.dec$id <- interaction(standing.biomass.con.dec$Treatment, standing.biomass.con.dec$locationID, sep="")
BN <- within(BN, DC_ratio <- standing.biomass.con.dec$dec_con[match(BN$id, standing.biomass.con.dec$id)])
rm(standing.biomass.con.dec)

# Temperature #####
library(readr)
soil_processes_w_temp <- read_csv("M:/Anders L Kolstad/systherb data/exported cvs/soil_processes_w_temp.csv") # same as soil processes excel file
temp <- aggregate(cbind(soil_temp = soil_processes_w_temp$soil_temp_15june_25_july),
                  by=list(localityID=soil_processes_w_temp$localityID, trt=soil_processes_w_temp$treatment), FUN=mean, na.rm=T)
temp$id <- interaction(temp$trt, temp$localityID, sep="")
BN <- within(BN, soil_temp <- temp$soil_temp[match(BN$id, temp$id)])
rm(temp);rm(soil_processes_w_temp)

head(BN)
BN <- BN[BN$thinned!=3,]
colnames(BN)

#BN_B <- BN[BN$trt=="B",c(5:6, 8:20)]
#BN_UB <- BN[BN$trt=="UB",c(5:6, 8:20)]
#colnames(BN_B) <- c("CaCO", "PI", "S", "k", "N","relNit", "pH", "Bd", "totN", "orgDepth", "C:N", "total_C", 
#                    "totC", "D:C", "T")
#colnames(BN_UB) <- colnames(BN_B)

#write.csv(BN_B, file="M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_B.csv", row.names = F)
#write.csv(BN_UB, file="M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_UB.csv", row.names = F)

# Reshape to get trt effect #####

require(reshape2)
long <- melt(BN, id.vars = c(1:4), measure.vars = c(5:21))
head(long)
wide <- dcast(long, locationID+variable~trt, value.var = "value")
head(wide)


levels(wide$variable)
ph_PI_site <- filter(wide,
                  variable == 'pH_org' | variable == 'PI')
ph_PI_site$average <- (ph_PI_site$B+ph_PI_site$UB)/2
ph_PI_site <- dcast(ph_PI_site, locationID~variable, value.var = "average")
ph_PI_site <- dplyr::rename(ph_PI_site, pH_site = pH_org)



#OLD:
#wide$CaCO <- wide$UB_CaCOindex-wide$B_CaCOindex
#wide$PI <- wide$UB_PI
#wide$S <- wide$UB_S-wide$B_S
#wide$k <- wide$UB_k-wide$B_k
#wide$N <- wide$UB_nitrogen-wide$B_nitrogen
#wide$relNit <- wide$UB_relNit-wide$B_relNit
#wide$pH <- wide$UB_pH_org-wide$B_pH_org
#wide$pH2 <- (wide$UB_pH_org+wide$B_pH_org)/2
#wide$BD <- wide$UB_BD-wide$B_BD
#wide$CN <- wide$UB_CN-wide$B_CN
#wide$totN <- wide$UB_totN-wide$B_totN
#wide$totC <- wide$UB_totC-wide$B_totC
#wide$DC_ratio <- wide$UB_DC_ratio-wide$B_DC_ratio
#wide$T <- wide$UB_soil_temp-wide$B_soil_temp
#wide$total_C <- wide$UB_total_C-wide$B_total_C
#wide$depth <- wide$UB_orgDepth-wide$B_orgDepth

wide$treatment_diff <- wide$UB-wide$B
wide2 <- dcast(wide, locationID~variable, value.var = "treatment_diff")
head(wide2)
colnames(wide2)

library(dplyr) # OBS, load plyr before dplyr, or specify package

#wide2 <-  dplyr::rename(wide2, Bd = BD, C.N = CN, D.C = DC_ratio)
wide2 <- arrange(wide2, locationID)
ph_PI_site <- arrange(ph_PI_site, locationID)
wide2$pH_site <- ph_PI_site$pH_site
wide2$PI <- ph_PI_site$PI


write.csv(wide2, file="M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset070917.csv", row.names = F)




