# Creating Bayesian Netwok (DAG)             ###
#using the TABU structure learning algorithm ###
 


# LIBRARY ###########
require(bnlearn)
require(Rgraphviz)
require(dplyr)
#source("https://bioconductor.org/biocLite.R")
#biocLite("Rgraphviz")

##### IMPORTS DATASET #######################
BN_ph2 <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset.csv")


# rename columns
colnames(BN_ph2)
BN_ph2 <- select(BN_ph2,
                 CaCO = CaCOindex,
                 PI,
                 S,
                 k,
                 N = nitrogen,
                 relNit,
                 Bd = BD,
                 depth = orgDepth,
                 percent_C,
                 percent_N,
                 C.N = CN,
                 D.C = DC_ratio,
                 T = soil_temp,
                 pH_site,
                 totN,
                 totC)


# run "correlation matrix" script
#pairs(BN_ph,
#      lower.panel=panel.smooth, upper.panel=panel.cor,diag.panel=panel.hist)


# BLACKLIST ################
# - all upstream arcs, but with pH on top along with PI

bl3 = matrix(c("N", "PI",
               "N", "pH_site",
               "N", "CaCO",
               "N", "D.C",
               "N", "Bd",
               "N", "T",
               "N", "depth",
               
               "percent_N", "PI",
               "percent_N", "pH_site", 
               "percent_N", "CaCO",
               "percent_N", "D.C",
               "percent_N", "Bd",
               "percent_N", "T",
               "percent_N", "depth",
               
               
               "percent_C", "PI",
               "percent_C", "pH_site", 
               "percent_C", "CaCO",
               "percent_C", "D.C",
               "percent_C", "Bd",
               "percent_C", "T",
               "percent_C", "depth",
               
               "totC", "PI",
               "totC", "pH_site", 
               "totC", "CaCO",
               "totC", "D.C",
               "totC", "Bd",
               "totC", "T",
               "totC", "depth",
               "totC", "percent_C",
               
               "totN", "PI",
               "totN", "pH_site", 
               "totN", "CaCO",
               "totN", "D.C",
               "totN", "Bd",
               "totN", "T",
               "totN", "depth",
               "totN", "percent_C",
               
               "relNit", "PI", 
               "relNit", "pH_site",
               "relNit", "CaCO",
               "relNit", "D.C",
               "relNit", "Bd",
               "relNit", "T",
               "relNit", "depth",
               
               "C.N", "PI", 
               "C.N", "pH_site",
               "C.N", "CaCO",
               "C.N", "D.C",
               "C.N", "Bd",
               "C.N", "T",
               "C.N", "depth",
               "C.N", "percent_C",
               "C.N", "percent_N",
               
               "S", "T",
               "S", "CaCO",
               "S", "D.C",
               "S", "Bd",
               "S", "PI",
               "S", "pH_site",
               "S", "k",
               
               "k", "T",
               "k", "CaCO",
               "k", "D.C",
               "k", "Bd",
               "k", "PI",
               "k", "pH_site",
               "k", "depth",
               
               "T", "CaCO",
               "T", "D.C",
               "T", "Bd",
               "T", "PI",
               "T", "pH_site",
               
               "depth", "PI",
               "depth", "CaCO",
               "depth", "Bd",
               "depth", "D.C",
               "depth", "pH_site",
               
               "CaCO", "D.C",
               "CaCO", "Bd",
               "CaCO", "PI",
               "CaCO", "pH_site",
               
               "D.C", "CaCO",
               "D.C", "Bd",
               "D.C", "PI",
               "D.C", "pH_site",
               
               "Bd", "CaCO",
               "Bd", "D.C",
               "Bd", "PI",
               "Bd", "pH_site",
               
               "PI", "pH_site",
               
               "pH_site", "PI" 
               
), ncol = 2, byrow = TRUE)





# *****************#
# Learn strucure ####
# *****************#


#boot_stocksANDcon <- boot.strength(data = BN_ph2, R = 1000,
#                                   algorithm = "tabu", algorithm.args = list(blacklist = bl3, tabu=10))
boot_stocksANDcon2 <- boot.strength(data = BN_ph2, R = 10000,
                                    algorithm = "tabu", algorithm.args = list(blacklist = bl3, tabu=10))

#avg.boot_stocksANDcon <- averaged.network(boot_stocksANDcon, threshold = 0.75)
#strength.plot(avg.boot_stocksANDcon, boot_stocksANDcon, threshold = 0.75, main = "Treatment Effect")




# **************************#
# Average model and plot ####
# **************************#

avg.boot_stocksANDcon2 <- averaged.network(boot_stocksANDcon2, threshold = 0.75)
strength.plot(avg.boot_stocksANDcon2, boot_stocksANDcon2, threshold = 0.75, main = "Treatment Effect")
boot_stocksANDcon2[boot_stocksANDcon2$strength > 0.75,]



# **************************************#
# Get direction of the relationships ####
# **************************************#

fitted_1 <- bn.fit(avg.boot_stocksANDcon, data=BN_ph2)
fitted_1$percent_N
fitted_1$CaCO


# **************************************#
# Get strength  of the relationships ####
# **************************************#

boot_stocksANDcon[boot_stocksANDcon$strength>0.75,]



# **************************************#
# Conditional independence           ####
# **************************************#

ci.test("totC", "totN", "depth", data=BN_ph2, test="mi-g") # the only v-structure



#***************#####
# OLD ###############


# IMPORT #
BN <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset.csv")

colnames(BN)
BN <- select(BN, -pH2)
#BN <- BN[,c(1,3:11,2)] # rearrange
#write.csv(BN, file="M:/Anders L Kolstad/systherb data/exported cvs/BN_dfTRT_netica.csv", row.names = F)
#BND <- discretize(BN, breaks = 2, method = "quantile")


#write.csv(BND, file="M:/Anders L Kolstad/systherb data/exported cvs/BND_dfTRT_netica.csv", row.names = F)



# run "correlation matrix" script
#pairs(BN[,1:10],
#      lower.panel=panel.smooth, upper.panel=panel.cor,diag.panel=panel.hist)


# BLACKLIST ##
# - all upstream arcs
#http://www.bnlearn.com/examples/

bl = matrix(c("N", "PI", 
              "N", "CaCO",
              "N", "D.C",
              "N", "Bd",
              "N", "T",
              "N", "k",
              "N", "S",
              "N", "pH",
              "N", "C.N",
              "N", "relNit",
              "N", "totN",
              "totN", "PI", 
              "totN", "CaCO",
              "totN", "D.C",
              "totN", "Bd",
              "totN", "T",
              "totN", "k",
              "totN", "S",
              "totN", "pH",
              "totN", "C.N",
              "totN", "relNit",
              "totN", "N",
              "pH", "PI", 
              "pH", "CaCO",
              "pH", "D.C",
              "pH", "Bd",
              "pH", "T",
              "pH", "k",
              "pH", "S",
              "pH", "N",
              "pH", "C.N",
              "pH", "relNit",
              "relNit", "PI", 
              "relNit", "CaCO",
              "relNit", "D.C",
              "relNit", "Bd",
              "relNit", "T",
            #  "relNit", "k",
            #  "relNit", "S",
            # "relNit", "pH",
            # "relNit", "C.N",
            "C.N", "PI", 
            "C.N", "CaCO",
            "C.N", "D.C",
            "C.N", "Bd",
            "C.N", "T",
            #"C.N", "k",
            #"C.N", "S",
            #"C.N", "pH",
            #"C.N", "N",
              "S", "k",
              "S", "T",
              "S", "CaCO",
              "S", "D.C",
              "S", "Bd",
              "S", "PI",
            # "S", "C.N",
              "k", "T",
              "k", "CaCO",
              "k", "D.C",
              "k", "Bd",
              "k", "PI",
           #  "k", "C.N",
              "T", "CaCO",
              "T", "D.C",
              "T", "Bd",
              "T", "PI",
              "CaCO", "D.C",
              "CaCO", "Bd",
              "CaCO", "PI",
              "D.C", "CaCO",
              "D.C", "Bd",
              "D.C", "PI",
              "Bd", "CaCO",
              "Bd", "D.C",
              "Bd", "PI",
              "PI", "k",
              "PI", "S",
              "PI", "pH",
              "PI", "N",
              "PI", "C.N",
              "PI", "T",
              "PI", "relNit",
              "PI", "totN"
              ), ncol = 2, byrow = TRUE)

# TABU avg #
#cor.test(BN$CaCO, BN$D.C) # expected a strong positive correlation

boot <- boot.strength(data = BN, R = 1000,
               algorithm = "tabu", algorithm.args = list(blacklist = bl, tabu=10))
avg.boot <- averaged.network(boot)
strength.plot(avg.boot, boot, threshold = 0.75, main = "Treatment Effect")

boot[boot$strength>0.75,]

fitted <- bn.fit(avg.boot, data=BN)
fitted$pH #from D.C <- neg
          #from CaCO <- neg
          #from CN <- neg

ci.test("pH", "PI", "CaCO", data=BN, test="mc-cor") # not sig. 
ci.test("pH", "CaCO", data=BN, test="mc-cor")       # not sig.
ci.test("pH", "C.N", data=BN, test="mc-cor")  # sites where B increased C:N ratio, pH was reduced - but CN wasn't affected
ci.test("T", "CaCO", data=BN, test="mc-cor")

fitted$S  # pos(k); neg(rN)
fitted$Bd #from PI <- neg
fitted$CaCO # from PI <- pos
fitted$N  # pos from CaCO
fitted$totN # neg(s); pos(k)
ci.test("N", "CaCO", data=BN, test="mc-cor")  # when UB increased CaCO, N also increased. Whats the mechanism?

a <- arcs(avg.boot)
pos1 <- a[a[,"from"]=="C.N" & a[,"to"]=="pH",]
pos2 <- a[a[,"from"]=="CaCO" & a[,"to"]=="pH",]
pos3 <- a[a[,"from"]=="PI" & a[,"to"]=="Bd",]
pos <- rbind(pos1, pos2, pos3)

trtEff <- 
  strength.plot(avg.boot, boot, threshold = 0.8, highlight = list(arcs = pos), main = "Treatment Effect")


bootD <- boot.strength(data = BND, R = 200,
                      algorithm = "tabu", algorithm.args = list(blacklist = bl, tabu=50))
avg.boot_D <- averaged.network(bootD)
strength.plot(avg.boot_D, bootD, threshold = 0.8, main = "Treatment Effect")

#***********************#

BN_ph <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset.csv")

colnames(BN_ph)
BN_ph <- select(BN_ph,
                CaCO = CaCOindex,
                PI,
                S,
                k,
                N = nitrogen,
                relNit,
                Bd = BD,
                depth = orgDepth,
                percent_C,
                percent_N,
                C.N = CN,
                D.C = DC_ratio,
                T = soil_temp,
                pH_site)
                

# run "correlation matrix" script
#pairs(BN_ph,
#      lower.panel=panel.smooth, upper.panel=panel.cor,diag.panel=panel.hist)


# BLACKLIST2 ##
# - all upstream arcs, but with pH on top along with PI

bl2 = matrix(c("N", "PI",
               "N", "pH_site",
               "N", "CaCO",
               "N", "D.C",
               "N", "Bd",
               "N", "T",
               "N", "depth",
               
               "percent_N", "PI",
               "percent_N", "pH_site", 
               "percent_N", "CaCO",
               "percent_N", "D.C",
               "percent_N", "Bd",
               "percent_N", "T",
               "percent_N", "depth",
               
               
               "percent_C", "PI",
               "percent_C", "pH_site", 
               "percent_C", "CaCO",
               "percent_C", "D.C",
               "percent_C", "Bd",
               "percent_C", "T",
               "percent_C", "depth",
               
               "relNit", "PI", 
               "relNit", "pH_site",
               "relNit", "CaCO",
               "relNit", "D.C",
               "relNit", "Bd",
               "relNit", "T",
               "relNit", "depth",
               
               "C.N", "PI", 
               "C.N", "pH_site",
               "C.N", "CaCO",
               "C.N", "D.C",
               "C.N", "Bd",
               "C.N", "T",
               "C.N", "depth",
               "C.N", "percent_C",
               "C.N", "percent_N",
               
               "S", "T",
               "S", "CaCO",
               "S", "D.C",
               "S", "Bd",
               "S", "PI",
               "S", "pH_site",
               "S", "k",
               
               "k", "T",
               "k", "CaCO",
               "k", "D.C",
               "k", "Bd",
               "k", "PI",
               "k", "pH_site",
               "k", "depth",
               
               "T", "CaCO",
               "T", "D.C",
               "T", "Bd",
               "T", "PI",
               "T", "pH_site",
               
               "depth", "PI",
               "depth", "CaCO",
               "depth", "Bd",
               "depth", "D.C",
               "depth", "pH_site",
               
               "CaCO", "D.C",
               "CaCO", "Bd",
               "CaCO", "PI",
               "CaCO", "pH_site",
               
               "D.C", "CaCO",
               "D.C", "Bd",
               "D.C", "PI",
               "D.C", "pH_site",
               
               "Bd", "CaCO",
               "Bd", "D.C",
               "Bd", "PI",
               "Bd", "pH_site",
       
               "PI", "pH_site",
               
               "pH_site", "PI" 
               
), ncol = 2, byrow = TRUE)



boot_ph <- boot.strength(data = BN_ph, R = 1000,
                      algorithm = "tabu", algorithm.args = list(blacklist = bl2, tabu=10))
boot_ph2 <- boot.strength(data = BN_ph, R = 1500,
                         algorithm = "tabu", algorithm.args = list(blacklist = bl2, tabu=10))

boot_ph_hc <- boot.strength(data = BN_ph, R = 1000,
                         algorithm = "hc", algorithm.args = list(blacklist = bl2))
boot_ph_mmhc <- boot.strength(data = BN_ph, R = 1000,
                                         algorithm = "mmhc", algorithm.args = list(blacklist = bl2))
boot_ph_gs <- boot.strength(data = BN_ph, R = 1000,
                              algorithm = "gs", algorithm.args = list(blacklist = bl2))

avg.boot_ph <- averaged.network(boot_ph)
avg.boot_ph2 <- averaged.network(boot_ph2,threshold = 0.75)

#avg.boot_ph2 <- averaged.network(boot_ph, threshold = 0.75)
avg.boot_ph_hc <- averaged.network(boot_ph_hc)
avg.boot_ph_mmhc <- averaged.network(boot_ph_mmhc)
#score(cextend(cpdag(boot_ph)), BN_ph, type = "bde", iss = 10)   # ??
strength.plot(avg.boot_ph, boot_ph, threshold = 0.75, main = "Treatment Effect")
strength.plot(avg.boot_ph2, boot_ph2, threshold = 0.75, main = "Treatment Effect") # equlr to 1000 itereations

strength.plot(avg.boot_ph_hc, boot_ph_hc, main = "HC", threshold = 0.75)
strength.plot(avg.boot_ph_mmhc, boot_ph_mmhc,main = "MMHC")
require(ggm)

dag <- DAG(CaCO~PI+pH2, totC~D.C+totN, totN~depth+T, S~k+totN)
shipley.test(dag, cov(BN_ph), n=12)
qchisq(.95, df=74) 
# C statitsic is lower that the critical value, in support of the model

#strength.plot(avg.boot_ph_hc, boot_ph, threshold = 0.8, main = "Treatment Effect")

fitted_ph <- bn.fit(avg.boot_ph, data=BN_ph)
fitted_ph$CaCO                 #from PI <- pos ; neg(ph)
fitted_ph$Bd #neg (PI)
fitted_ph$N # pos(caco); neg(ph)
fitted_ph$S # neg(D); pos(k); neg(rN); neg(totN)
fitted_ph$totN # pos(D); neg(T)
fitted_ph$depth # pos (k)
fitted_ph$totC # pos(totN); pos(DC)
boot_ph[boot_ph$strength>0.75,]
vstructs(avg.boot_ph)
ci.test("totC", "totN", "depth", data=BN_ph, test="mi-g")
ci.test("S", "depth", "totN", data=BN_ph, test="mi-g")
ci.test("totC", "T", "totN", data=BN_ph, test="mi-g")
ci.test("S", "T", "totN", data=BN_ph, test="mi-g")


cor.test(BN_ph$CaCO, BN_ph$T, method="spearman")
cor.test(BN_ph$D.C, BN_ph$pH, method="spearman")

svg("N_and_depth.svg", height=5, width=5)
par(mfrow=c(1,1), mar=c(7,7,3,3))
plot(BN_ph$depth, BN_ph$totN, ann=F, xlim=c(-0.05, 0.05), 
     ylim=c(-0.04,0.04), pch=20, cex=2, asp=1) 
mtext(expression(atop("Effect of moose exclusion", "on organic soil N (kg m"^" -2"*")")), 
      side=2, line=3)
mtext(expression(atop("Effect of moose exclusion", "on organic soil depth (cm)")), 
      side=1, line=5)
abline(v=0)
abline(h=0)
dev.off()
getwd()

plot(BN_ph$depth, BN_ph$totC, ann=F, xlim=c(-0.05, 0.05), 
     ylim=c(-2,2), pch=20, cex=2) 
mtext(expression(atop("Effect of moose exclusion", "on organic soil C (kg m"^" -2"*")")), 
      side=2, line=3)
mtext(expression(atop("Effect of moose exclusion", "on organic soil depth (cm)")), 
      side=1, line=5)
abline(v=0)
abline(h=0)





# BLACKLIST_short ###
# - shortlist

bl_short = matrix(c("N", "PI",
                    "N", "pH_site",
                    
                    "percent_N", "PI",
                    "percent_N", "pH_site", 
                    
                    "percent_C", "PI",
                    "percent_C", "pH_site", 
                    
                    "totC", "PI",
                    "totC", "pH_site", 
                    "totC", "percent_C",
                    
                    "totN", "PI",
                    "totN", "pH_site", 
                    "totN", "percent_N",
                    
                    "relNit", "PI", 
                    "relNit", "pH_site",
                    
                    "C.N", "PI", 
                    "C.N", "pH_site",
                    "C.N", "percent_C",
                    "C.N", "percent_N",
                    
                    "S", "PI",
                    "S", "pH_site",
                    # "S", "k",
                    
                    "k", "PI",
                    "k", "pH_site",
                    
                    "T", "PI",
                    "T", "pH_site",
                    
                    "depth", "PI",
                    "depth", "pH_site",
                    
                    "CaCO", "PI",
                    "CaCO", "pH_site",
                    
                    "D.C", "PI",
                    "D.C", "pH_site",
                    
                    "Bd", "PI",
                    "Bd", "pH_site",
                    
                    "PI", "pH_site",
                    
                    "pH_site", "PI" 
                    
), ncol = 2, byrow = TRUE)

strength.plot(avg.boot_stocksANDcon2, boot_stocksANDcon2, threshold = 0.75, main = "Treatment Effect")
avg.boot_stocksANDcon2 <- averaged.network(boot_stocksANDcon2, threshold = 0.75)
# not good. Some links are non-logical.


# Blacklist_loose#
bl_loose = matrix(c("N", "PI",
               "N", "pH_site",
               "N", "CaCO",
               "N", "D.C",
               "N", "Bd",
               "N", "T",
               "N", "depth",
               
               "percent_N", "PI",
               "percent_N", "pH_site", 
               "percent_N", "CaCO",
               "percent_N", "D.C",
               "percent_N", "Bd",
               "percent_N", "T",
               "percent_N", "depth",
               
               
               "percent_C", "PI",
               "percent_C", "pH_site", 
               "percent_C", "CaCO",
               "percent_C", "D.C",
               "percent_C", "Bd",
               "percent_C", "T",
               "percent_C", "depth",
               
               "totC", "PI",
               "totC", "pH_site", 
               "totC", "CaCO",
               "totC", "D.C",
               "totC", "Bd",
               "totC", "T",
               "totC", "depth",
               "totC", "percent_C",
               "totC", "C.N",
               
               "totN", "PI",
               "totN", "pH_site", 
               "totN", "CaCO",
               "totN", "D.C",
               "totN", "Bd",
               "totN", "T",
               "totN", "depth",
               "totN", "percent_C",
               "totN", "C.N",
               
               "relNit", "PI", 
               "relNit", "pH_site",
               "relNit", "CaCO",
               "relNit", "D.C",
               "relNit", "Bd",
               "relNit", "T",
               "relNit", "depth",
               
               "C.N", "PI", 
               "C.N", "pH_site",
               "C.N", "CaCO",
               "C.N", "D.C",
               "C.N", "Bd",
               "C.N", "T",
               "C.N", "depth",
               "C.N", "percent_C",
               "C.N", "percent_N",
               "C.N", "totN",
               "C.N", "totC",
               
               "S", "T",
               "S", "CaCO",
               "S", "D.C",
               "S", "Bd",
               "S", "PI",
               "S", "pH_site",
               "S", "k",
               
               "k", "T",
               "k", "CaCO",
               "k", "D.C",
               "k", "Bd",
               "k", "PI",
               "k", "pH_site",
               "k", "depth",
               
               "T", "CaCO",
               "T", "D.C",
               "T", "Bd",
               "T", "PI",
               "T", "pH_site",
               
               "depth", "PI",
               "depth", "CaCO",
               #"depth", "Bd",
               "depth", "D.C",
               "depth", "pH_site",
               
               "CaCO", "D.C",
               "CaCO", "Bd",
               "CaCO", "PI",
               "CaCO", "pH_site",
               
               #"D.C", "CaCO",
               #"D.C", "Bd",
               "D.C", "PI",
               "D.C", "pH_site",
               
               "Bd", "CaCO",
               #"Bd", "D.C",
               "Bd", "PI",
               "Bd", "pH_site",
               
               "PI", "pH_site",
               
               "pH_site", "PI" 
               
), ncol = 2, byrow = TRUE)

boot_loose <- boot.strength(data = BN_ph2, R = 1000,
                                   algorithm = "tabu", algorithm.args = list(blacklist = bl_loose, tabu=10))


avg.boot_loose <- averaged.network(boot_loose, threshold = 0.75)
strength.plot(avg.boot_loose, boot_loose, threshold = 0.75, main = "Treatment Effect")
fitted_loose <- bn.fit(avg.boot_loose, data=BN_ph2)
fitted_loose$totN
fitted_loose$S
boot_loose[boot_loose$strength>0.75,]

ci.test("totC", "totN", "depth", data=BN_ph2, test="mi-g") # the only v-structure


# **********#############
# DISCRETIZED ##
dBN <- discretize(BN_ph, breaks = 2, method = "quantile")
summary(dBN$CaCO) # four in each

boot_dBN <- boot.strength(data = dBN, R = 1000,
                         algorithm = "tabu", algorithm.args = list(blacklist = bl2, tabu=10))
avg.boot_dBN <- averaged.network(boot_dBN)
strength.plot(avg.boot_dBN, boot_dBN, main = "Treatment Effect")

boot_dBN_hc <- boot.strength(data = dBN, R = 1000,
                             algorithm = "hc", algorithm.args = list(blacklist = bl2))
avg.boot_dBNhc <- averaged.network(boot_dBN_hc)
strength.plot(avg.boot_dBNhc, boot_dBN_hc, main = "Treatment Effect") # same result as tabu

ci.test("T", "PI", "CaCO", data=dBN, test="mi")
ci.test("totC", "depth", "totN", data=dBN, test="mi")

dag_d <- DAG

# Model w pH unconstrained ##

bl3 = matrix(c("N", "PI", 
               "N", "CaCO",
               "N", "D.C",
               "N", "Bd",
               "N", "T",
               "N", "k",
               "N", "S",
               "N", "pH2",
               "N", "C.N",
               "N", "relNit",
               "relNit", "PI", 
               "relNit", "CaCO",
               "relNit", "D.C",
               "relNit", "Bd",
               "relNit", "T",
               #  "relNit", "k",
               #  "relNit", "S",
               "relNit", "pH2",
               # "relNit", "C.N",
               "C.N", "PI", 
               "C.N", "CaCO",
               "C.N", "D.C",
               "C.N", "Bd",
               "C.N", "T",
               #"C.N", "k",
               #"C.N", "S",
               "C.N", "pH2",
               #"C.N", "N",
               "S", "k",
               "S", "T",
               "S", "CaCO",
               "S", "D.C",
               "S", "Bd",
               "S", "PI",
               "S", "pH2",
               # "S", "C.N",
               "k", "T",
               "k", "CaCO",
               "k", "D.C",
               "k", "Bd",
               "k", "PI",
               "k", "pH2",
               #  "k", "C.N",
               "T", "CaCO",
               "T", "D.C",
               "T", "Bd",
               "T", "PI",
               "T", "pH2",
               "CaCO", "D.C",
               "CaCO", "Bd",
               "CaCO", "PI",
               "CaCO", "pH2",
               "D.C", "CaCO",
               "D.C", "Bd",
               "D.C", "PI",
               "D.C", "pH2",
               "Bd", "CaCO",
               "Bd", "D.C",
               "Bd", "PI",
               "Bd", "pH2",
               "PI", "k",
               "PI", "S",
               "PI", "pH2",
               "PI", "N",
               "PI", "C.N",
               "PI", "T",
               "PI", "relNit",
               "pH2", "PI", 
              # "pH2", "CaCO",
              # "pH2", "D.C",
              # "pH2", "Bd",
              # "pH2", "T"
               # "pH2", "k",
               # "pH2", "S",
               # "pH2", "N",
               # "pH2", "C.N",
               # "pH2", "relNit"
), ncol = 2, byrow = TRUE)



boot_ph2 <- boot.strength(data = BN_ph, R = 2000,
                         algorithm = "tabu", algorithm.args = list(blacklist = bl3, tabu=10))

avg.boot_ph2 <- averaged.network(boot_ph2)
strength.plot(avg.boot_ph2, boot_ph2, threshold = 0.8, main = "Treatment Effect")

fitted_ph2 <- bn.fit(avg.boot_ph2, data=BN_ph)
fitted_ph2$N # neg from ph

boot_ph2[boot_ph2$strength>0.8,]

# Model rm CN, pH, Bd, DC
BNshort <- BN_ph[,-c(7:10)]

bl4 = matrix(c("N", "PI", 
               "N", "CaCO",
               "N", "T",
               "N", "k",
               "N", "S",
               "N", "relNit",
               
               "relNit", "PI", 
               "relNit", "CaCO",
               "relNit", "T",
               #  "relNit", "k",
               #  "relNit", "S",
             
               "S", "k",
               "S", "T",
               "S", "CaCO",
               "S", "PI",
             
               "k", "T",
               "k", "CaCO",
               "k", "PI",
              
               "T", "CaCO",
               "T", "PI",
              
               "CaCO", "PI",
              
               "PI", "k",
               "PI", "S",
               "PI", "N",
               "PI", "T",
               "PI", "relNit"
         
), ncol = 2, byrow = TRUE)

boot_3 <- boot.strength(data = BNshort, R = 1000,
                          algorithm = "tabu", algorithm.args = list(blacklist = bl4, tabu=10))

avg.boot_3 <- averaged.network(boot_3)
strength.plot(avg.boot_3, boot_3, threshold = 0.8, main = "Treatment Effect")

# OLD ##

# UB MODEL ##
dfUB <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_UB.csv")
dfUB <- select(dfUB,
               -PI)
# PI don't make sense in this model. AG Biomass could perhaps replace it...
 #no constraints



boot_UB <- boot.strength(data = dfUB, R = 200,
                      algorithm = "tabu", algorithm.args = list(tabu=50))
avg.boot_UB <- averaged.network(boot_UB)

fitted_UB <- bn.fit(avg.boot_UB, data=dfUB)
fitted_UB$Bd # from pH <- pos
fitted_UB$k  # from S <- pos

dag_UB <- strength.plot(avg.boot_UB, boot_UB, threshold = 0.8, main = "Un-browsed")

plot(dfUB$S, dfUB$k) # strong relationship
summary(lm(k~S, data=dfUB))
plot(dfUB$Bd, dfUB$pH)
summary(lm(Bd~pH, data=dfUB)) # sig regression
plot(dfUB$T, dfUB$k) # weak

# B MODEL ##
dfB <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_B.csv")
dfB <- select(dfB,
               -PI)
boot_B <- boot.strength(data = dfB, R = 200,
                         algorithm = "tabu", algorithm.args = list(tabu=50))
avg.boot_B <- averaged.network(boot_B)

fitted_B <- bn.fit(avg.boot_B, data=dfB)
fitted_B$N # from CacO <- pos 
fitted_B$T # from CN <- neg
a_B <- arcs(avg.boot_B)
pos1_B <- a_B[a_B[,"from"]=="C.N" & a_B[,"to"]=="T",]
dag_B <- strength.plot(avg.boot_B, boot_B, threshold = 0.8,  highlight = list(arcs = pos1_B))

plot(dfB$N, dfB$CaCO) # strong relationship
summary(lm(N~CaCO, data=dfB))


## COMBINED MODEL ##
dfComb <- rbind(dfB, dfUB)
boot_comb <- boot.strength(data = dfComb, R = 200,
                        algorithm = "tabu", algorithm.args = list(tabu=50))
avg.boot_Comb <- averaged.network(boot_comb)
fitted_Comb <- bn.fit(avg.boot_Comb, data=dfComb)
fitted_Comb$T # neg
fitted_Comb$Bd # pos
a_C <- arcs(avg.boot_Comb)
pos1_C <- a_C[a_C[,"from"]=="C.N" & a_C[,"to"]=="T",]

dag_comb <- strength.plot(avg.boot_Comb, boot_comb, threshold = 0.8, main = "Combined", highlight = list(arcs=pos1_C))

par(mfrow=c(2,2))
strength.plot(avg.boot_B, boot_B, threshold = 0.8,  highlight = list(arcs = pos1_B), main = "Browsed") # dag_B
strength.plot(avg.boot_UB, boot_UB, threshold = 0.8, main = "Un-browsed")                              #dag_UB
strength.plot(avg.boot_Comb, boot_comb, threshold = 0.8, main = "Combined", highlight = list(arcs=pos1_C))
strength.plot(avg.boot, boot, threshold = 0.8, highlight = list(arcs = pos), main = "Treatment Effect") # trtEff

# DISCRETE MODEL ##
df1 <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_UB.csv")
df2 <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_B.csv")
df_D <- rbind(df1, df2)
df_D2 <- discretize(df_D, breaks = 3, method = "quantile")
df_D2$TRT <- as.factor(rep(c("UB", "B"), each=12))  # problem due to paired data design
summary(df_D2$D.C)
summary(df_D2$CaCO)

boot_di <- boot.strength(data = df_D2, R = 200,
                      algorithm = "tabu", algorithm.args = list(tabu=50))
avg.boot_di <- averaged.network(boot_di)
strength.plot(avg.boot_di, boot_di, threshold = 0.8, highlight = list(arcs = pos), main = "Treatment Effect")
fitted_di <- bn.fit(avg.boot_di, data=df_D2)

df_D$TRT <- as.factor(rep(c("UB", "B"), each=12))  # problem due to paired data design
write.csv(df_D, file="M:/Anders L Kolstad/systherb data/exported cvs/BN_dfFull_netica.csv", row.names = F)



# EXPERT STRUCTURE ##
#create empty network
ug <- empty.graph(names(BN))
#add arcs (paths)
dag <- empty.graph(nodes(ug))
dag <- set.arc(dag, "PI", "T")
dag <- set.arc(dag, "PI", "CaCO")
dag <- set.arc(dag, "PI", "D.C")
dag <- set.arc(dag, "PI", "Bd")
dag <- set.arc(dag, "T", "S")
dag <- set.arc(dag, "T", "k")
dag <- set.arc(dag, "T", "N")
dag <- set.arc(dag, "T", "pH")
dag <- set.arc(dag, "T", "C.N")
dag <- set.arc(dag, "CaCO", "S")
dag <- set.arc(dag, "CaCO", "k")
dag <- set.arc(dag, "CaCO", "N")
dag <- set.arc(dag, "CaCO", "pH")
dag <- set.arc(dag, "CaCO", "C.N")
dag <- set.arc(dag, "CaCO", "T")
dag <- set.arc(dag, "D.C", "S")
dag <- set.arc(dag, "D.C", "k")
dag <- set.arc(dag, "D.C", "N")
dag <- set.arc(dag, "D.C", "pH")
dag <- set.arc(dag, "D.C", "C.N")
dag <- set.arc(dag, "D.C", "T")
dag <- set.arc(dag, "Bd", "S")
dag <- set.arc(dag, "Bd", "k")
dag <- set.arc(dag, "Bd", "N")
dag <- set.arc(dag, "Bd", "pH")
dag <- set.arc(dag, "Bd", "C.N")
dag <- set.arc(dag, "Bd", "T")


#
dag <- set.arc(dag, "k", "C.N")
dag <- set.arc(dag, "k", "N")
dag <- set.arc(dag, "k", "pH")

dag <- set.arc(dag, "S", "C.N")
dag <- set.arc(dag, "S", "N")
dag <- set.arc(dag, "S", "pH")

dag <- set.arc(dag, "k", "S")


#vstructs(dag, moral=F)
#vstructs(dag, moral=T)
#score(dag, data = BN, type = "loglik-g")
#node.ordering(dag)

graphviz.plot(dag,      layout = "dot", main = "dag")
#dot, neato, twopi, circo and fdp

strength <- arc.strength(dag, data=BN)
strength[strength$strength<0.1,]
a <- arcs(dag)
pos1 <- a[a[,"from"]=="CaCO" & a[,"to"]=="pH",]
pos2 <- a[a[,"from"]=="DC_ratio" & a[,"to"]=="pH",]
pos3 <- a[a[,"from"]=="PI" & a[,"to"]=="BD",]
pos <- rbind(pos1, pos2, pos3)
plt <- strength.plot(dag, strength, threshold = 0.1, highlight = list(arcs = pos))

#svg(filename="BaysNet.svg" 
    #,width=5, 
    #height=4
    )
#my_sc_plot(plt)
#dev.off()

#setwd()
?strength.plot

fitted <- bn.fit(dag, data=BN)
fitted$CaCO
fitted$t
fitted$pH
fitted$S
fitted$BD


cor.test(BN$DC_ratio, BN$pH) # significant arc but not correlation
cor.test(BN$CaCO, BN$t)      # expected thisone to be significant
cor.test(BN$k, BN$S)         # strong positive
cor.test(BN$PI, BN$CaCO)     # reflecting significant interaction in LMM

ci.test("pH", "PI", "CaCO", data=BN, test="zf")
ci.test("pH", "PI", "CaCO", data=BN, test="mc-cor")
ci.test("pH", "PI", "CaCO", data=BN, test="mc-mi-g")

ci.test("pH", "CaCO", data=BN, test="mc-cor")
ci.test("pH", "CaCO", data=BN)
cor.test(BN$CaCO, BN$pH) # same as above

ci.test("PI", "CaCO", data=BN)
cor.test(BN$PI, BN$CaCO) # same as above

# UB MODEL #
dfUB <- read.csv("M:/Anders L Kolstad/systherb data/exported cvs/BN_dataset_UB.csv")

#  STRUCTURE ##
#create empty network
ug_ub <- empty.graph(names(dfUB))
#add arcs (paths)
dag_ub <- empty.graph(nodes(ug_ub))
dag_ub <- set.arc(dag_ub, "PI", "D.C")
dag_ub <- set.arc(dag_ub, "PI", "CaCO")
dag_ub <- set.arc(dag_ub, "PI", "Bd")
dag_ub <- set.arc(dag_ub, "PI", "T")
dag_ub <- set.arc(dag_ub, "PI", "k")
dag_ub <- set.arc(dag_ub, "PI", "S")
dag_ub <- set.arc(dag_ub, "PI", "N")
dag_ub <- set.arc(dag_ub, "PI", "C.N")
dag_ub <- set.arc(dag_ub, "PI", "pH")

dag_ub <- set.arc(dag_ub, "T", "S")
dag_ub <- set.arc(dag_ub, "T", "k")
dag_ub <- set.arc(dag_ub, "T", "N")
dag_ub <- set.arc(dag_ub, "T", "pH")
dag_ub <- set.arc(dag_ub, "T", "C.N")

dag_ub <- set.arc(dag_ub, "CaCO", "S")
dag_ub <- set.arc(dag_ub, "CaCO", "k")
dag_ub <- set.arc(dag_ub, "CaCO", "N")
dag_ub <- set.arc(dag_ub, "CaCO", "pH")
dag_ub <- set.arc(dag_ub, "CaCO", "C.N")
dag_ub <- set.arc(dag_ub, "CaCO", "T")

dag_ub <- set.arc(dag_ub, "D.C", "S")
dag_ub <- set.arc(dag_ub, "D.C", "k")
dag_ub <- set.arc(dag_ub, "D.C", "N")
dag_ub <- set.arc(dag_ub, "D.C", "pH")
dag_ub <- set.arc(dag_ub, "D.C", "C.N")
dag_ub <- set.arc(dag_ub, "D.C", "T")
dag_ub <- set.arc(dag_ub, "D.C", "CaCO")
dag_ub <- set.arc(dag_ub, "D.C", "Bd")

dag_ub <- set.arc(dag_ub, "Bd", "S")
dag_ub <- set.arc(dag_ub, "Bd", "k")
dag_ub <- set.arc(dag_ub, "Bd", "N")
dag_ub <- set.arc(dag_ub, "Bd", "pH")
dag_ub <- set.arc(dag_ub, "Bd", "C.N")
dag_ub <- set.arc(dag_ub, "Bd", "T")

dag_ub <- set.arc(dag_ub, "k", "C.N")
dag_ub <- set.arc(dag_ub, "k", "N")
dag_ub <- set.arc(dag_ub, "k", "pH")
dag_ub <- set.arc(dag_ub, "k", "S")

dag_ub <- set.arc(dag_ub, "S", "C.N")
dag_ub <- set.arc(dag_ub, "S", "N")
dag_ub <- set.arc(dag_ub, "S", "pH")


strength_ub <- arc.strength(dag_ub, data=dfUB)
strength_ub[strength_ub$strength<0.1,]

fitted_UB <- bn.fit(dag_ub, data=dfUB)
fitted_UB$S #k-S = pos
fitted_UB$pH # Bd-pH = pos
fitted_UB$N
plot(dfUB$PI,dfUB$N)   # why does this show as significant?
ci.test("N", "PI", data=dfUB, test="mc-cor") # , when theres no relationship between the two...

plot(dfUB$PI,dfUB$CaCO)
#a_ub <- arcs(dag_ub)
#UBpos1 <- a_ub[a_ub[,"from"]=="CaCO" & a_ub[,"to"]=="pH",]
#UBpos2 <- a_ub[a_ub[,"from"]=="DC_ratio" & a_ub[,"to"]=="pH",]
#UBpos3 <- a_ub[a_ub[,"from"]=="PI" & a_ub[,"to"]=="BD",]
#UBpos <- rbind(pos1, pos2, pos3)

strength.plot(dag_ub, strength_ub, threshold = 0.1)

ci.test("N", "CaCO", data=dfUB, test="mc-cor")
ci.test("CaCO", "PI", data=dfUB, test="mc-cor")



boot_UB <- boot.strength(data = dfUB, R = 200,
                                        algorithm = "tabu", algorithm.args = list(tabu=50))

avg.boot_UB <- averaged.network(boot_UB)
graphviz.plot(avg.boot_UB)
boot_UB[(boot_UB$strength > 0.8) &
              (boot_UB$direction >= 0.5), ]
       




# I think I need to take a different approach - blacklisting everything I haven't
# included in my 'expert structure', and to score-based approach. The strength of arches depend on 
# the whole list of interdependencies (not sure how it's calculated), therefore simlifying the structire is important

# also, the blacklist can be less extensive than for the trtEff model: N can for example influence CaCO.
















# MODEL LEARNING ##


# force arcs from PI
#wl = matrix(c(rep("PI", 9), names(BN)[c(1:9)]),
#            ncol = 2)
#and add these to the 'whitelist'
#bn.wl <- tabu(BN, whitelist = wl, score= NULL,
#              iss=10, tabu=50)
#graphviz.plot(bn.wl)


# blacklist

bl = matrix(c(names(BN)[c(1:9)], names(BN)[c(2:9)],names(BN)[c(1:6,8:9)], names(BN)[c(2:5,7:8)], 
              rep("PI", 9), rep("CaCO",8), rep("DC_ratio", 8), rep("t", 6)),
            ncol = 2)

# Learning, using tabu which is a greedy (?), score-based algorithm. The (network) score is BIC by default.
#bn.bl <- tabu(BN, blacklist = bl, score= NULL,
                 tabu=50)
#graphviz.plot(bn.bl)


# bootstrapping 500 times
#boot <- boot.strength(data = BN, R = 200,
#                     algorithm = "tabu", algorithm.args = list(blacklist = bl, tabu=50))
                      
#boot[(boot$strength > 0.8) &
#       (boot$direction >= 0.5), ]

#avg.boot <- averaged.network(boot)

#vs = list(arcs = vstructs(avg.boot, arcs = TRUE),
#           lwd = 4, col = "black")


#graphviz.plot(avg.boot)
#strength.plot(avg.boot, boot, threshold = 0.6)
#fitted <- bn.fit(avg.boot, data=BN)

#fitted$N
#cpquery(fitted, event = (N>0), evidence = ( CaCO<0) )



#dBN <- discretize(BN, method = "quantile",
#                     breaks = 2             )
#boot2 <- boot.strength(data = dBN, R = 100,
#                      algorithm = "tabu", algorithm.args = list(blacklist = bl, tabu=20))
#avg.boot2 <- averaged.network(boot2)
#strength.plot(avg.boot2, boot2, threshold = 0.6)
#fitted2 <- bn.fit(avg.boot2, data=dBN)

# std dataset
BN2 <- BN

for(i in c(1:10)){
  BN2[,i] <- BN2[,i]/sd(BN2[,i])
}

boot3 <- boot.strength(data = BN2, R = 200,
                      algorithm = "tabu", algorithm.args = list(blacklist = bl, tabu=50))

#boot4 <- boot.strength(data = BN2, R = 200,
#                       algorithm = "hc", algorithm.args = list(blacklist = bl))




avg.boot3 <- averaged.network(boot3)
#avg.boot4 <- averaged.network(boot4)


#h_nodes <- list(nodes=c("PI", "CaCO", "DC_ratio", "t"), fill="gray80")

strength.plot(avg.boot3, boot3, threshold = 0.8, 
              highlight = list(arcs = pos))
              
plot(boot3)
ci.test("N", "PI", "CaCO", data=BN2, test="mc-cor")
ci.test("N", "CaCO", data=BN2, test="mc-cor")
cor.test(BN2$CaCO, BN2$N)
cor.test(BN2$PI, BN2$N)


fitted <- bn.fit(avg.boot3, data=BN2, method="mle")

str(fitted)

fitted$N$coefficients["S"]
boot3
# I need to write the arcs, in text, that are negative
myArcs <- as.data.frame(arcs(avg.boot3))
myArcs$direction <- ""

for(i in names(BN2)){
  for(j in names(BN2)[names(BN2)!="i"]){
  myArcs$direction[myArcs$to == "i" & myArcs$from == "j"] 
    <- fitted$'i'$coefficients["j"]
  print(myArcs)
}}


for(i in length(arcs(avg.boot3))){
  x <- fitted$myArcs[i,2]$coefficients["myArcs[i,1]"]
}


length(arcs(avg.boot3))
pos <- arcs(avg.boot3)[c(8,22,30, 2, 6,14,17,21,29,9,24,28,15),]   #OBS, the order changes due to resampling

myArcs[myArcs$to == "N" & myArcs$from == "CN", 3] 


boot3[(boot3$strength > 0.8) &
       (boot3$direction >= 0.5), ]
cor.test(BN2$N, BN2$CaCO)
cor.test(BN2$S, BN2$k)
cor.test(BN2$PI, BN2$CaCO)
