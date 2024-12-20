
## Bioenergetics model for foraging African penguins ##


pacman::p_load(jagsUI, # wrapper to r2jags
               MCMCvis, # for the whisker plot
               HDInterval, # for highest posterior density intervals
               EnvStats, # For truncated normal distribution
               dplyr, tidyr, #data manipulation
               ggplot2) # data visualisation

conflicted::conflicts_prefer(dplyr::filter, stats::predict)

setwd("Data/")


pe_dat <- read.csv('df_energetics.csv', header = T)
dd_dat <- read.csv('dive_data.csv', header = T)
head(pe_dat)
head(dd_dat)

set.seed(1234)

# Function to translate mean and sd of rates 
#  into parameters of beta distributions
beta.parameters <- function(x, sd.x){
  u <- x*(1-x)/sd.x^2-1
  alpha <- x*u
  beta <- (1-x)*u
  return(list(alpha = alpha, beta = beta))
}
##############################################

###############################
### Penguin - Input values: ###
###############################

### Penguin Daily Energy Expenditures (in kj/day/kg) ###
# From Steinfurth & Underhill 2011 (https://www.rfalliance.org.za/wp-content/uploads/2022/12/Steinfurth-Underhill-2011-Project-Report-Energy-requirements-of-African-penguins.pdf)
m.FMR.s = pe_dat$FMRSea[1]
m.FMR.l = pe_dat$FMRLand[1]
sd.FMR.s = pe_dat$FMRSea[2] # Note, these are SE from a regression with a sample size of 8
sd.FMR.l = pe_dat$FMRLand[2] # Note, these are SE from a regression with a sample size of 8
shape.FMR.l = ((m.FMR.l)^2/(sd.FMR.l)^2)
rate.FMR.l =  m.FMR.l/(sd.FMR.l)^2
shape.FMR.s = ((m.FMR.s)^2/(sd.FMR.s)^2)
rate.FMR.s =  m.FMR.s/(sd.FMR.s)^2

# African Penguins mass-specific RMR in water from Wilson et al. 2018, based on Nagy et al. 1984
# 11.3 in Watts (for kJ, multiply by time in seconds and divide by 1000)
RMR.w = 11.3

### Penguin Mass (in kg) ###
# From all GPS/TDR/Camera deployments - 2008 to 2019, 2022 to 2024
# N = 478 birds weighed
m.pm = pe_dat$PengMass[1]
sd.pm = pe_dat$PengMass[2]


### Assimilation efficiency (proportion) ###
# mean and sd based on one value for adults from Nagy et al. 1984 
# five values for growing chicks (0.736 to 0.793) from Table 2 of Cooper 1984
m.ae = pe_dat$AssEff[1]
sd.ae = pe_dat$AssEff[2]
a.ae = beta.parameters(m.ae,sd.ae)$alpha
b.ae = beta.parameters(m.ae,sd.ae)$beta
###

### Penguin Trip Duration (time at sea in minutes) ###
# Gamma distributed - based on GPS (global positioning system) data from 
# Robben Island and Dassen Island 2008 to 2019, and 2022 to 2024. 
# Excluding n = 7 birds that foraged for more than 48 hrs
# N = 262 complete foraging trips.
m.td24 = pe_dat$TripDur24[1]
sd.td24 = pe_dat$TripDur24[2]
min.td = pe_dat$TripDur24[3]
max.td = pe_dat$TripDur48[4]
shape.td24 = ((m.td24)^2/(sd.td24)^2)
rate.td24 =  m.td24/(sd.td24)^2


m.td48 = pe_dat$TripDur48[1]
sd.td48 = pe_dat$TripDur48[2]
shape.td48 = ((m.td48)^2/(sd.td48)^2)
rate.td48 =  m.td48/(sd.td48)^2

# proportion of trips which are one or two days
p.td24 = 0.85

### Penguin travel speeds at sea ###
# Derived from the speeds of travel (in m/sec) from GPS data up to the first foraging or search dive
# on each trip for TDR (time-depth recorder) and GPS data from 
# Robben Island and Dassen Island 2008 to 2019, and 2022 to 2024. 
# N = 222 foraging trips.
# Gamma distributed
m.V = pe_dat$SpeedTravel[1]
sd.V = pe_dat$SpeedTravel[2]
shape.V = ((m.V)^2/(sd.V)^2)
rate.V =  m.V/(sd.V)^2

### Foraging success rate ###
# Probability that a prey capture attempt is successful
# based on penguin-borne camera data from Robben Island, 2018, 2019, 2022 to 2024.
# N = 10 camera deployments
m.fs = pe_dat$ForageSucc[1]
sd.fs = pe_dat$ForageSucc[2]
a.fs = beta.parameters(m.fs,sd.fs)$alpha
b.fs = beta.parameters(m.fs,sd.fs)$beta
###

### No. of prey capture attempts per dive ###
# Assume Gamma distributed, so will derive
# parameters to specify a gamma prior using 
# the parameterization gamma(shape,rate): 
# shape = mean^2/sd^2, rate = mean/sd^2 (Kruschke 2015)
# based on penguin-borne camera data from Robben Island, 2018, 2019, 2022 to 2024.
# N = 10 camera deployments (for shoals)
# N = 12 camera deployments (for individual fish)
# This number differs between when targeting shoals/aggregations (s)
# and when targeting individual (i) fish
m.pc.s = pe_dat$PreyCapShoal[1]
sd.pc.s = pe_dat$PreyCapShoal[2]
shape.pc.s = ((m.pc.s)^2/(sd.pc.s)^2)
rate.pc.s =  m.pc.s/(sd.pc.s)^2

m.pc.i = pe_dat$PreyCapInd[1]
sd.pc.i = pe_dat$PreyCapInd[2]
shape.pc.i = ((m.pc.i)^2/(sd.pc.i)^2)
rate.pc.i = m.pc.i/(sd.pc.i)^2


### Probability of encountering shoals/aggregation ###
# This is the proportion of interactions with fish (foraging dives where fish are present)
# in the camera data in which the fish were in shoals/aggregations (rather than individuals)
# based on penguin-borne camera data from Robben Island, 2018, 2019, 2022 to 2024.
# N = 10 camera deployments
m.pes = pe_dat$PropDivesShoals[1]
sd.pes = pe_dat$PropDivesShoals[2]
a.pes = beta.parameters(m.pes,sd.pes)$alpha
b.pes = beta.parameters(m.pes,sd.pes)$beta
###

### Number of foraging dives per foraging trip ###
# Gamma distributed - based on TDR (time-depth recorder) data from 
# Robben Island and Dassen Island 2008 to 2019, and 2022 to 2024. 
# N = 397 foraging trips.
m.fd = pe_dat$NumForageDives[1]
sd.fd = pe_dat$NumForageDives[2]
shape.fd = ((m.fd)^2/(sd.fd)^2)
rate.fd = m.fd/(sd.fd)^2

### Proportion of foraging dives that encounter prey ###
# Proportion of U-shaped (foraging dives) that also contain wiggles (indices of foraging behaviour)
# (wiggles here follow the definition in Campbell et al. 2019)
# Based on TDR (time-depth recorder) data from 
# Robben Island and Dassen Island 2008 to 2019, and 2022 to 2024. 
# N = 398 foraging trips.
# Passed to JAGS for use in a binomial distribution with n = number of foraging dives on each iteration
m.dep = pe_dat$PropDivesEncPrey[1]
sd.dep = pe_dat$PropDivesEncPrey[2]
a.dep = beta.parameters(m.dep,sd.dep)$alpha
b.dep = beta.parameters(m.dep,sd.dep)$beta
hist(rbeta(1000,a.dep,b.dep))

### Proportion of time at sea in different behaviours ###
# Here we assume the proportion of time spent in forage/search dives is the main
# driver of all other behaviours. So, time spent in forage dives is the 
# variable that is stochastic. The other variables are derived as the proportion 
# of time left over, in accordance with the spilts recorded in the TDR data
# Based on TDR (time-depth recorder) and GPS data from 
# Robben Island and Dassen Island 2008 to 2019, and 2022 to 2024. 
# N = 212 foraging trips.
m.ptad24 = pe_dat$PropTimeAllDives24[1] # Proportion of time diving (U- and V-shaped dives)
sd.ptad24 = pe_dat$PropTimeAllDives24[2]
a.ptad24 = beta.parameters(m.ptad24,sd.ptad24)$alpha
b.ptad24 = beta.parameters(m.ptad24,sd.ptad24)$beta

m.ptad48 = pe_dat$PropTimeAllDives48[1] # Proportion of time diving (U- and V-shaped dives)
sd.ptad48 = pe_dat$PropTimeAllDives48[2]
a.ptad48 = beta.parameters(m.ptad48,sd.ptad48)$alpha
b.ptad48 = beta.parameters(m.ptad48,sd.ptad48)$beta

#m.ptfd = pe_dat$PropTimeForageDives[1] # Proportion of time forage dives (U-shaped dives)
#sd.ptfd = pe_dat$PropTimeForageDives[2]
#min.ptfd = pe_dat$PropTimeForageDives[3]
#max.ptfd = pe_dat$PropTimeForageDives[4]
#a.ptfd = beta.parameters(m.ptfd,sd.ptfd)$alpha
#b.ptfd = beta.parameters(m.ptfd,sd.ptfd)$beta


m.pfd = pe_dat$PropForageDives[1] # Proportion of all dives which are classed as forage (U-shaped) dives
sd.pfd = pe_dat$PropForageDives[2]
min.pfd = pe_dat$PropForageDives[3]
max.pfd = pe_dat$PropForageDives[4]
a.pfd = beta.parameters(m.pfd,sd.pfd)$alpha
b.pfd = beta.parameters(m.pfd,sd.pfd)$beta


m.nad = pe_dat$NumDives[1] # Number of all dives
sd.nad = pe_dat$NumDives[2]
shape.nad = ((m.nad)^2/(sd.nad)^2)
rate.nad = m.nad/(sd.nad)^2


# Input values to derive the other proportions 
m.ptrs = pe_dat$PropTimeSurface[1]
sd.ptrs = pe_dat$PropTimeSurface[2]
a.ptrs = beta.parameters(m.ptrs,sd.ptrs)$alpha
b.ptrs = beta.parameters(m.ptrs,sd.ptrs)$beta
hist(rbeta(1000, a.ptrs, b.ptrs))


#m.ptt = pe_dat$PropTimeTravel[1]
#m.p.not.d = m.ptrs+m.ptt

# model
#mod1 <- lm(NFD ~ TFT, data = dd_dat)
#plot(dd_dat$NFD ~ dd_dat$TFT)
#abline(mod1)
#hist(resid(mod1))
#summary(mod1)

### Dive parameters for search and forage dives ###
# Gamma distributed - based on TDR (time-depth recorder) from 
# Robben Island and Dassen Island 2008 to 2019, and 2022 to 2024. 
# N = 397 foraging trips.
m.md.f = pe_dat$DepthForage[1] # Maximum depths for forage dives
sd.md.f = pe_dat$DepthForage[2]
min.md.f = pe_dat$DepthForage[3]
max.md.f = pe_dat$DepthForage[4]
shape.md.f = ((m.md.f)^2/(sd.md.f)^2) 
rate.md.f = m.md.f/(sd.md.f)^2

m.md.s = pe_dat$DepthSearch[1] # Maximum depths for search dives
sd.md.s = pe_dat$DepthSearch[2]
min.md.s = pe_dat$DepthSearch[3]
max.md.s = pe_dat$DepthSearch[4]
shape.md.s = ((m.md.s)^2/(sd.md.s)^2) 
rate.md.s = m.md.s/(sd.md.s)^2

#357 foraging trips
m.btf = pe_dat$BotttimForage[1] # Time spent in the bottom section of the dive for forage dives
sd.btf = pe_dat$BotttimForage[2]
min.btf = pe_dat$BotttimForage[3]
max.btf = pe_dat$BotttimForage[4]
shape.btf = ((m.btf)^2/(sd.btf)^2) 
rate.btf = m.btf/(sd.btf)^2

# Gamma distributed - based on accelerometer data from 
# Robben Island 2017 to 2019, and 2022 to 2024 #### 
# n forgaging dives
m.odba = pe_dat$ODBA_bottom[1] # Mean ODBA in the bottom section of the dive for forage dives
sd.odba = pe_dat$ODBA_bottom[2]
shape.odba = ((m.odba)^2/(sd.odba)^2) #check distribution ####
rate.odba = m.odba/(sd.odba)^2

### Penguin chick Mass (in kg) ###
# From all GPS/TDR/Camera deployments - 2008 to 2019, 2022 to 2024
# N =  birds weighed
#m.cm = pe_dat$ChickMass[1]
#sd.cm = pe_dat$ChickMass[2]

### Energy to raise one penguin chick - Bouwhuis et al  ###
# Data taken from figure 
#
min.ce = pe_dat$Chick_Energy[3]
max.ce = pe_dat$Chick_Energy[4]

# Clutch size Robben
m.cs = pe_dat$ClutchSize[1]
sd.cs = pe_dat$ClutchSize[2]
min.cs = pe_dat$ClutchSize[3]
max.cs = pe_dat$ClutchSize[4]

############################
### Fish - Input values: ###
############################
# calorific content of anchovy
m.AEC = pe_dat$AnchEnergeticCont[1]
sd.AEC = pe_dat$AnchEnergeticCont[2]
min.AEC = pe_dat$AnchEnergeticCont[3]
max.AEC = pe_dat$AnchEnergeticCont[4]

# anchovy length (in mm) data (based on anchovy in penguin diet)
# to be converted to mass data in the model using a length-weight relationship
# (6*10^-6) * L^2.992 from Randall and Randall 1986, Biological Conservation
m.AL = 96   # Based on the mid point of the size range in Randall and Randall 1986
min.AL = 23  # from Randall and Randall 1986, Biological Conservation
max.AL = 169 # from Randall and Randall 1986, Biological Conservation
sd.AL <- (((max.AL-m.AL)/4)+((m.AL-min.AL)/4))/2 # # derive the variance based on the central limit theorm

# calorific content of sardine
m.SEC = pe_dat$SardEnergeticCont[1]
sd.SEC = pe_dat$SardEnergeticCont[2]
min.SEC = pe_dat$SardEnergeticCont[3]
max.SEC = pe_dat$SardEnergeticCont[4]

# sardine length (in mm) data (based on sardine in penguin diet)
# to be converted to mass data in the model using a length-weight relationship
# (3*10^-6) * L^3.161 from Randall and Randall 1986
m.SL = 132.5  # Based on the mid point of the size range in Randall and Randall 1986
min.SL = 43  # from Randall and Randall 1986
max.SL = 222 # from Randall and Randall 1986
sd.SL <- (((max.SL-m.SL)/4)+((m.SL-min.SL)/4))/2 # # derive the variance based on the central limit theorm

# Ratio of anchovy to sardine in the diet
# based on 1989 to 2009 diet sampling at Robben Island, Sherley et al. 2013
# Assumes that sardine + anchovy = 100% of the diet.
m.APD = 0.9591
sd.APD = 0.0450
a.APD = beta.parameters(m.APD,sd.APD)$alpha
b.APD = beta.parameters(m.APD,sd.APD)$beta

############################
### Time - Input values: ###
############################
d.sec = 86400 #(24*3600) # day length in seconds
two.d.min = 2880 
############################
### Pass data to JAGS:   ###
############################
jags.data = list(shape.fd=shape.fd, rate.fd=rate.fd,
                 shape.pc.i=shape.pc.i, rate.pc.i=rate.pc.i,
                 shape.pc.s=shape.pc.s, rate.pc.s=rate.pc.s,
                 shape.td24=shape.td24, rate.td24=rate.td24, 
                 shape.td48=shape.td48, rate.td48=rate.td48, 
                 p.td24 = p.td24,
                 min.td=min.td,max.td=max.td,
                 a.pes=a.pes, b.pes=b.pes,
                 a.fs=a.fs, b.fs=b.fs,
                 m.AEC=m.AEC, sd.AEC=sd.AEC,
                 min.AEC=min.AEC, max.AEC=max.AEC,
                 m.AL = m.AL, sd.AL = sd.AL,
                 max.AL = max.AL, min.AL = min.AL,
                 m.SEC=m.SEC, sd.SEC=sd.SEC,
                 min.SEC=min.SEC, max.SEC=max.SEC,
                 m.SL = m.SL, sd.SL = sd.SL,
                 max.SL = max.SL, min.SL = min.SL,
                 m.APD=m.APD,sd.APD=sd.APD, 
                 a.APD = a.APD,b.APD = b.APD,
                 a.ae = a.ae, b.ae = b.ae,
                 m.dep=m.dep,
                 a.dep = a.dep, b.dep = b.dep,
                 RMR.w = RMR.w, shape.FMR.s = shape.FMR.s, 
                 #FMR.s = m.FMR.s, # are these two right?####
                 FMR.l = m.FMR.l, shape.FMR.l = shape.FMR.l,
                 rate.FMR.l = rate.FMR.l,
                 #rate.FMR.s = rate.FMR.s, 
                 shape.V = shape.V, rate.V = rate.V,
                 m.pm = m.pm, sd.pm = sd.pm,
                 min.ce = min.ce, max.ce = max.ce,
                 m.cs = m.cs, sd.cs = sd.cs,
                 min.cs = min.cs, max.cs = max.cs,
                 a.ptad24 = a.ptad24, b.ptad24 = b.ptad24, 
                 a.ptad48 = a.ptad48, b.ptad48 = b.ptad48, 
                 #a.ptfd = a.ptfd, b.ptfd = b.ptfd, min.ptfd = min.ptfd, max.ptfd = max.ptfd,
                 a.pfd = a.pfd, b.pfd = b.pfd, min.pfd=min.pfd, max.pfd=max.pfd,m.pfd=m.pfd,
                 #m.ptrs = m.ptrs,
                 a.ptrs = a.ptrs, b.ptrs = b.ptrs,
                 #m.ptt = m.ptt, m.p.not.d = m.p.not.d,
                 shape.nad = shape.nad, rate.nad = rate.nad,
                 shape.md.f = shape.md.f, rate.md.f = rate.md.f,
                 min.md.f = min.md.f, max.md.f = max.md.f, 
                 shape.md.s = shape.md.s, rate.md.s = rate.md.s,
                 min.md.s = min.md.s, max.md.s = max.md.s, 
                 shape.btf = shape.btf, rate.btf = rate.btf,
                 min.btf = min.btf, max.btf = max.btf, 
                 shape.odba = shape.odba, rate.odba = rate.odba, 
                 d.sec=d.sec, two.d.min=two.d.min,
                 TFT = (dd_dat$TFT),NFD=dd_dat$NFD,
                 TFT.pred=seq(min((dd_dat$TFT)),max((dd_dat$TFT)),by=1),
                 I=dim(dd_dat)[1]) # close jags.data




# JAGS model:

cat("
    model { 
    
############ Priors for Penguin Time energy budget ###########    
FMR.l ~ dgamma(shape.FMR.l, rate.FMR.l) # Informative prior for the daily energy expenditure on land per kg
FD ~ dgamma(shape.fd, rate.fd) # Informative prior for the number of foraging dives per foraging trip
PES ~ dbeta(a.pes, b.pes) # Informative prior for the probability of a prey encounter being a shoal
PCS ~ dgamma(shape.pc.s, rate.pc.s) # Informative prior for number of prey captures on shoals/dive
PCI ~ dgamma(shape.pc.i, rate.pc.i) # Informative prior for number of prey captures on indivdual fish/dive
FS ~ dbeta(a.fs, b.fs) # Informative prior for foraging success probability
X ~ dunif(0,1)
TD24 ~ dgamma(shape.td24, rate.td24)T(min.td,1440) # Informative prior for trip duration - truncated gamma, truncated at the min and max observed trip durations
TD48 ~ dgamma(shape.td48, rate.td48)T(1441,max.td) # Informative prior for trip duration - truncated gamma, truncated at the min and max observed trip durations
PM ~ dnorm(m.pm,p.pm) # Informative prior for penguin mass (assummed to be normally distributed)
p.pm <- 1/pow(sd.pm,2)
PTAD24 ~ dbeta(a.ptad24, b.ptad24) # Informative prior for proportion of time at sea spent in all divesT(0.1,0.6)
PTAD48 ~ dbeta(a.ptad48, b.ptad48)# Informative prior for proportion of time at sea spent in all divesT(0.03,0.25) 
PTS ~ dbeta(a.ptrs, b.ptrs)
#PTFD ~ dbeta(a.ptfd, b.ptfd)T(min.ptfd,max.ptfd) # Informative prior for proportion of time at sea spent in forage dives - truncated
PFD ~ dbeta(a.pfd, b.pfd)T(min.pfd,max.pfd) # Informative prior for proportion of dives classed as forage dives
DEP ~ dbeta(a.dep, b.dep)
#NAD ~ dgamma(shape.nad, rate.nad) # Informative prior for the number of dives 
V ~ dgamma(shape.V, rate.V) # Informative prior for travel speeds at sea
MDF ~ dgamma(shape.md.f, rate.md.f)T(min.md.f, max.md.f) # Informative prior for maximum dive depths of forage dives - truncated gamma, truncated at the min and max observed depths (forage dives)
MDS ~ dgamma(shape.md.s, rate.md.s)T(min.md.s, max.md.s)  # Informative prior for maximum dive depths of search dives - truncated gamma, truncated at the min and max observed depths (search dives)
BTF ~ dgamma(shape.btf, rate.btf)T(min.btf, max.btf)  # Informative prior for the time spent at the bottom of forage dives - truncated gamma, truncated at the min and max observed bottom durations (forage dives)
OBA ~ dgamma(shape.odba, rate.odba)  # Informative prior for ODBA at the bottom of forage dives 
CE ~ dunif(min.ce,max.ce) # Informative prior for amount of energy to raise a single penguin chick (assummed to be uniformally distributed)
CS ~ dnorm(m.cs,p.cs)T(min.cs,max.cs) # Informative prior for clutch size (assummed to be normally distributed - truncated to min and max)
p.cs <- 1/pow(sd.cs,2)

############ Priors for Fish energy parameters ########### 
# Anchovy
AEC ~ dnorm(m.AEC,p.AEC)T(min.AEC,max.AEC)
p.AEC <- 1/pow(sd.AEC,2)
AL ~ dnorm(m.AL,p.AL)T(min.AL,max.AL)
p.AL <- 1/pow(sd.AL,2)
# Sardine
SEC ~ dnorm(m.SEC,p.SEC)T(min.SEC,max.SEC)
p.SEC <- 1/pow(sd.SEC,2)
SL ~ dnorm(m.SL,p.SL)T(min.SL,max.SL)
p.SL <- 1/pow(sd.SL,2)
# Assimilation efficency (assumed the same for sardine and anchovy)
AE ~ dbeta(a.ae, b.ae)
# Proportion of anchovy in the diet
APD ~ dbeta(a.APD, b.APD)

############ Convert fish length info to mass distribution ############
AM <- (6*10^-6) * AL^2.992
SM <- (3*10^-6) * SL^3.161
############ Model Likelihood ############

## Energy Out (in Kj)
    # Trip duration - draw from either a one or two day trip duration distribution
    TD = ifelse(X < p.td24, TD24, TD48)

    # Resting in the colony (time spent attending chicks in a 48 hour period)
    RIC = (FMR.l*PM)*((two.d.min-TD)/(two.d.min/2))
    
    
    # Total dive time
    TDT = ifelse(TD*60 > 60000, TD * 60 * PTAD48, TD * 60 * PTAD24) # total dive time 
    # Calculate proportions of non-diving behaviours
    PTAD = TDT/(TD*60)
    PTT = 1 - PTAD - PTS
    
    # Resting on the sea surface 
    ROS = ((TD*60*PTS)*(RMR.w*PM))/1000
    

    # Energy costs of travelling at sea
    # Based on estimations for power to swim underwater as a function of speed (v) 
    # taken from Luna-Jorquera & Culik (2000), derived from the congeneric Humboldt Penguin Spheniscus humboldti
    # where mass-specific power = 2.954 x v^3 - 6.354 x v^2 + 5.818 x v + RMR
    # v is based on travel speeds from GPS data (see above)
    TAS = ((TD*60 - TDT)*PTT*((2.954*V^3)-(6.354*V^2)+(5.818*V)+(RMR.w*PM)))/1000
    
    # Energy costs of foraging
    
    # Energy costs of search dives 
    # Specify a linear regression of time spent diving and the number of dives 
    for(i in 1:I){  
      NFD[i] ~ dnorm(mu[i],tau.nfd)  
      mu[i] <- alpha + beta*TFT[i]
    }
    
    # Prior for linear regression of number of forage dives as a function of time foraging 
      alpha ~ dnorm(0,0.001)
      beta ~ dnorm(0.0, 0.001)
      sigma.nfd ~ dunif(0, 100) # standard deviation
	    tau.nfd <- 1/pow(sigma.nfd,2)
    
    TF = round(TDT*PFD)
    NDF = round(alpha + beta*TF)
    
    NDA = round(NDF/PFD)
    NDS = NDA - NDF
    
    #if we want to increase PFD by 10% (NDF*1.1)
    #TF = round(TDT*PFD)
    #NDF = round(alpha + beta*TF)
    
    #NDA = round(NDF/(PFD))
    #NDS = NDA - NDF
    
    # For every dive for NDS (number of search dives) pick a value of maximum depth (search dives), plug it into the equation
    # taken from Wilson et al (2010), derived from the congeneric Magellanic Penguin
    ESD = NDS * ((2604.9* log(MDS) - 5146.8)/1000) # energy spent doing search dives

    
 
  
    # Energy costs of forage dives
    # For every dive for NFD (number of forage dives) pick a value of maximum depth (forage dives), ODBA and bottom time (BTF)
    # taken from two equations in Wilson et al (2010), derived from the congeneric Magellanic Penguin
    EFD = NDF * (((2604.9* log(MDF) - 5146.8) + ((117.7 * OBA) + 22) * BTF) /1000) # energy spent doing forage dives

    
    # Total Energy expended 
    TEE = RIC + ROS + TAS + ESD + EFD

    
    
    ## Energy In: 
  # Energy assimilated per anchovy caught (AAE)
    AAE = (AEC * AM * AE)
  # Energy assimilated per sardine caught (SAE)
    SAE = (SEC * SM * AE)
  # Energy assimilated per fish caught
    FAE = (SAE * (1-APD)) + (AAE * APD)  
    #if we want to change APD down 10% (1-(APD*0.9))
    #FAE = (SAE * (1-(APD*1.1))) + (AAE * (APD*1.1))  
    
  # Number of foraging dives that encounter prey
    #FDEP ~ dbin(m.dep, round(mean(FD))) # OLD - DELETE?
    FDEP = round(DEP * NDF)
    
  # Number anchovy caught when foraging in shoals
    shoals.A = ((FDEP) * (PES * PCS) * FS)
  
  # Number anchovy caught when foraging on indivduals
    indfish.A = ((FDEP) * ((1-PES) * PCI) * FS)
  
  # if we want to change PES up 10% (PES*1.1))
    #shoals.A = (FDEP * ((PES*1.1) * PCS) * FS)
    #indfish.A = ((FDEP) * ((1-(PES*1.1)) * PCI) * FS)
  # if we want to change the number of forage dives by 10%
    #shoals.A = ((FDEP*1.1) * ((PES) * PCS) * FS)
    #indfish.A = ((FDEP*1.1) * ((1-(PES)) * PCI) * FS)
  
  # Total Fish Caught (number)
    TFC = shoals.A + indfish.A
  
  # Total Energy in (kj)
    TEI = TFC * FAE
         

    ## Net energy without raising chicks(in Kj)
    E.Balance0 = TEI - TEE 
    
        
    ## Net energy after raising one chick (in Kj)
    E.Balance1 = TEI - TEE - CE
    
        
    ## Net energy after raising mean clutch size (in Kj)
    #E.BalanceM = TEI - TEE - (CE*CS)

    ## Net energy after mean chicks fledged per nest (in Kj)
    E.BalanceM = TEI - TEE - (CE*0.809)
    
    ## Net energy after raising two chicks (in Kj)
    E.Balance2 = TEI - TEE - (CE*2)




################################################ 
  
    } # end model
    ",file ="AP_FE_Basic.jags")


inits <- function() list(   
  PES = rbeta(n=1,shape1=jags.data$a.pes, shape2=jags.data$b.pes), 
  FS = rbeta(n=1,shape1=jags.data$a.fs, shape2=jags.data$b.fs),
  AE = rbeta(n=1,shape1=jags.data$a.ae, shape2=jags.data$b.ae),
  PCS = rgamma(n=1,jags.data$shape.pc.s, jags.data$rate.pc.s),
  PCI = rgamma(n=1,jags.data$shape.pc.i, jags.data$rate.pc.i), 
  FD = rgamma(n=1,jags.data$shape.fd, jags.data$rate.fd), 
  #TD = rgamma(n=1,jags.data$shape.td, jags.data$rate.td),
  AEC = rnormTrunc(n=1, mean = m.AEC, sd = sd.AEC, min = min.AEC, max = max.AEC),
  AL = rnormTrunc(n=1, mean = m.AL, sd = sd.AL, min = min.AL, max = max.AL),
  SEC = rnormTrunc(n=1, mean = m.SEC, sd = sd.SEC, min = min.SEC, max = max.SEC),
  SL = rnormTrunc(n=1, mean = m.SL, sd = sd.SL, min = min.SL, max = max.SL),
  alpha = rnorm(1,0), beta = rnorm(1,0)
) 


<<<<<<< HEAD
parameters <- c("E.BalanceM")#,"E.Balance1", "E.Balance2",
                #"PFD", "APD","PES",
                #"PM", "TD24", "TD48", "V", "FS", "PCS", "PCI", "PTAD24", 
                #"PTAD48", "NDA", "MDF", "MDS", "BTF", "OBA", "CE")
=======
parameters <- c("E.Balance0","E.Balance1", "E.Balance2",
                "PFD", "APD","PES",
                "PM", "TD24", "TD48", "V", "FS", "PCS", "PCI", "PTAD24", 
                "PTAD48", "NDA", "MDF", "MDS", "BTF", "OBA", "DEP", "PTS")
>>>>>>> bc455d6b77b2ef2de11e9826dd2c391488d2111a


# MCMC settings
ni <- 750000
nt <- 1
nb <- 50000
nc <- 3

# Call JAGS from R
mod <- jags(data=jags.data, inits=inits, parallel=T, parameters=parameters, model="AP_FE_Basic.jags", n.chains = nc, n.thin = nt, n.iter = ni, n.burnin = nb, DIC = F)
saveRDS(mod, file = paste0("E:/Chapter 5 - Energetics/model_outputs/Base.RDS"))
print(mod, 5)
(length(mod$sims.list$E.Balance0[mod$sims.list$E.Balance0>0])/length(mod$sims.list$E.Balance0))*100
(length(mod$sims.list$E.Balance1[mod$sims.list$E.Balance1>0])/length(mod$sims.list$E.Balance1))*100
(length(mod$sims.list$E.Balance2[mod$sims.list$E.Balance2>0])/length(mod$sims.list$E.Balance2))*100

MCMCvis::MCMCplot(object=mod, params = c("E.Balance0","E.Balance1","E.Balance2"),HPD=TRUE,horiz=T, labels = c("No chicks","One chick","Two chicks"))
plot(density(mod$sims.list$FDEP))
plot(density(mod$sims.list$FDEP2))

hist(dd_dat$NFD)

base0 <- data.frame(value = mod$sims.list$E.Balance0, Parameter = "NoChicks")
base1 <- data.frame(value = mod$sims.list$E.Balance1,  Parameter = "OneChick")
base2 <- data.frame(value = mod$sims.list$E.Balance2,  Parameter = "TwoChicks")

df <- rbind(base0, base1, base2)
dfsum <- df %>%
  group_by(Parameter) %>%
  summarise(Median = median(value),
            Mean = mean(value),
            Min2.5 = quantile(value, probs = 0.025),
            Max97.5 = quantile(value, probs = 0.975),
            Q25 = quantile(value, probs = 0.25),
            Q75 = quantile(value, probs = 0.75))
saveRDS(dfsum, file = paste0("~/PhD/Energetics model/basemodelOutput.RDS"))
ggplot() +
  geom_point(data = dfsum, aes(x = Mean, y = Parameter), size = 4) +
  geom_segment(data = dfsum, aes(x = Q25, xend = Q75, y = Parameter, yend = Parameter), size = 2)+
  geom_segment(data = dfsum, aes(x = Min2.5, xend = Max97.5, y = Parameter, yend = Parameter), size = 1) +
  geom_vline(xintercept = 0, col = "grey", linetype = "dashed") +
  theme_classic()


basefull <- data.frame(mod$sims.list)
dfsum <- basefull %>% 
  gather %>% 
  group_by(key) %>%
  summarize(mean_val = mean(value), 
            q2.5 = quantile(value, probs = .025),
            q97.5 = quantile(value, probs = .975),
            q25 = quantile(value, probs = .25),
            q75 = quantile(value, probs = .75))
df <- dfsum %>%
  filter(key == "APD")
ggplot() +
  geom_point(data = df, aes(x = mean_val, y = 1), size = 4) +
  geom_segment(data = df, aes(x = q25, xend = q75, y = 1, yend = 1), size = 2)+
  geom_segment(data = df, aes(x = q2.5, xend = q97.5, y = 1, yend = 1), size = 1) +
 # geom_vline(xintercept = 0, col = "grey", linetype = "dashed") +
  theme_classic() 


# Simple calculation based on values in Passuni et al. 2021 (https://doi.org/10.2989/1814232X.2021.1987984), which are derived from
# Steinfurth & Underhill 2011 (https://www.rfalliance.org.za/wp-content/uploads/2022/12/Steinfurth-Underhill-2011-Project-Report-Energy-requirements-of-African-penguins.pdf)
# Energy cost for a 48 hrs period:
# Where energy expenditure on land (from DLW) was 361.6 kj/day/kg
# and energy expenditure at sea was 1491.2 kj/day/kg
a = (1491.2*2.742*(m.td*60)/d.sec) # energy while at sea
b = (361.6*2.742)*(1+(1-((m.td*60)/d.sec))) # energy while on land
a+b
# 3645.5 kJ

# Simple calculation based on values in Wilson et al. 2018 (https://doi.org/10.1016/j.cub.2018.10.034)
# Energy cost for a 48 hrs period:
# where RMR on land = 14.5 W, RMR at sea = 11.3 W per kg and cost of foraging - 44 W
c = (11.3*2.742)*((m.td*60)/1000)*0.32 # energy while resting at sea (0.32 is prop. time at surface in our GPS data)
d = (44)*((m.td*60)/1000)*(1-0.32) # energy while foraging at sea
e = ((14.5 * ((2*d.sec)-(m.td*60)))/1000) # energy while on land
c+d+e
# 3680.5 kJ      

# Simple calculation based on values in Nagy et al. 1984 (https://www.jstor.org/stable/1939143)
# Energy cost for a 48 hrs period:
# where RMR on land = 14.4 W, FMR at sea = 33.8 W
((33.8*(m.td*60))/1000) + ((14.4 * ((2*d.sec)-(m.td*60)))/1000)
# 3388.0 kJ


mod$sims.list$TD[1:10]
mod$sims.list$TDT[1:10]
hist(mod$sims.list$MDF)



# Plotting data and prior vs posterior distributions ####
# load data # 
Metadata <- read.csv("~/PhD/South Africa/Metadata_GOLD.csv")
tripstats <- read.csv("E:/Chapter 5 - Energetics/Tripstats.csv") %>%
  filter(duration_min < (48*60)) %>%
  mutate(TD24 = ifelse(duration_min < (24*60), duration_min, NA),
         TD48 = ifelse(duration_min > (24*60), duration_min, NA))

travel_speed <- readRDS("E:/Chapter 5 - Energetics/processed_data/TDRGPS_merged.RDS")  %>%
  filter(tripcomplete == TRUE) %>%
  #filter(DiveID == 0) %>%
  arrange(deployID) %>% #arrange
  mutate(section = rle(DiveID)$lengths %>% {rep(seq(length(.)), .)}) %>%  #number trips based on changes in TripOrColony
  mutate(section = as.numeric(section)) %>%  
  filter(section == 1) %>%
  group_by(deployID) %>%
  summarise(travel_speed = mean(speed_msec))

preycaptures <- read.csv(paste0("E:/Chapter 5 - Energetics/processed_data/camera_all_labelled.csv"), header = T) %>%
  filter(Behavior == "capture attempt") %>%
  group_by(deployID, Modifier..1) %>%
  summarise(outcome = n()) %>%
  ungroup(.) %>%
  group_by(deployID) %>%
  summarise(success = outcome[1]/(outcome[1] + outcome[3])) %>%
  filter(!is.na(success))

diveno <- read.csv(paste0("E:/Chapter 5 - Energetics/processed_data/camera_all_labelled.csv"), header = T) %>%
  filter(Behavior == "surface" | Behavior == "underwater") %>%
  group_by(Observation.id) %>%
  mutate(dive_no = rle(Behavior)$lengths %>% {rep(seq(length(.)), .)}) %>%
  select(Observation.id, Total.duration, Behavior, deployID, dive_no, Start..s.) %>%
  mutate(dive_no = as.numeric(dive_no),  #convert trip_num to numeric
         dive_no = case_when( 
           Behavior == "surface" ~ 0, #(does not count as a dive)
           Behavior == "underwater" ~ dive_no ),
         dive_no = na_if(dive_no, 0),  #change all the zeros to NA's (to help avoid problems with plotting later)
         dive_no = dense_rank(dive_no)) %>%
  filter(Behavior == "underwater") %>%
  select(Observation.id, Start..s., dive_no)

dives <- read.csv(paste0("E:/Chapter 5 - Energetics/processed_data/camera_all_labelled.csv"), header = T) %>%
  select(Observation.id, Total.duration, deployID, Behavior, Modifier..1, Start..s., Stop..s., Duration..s.) %>%
  left_join(., diveno, relationship = "many-to-many") %>%
  filter(Behavior == "underwater" | Behavior == "capture attempt" | Behavior == "prey-encounter") %>%
  group_by(Observation.id) %>%
  fill(dive_no) 

#for a given dive which contains prey capture attempt on a school - label all prey captures as on a school unless otherwise specified
# for prey captures with no prior prey encounter - label as individual fish
prey_captures <- dives %>%
  filter(Behavior != "underwater") %>%
  mutate(prey = case_when(
    Modifier..1 == "fish_shoal" ~ "shoal",
    Modifier..1 == "fish_individual" ~ "individual",
    Behavior == "prey-encounter" & Modifier..1 == "unknown" ~ "individual",
    Modifier..1 == "squid" ~ "individual",
    Modifier..1 == NA ~ NA)) %>%
  group_by(Observation.id, dive_no) %>%
  fill(prey) %>%
  mutate(prey = ifelse(is.na(prey) == TRUE, "individual", prey)) %>%
  filter(Behavior == "capture attempt")

pcpd_shoal <- prey_captures %>%
  filter(prey == "shoal") %>%
  group_by(Observation.id, dive_no, deployID) %>%
  summarise(no_preycap = length(prey)) 


pcpd_ind <- prey_captures %>%
  filter(prey == "individual") %>%
  group_by(Observation.id, dive_no, deployID) %>%
  summarise(no_preycap = length(prey))

prey_captures_shoal <- dives %>%
  filter(Behavior != "underwater") %>%
  mutate(prey = case_when(
    Modifier..1 == "fish_shoal" ~ "shoal",
    Modifier..1 == "fish_individual" ~ "individual",
    Behavior == "prey-encounter" & Modifier..1 == "unknown" ~ "individual",
    Modifier..1 == "squid" ~ "individual",
    Modifier..1 == NA ~ NA)) %>%
  group_by(Observation.id, dive_no, deployID) %>%
  fill(prey) %>%
  mutate(prey = ifelse(is.na(prey) == TRUE, "individual", prey),
         sameprey = length(unique(prey)),
         prey1 = ifelse(sameprey == 2, "shoal", prey)) %>%
  filter(Behavior == "capture attempt") %>%
  ungroup(.) %>%
  group_by(deployID, dive_no) %>%
  summarise(preypd = first(prey1)) %>% 
  ungroup(.) %>%
  group_by(deployID) %>%
  summarise(p_shoal = length(preypd[preypd=="shoal"])/length(preypd))

numdives <- read.csv(paste0("E:/Chapter 5 - Energetics/Divestats.csv")) %>%
  filter(deployID != "03_2019R" & deployID != "04_2010D") %>%
  mutate(Shape = ifelse(botttim < 4, "V", "U")) %>%
  group_by(deployID) %>%
  summarise(numdives = max(diveID),
            foragedives = length(Shape[Shape=="U"]),
            prop_forage = foragedives/numdives) 

finalaxytdr <- read.csv(paste0("E:/Chapter 5 - Energetics/odba_bottom_ALL.csv"))


foragedives <- read.csv(paste0("E:/Chapter 5 - Energetics/Divestats.csv")) %>%
  filter(deployID != "03_2019R") %>%
  mutate(Shape = ifelse(botttim < 4, "V", "U")) %>%
  filter(Shape == "U") %>%
  group_by(deployID) %>%
  summarise(divedur = mean(divetim),
            depth = mean(maxdep),
            botttim = mean(botttim),
            num_dives = length(deployID)) 

searchdives <- read.csv(paste0("E:/Chapter 5 - Energetics/Divestats.csv")) %>%
  mutate(Shape = ifelse(botttim < 4, "V", "U")) %>%
  filter(Shape == "V") %>%
  group_by(deployID) %>%
  summarise(divedur = mean(divetim),
            depth = mean(maxdep)) 
trip.stats <- read.csv(paste0("E:/Chapter 5 - Energetics/Tripstats.csv")) %>%
  dplyr::select(deployID, duration_min) %>%
  filter(deployID != "11_2022R") %>%
  filter(duration_min < (48*60)) %>%
  mutate(T1or2 = ifelse(duration_min < 24*60, "OneDay", "TwoDay"))

alldives <- read.csv(paste0("E:/Chapter 5 - Energetics/Divestats.csv")) %>%
  filter(deployID != "11_2022R" & deployID != "03_2019R") %>%
  mutate(Shape = ifelse(botttim < 4, "V", "U")) %>%
  #filter(Shape == "U") %>%
  group_by(deployID) %>%
  summarise(totaldivetime = sum(divetim)/60) %>%
  left_join(., trip.stats) %>%
  filter(!is.na(duration_min)) %>%
  mutate(prop_diving = totaldivetime/duration_min)


chickenergy <- read.csv("E:/Chapter 5 - Energetics/chick_energy_Bouwhuis_etal.csv")

dep <- read.csv("~/PhD/Github PhD chapters/AP_Energetics/Data/dives_encouter_prey.csv")


# PLOTS ####
# penguin mass
figa<- ggplot() +
  geom_histogram(data = Metadata, aes(Weight, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dnorm, 
    args = list(mean = m.pm, sd = sd.pm), 
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PM),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic()  

ggsave(figa, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PenguinMass.png"), width = 3, height = 2)

# trip duration - 1 day

figb<- ggplot() +
  geom_histogram(data = tripstats, aes(TD24, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.td24, rate = rate.td24), 
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$TD24),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic()  

ggsave(figb, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/TripDur24.png"), width = 3, height = 2)

# trip duration - 2 day
figc<- ggplot() +
  geom_histogram(data = tripstats, aes(TD48, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.td48, rate = rate.td48),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$TD48),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figc, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/TripDur48.png"), width = 3, height = 2)

# travel speed 
figd<- ggplot() +
  geom_histogram(data = travel_speed, aes(travel_speed, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.V, rate = rate.V),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$V),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figd, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/TravelSpeed.png"), width = 3, height = 2)

# Foraging success 
fige<- ggplot() +
  geom_histogram(data = preycaptures, aes(success, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dbeta, 
    args = list(a.fs, b.fs), 
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$FS),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(fige, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/ForagingSuccess.png"), width = 3, height = 2)

# Prey capture per dive when foraging on a shoal
figf<- ggplot() +
  geom_histogram(data = pcpd_shoal, aes(no_preycap, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.pc.s, rate = rate.pc.s),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PCS),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figf, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PreyCaptureShoal.png"), width = 3, height = 2)


# Prey capture per dive when foraging on a individual prey
figg<- ggplot() +
  geom_histogram(data = pcpd_ind, aes(no_preycap, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.pc.i, rate = rate.pc.i),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PCI),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figg, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PreyCaptureIndividual.png"), width = 3, height = 2)


# Probability of encountering a shoal 
figh<- ggplot() +
  geom_histogram(data = prey_captures_shoal, aes(p_shoal, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dbeta, 
    args = list(a.pes, b.pes), 
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PES),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figh, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/ProbEncouterShoal.png"), width = 3, height = 2)



# proportion of time diving (all - one day)
PTAD24 <- alldives %>% filter(T1or2 == "OneDay")
figi<- ggplot() +
  geom_histogram(data = PTAD24, aes(prop_diving, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dbeta, 
    args = list(a.ptad24, b.ptad24),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PTAD24),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figi, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PropTimeAllDives24.png"), width = 3, height = 2)


# proportion of time diving (all - two day)
PTAD48 <- alldives %>% filter(T1or2 == "TwoDay")
figj<- ggplot() +
  geom_histogram(data = PTAD48, aes(prop_diving, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dbeta, 
    args = list(a.ptad48, b.ptad48), 
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PTAD48),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figj, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PropTimeAllDives48.png"), width = 3, height = 2)

# number of dives (all)
figk<- ggplot() +
  geom_histogram(data = numdives, aes(numdives, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.nad, rate = rate.nad),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$NDA),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figk, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/NumberAllDives.png"), width = 3, height = 2)

# maximum depth of forage dives
figl<- ggplot() +
  geom_histogram(data = foragedives, aes(depth, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.md.f, rate = rate.md.f),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$MDF),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figl, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/MaxDepthForage.png"), width = 3, height = 2)

# maximum depth of search dives
figm<- ggplot() +
  geom_histogram(data = searchdives, aes(depth, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.md.s, rate = rate.md.s),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$MDS),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figm, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/MaxDepthSearch.png"), width = 3, height = 2)

# bottom time of forage dives
fign<- ggplot() +
  geom_histogram(data = foragedives, aes(botttim, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.btf, rate = rate.btf),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$BTF),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(fign, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/BottomTimeForage.png"), width = 3, height = 2)


# ODBA
figo<- ggplot() +
  geom_histogram(data = finalaxytdr, aes(mean, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dgamma, 
    args = list(shape = shape.odba, rate = rate.odba),
    lwd = 1, 
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$OBA),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figo, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/ODBA.png"), width = 3, height = 2)

# Proportion of forage dives
figp<- ggplot() +
  geom_histogram(data = numdives, aes(prop_forage, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dbeta, 
    args = list(a.pfd, b.pfd),
    lwd = 1,
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$PFD),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figp, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PropDivesForage.png"), width = 3, height = 2)

# Proportion of forage dives encountering prey
figq<- ggplot() +
  geom_histogram(data = dep, aes(pdep, y = after_stat(density)), fill = "lightgrey") +
  stat_function(
    fun = dbeta, 
    args = list(a.dep, b.dep),
    lwd = 1,
    col = '#8B0A50') +
  geom_density(aes(x = mod$sims.list$DEP),
               lwd = 1, linetype = "dashed",
               col = 'pink') +
  theme_classic() 

ggsave(figq, file = ("~/PhD/Thesis/Chapter 4 energy expenditure/Figures/PropDivesEncounterPrey.png"), width = 3, height = 2)


#END ####