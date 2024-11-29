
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
#PTFD ~ dbeta(a.ptfd, b.ptfd)T(min.ptfd,max.ptfd) # Informative prior for proportion of time at sea spent in forage dives - truncated
PFD ~ dbeta(a.pfd, b.pfd)T(min.pfd,max.pfd) # Informative prior for proportion of dives classed as forage dives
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
    
    TDT = ifelse(TD*60 > 60000, TD * 60 * PTAD48, TD * 60 * PTAD24) # total dive time 
    
    # Resting on the sea surface 
    ROS = ((TD*60 - TDT)*(m.ptrs/m.p.not.d)*(RMR.w*PM))/1000
    

    # Energy costs of travelling at sea
    # Based on estimations for power to swim underwater as a function of speed (v) 
    # taken from Luna-Jorquera & Culik (2000), derived from the congeneric Humboldt Penguin Spheniscus humboldti
    # where mass-specific power = 2.954 x v^3 - 6.354 x v^2 + 5.818 x v + RMR
    # v is based on travel speeds from GPS data (see above)
    TAS = ((TD*60 - TDT)*(m.ptt/m.p.not.d)*((2.954*V^3)-(6.354*V^2)+(5.818*V)+(RMR.w*PM)))/1000
    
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
    NDF = round((alpha + beta*TF)*1.06)
    
    NDA = round(NDF/PFD)
    NDS = NDA - NDF
    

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
    FAE = (SAE * (1-(APD*0.9))) + (AAE * (APD*0.9))  
    
  # Number of foraging dives that encounter prey
    #FDEP ~ dbin(m.dep, round(mean(FD))) # OLD - DELETE?
    FDEP = round(m.dep * NDF)
    
  # Number anchovy caught when foraging in shoals
    shoals.A = ((FDEP) * ((PES*1.05) * PCS) * FS)
  
  # Number anchovy caught when foraging on indivduals
    indfish.A = ((FDEP) * ((1-(PES*1.05)) * PCI) * FS)
  

  
  # Total Fish Caught (number)
    TFC = shoals.A + indfish.A
  
  # Total Energy in (kj)
    TEI = TFC * FAE
         

    ## Net energy without raising chicks(in Kj)
    E.Balance0 = TEI - TEE 
    
        
    ## Net energy after raising one chick (in Kj)
    E.Balance1 = TEI - TEE - CE
    
        
    ## Net energy after raising mean clutch size (in Kj)
    E.BalanceM = TEI - TEE - (CE*CS)

    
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


parameters <- c("E.Balance0","E.Balance1", "E.BalanceM", "E.Balance2", 
                "NDF", "APD","PES",
                "FS", "PCS", "PCI", 
                "BTF", "OBA")



# MCMC settings
ni <- 250000
nt <- 1
nb <- 50000
nc <- 3

# Call JAGS from R
mod <- jags(data=jags.data, inits=inits, parallel=T, parameters=parameters, model="AP_FE_Basic.jags", n.chains = nc, n.thin = nt, n.iter = ni, n.burnin = nb, DIC = F)

print(mod, 5)
(length(mod$sims.list$E.Balance0[mod$sims.list$E.Balance0>0])/length(mod$sims.list$E.Balance0))*100
(length(mod$sims.list$E.Balance1[mod$sims.list$E.Balance1>0])/length(mod$sims.list$E.Balance1))*100
(length(mod$sims.list$E.Balance2[mod$sims.list$E.Balance2>0])/length(mod$sims.list$E.Balance2))*100




all0 <- data.frame(value = mod$sims.list$E.Balance0, Parameter = "NoChicks")
all1 <- data.frame(value = mod$sims.list$E.Balance1,  Parameter = "OneChick")
all2 <- data.frame(value = mod$sims.list$E.Balance2,  Parameter = "TwoChicks")

df <- rbind(all0, all1, all2)
dfsum <- df %>%
  group_by(Parameter) %>%
  summarise(Median = median(value),
            Mean = mean(value),
            Min2.5 = quantile(value, probs = 0.025),
            Max97.5 = quantile(value, probs = 0.975),
            Q25 = quantile(value, probs = 0.25),
            Q75 = quantile(value, probs = 0.75))
saveRDS(dfsum, file = paste0("~/PhD/Energetics model/allmodelOutput.RDS"))
