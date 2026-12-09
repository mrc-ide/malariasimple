## Mosquito-only version of malariasimple_deterministic.R
## Retains only the elements needed to compute the total adult mosquito population (mv):
## larval dynamics, adult mosquito births/deaths and the ITN effects on mosquito mortality.
## Human, immunity and parasite (infection) components have been removed.
##
## Adult mosquitoes are held in a single compartment rather than Sv/Pv/Iv. In the full model
## infection only moves mosquitoes between Sv, Pv and Iv, so their sum (mv) follows the same
## dynamics: d(mv)/dt = betaa - mu*mv.

## DECLARE TIME STEPS
n_days <- parameter()

dim(days) <- n_days + 1
days <- parameter()

dim(daily_rain_input) <- n_days + 1
daily_rain_input <- parameter()
rain_input <- interpolate(days, daily_rain_input, "linear")

##------------------------------------------------------------------------------
#####################
## MOSQUITO STATES ##
#####################
##------------------------------------------------------------------------------

# See supplementary materials S1 from http://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1000324#s6

# Mv_adult - All adult mosquitoes (Sv + Pv + Iv in the full model)

# initial state values:
init_Sv <- parameter()
init_Pv <- parameter()
init_Iv <- parameter()
initial(Mv_adult) <- (init_Sv + init_Pv + init_Iv) * mv0

# Number of mosquitoes born (depends on PL, number of larvae), or is constant outside of seasonality
betaa <- 0.5*PL/dPL

update(Mv_adult) <- if(Mv_adult + dt*(-mu*Mv_adult + betaa) < 0) 0 else Mv_adult + dt*(-mu*Mv_adult + betaa)

# Total mosquito population
# As in the full model, mv starts at 0 and lags Mv_adult by one time step
initial(mv) <- 0
update(mv) <- Mv_adult

##------------------------------------------------------------------------------
###################
## LARVAL STATES ##
###################
##------------------------------------------------------------------------------

# Model by White et al.
# (https://parasitesandvectors.biomedcentral.com/articles/10.1186/1756-3305-4-153)

# EL - early larval instar stage
# LL - late larval instar stage
# PL - pupal stage

# mean carrying capacity from initial mosquito density:
dLL <- parameter()
dPL <- parameter()
dEL <- parameter()
muLL <- parameter()
muEL <- parameter()
muPL <- parameter()
gammaL <- parameter()

# fitted entomological parameters:
mv0 <- parameter()
mum <- parameter()
foraging_time <- parameter()
gonotrophic_cycle <- parameter()
betaL <- parameter()

# Entomological variables:
mum_use <- mum
p10 <- exp(-mum_use * foraging_time)  # probability of surviving one feeding cycle
p2 <- exp(-mum_use * gonotrophic_cycle)  # probability of surviving one resting cycle
eov <- betaL/mu*(exp(mu/fv)-1)
beta_larval <- eov*mu*exp(-mu/fv)/(1-exp(-mu/fv)) # Number of eggs laid per day
b_lambda <- (gammaL*muLL/muEL-dEL/dLL+(gammaL-1)*muLL*dEL)
lambda <- -0.5*b_lambda + sqrt(0.25*b_lambda^2 + gammaL*beta_larval*muLL*dEL/(2*muEL*mum_use*dLL*(1+dPL*muPL)))
K0 <- 2*mv0*dLL*mum_use*(1+dPL*muPL)*gammaL*(lambda+1)/(lambda/(muLL*dEL)-1/(muLL*dLL)-1)

# Seasonal carrying capacity KL = base carrying capacity K0 * effect for time of year theta:
KL <- K0 * rain_input
fv <- 1/( foraging_time/(1-zbar) + gonotrophic_cycle ) # mosquito feeding rate (zbar from intervention param.)
mu <- -fv*log(p1*p2) # mosquito death rate

# finding equilibrium and initial values for EL, LL & PL
init_PL <- parameter()
initial(PL) <- init_PL
init_LL <- parameter()
initial(LL) <- init_LL
init_EL <- parameter()
initial(EL) <- init_EL

# (beta_larval (egg rate) * total mosquito) - den. dep. egg mortality - egg hatching
update(EL) <- if(EL + dt*(beta_larval*mv-muEL*(1+(EL+LL)/KL)*EL - EL/dEL) < 0) 0 else (EL + dt*(beta_larval*mv-muEL*(1+(EL+LL)/KL)*EL - EL/dEL))
# egg hatching - den. dep. mortality - maturing larvae
update(LL) <- if(LL + dt*(EL/dEL - muLL*(1+gammaL*(EL + LL)/KL)*LL - LL/dLL) < 0) 0 else (LL + dt*(EL/dEL - muLL*(1+gammaL*(EL + LL)/KL)*LL - LL/dLL))
# pupae - mortality - fully developed pupae
update(PL) <- if(PL + dt*(LL/dLL - muPL*PL - PL/dPL) < 0) 0 else (PL + dt*(LL/dLL - muPL*PL - PL/dPL))


##------------------------------------------------------------------------------
########################
## INTERVENTION MODEL ##
########################
##------------------------------------------------------------------------------

################## SMC #######################
# SMC does not act on mosquitoes; max_smc_cov is only needed to split the population
# into intervention categories (cov), which weights the ITN effect
max_smc_cov <- parameter()

################## ITN #######################
# See supplementary materials S2 from http://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1000324#s6
max_itn_cov <- parameter()


Q0 <- parameter()
phi_bednets <- parameter()

# General intervention model terminology:
# r - probability of trying to repeat feed after hitting ITN
# d - probability of dying after hitting ITN
# s - probability of successful feed after hitting ITN

dim(r_itn_daily) <- n_days + 1 #Bednet insecticide decay
dim(s_itn_daily) <- n_days + 1 #Proportion of individuals in the ITN compartment who currently have ITNs.= daily_ITN / max(daily_ITN)
r_itn_daily <- parameter()
s_itn_daily <- parameter()

r_itn <- interpolate(days, r_itn_daily, "linear")
s_itn <- interpolate(days, s_itn_daily, "linear")
################## GENERAL INTERVENTION PARAMETERS #######################
num_int <- parameter()

# cov is a vector of coverages for each intervention category:
dim(cov_) <- 4
cov_[1] <- (1-max_itn_cov)*(1-max_smc_cov)  # {No intervention}
cov_[2] <- max_itn_cov*(1-max_smc_cov) # 	   {ITN only}
cov_[3] <- (1-max_itn_cov)*max_smc_cov	#      {SMC only}
cov_[4] <- max_itn_cov*max_smc_cov #	   {Both itn and SMC}
cov[] <- cov_[i]
dim(cov) <- num_int

# probability that mosquito bites and survives for each intervention category
dim(w_) <- 4
w_[1] <- 1
w_[2] <- 1 - phi_bednets + phi_bednets*s_itn
w_[3] <- 1
w_[4] <- 1 - phi_bednets + phi_bednets*s_itn
w[] <- w_[i]
dim(w) <- num_int

# probability that mosquito is repelled during a single attempt for each int. cat.
dim(z_) <- 4
z_[1] <- 0
z_[2] <- phi_bednets*r_itn
z_[3] <- 0
z_[4] <- phi_bednets*r_itn
z[] <- z_[i]
dim(z) <- num_int

# Calculating Z (zbar) and W (wbar) - see Supplementary materials 2 for details
dim(zhi) <- num_int
dim(whi) <- num_int
zhi[1:num_int] <- cov[i]*z[i]
whi[1:num_int] <- cov[i]*w[i]
zh <- sum(zhi)
wh <- sum(whi)
# Z (zbar) - average probability of mosquito trying again during single feeding attempt
zbar <- Q0*zh
# W (wbar) - average probability of mosquito successfully feeding during single attempt
wbar <- 1 - Q0 + Q0*wh

# p1 is the updated p10 given that interventions are now in place:
p1 <- wbar*p10/(1-zbar*p10)

##------------- FOR INTERACTION WITH MONTY. ALLOWS FITTING TO MOSQUITO DENSITY DATA --------------
phi <- parameter(1)
sigma_mv <- parameter(0.5)
sigma0 <- parameter(0.05) #Floor so that sd doesn't collapse when mu --> zero.
mv_obs <- data()
mv_obs ~ Normal(mv * phi, sqrt(sigma_mv^2 * (mv * phi) + sigma0^2))
