# Simulation Script
rm(list=ls())

library(sparseVARboot)
library(parallel)

#### Sourcing scripts ####
source("/home/DGP.R") # R-script that collects relevant DGPs
source("/home/Simulation.R")
source("/home/Common_Parameters.R")

set.seed(200320259)

# DGPs
type <- 3
# Mean
mu <- 0.013
# Proportion
prop <- 0.5
# Methods
boot <- c(boot, "VAR-oracle")

pars <- expand.grid(mean = mu, prop = prop, n = n, N = N, DGP = type)
out <- simulations(pars = pars, boot = boot, mu0 = mu0, sim = sim, B = B, level = level, p = 0, l = 0,
                   abs_val = abs_val, standardize = standardize, 
                   parallel_sims = parallel_sims, n_cores = n_cores)
reject <- out$reject
tuning <- out$tuning
timing <- out$timing

save(reject, tuning, timing, file = "/home/output/dgp3_power_mu0013_prop05.RData")