# Simulation Script
rm(list=ls())

library(sparseVARboot)
library(parallel)

#### Sourcing scripts ####
source("/home/DGP.R") # R-script that collects relevant DGPs
source("/home/Simulation.R")
source("/home/Common_Parameters.R")
############################# override common parameters #######################
# Sample sizes - smaller values of T than the other simulations
n <- c(25, 50, 75, 100)
N <- c(20, 40, 100, 200)
# Methods - only comparing VAR-TF and VAR-GP
boot <- c(#"VAR-L1-unpen-own-BIC",
          "VAR-L1-unpen-own-TF-11",
          #"MBB", "BWB", "DWB",
          #"VAR-GP-unpen-own-BIC",
          "VAR-GP-unpen-own-TF-11")
################################################################################

set.seed(2003202052)

# DGPs
type <- 1
# Mean
mus <- seq(from = -0.25, to = 0.25, length.out = 51)
# Proportion
prop <- 0.5

for(m in 1:length(mus)){
  pars <- expand.grid(mean = mus[m], prop = prop, n = n, N = N, DGP = type)
  out <- simulations(pars = pars, boot = boot, mu0 = mu0, sim = sim, B = B, level = level, p = 0, l = 0,
                     abs_val = abs_val, standardize = standardize, 
                     parallel_sims = parallel_sims, n_cores = n_cores)
  reject <- out$reject
  tuning <- out$tuning
  timing <- out$timing

  save(reject, tuning, timing, file = paste0("/home/output/dgp1_power_curve_mu", m, ".RData"))
}