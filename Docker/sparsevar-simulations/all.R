# But for us, if we want to change things, the following way is easier
# Note, this does not work for parallel computing. Then we really need to install the package.
# setwd(this.path::here())
# setwd("../sparseVARboot")
# devtools::load_all()
# setwd(this.path::here())

# DGP1
source("/home/dgp1_size.R")
source("/home/dgp1_power_mu00175_prop05.R")
source("/home/dgp1_power_mu0035_prop05.R")
source("/home/dgp1_power_mu00175_prop09.R")
source("/home/dgp1_power_curve.R")

# DGP2
source("/home/dgp2_size.R")
source("/home/dgp2_power_mu05_prop05.R")

# DGP3
source("/home/dgp3_size.R")
source("/home/dgp3_power_mu0013_prop05.R")

# DGP4
source("/home/dgp4_size.R")
source("/home/dgp4_power_mu025_prop05.R")

# plots
source("/home/plot_simulations.R")