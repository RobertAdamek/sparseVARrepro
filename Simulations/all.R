# install package
setwd(this.path::here())
install.packages("../sparseVARboot_0.5.0.tar.gz", repos = NULL, type = "source")
library(sparseVARboot)

# But for us, if we want to change things, the following way is easier
# Note, this does not work for parallel computing. Then we really need to install the package.
# setwd(this.path::here())
# setwd("../sparseVARboot")
# devtools::load_all()
# setwd(this.path::here())

# DGP1
source("dgp1_size.R")
source("dgp1_power_mu00175_prop05.R")
source("dgp1_power_mu0035_prop05.R")
source("dgp1_power_mu00175_prop09.R")
source("dgp1_power_curve.R")

# DGP2
source("dgp2_size.R")
source("dgp2_power_mu05_prop05.R")

# DGP3
source("dgp3_size.R")
source("dgp3_power_mu0013_prop05.R")

# DGP4
source("dgp4_size.R")
source("dgp4_power_mu025_prop05.R")
