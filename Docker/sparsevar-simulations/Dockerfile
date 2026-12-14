# get a version of R
FROM rocker/r-ver:4.6.2

# install something called cmake, which is needed for the package RcppParallel
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       cmake \
       g++ \
       make \
    && rm -rf /var/lib/apt/lists/*
	
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    && rm -rf /var/lib/apt/lists/*
	
# create file structure
RUN mkdir /home/output

# install packages
COPY Packages /home/Packages
RUN Rscript /home/Packages/package_installer.R

# auxiliary simulation scripts
COPY DGP.R /home/DGP.R
COPY Simulation.R /home/Simulation.R
COPY Common_Parameters.R /home/Common_Parameters.R

# main simulation scripts
COPY all.R /home/all.R
# DGP1
COPY dgp1_size.R /home/dgp1_size.R
COPY dgp1_power_mu0035_prop05.R /home/dgp1_power_mu0035_prop05.R
COPY dgp1_power_mu00175_prop05.R /home/dgp1_power_mu00175_prop05.R
COPY dgp1_power_mu00175_prop09.R /home/dgp1_power_mu00175_prop09.R
COPY dgp1_power_curve.R /home/dgp1_power_curve.R
# DGP2
COPY dgp2_size.R /home/dgp2_size.R
COPY dgp2_power_mu05_prop05.R /home/dgp2_power_mu05_prop05.R
# DGP3 
COPY dgp3_size.R /home/dgp3_size.R
COPY dgp3_power_mu0013_prop05.R /home/dgp3_power_mu0013_prop05.R
# DGP4
COPY dgp4_size.R /home/dgp4_size.R
COPY dgp4_power_mu025_prop05.R /home/dgp4_power_mu025_prop05.R
# plotting 
COPY plot_simulations.R /home/plot_simulations.R

ENV SCRIPT_NAME=all.R

# this prevents Docker's automatic parallelization
ENV OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 \
    MKL_NUM_THREADS=1

ENTRYPOINT ["sh", "-c", "Rscript /home/${SCRIPT_NAME}"]

