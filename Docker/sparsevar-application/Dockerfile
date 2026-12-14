# get a version of R
FROM rocker/r-ver:4.6.2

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
    cmake \
    && rm -rf /var/lib/apt/lists/*

# create file structure
RUN mkdir /home/output
COPY Packages /home/Packages

RUN Rscript /home/Packages/package_installer.R \
    && Rscript -e "stopifnot(requireNamespace('sparseVARboot', quietly = TRUE))"

# scripts
COPY empirical_application_PWT.R /home/empirical_application_PWT.R
COPY StepM.R /home/StepM.R
COPY pwt110.xlsx /home/pwt110.xlsx

ENTRYPOINT ["sh", "-c", "Rscript /home/empirical_application_PWT.R"]