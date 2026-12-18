# sparseVARrepro
This repository contains everything necessary to reproduce the simulations and empirical application of the paper "Sparse High-Dimensional Vector Autoregressive Bootstrap" by Robert Adamek, Stephan Smeekes, and Ines Wilms. 
If you only want to re-produce the simulations and/or application plots, we provide Docker images and instructions how to run them. This method is reproducible regardless of future updates to R or its packages. For transparency, and to make the code usable for other purposes, we also provide the source code used to build the Docker images. 

# How to run the code via Docker
*Warning: the simulations can take a significant amount of time to run, and requires at least 16GB of RAM. We ran them on an AMD Ryzen Threadripper PRO 3955WX processor with 128 GB RAM for approximately 18 hours in total, see the runtimes listed in the table below for a more detailed breakdown.*

1. Download the two Docker images for the empirical application and the simulations, respectively:
    - sparsevar-application.tar (~582MB): [https://drive.google.com/file/d/1WFluiLDVPIuz-FjEdP4o8ko0PF0QYXzw/view?usp=sharing](https://drive.google.com/file/d/1WFluiLDVPIuz-FjEdP4o8ko0PF0QYXzw/view?usp=sharing)
    - sparsevar-simulations.tar (~567MB): [https://drive.google.com/file/d/1W-k6WnvlB1FNsQRvEKYiSWhFqhsn7P-x/view?usp=sharing](https://drive.google.com/file/d/1W-k6WnvlB1FNsQRvEKYiSWhFqhsn7P-x/view?usp=sharing)
2. Download and install Docker Desktop from [https://www.docker.com/products/docker-desktop/](https://www.docker.com/products/docker-desktop/).
    - Docker Desktop has a user-friendly interface which can also be used to do the following steps, but here we provide precise commands you can use in your computer's Terminal/PowerShell.
3. Start your Terminal/Powershell and navigate to the folder where you saved "sparsevar-application.tar" and "sparsevar-simulations.tar".
    - On Windows, you can open PowerShell by opening the start menu (pressing the Windows key) and typing `powershell`. On Mac, use Command+Space to search for `terminal`.
    - Your starting working directory (on Windows) is probably "C:\Users\yourname". You can tell where you are by looking left of the ">" sign next to your flashing input line (it's "%" in the Mac Terminal).
    - If you're ever lost, the command `pwd` (print working directory) will also tell you where you are.
    - To navigate to a specific folder, use `cd path\to\folder` to set that as your working directory. For example, if the file is in your default Windows downloads folder, you can get there directly with `cd C:\Users\yourname\Downloads`.
    - If you want to quickly return to your home folder, type `cd ~`. "~" is shorthand for "C:\Users\yourname".
    - Instead of giving the full address of the folder (the absolute path) you can also give the relative path: If you're currently in "C:\Users\yourname", you can just type `cd Downloads`, because "Downloads" is a folder in your working directory.
    - To see the contents of the current folder you're in, `ls` will list all the files and folders, along with some metadata. If you're in the right place, "sparsevar-application.tar" and "sparsevar-simulations.tar" should be on the list.
4. Load the Docker images with `docker load -i .\sparsevar-application.tar` and `docker load -i .\sparsevar-simulations.tar`. This could take a few minutes.
    - The "." is shorthand for your current working directory, the same way that "~" is shorthand for your home directory. 
5. Check that the images loaded correctly: `docker images` should list all the Docker images you have access to. "sparsevar-application" and "sparsevar-simulations" should be on the list.
6. Create a container that runs the image: `docker run -v .:/home/output sparsevar-application`
    - The default command to create a container is `docker run image-name`; but the optional argument "-v .:/home/output" will put the simulation outputs/results into your current working directory. Without this optional argument, the will not produce any output!
    - This container could take a few minutes to run. If everything went correctly, it should produce the files "country_list_table.tex" and "pval_gdp.pdf".
      + "country_list_table.tex" is the table of countries included in our empirical application, and their three-letter country codes.
      + "pval_gdp.pdf" is the plot of the results of our empirical application.
7. Create a container that runs the image: `docker run -v .:/home/output sparsevar-simulations`
    - This method runs the entire simulation. It should produce a total of 61 RData files, and 11 PDF files:
      + The RData files are the raw simulation outputs, which can be manually inspected with the `load()` function in R. They track test rejections, the number of lags chosen, and the runtimes of each DGP, method, and combination of N and T. 
      + The PDF files contain include all the plots related to our simulation: "dgp1_size_power.pdf" - "dgp4_size_power.pdf" are the main results in our Simulations section, "power_curve.pdf" are the power curves comparing the methods VAR-TF and GPI-TF in the supplementary material, "Krampe_blocks.pdf" gives a visual representation of DGP3 in the supplementary material, and "dgp1_runtime.pdf" - "dgp4_runtime.pdf", "power_curve_runtimes.pdf" give an overview of the relative runtimes of VAR-TF and GPI-TF in all simulations performed.  
    - If you want to run the simulation in smaller chunks, you can also add another optional argument, e.g.: `docker run -e SCRIPT_NAME=dgp1_size.R -v .:/home/output sparsevar-simulations`. This runs only the "dgp1_size.R" script. 
    - There are 11 different scripts, listed below. The scripts beginning with "dgp" can be run in any order, but "plot_simulations.R" should be run last. For the plotting script to work, the 61 RData files should be in your working directory.     

| Script name    | Approx. runtime |
| -------- | ------- |
| dgp1_size.R                 | 1h25m |
| dgp1_power_mu00175_prop05.R | 1h25m |
| dgp1_power_mu00175_prop09.R | 1h25m |
| dgp1_power_mu0035_prop05.R  | 1h25m |
| dgp1_power_curve.R          | 4h    |
| dgp2_size.R                 | 1h25m |
| dgp2_power_mu05_prop05.R    | 1h25m |
| dgp3_size.R                 | 1h25m |
| dgp3_power_mu0013_prop05.R  | 1h25m |
| dgp4_size.R                 | 1h25m |
| dgp4_power_mu025_prop05.R   | 1h25m |
| plot_simulations.R          | 1m    |

# Contents
- The simulation and empirical application code uses functions from the bespoke package "sparseVARboot". The code used to create this package is in the folder <ins>sparseVARboot</ins>.

- If you wish to run the code yourself in R (without using the Docker images), you will need several packages. We provide their tarballs in the <ins>Packages</ins> folder, in case future updates to these packages break our code. 
    + The folder contains a script "package_installer.R" which gives two methods of installing them automatically and in the correct order (this can also be done manually). 
    + The folder includes the tarball of our package "sparseVARboot" (v0.6.0), which implements the main functions relating to our proposed method.
    + Depending on your operating system and installed software, you may need additional compilers/development tools to install these packages (such as Rtools on Windows or XCode and CMake on MacOS). 

- To see how the Docker images were created, see the <ins>Docker</ins> folder. It contains all the scripts necessary to run the simulation and application code yourself if you wish. 
    + You may need to correctly set your working directory, or edit the file paths in the scripts for the scripts to run correctly. 
    + For further guidance on running the simulations manually, see the file "Dockerfile". It is a plain text document of commands which execute the simulation insider the Docker container.
    + The sparsevar-application folder includes a copy of data obtained from [https://www.rug.nl/ggdc/productivity/pwt/](https://www.rug.nl/ggdc/productivity/pwt/), licensed under a [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/). For more information about this dataset, see: Feenstra, Robert C., Robert Inklaar and Marcel P. Timmer (2015), "The Next Generation of the Penn World Table" American Economic Review, 105(10), 3150-3182, available for download at [www.ggdc.net/pwt](https://www.rug.nl/ggdc/productivity/pwt/related-research).

- The <ins>Results</ins> folder contains all files produced by our code, which include all figures and tables in our paper. These should be identical to those produced by running the code via Docker (except the runtime plots, which depend on your hardware), but may differ slightly if you run the R code manually - we do not have seed control between different operating systems. 


