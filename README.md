# Installation requirements  
See `requirements.txt` which contains all the libraries and their version for the python code. Concerning the C and Cuda you only need GSL and a nvcc compiler. Below a summary.
- nvcc compiler
- healpy (python library)
- GSL (c library)
- SBI (python library)
- xlrd (python library)
- matlplotlib (python library)
- odfpy (python library)
- mocpy

# User guide

This code generates a synthetic population of normal pulsars, considering radio, gamma-ray emission and thermal X-ray emission from two antipodal hot spots. If you download this repository, you are comparing the simulation to the detection made by Parkes, FAST and Fermi/LAT. 

This branch is designed to work specifically on Kairos (HPC Occitanie), with GPU. You will need to go to the drive to get the temperature map of the sky obtained by Remazeilles 2014 at 408 MHz, the fits containing the sky coverage of Chandra and XMM-Newtonn, a file containing anisotropy factor depending on the geometry (J.Pétri work's), the 3PC data, the files to compare the simulation to and reference files for a synthetic population from which we can search the parameters with SBI: https://drive.google.com/drive/folders/1g5Z820uUpipQSCmaCKylrhwtkVzcgv_w?usp=sharing

## Compilation 

Use sbatch run_HPC.slurm to compile, execute the code and generate the plots ! (the plots will go in the folder $WORK/data_cano_pop)

Use sbatch run_HPC_sbi.slurm to execute the code that will run SBI for the population, you need to choose beforehand in run_sbi_func.py if you want to run a bunch of simulations and store the data or if you want to verify the inference. 

## Description of the code

`macro.h` -> Contains the declaration of most variables and lists.

`initialize.cu` -> Declare also some variables + allows to finalize the declaration of the tables. The parameters can be changed here. 

`main.cu` -> Spatial evolution, made with GPU is here, allows to choose the order of use of each function. Free the memory at the end.

`cn.h`, `dmdtau.cu`, `dora.cu`, `fermibubble.cu`, `frb_d.cu`, `galcen.cu`, `gum.cu`, `lmc.cu`, `localbubble.cu`, `ne_crd.cu`, `nps.cu`, `smc.cu`, `spiral.cu`, `spiral.txt`, `thick.cu`, `thin.cu`, `ymw16`, `ymw16a`, `ymw16.cu`, `ymw16_ne`, `ymw16_ne.cu`, `ymw16par.cu` and `ymw16par.txt` -> files related to ISM dispersion of the width of the radio pulse profile. Adapted to GPU from Yao et al. (2017)

`galac_pot.cu` -> Contains function for initial speed.

`3PC_Catalog_20230803.xls` and `3PC_SensitivityMap_20230629.fits` -> Contains the 3PC catalog and Fermi/LAT sensitivity map

`birth_pulsars.cu` -> Contains the initial distribution for P, B and the age.

`evolution.cu` -> Contains the functions to evolve Omega, Omega_dot and B. 

`detection.cu` -> Handles the detection in radio + gamma. Most important functions are there.

`facteur_omega.dat` -> File obtained from J.Pétri allowing to obtain the anisotropy factor from simulation (cf J.Pétri (2024)). 

`get_temp.py` -> Python file allowing to compute the temperature of the sky at a position in the sky. 

`plots.py` -> Makes the plots. Look here if you want to know which file is needed to obtain plots.

`sensitivity_3PC.py` -> Compute sensitivity in gamma thanks to the fits map. 

`fast_fermi_pmps.txt` -> Contains the data to compare with normal pulsars detected by FAST, Fermi and Parkes. 

`get_X_coverage.py` -> Contains the code to compute the sky coverage from Chandra and XMM-Newton.

`x_ray_analysis.py` -> Contains the code to make the plots for the X-ray analysis.

`X_ray_data_wu_et_al.ods` -> Contains the data of X ray pulsars. 

`run_sbi_func.py` -> File which allow the user to choose if you run many simulations to store the results, or if you check the inference against a reference population or the observations. 

`sbi_tools_CNN.py` -> Contains all the code related to the use of SBI and the CNNs.
