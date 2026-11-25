#!/usr/bin/bash
#SBATCH --job-name=compile_yao  # Nom du job        (-J JobName)
#SBATCH --ntasks=1             # Nombre de tâches  (-n 2)
#SBATCH --cpus-per-task=1      # Nombre de cœurs CPU par tâche, threads
#SBATCH --time=00:05:00        # Limite de temps h:m:s    (-t 01:00:00) 
#SBATCH --partition=shared-gpu  # Nom de la partition CPU  (-p shared-gpu)
#SBATCH --gres=gpu:1           # Demander 1 GPU

module purge
module load nvidia nvhpc-nompi/26.1
module load gsl/2.8-gcc14

YMWDIR=/work/p19056/p19056strn/ymw
CANOPULSARS=/users/p19056/p19056strn/Canonical-pulsars

rm *.o rm *.a rm $YMWDIR/*.o rm $YMDIR/*.a
nvcc -rdc=true -g -diag-suppress 2464,177,550 -odir $YMWDIR -c dmdtau.cu dora.cu fermibubble.cu frb_d.cu galcen.cu gum.cu lmc.cu localbubble.cu ne_crd.cu nps.cu smc.cu spiral.cu thick.cu thin.cu ymw16par.cu
ar -rvs $YMWDIR/ymw16.a $YMWDIR/*.o   
nvcc -rdc=true -g -diag-suppress 2464,177,550 ymw16.cu $YMWDIR/ymw16.a  -o $YMWDIR/ymw16 -lm
nvcc -rdc=true -g -diag-suppress 2464,177,550 ymw16_ne.cu $YMWDIR/ymw16.a  -o $YMWDIR/ymw16_ne -lm
rm $YMWDIR/*.o
