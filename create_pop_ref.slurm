#!/usr/bin/bash
#SBATCH --job-name=Normal_pulsars_loop  # Nom du job        (-J JobName)
#SBATCH --ntasks=1             # Nombre de tâches  (-n 2)
#SBATCH --cpus-per-task=1      # Nombre de cœurs CPU par tâche, threads
#SBATCH --time=00:30:00        # Limite de temps h:m:s    (-t 01:00:00) 
#SBATCH --partition=shared-gpu  # Nom de la partition CPU  (-p shared-gpu)
#SBATCH --gres=gpu:1           # Demander 1 GPU

module purge
module load nvidia nvhpc-nompi/26.1
module load gsl/2.8-gcc14
#module load openmpi/nvidia_gpu/4.1.6-nvhpc26.1
module load miniforge/26.1.0
conda activate $WORK/conda/envs/popsynth_hpc
YMWDIR=/work/p19056/p19056strn/ymw

start_time=$(date +%s)
nvcc -O3 -rdc=true -fmad=false -Xcompiler -fno-fast-math --diag-suppress=177,550,2464 --ptxas-options=-v main.cu initialize.cu birth_pulsars.cu detection.cu galac_pot.cu evolution.cu $YMWDIR/ymw16.a -o YoungPop -lm -lgsl -lgslcblas -lc -lcudadevrt

echo "Creation of the reference population created"
for i in {1..100}; do
    srun gbind ./YoungPop
done
echo "Reference population created"
end_time=$(date +%s)
elapsed_time=$(( end_time - start_time ))
hours=$(( elapsed_time / 3600 ))
minutes=$(( (elapsed_time % 3600) / 60 ))
seconds=$(( elapsed_time % 60 ))
echo "Elapsed time : $(printf "%02d" $hours):$(printf "%02d" $minutes):$(printf "%02d" $seconds)"
