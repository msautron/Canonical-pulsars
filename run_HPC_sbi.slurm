#!/usr/bin/bash
#SBATCH --job-name=sbi_Normal_pulsars  # Nom du job        (-J JobName)
#SBATCH --ntasks=1             # Nombre de tâches  (-n 2)
#SBATCH --cpus-per-task=1      # Nombre de cœurs CPU par tâche, threads
#SBATCH --time=80:00:00        # Limite de temps h:m:s    (-t 01:00:00) 
#SBATCH --partition=shared-cpu  # Nom de la partition CPU  (-p shared-gpu)

module purge
module load miniforge/26.1.0
module load gcc/12.3
conda activate $WORK/conda/envs/sbienv
YMWDIR=/work/p19056/p19056strn/ymw
DATADIR=/work/p19056/p19056strn/data_cano_pop

start_time=$(date +%s)
#python test_imports.py
python run_sbi_func.py
end_time=$(date +%s)
elapsed_time=$(( end_time - start_time ))
hours=$(( elapsed_time / 3600 ))
minutes=$(( (elapsed_time % 3600) / 60 ))
seconds=$(( elapsed_time % 60 ))
echo "Elapsed time : $(printf "%02d" $hours):$(printf "%02d" $minutes):$(printf "%02d" $seconds)"
