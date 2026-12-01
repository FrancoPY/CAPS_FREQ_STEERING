#!/usr/bin/bash
#SBATCH --gpus-per-node=1
#SBATCH --nodes=1
#SBATCH --partition=thinkstation
#SBATCH --nodelist=worker12
#SBATCH --output="generateDensityMap_2Inc_w8.out"

srun matlab -nosplash -nodesktop -nodisplay -r "simulateInc9_2Inc_CAPS_steering_freq;  exit"
