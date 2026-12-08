#!/usr/bin/bash
#SBATCH --gpus-per-node=1
#SBATCH --nodes=1
#SBATCH --partition=thinkstation
#SBATCH --nodelist=worker12
#SBATCH --output="barrido_simulaciones_cuadrado.out"

srun matlab -nosplash -nodesktop -nodisplay -r "BA_COMPUTE_DeMuSC_Cuadrado_Barrido;  exit"
