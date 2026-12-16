#!/bin/bash
#SBATCH --partition=compute
#SBATCH --job-name=linear_tracer
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --hint=nomultithread
#SBATCH --mem=24G
#SBATCH --time=0-02:00:00
#SBATCH --mail-type=ALL
#SBATCH --account=bb1097

set -x

# Set Intel MPI configuration on compute partition.
export I_MPI_PMI=pmi
export I_MPI_PMI_LIBRARY=/usr/lib64/libpmi.so

# Run the model on compute partition.
srun --distribution=block:cyclic julia --project=examples -e 'using PinCFlow; 
linear_tracer(;
npx = 8,
npy = 4,
z_size = 480,
)' &> linear_tracer.log

exit 0
