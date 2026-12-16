#!/bin/bash
#SBATCH --partition=compute
#SBATCH --job-name=wkb_linear_tracer
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --hint=nomultithread
#SBATCH --mem=24G
#SBATCH --time=0-00:10:00
#SBATCH --mail-type=ALL
#SBATCH --account=bb1097

set -x

# Set Intel MPI configuration on compute partition.
export I_MPI_PMI=pmi
export I_MPI_PMI_LIBRARY=/usr/lib64/libpmi.so

# Run the model on compute partition.
srun --distribution=block:cyclic julia --project=examples -e 'using PinCFlow; 
wkb_linear_tracer(;
x_size = 150,
z_size = 150,
)' &> wkb_linear_tracer.log

exit 0
