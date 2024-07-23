#!/bin/bash
#SBATCH --account=rpp-kshook 
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --job-name=classic_make_dra
#SBATCH --mail-user=christian.seiler@queensu.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END

# module loads
module load openmpi/4.0.3
module load netcdf-fortran-mpi/4.5.2
module load hdf5-mpi/1.10.6

# make the executable run 
make mode=ppp debug=on
