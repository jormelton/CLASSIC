#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --comment="tmpfs_size=90%"
#SBATCH --time=01:00:00
set -ex
export https_proxy=http://webproxy.science.gc.ca:8888
export http_proxy=http://webproxy.science.gc.ca:8888
export no_proxy=localhost,science.gc.ca
export APPTAINER_TMPDIR=/tmp/singularity/tmp
export APPTAINER_CACHEDIR=/tmp/singularity/cache
unset SINGULARITY_BINDPATH
unset APPTAINER_BINDPATH

srun mkdir -p "${APPTAINER_TMPDIR}"
srun mkdir -p "${APPTAINER_CACHEDIR}"
srun make
