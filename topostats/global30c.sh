#!/usr/bin/env bash

#SBATCH --cpus-per-task=32
#SBATCH --time=0-12:00
#SBATCH --mem-per-cpu=2G

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

module purge
module load netCDF-Fortran

./topostats MERIT-Hydro.namelist -180/180/-90/90 30 MERIT-Hydro_30c.nc
