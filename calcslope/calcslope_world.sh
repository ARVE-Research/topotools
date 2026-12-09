#!/usr/bin/env bash
#SBATCH --cpus-per-task=32
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
module load netCDF-Fortran
./calcslope MERIT-Hydro.namelist -180/180/-90/90 MERIT-Hydro_slope.nc
