#!/bin/bash
#SBATCH --job-name=hNaFsbm
#SBATCH --partition=D9654
#SBATCH --nodes=1           # Specify the number of Node(s)
#SBATCH --ntasks=10        # Specify the number of MPI Rank(s)
#SBATCH --cpus-per-task=1   # Specify the number of CPU Core(s) of each MPI Rank
#SBATCH --qos=rush-cpu      # Depending on your needs [Priority: rush-cpu > huge-cpu]

# Below are executing commands
module load intel/tbb intel/compiler-rt intel/compiler intel/mpi intel/mkl
mpirun -np $SLURM_NTASKS ./../../hNaF/build/hNaF.out task.sin spin_boson_ohmic.ssys equilibrium_wigner.snic hweic.seic naf.sdyn tcfs.stcf >log_PC.log 2>log_PC.err