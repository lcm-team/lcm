#!/bin/bash
#SBATCH --job-name=deep-botany_lcm
#SBATCH --partition=cpu-genoa
#SBATCH --nodes=14
#SBATCH --exclusive
#SBATCH --ntasks-per-node=144
#SBATCH --ntasks-per-socket=72
#SBATCH --time=00:01:00
#SBATCH --account=bekwurth

exp="lcm_genoa-14n"
expdir="/scratch/usr/bekwurth/modeldata/dales/deep-botany"

nml="namoptions-14n.001"
nmldir="/home/bekwurth/run_settings/dales/namelists"

casedatadir="/home/bekwurth/code/dales-dales/cases/deep-botany"
casedataglob="*.inp.001*"
raddataglob="rrtmg_*.nc"

dalesbuilddir="/home/bekwurth/code/dales-dales/build/flexible-3d-output"
slurmlogsdir="/home/bekwurth/slurmlogs/dales/deep-botany"


set -euo pipefail

module purge
module load NHRZIBenv
module load sw.genoa.el9
module load slurm
module load gcc
module load openmpi/gcc
module load netcdf-parallel/ompi/gcc

mkdir -p $slurmlogsdir
rm -rf $expdir/$exp
mkdir -p  $expdir/$exp
cd $expdir/$exp

cp $nmldir/$nml .
cp $casedatadir/$casedataglob .
cp $casedatadir/$raddataglob .
cp $dalesbuilddir/bin/dales .

blocksize=$(stat -c %o dales)

cat > romio_hints.txt << EOF
romio_cb_write enable
cb_buffer_size ${blocksize}
striping_unit ${blocksize}
EOF

export OMPI_MCA_io=romio341						# ROMIO is an implementation of MPI-IO, tell OpenMPI to use it on LISE
export ROMIO_HINTS="$(pwd)/romio_hints.txt" 	# These optimization hints written above contain the diagnosed GPFS blocksize

srun --cpu-bind=cores --distribution=block:block --output=$slurmlogsdir/slurm-%j.out --error=$slurmlogsdir/slurm-%j.err ./dales $nml
