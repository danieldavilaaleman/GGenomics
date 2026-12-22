#!/bin/bash
#SBATCH --nodes=1 
#SBATCH --ntasks=1 
#SBATCH --cpus-per-task=12
#SBATCH --mem=12gb
#SBATCH --time=12:0:0

######## SETTING ENVIRONMENT ##########
WORKDIR=`pwd`
SCRATCH=/scratch/$SLURM_JOBID

cd $SCRATCH 

####### THE PIPELINE ############
proteinortho $WORKDIR/results/plass_clean/*.faa -identity=50 -conn=0.3 -project=Results_HADEG

