#!/bin/bash
#SBATCH --nodes=1 
#SBATCH --ntasks=1 
#SBATCH --cpus-per-task=24
#SBATCH --mem=120gb
#SBATCH --time=5-0:0:0

######## SETTING ENVIRONMENT ##########
WORKDIR=`pwd`
SCRATCH=/scratch/$SLURM_JOBID

cd $SCRATCH 

####### THE PIPELINE ############
for sample in $WORKDIR/results/fastp/DKF_client20261022_rd2_CH_MG01*
do
name=$(basename -s _clean_R1.fastq.gz $sample)
if [[ -f "$WORKDIR/results/plass/${name}.plass.out.faa" ]]; then
echo "Sample $name already analyzed"
continue
fi
echo "Running assembly in sample $name"
plass assemble $WORKDIR/results/fastp/${name}_clean_R1.fastq.gz \
$WORKDIR/results/fastp/${name}_clean_R2.fastq.gz ${name}.plass.out.faa tmp --threads 24 \
--split-memory-limit 100G
done
