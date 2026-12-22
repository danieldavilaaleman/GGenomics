#!/bin/bash
#SBATCH --nodes=1 
#SBATCH --ntasks=1 
#SBATCH --cpus-per-task=12
#SBATCH --mem=50gb
#SBATCH --time=1-0:0:0

######## SETTING ENVIRONMENT ##########
WORKDIR=`pwd`
SCRATCH=/scratch/$SLURM_JOBID

cd $SCRATCH 

####### THE PIPELINE ############
for sample in $WORKDIR/results/fastp/*_clean_R1.fastq.gz
do
name=$(basename -s _clean_R1.fastq.gz $sample)
echo "Running OXYMETAG in $name"
### EXTRACT ###
#echo "Running EXTRACT in sample $name"
#oxymetag extract -R1 $WORKDIR/results/fastp/${name}_clean_R1.fastq.gz \
#-R2 $WORKDIR/results/fastp/${name}_clean_R2.fastq.gz \
#-o ${name}.BactReads -t 12 --kraken-db /work/ebg_lab/referenceDatabases/kraken2_standard_16G_20261022
### PROFILE ###
echo "Running PROFILE in sample $name"
oxymetag profile -i /scratch/52093287/${name}.BactReads -o ${name}.diamond_output -m diamond -t 8
echo "Running prodiction of aerobe levels in sample $name"
oxymetag predict -i ${name}.diamond_output -o ${name}.per_aerobe_predictions.tsv -m modern
done


