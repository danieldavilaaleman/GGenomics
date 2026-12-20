# GGenomics
Code for the GGeonomics analysis

## Renaming files ###
```
for file in *
do
name=$(basename -s .fastq.gz $file | sed 's/prefix//')
echo $name; mv $file ${name}.fastq.gz
done
```

## Running fastp, multiQC, and singleM for each of the samples ###
```
#!/bin/bash
#SBATCH --nodes=1 
#SBATCH --ntasks=1 
#SBATCH --cpus-per-task=12
#SBATCH --mem=12gb
#SBATCH --time=12:0:0

######## SETTING ENVIRONMENT ##########
module load bioconda

apptainer build singleM.sif docker://wwood/singlem:0.21.4

WORKDIR=`pwd`
SCRATCH=/scratch/$SLURM_JOBID

cd $SCRATCH 

####### THE PIPELINE ############

### FASTP ######
for file in $WORKDIR/samples/*R1_*
do
name=$(basename -s _R1_001.fastq.gz $file)
echo "Running fastp in sample $name"
fastp -i $WORKDIR/samples/${name}_R1_001.fastq.gz -I $WORKDIR/samples/${name}_R2_001.fastq.gz \
-o ${name}_clean_R1.fastq.gz -O ${name}_clean_R2.fastq.gz -V -t 8

### FASTQC #####
echo "Running fastQC in sample $name"
fastqc -t 8 ${name}_clean_R1.fastq.gz ${name}_clean_R2.fastq.gz

### SINGLEM ######
if [[ -f "$WORKDIR/results/singleM/${name}.output.profile.tsv" ]]; then
echo "File $WORKDIR/results/singleM/${name}.output.profile.tsv already analyzed"
continue
fi
echo "Running singleM for sample $name"
apptainer run $WORKDIR/singleM.sif pipe -1 $WORKDIR/results/fastp/${name}_clean_R1.fastq.gz \
-2 $WORKDIR/results/fastp/${name}_clean_R2.fastq.gz --otu-table ${name}.otu_table.tsv --threads 12 \
-p ${name}.output.profile.tsv
done

### MULTIQC ######
echo "Running MultiQC in all the samples"
module unload bioconda
module load python/3.12

multiqc .

### SINGLEM SUMMARISE ####
apptainer run --no-home   --bind /home/franciscodaniel.davi/GGenomics/   /home/franciscodaniel.davi/GGenomics/singleM.sif   summarise   --input-taxonomic-profiles results/singleM/*.profile.tsv   --output-species-by-site-relative-abundance results/singleM/merged.profile.out.tsv   --output-species-by-site-level genus
```

## Get the combined OTU table from singleM ###
```
apptainer run --no-home --bind /home/franciscodaniel.davi/GGenomics/   /home/franciscodaniel.davi/GGenomics/singleM.sif   summarise --input-otu-tables results/singleM/*.otu_table.tsv --output-otu-table results/singleM/combined_otu_table.csv
```

## For annotation - I used eggnog-mapper