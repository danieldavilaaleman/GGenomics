#!/bin/bash
#SBATCH --nodes=1 
#SBATCH --ntasks=1 
#SBATCH --cpus-per-task=20
#SBATCH --mem=180gb
#SBATCH --time=24:0:0

######## SETTING ENVIRONMENT ##########
WORKDIR=`pwd`
SCRATCH=/scratch/$SLURM_JOBID

cd $SCRATCH 
####### THE PIPELINE ############
for sample in $WORKDIR/results/plass/*.plass.out.faa
do
name=$(basename -s .plass.out.faa $sample)
if [[ -f "$WORKDIR/results/eggnog/${name}.emapper.annotations" ]]; then
echo "Sample $name already analyzed"
continue
fi
echo "Removing proteins < 100 aa in $name"
### Filter aa lower than 100 aa - Recommendation from PLASS pipeline
seqtk seq -L 100 $WORKDIR/results/plass/${name}.plass.out.faa > ${name}.plass.out.100aa.faa

echo "Removing * in ${name}"
### Remove * in the protein sequences for format issues with proteinortho and DIAMOND
sed 's/*//g' ${name}.plass.out.100aa.faa > ${name}.plass.out.100aa.clean.faa

### Move clean file to $WORKDIR/results/plass_clean
echo "Moving clean proteins file ${name} to plass_clean"
mv ${name}.plass.out.100aa.clean.faa $WORKDIR/results/plass_clean

echo "Running eggnog-mapper to sample ${name}"
### Running eggnog-mapper
emapper.py -i $WORKDIR/results/plass_clean/${name}.plass.out.100aa.clean.faa \
-o ${name} --itype proteins --data_dir $WORKDIR/eggnog-db --output_dir $SCRATCH --cpu 0 --dmnd_sensmode mid-sensitive \
--dmnd_block_size 8 --dmnd_index_chunks 1 --temp_dir $SCRATCH --scratch_dir $SCRATCH
done

