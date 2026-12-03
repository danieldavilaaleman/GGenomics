# GGenomics
Code for the GGeonomics analysis

## Renaming files
```
for file in *; do name=$(basename -s .fastq.gz $file | sed 's/prefix//'); echo $name; mv $file ${name}.fastq.gz; done
```
