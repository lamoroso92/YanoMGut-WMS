#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for fq in $(ls ${in}/*_R1.fastq.gz) ; do

        bn=$(basename ${fq} _clean_R1.fastq.gz)

        echo "[BOWTIE2 against GRCh38] ${bn}"

	bowtie2 \
		-x /home/lucas.amoroso/db/GRCh38_noalt_as/GRCh38_noalt_as \
		--threads $SLURM_CPUS_PER_TASK \
		-1 ${in}/${bn}_clean_R1.fastq.gz \
		-2 ${in}/${bn}_clean_R2.fastq.gz \
		--very-sensitive-local \
		--reorder \
		--un-conc-gz ${out}/${bn}_no-host > ${out}/${bn}.sam

	mv ${out}/${bn}_no-host.1 ${out}/${bn}_no-host_R1.fastq.gz
	mv ${out}/${bn}_no-host.2 ${out}/${bn}_no-host_R2.fastq.gz

	samtools view -bS ${out}/${bn}.sam > ${out}/${bn}.bam
	
	rm ${out}/${bn}.sam

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
