#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

ref=$1
in=$2
out=$3

# Indexing

for asm in  `ls ${ref}/*.fasta`; do

	bn_ref=`basename ${asm} .fasta`
	echo ${bn_asm}

	bwa index ${ref}/${bn_ref}.fasta
	samtools faidx ${ref}/${bn_ref}.fasta

	mkdir -p ${out}/${bn_ref}

	# Alignment

	for f in `ls ${in}/*_no-host_R1.fastq.gz`; do

        	bn=`basename ${f} _no-host_R1.fastq.gz`
	        echo ${bn}
	        bwa mem -M -t $SLURM_CPUS_PER_TASK ${ref}/${bn_ref}.fasta ${in}/${bn}_no-host_R1.fastq.gz ${in}/${bn}_no-host_R2.fastq.gz > ${out}/${bn_ref}/${bn}.sam
	        samtools view -bS ${out}/${bn_ref}/${bn}.sam > ${out}/${bn_ref}/${bn}.bam
	        samtools sort -@ $SLURM_CPUS_PER_TASK ${out}/${bn_ref}/${bn}.bam > ${out}/${bn_ref}/${bn}.sorted.bam
	        samtools index -@ $SLURM_CPUS_PER_TASK ${out}/${bn_ref}/${bn}.sorted.bam

	done

	# Stats

	for f in `ls ${out}/${bn_ref}/*.sorted.bam`; do
	
	        bn=`basename ${f} .sorted.bam`
	        echo ${bn}
	        picard CollectMultipleMetrics INPUT= ${out}/${bn_ref}/${bn}.sorted.bam OUTPUT= ${out}/${bn_ref}/${bn}.sorted.stat

	done

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
