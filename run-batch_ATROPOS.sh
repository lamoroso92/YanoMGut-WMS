#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for fq in $(ls ${in}/*_R1.fastq.gz) ; do

        bn=$(basename ${fq} _R1.fastq.gz)

        echo "[ATROPOS] ${bn}"

        atropos \
                -a AGATCGGAAGAG \
                -A AGATCGGAAGAG \
                --minimum-length=50 \
                --pair-filter=any \
                --match-read-wildcards \
                --threads $SLURM_CPUS_PER_TASK \
                -o ${out}/${bn}_tmp_R1.fastq.gz \
                -p ${out}/${bn}_tmp_R2.fastq.gz \
                -pe1 ${in}/${bn}_R1.fastq.gz \
                -pe2 ${in}/${bn}_R2.fastq.gz #> /dev/null 2> /dev/null

        atropos \
                -a CTGTCTCTTATA \
                -A CTGTCTCTTATA \
                --minimum-length=50 \
                --pair-filter=any \
                --match-read-wildcards \
                --threads $SLURM_CPUS_PER_TASK \
                -o ${out}/${bn}_noadapt_R1.fastq.gz \
                -p ${out}/${bn}_noadapt_R2.fastq.gz \
                -pe1 ${out}/${bn}_tmp_R1.fastq.gz \
                -pe2 ${out}/${bn}_tmp_R2.fastq.gz #> /dev/null 2> /dev/null

rm -rf ${out}/${bn}_tmp_R1.fastq.gz
rm -rf ${out}/${bn}_tmp_R2.fastq.gz

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
