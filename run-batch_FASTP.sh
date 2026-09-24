#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for fq in $(ls ${in}/*_R1.fastq.gz) ; do

        bn=$(basename ${fq} _noadapt_R1.fastq.gz)

        echo "[FASTP] ${bn}"

        fastp \
                -i ${in}/${bn}_noadapt_R1.fastq.gz \
                -I ${in}/${bn}_noadapt_R2.fastq.gz \
                -o ${out}/${bn}_clean_R1.fastq.gz \
                -O ${out}/${bn}_clean_R2.fastq.gz \
                --low_complexity_filter \
                --complexity_threshold 30 \
                --trim_poly_g \
                --trim_front1 10 \
		--trim_front2 10 \
                --cut_tail \
                --cut_tail_window_size 3 \
                --cut_tail_mean_quality 25 \
                --length_required 90 \
                --average_qual 25 \
                --thread $SLURM_CPUS_PER_TASK \
                --html /dev/null \
                --json /dev/null #> /dev/null 2> /dev/null

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
