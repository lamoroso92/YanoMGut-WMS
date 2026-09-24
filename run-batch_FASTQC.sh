#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for fq in $(ls ${in}/*_R1.fastq.gz) ; do

        bn=$(basename ${fq} _R1.fastq.gz)

        echo "[FastQC] ${bn}"

        fastqc \
                ${in}/${bn}_R1.fastq.gz \
                ${in}/${bn}_R2.fastq.gz \
                --outdir ${out} \
                --nogroup > /dev/null 2> /dev/null

done

cd ${out}

multiqc ./ -n $(basename $in)

rm *.zip

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
