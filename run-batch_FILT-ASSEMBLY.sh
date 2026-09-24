#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for asm in $(ls ${in}/*.fna) ; do

    bn=$(basename ${asm} .fna)

    seqkit seq -m 500 ${in}/${bn}.fna | seqkit sort -lr > ${out}/${bn}.filt.fna

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
