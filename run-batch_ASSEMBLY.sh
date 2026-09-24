#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2
gp=$(basename ${out})
cpwd=$PWD

cd ${in}

echo "Merging PE R1 files..."
zcat $(ls|grep "no-host"|grep "_R1") > ${gp}_PE_R1.fastq

echo "Merging PE R2 files..."
zcat $(ls|grep "no-host"|grep "_R2") > ${gp}_PE_R2.fastq

gzip ${gp}_PE_R1.fastq
gzip ${gp}_PE_R2.fastq

cd $cpwd

mkdir -p ${out}/metaspades/

echo "Assembling with MEGAHIT for ${gp}:"
echo
megahit -v

echo "MEGAHIT"
echo

megahit \
        -1 ${in}/${gp}_PE_R1.fastq.gz \
        -2 ${in}/${gp}_PE_R2.fastq.gz \
        --memory 0.3 \
        --num-cpu-threads $SLURM_CPUS_PER_TASK \
        -o ${out}/megahit/ #\
        #> ${out}/megahit/megahit-isolate_out.log \
        #2> ${out}/megahit/megahit-isolate_err.log

echo "Assembling with SPADES ${bn}:"
echo
python3 ~/miniconda3/bin/spades.py --version

echo "SPADES [Careful mode]"
echo

python3 ~/miniconda3/bin/spades.py \
        --memory 500 \
        --threads $SLURM_CPUS_PER_TASK \
        --meta \
        -1 ${in}/${gp}_PE_R1.fastq.gz \
        -2 ${in}/${gp}_PE_R2.fastq.gz \
        -o ${out}/metaspades/ #\
        #> ${out}/metaspades/metaspades_out.log \
        #2> ${out}/metaspades/metaspades_err.log

echo "Done!"

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
