#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

gp=$1

tbl=../misc/counts_${gp}.tsv

if [ -f ${tbl} ]; then

        rm -rf ${tbl}

fi

echo -e "ID\tRaw\tAdapt\tQC\tnoHuman" > ${tbl}

for fq in $(ls ../data/${gp}/*_R1.fastq.gz) ; do

        bn=$(basename ${fq} _R1.fastq.gz)

        raw=$(zcat ../data/${gp}/${bn}_R1.fastq.gz | wc -l | sed 's/ /\t/g' | awk '{print $1/4}')
        adp=$(zcat ../analysis/atropos/${gp}/${bn}_noadapt_R1.fastq.gz | wc -l | sed 's/ /\t/g' | awk '{print $1/4}')
        qlc=$(zcat ../analysis/fastp/${gp}/${bn}_clean_R1.fastq.gz | wc -l | sed 's/ /\t/g' | awk '{print $1/4}')
        nhu=$(zcat ../analysis/bowtie2_GRCh38/${gp}/${bn}_no-host_R1.fastq.gz | wc -l | sed 's/ /\t/g' | awk '{print $1/4}')

        echo -e "${bn}\t${raw}\t${adp}\t${qlc}\t${nhu}" >> ${tbl}

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
