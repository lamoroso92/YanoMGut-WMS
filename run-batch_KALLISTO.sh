#!/bin/bash --login

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

ref=$1
in=$2
out=$3

bn_g=$(basename ${ref} .fna)

if [ -d ${out}/${bn_g} ]; then

	rm -rf ${out}/${bn_g}
        mkdir -p ${out}/${bn_g}
 	echo "Index of ${bn_g} assemble already done!"
		
else
	
	mkdir -p ${out}/${bn_g}
	kallisto index --index=${ref}.idx ${ref}
	
fi

for fq in $(ls ${in}/*_no-host_R1.fastq.gz) ; do

	bn_s=$(basename ${fq} _no-host_R1.fastq.gz)
	
	if [ -d ${out}/${bn_g}/${bn_s} ]; then
		
		rm -rf ${out}/${bn_g}/${bn_s}
		mkdir -p ${out}/${bn_g}/${bn_s}
		echo "[Kallisto] Counts of ${bn_g} assemble and ${bn_s} libraries already done!"
	
	else
		
		mkdir -p ${out}/${bn_g}/${bn_s}
		echo "[Kallisto] Obtaining counts of ${bn_g} assemble and ${bn_s} libraries."
	
		kallisto quant \
			--index=${ref}.idx \
			--plaintext \
			--threads=$SLURM_CPUS_PER_TASK \
			--verbose \
			${in}/${bn_s}_no-host_R1.fastq.gz ${in}/${bn_s}_no-host_R2.fastq.gz \
			-o ${out}/${bn_g}/${bn_s}
		
		mv ${out}/${bn_g}/${bn_s}/abundance.tsv ${out}/${bn_g}/${bn_s}_abundance.tsv

		rm -rf ${out}/${bn_g}/${bn_s}
	
	fi

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
