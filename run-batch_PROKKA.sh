#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for fa in $(ls ${in}/*_assembly.fasta) ; do

	bn=$(basename ${fa} _assembly.fasta)
	
	mkdir -p ${out}/${bn}
	
	echo "[PROKKA] ${bn}"

	prokka \
		${in}/${bn}_assembly.fasta \
		--outdir ${out}/${bn} --force \
		--prefix ${bn} --addgenes --locustag ${bn} \
		--increment 10 --gffver 3 \
		--metagenome --kingdom Bacteria \
		--gcode 11 \
		--evalue 1e-9 \
		--coverage 80 \
		--rfam \
		--centre YanoM --compliant \
		--cpus $SLURM_CPUS_PER_TASK #> /dev/null 2> /dev/null

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
