#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

for fa in $(ls ${in}/*.faa) ; do

	bn=$(basename ${fa} .faa)
	
	mkdir -p ${out}/${bn}
	
	echo "[eggNOG-mapper] ${bn}"

	emapper.py \
		-i ${in}/${bn}.faa \
		--output ${out}/${bn}/${bn} \
		-m diamond \
		--itype proteins \
		--target_orthologs all \
		--sensmode ultra-sensitive \
		--evalue 1e-5 \
		--tax_scope Bacteria \
		--cpu $SLURM_CPUS_PER_TASK \
		--override \
		--report_orthologs \
		--go_evidence all \
		--dbmem \
		--excel #> ${out}/log_info.txt 2> ${out}/log_error.txt	

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
