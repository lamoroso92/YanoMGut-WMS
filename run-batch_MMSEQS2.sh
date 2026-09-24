#!/bin/bash --login

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in_fna=$1
db_ref=$2
out=$3

for fa in $(ls ${in_fna}/*.fna) ; do

	bn=$(basename ${fa} .fna)
	
	mkdir -p ${out}/${bn}

	ln -s $PWD/${in_fna}/${bn}.fna ${out}/${bn}/${bn}.fna

	echo "[mmseqs2: running 'createdb' function] ${bn}/n"

	mmseqs createdb ${out}/${bn}/${bn}.fna ${out}/${bn}/${bn}_DB

        echo "[mmseqs2: running 'taxonomy' function] ${bn}/n"
	echo $SLURM_MEM_PER_NODE

	mmseqs taxonomy \
		${out}/${bn}/${bn}_DB \
		${db_ref} \
		${out}/${bn}/${bn}_taxonomy.txt \
		${out}/${bn}/${bn}_tmp \
		--tax-lineage 1 \
		--orf-filter 1 \
		--threads $SLURM_CPUS_PER_TASK \
		--split-memory-limit $SLURM_MEM_PER_NODE

	echo "[mmseqs2: running 'taxonomy' function] ${bn}/n"

	mmseqs createtsv \
		${out}/${bn}/${bn}_DB \
		${out}/${bn}/${bn}_taxonomy.txt \
		${out}/${bn}/${bn}_taxonomy.tsv

	cat ${out}/${bn}/${bn}_taxonomy.tsv |\
	       	cut -f 1,2,3,4,5,6,7,8 |\
	       	taxonkit reformat2 \
		-I 2 \
		-r "Unassigned" \
		-f "d__{domain|acellular root|superkingdom}\tp__{phylum}\tc__{class}\to__{order}\tf__{family}\tg__{genus}\ts__{species}"\
	       	> ${out}/${bn}/${bn}_taxonomy2.tsv

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
