#!/bin/bash

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
gp=$2

files=(${in}/${gp}/*)

cut -f 1 ${files[0]} | sed 's/^Contig/target_id/g' > ${in}/${gp}/${gp}_abundance.tsv
cut -f 1 ${files[0]} | sed 's/^Contig/target_id/g' > ${in}/${gp}/${gp}_tpm.tsv

for f in ${files[*]} ; do
	
	bn=$(basename ${f} _abundance.tsv)
	
	cut -f 1,3 $f | sed 's/^Contig/target_id/g' | sed "s/\t.*Mean/\t$bn/g" > ${in}/${gp}/tmp
	
	echo "[Merging counts] ${bn} table."

	mergeR.R \
		--x=${in}/${gp}/${gp}_abundance.tsv \
		--y=${in}/${gp}/tmp \
		--by.x=target_id \
		--by.y=target_id \
		--out=${in}/${gp}/${gp}_abundance.tsv \
		--print.out.label
	
	rm ${in}/${gp}/tmp

	cut -f 1,5 $f | sed 's/^Contig/target_id/g' | sed "s/\t.*TPM/\t$bn/g" > ${in}/${gp}/tmp

        echo "[Merging counts] ${bn} table."

        mergeR.R \
                --x=${in}/${gp}/${gp}_tpm.tsv \
                --y=${in}/${gp}/tmp \
                --by.x=target_id \
                --by.y=target_id \
                --out=${in}/${gp}/${gp}_tpm.tsv \
                --print.out.label

        rm ${in}/${gp}/tmp

done

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
