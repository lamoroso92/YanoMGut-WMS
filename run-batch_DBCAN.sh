#!/bin/bash --login

# for calculating the amount of time the job takes and echo the hostname
begin=`date +%s`

in=$1
out=$2

source activate ~/miniconda3/envs/dbcan/

for fa in $(ls ${in}/*.faa) ; do

	bn=$(basename ${fa} .faa)
	
	mkdir -p ${out}/${bn}
	
	echo "[dbCAN] ${bn}"

	run_dbcan \
		${in}/${bn}.faa protein \
		--db_dir /home/lucas.amoroso/db/dbcan \
		--out_dir ${out}/${bn} \
		--dia_cpu $SLURM_CPUS_PER_TASK --dia_eval 1e-5 \
		--hmm_cpu $SLURM_CPUS_PER_TASK --hmm_cov 0.35 --hmm_eval 1e-5 \
		--tf_cpu $SLURM_CPUS_PER_TASK --tf_cov 0.35 --tf_eval 1e-5 \
		--stp_cpu $SLURM_CPUS_PER_TASK --stp_cov 0.35 --stp_eval 1e-5 \
		--dbcan_thread $SLURM_CPUS_PER_TASK \
		--cluster ${in}/${bn}.gff \
		--cgc_dis 2 --cgc_sig_genes all --cgc_substrate \
		--tools all \
		--verbose #> ${out}/log_info.txt 2> ${out}/log_error.txt

done

conda deactivate

# getting end time to calculate time elapsed
end=`date +%s`
elapsed=`expr $end - $begin`
echo
echo Time taken: ${elapsed} seconds.
