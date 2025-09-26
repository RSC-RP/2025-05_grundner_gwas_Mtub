#! /bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH --partition cpu-core-sponsored
#SBATCH --account cpu-grundner_lab-sponsored
#SBATCH --cpus-per-task 8
#SBATCH --mem=60G
#SBATCH --time=10:00:00
#SBATCH --job-name=pyseer
#SBATCH -o pyseer_pza_%A_%a.out
#SBATCH -D /data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/scripts/log
#SBATCH --mail-user=Lindsay.Clark@seattlechildrens.org
#SBATCH --mail-type=ALL
#SBATCH --array=0-13

cd /data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/results

source ~/.bashrc

mamba activate pyseer

phen=("PPE35_p.Val63Ala" "PPE35_p.Gly51Glu" "PPE35_p.Trp31*" "PPE35_p.Gly22Glu" "PPE35_p.Ala19Pro" "PPE35_p.Ile15Met" "PPE35_p.Val5Ala" "PPE35_c.-11G>A" "PPE35_c.-17C>T" "PPE35_c.-57G>A" "PPE35_c.-63G>C" "PPE35_c.-95G>A" "PPE35_c.-99T>C" "PPE35_c.-108A>G")
DR=${phen[$SLURM_ARRAY_TASK_ID]}

pyseer --lmm \
--phenotypes pyseer_prep/pheno_ppe35_2025-05-09.txt \
--phenotype-column $DR \
--pres pyseer_prep/geno_pza_2025-05-09.Rtab \
--similarity pyseer_prep/kinship_2024-12-23.txt \
--covariates pyseer_prep/covariates_2024-12-23.txt \
--use-covariates 2 \
--print-filtered \
--cpu $SLURM_CPUS_PER_TASK \
--min-af 0.0001 \
--max-af 0.9999 > pyseer_out/${DR}_pza_2025-05-09.txt
