#! /bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH --partition cpu-core-sponsored
#SBATCH --account cpu-grundner_lab-sponsored
#SBATCH --cpus-per-task 8
#SBATCH --mem=60G
#SBATCH --time=10:00:00
#SBATCH --job-name=pyseer
#SBATCH -o pyseer_aa_%A_%a.out
#SBATCH -D /data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/scripts/log
#SBATCH --mail-user=Lindsay.Clark@seattlechildrens.org
#SBATCH --mail-type=ALL
#SBATCH --array=0-24

cd /data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/results

source ~/.bashrc

mamba activate pyseer

drugs=("Isoniazid" "Rifampicin" "Ethambutol" "Pyrazinamide" "Streptomycin" "Ciprofloxacin" "Moxifloxacin" "Ofloxacin" "Amikacin" "Capreomycin" "Kanamycin" "Bedaquiline" "Clofazimine" "Delamanid" "Ethionamide" "Levofloxacin" "Linezolid" "Rifabutin" "Moxifloxacin_0_25" "Moxifloxacin_1_0" "P_aminosalicylic_acid" "Prothionamide" "Cycloserine" "Fluoroquinolones" "Aminoglycosides_injectible_agents")
DR=${drugs[$SLURM_ARRAY_TASK_ID]}

pyseer --lmm \
--phenotypes pyseer_prep/phenotypes_2024-12-23.txt \
--phenotype-column $DR \
--pres pyseer_prep/geno_all_peppe_2025-05-20.Rtab \
--similarity pyseer_prep/kinship_2024-12-23.txt \
--covariates pyseer_prep/covariates_2024-12-23.txt \
--use-covariates 2 \
--print-filtered \
--cpu $SLURM_CPUS_PER_TASK \
--min-af 0.0003 \
--max-af 0.9997 > pyseer_out/${DR}_all_pe_ppe_2025-05-20.txt
