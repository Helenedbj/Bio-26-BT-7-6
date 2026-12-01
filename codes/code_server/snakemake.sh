#!/usr/bin/bash -l
#SBATCH --job-name=test
#SBATCH --output=job_%j_%x.out
#SBATCH --error=job_%j_%x.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=20G
#SBATCH --time=10:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=bio-26-BT-7-6@student.aau.dk

cd /projects/students/bio-26-BT-7-6/16S_analysis

mamba activate /home/bio.aau.dk/jm12em/.conda/envs/snakemake_v8.11.1

snakemake --cores all --use-conda --conda-frontend conda  --conda-prefix /home/bio.aau.dk/yr42on/Other/all_you_can_peat/conda_envs

mamba deactivate

