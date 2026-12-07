#!/bin/bash
#SBATCH --job-name=jobtemplate       
#SBATCH --account=Basu              # generally, set to either class, project, or your PIs last name
#SBATCH --partition= kamiak         # can use cas if that partition is available to you
#SBATCH --mail-type=END,FAIL               # options include BEGIN,END,FAIL many people remove END to reduce emails
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=1-00:00:00     
#SBATCH --output=%x.o%j            # standard output file formatted: [jobname].o[jobid]
#SBATCH --error=%x.e%j             # error output file formatted: [jobname].e[jobid]

module load conda-env.env.r45
#Rscript amova_manual.r data.vcf
#Rscript amova_command_args_simple.r metadata.txt data.vcf 999
Rscript amova_optparse.r -v data.vcf -m metadata.txt -num 9999