#!/bin/bash
#SBATCH --job-name=run_micro_graphs_128G       
#SBATCH --account=  class             # generally, set to either class, project, or your PIs last name
#SBATCH --partition= class         # can use cas if that partition is available to you
#SBATCH --mail-user= @wsu.edu
#SBATCH --mail-type=END,FAIL               # options include BEGIN,END,FAIL many people remove END to reduce emails
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=
#SBATCH --mem=128GB
#SBATCH --time=1-01:00:00     
#SBATCH --output=%x.o%j            # standard output file formatted: [jobname].o[jobid]
#SBATCH --error=%x.e%j             # error output file formatted: [jobname].e[jobid]

module load conda-env/my.r45
Rscript microbiome_graphs_assign.R
exit
