#!/bin/bash
#SBATCH --job-name=integ
#SBATCH --account pedrini.edoardo
#SBATCH --mem=64GB  # amout of RAM in MB required (and max ram available).
#SBATCH --time=INFINITE  ## OR #SBATCH --time=10:00 means 10 minutes OR --time=01:00:00 means 1 hour
#SBATCH --ntasks=8  # number of required cores
#SBATCH --nodes=1  # not really useful for not mpi jobs
#SBATCH --mail-type=FAIL ## BEGIN, END, FAIL or ALL
#SBATCH --mail-user=pedrini.edoardo@hsr.it
#SBATCH --error="12_integrationSkip_harmony_manualClean.err"
#SBATCH --output="12_integrationSkip_harmony_manualClean.out"

echo "my job strart now" > 12_integrationSkip_harmony_manualClean.log;

date >> 12_integrationSkip_harmony_manualClean.log;

. /home/pedrini.edoardo/miniconda3/bin/activate;
conda activate env_R4.2_recover2;

Rscript /beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_run_05/analysis/R_analysis/scr/12_integrationSkip_harmony_manualClean.R

date >> 12_integrationSkip_harmony_manualClean.log;
echo "all done!!" >> 12_integrationSkip_harmony_manualClean.log