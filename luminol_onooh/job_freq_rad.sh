#!/bin/bash
#SBATCH --job-name=t3_freqrad
#SBATCH --partition=par16
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=14400M
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/rramos/work_turbomole/luminol_onooh/_freq_rad/%x_%j.out
#SBATCH --error=/home/rramos/work_turbomole/luminol_onooh/_freq_rad/%x_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# T3: frequencias + termo dos 5 radicais (M06-2X/def2-TZVP COSMO), apos STABILITY_OK.
# Sequencial (menores primeiro); cada um e validado por texto em job_tm_reaction.sh (freq).
source ~/skills/global/job_watchdog.sh
R=/home/rramos/work_turbomole/luminol_onooh
for s in oh_rad no2_rad co3_rad- l_rad- lh_rad_n2; do
  D=$R/$s/opt-cosmo_def2-TZVP_m06-2x
  [ -f $D/.stages/STABILITY_OK ] || { echo "$s: sem STABILITY_OK, pulo"; continue; }
  cd $D
  WATCHDOG_DIR=$D WATCHDOG_LOG=$D/watchdog.log WATCHDOG_IDLE_SEC=7200 run_watched bash /home/rramos/work_turbomole/scripts/job_tm_reaction.sh $D freq; rc=$?
  echo "$s rc=$rc stages: $(ls $D/.stages | tr "\n" " ")"
done
