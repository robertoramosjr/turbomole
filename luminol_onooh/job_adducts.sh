#!/bin/bash
#SBATCH --job-name=oh_adduct
#SBATCH --partition=par16,par8
#SBATCH --array=1-8%3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=1-00:00:00
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# .OH ring adducts (M06-2X/def2-TZVP, COSMO): opt -> C-O bond check ->
# UKS stability gate -> aoforce + freeh. One adduct per array task.
# Every step runs under run_watched (job_watchdog.sh); the called scripts also
# wrap jobex/aoforce/escf.
# Usage: cd <project>/_adducts && sbatch job_adducts.sh
set -uo pipefail
source /home/rramos/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=7200
R=/home/rramos/work_turbomole/luminol_onooh
S=/home/rramos/work_turbomole/scripts
LIST=(lh2oh_c5_rad:9 lh2oh_c6_rad:8 lh2oh_c7_rad:7 lh2oh_c8_rad:6
      lhoh_c5_rad-:9 lhoh_c6_rad-:8 lhoh_c7_rad-:7 lhoh_c8_rad-:6)
entry=${LIST[$((SLURM_ARRAY_TASK_ID - 1))]}
s=${entry%:*}; ic=${entry#*:}
D=$R/$s/opt-cosmo_def2-TZVP_m06-2x
WATCHDOG_DIR=$D run_watched bash $S/job_tm_reaction.sh $D opt || exit 1
python3 $S/luminol_onooh/build_oh_adducts.py check $D $ic \
  || { echo "OH detached" > $D/.stages/FAILED; echo "FAILED $s: OH detached"; exit 1; }
WATCHDOG_DIR=$R/$s/stab_m062x run_watched bash $S/luminol_onooh/job_stab_rad.sh "$s"
( source /etc/profile.d/modules.sh 2>/dev/null; python3 $S/luminol_onooh/check_stab_rad.py $R "$s" )
[ -f $D/.stages/STABILITY_OK ] || { echo "FAILED $s: no STABILITY_OK"; exit 1; }
WATCHDOG_DIR=$D run_watched bash $S/job_tm_reaction.sh $D freq || exit 1
echo "DONE $s"
