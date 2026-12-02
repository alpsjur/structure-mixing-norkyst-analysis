#!/bin/bash -f
#$ -N case_cur_turb
#$ -cwd -b n
#$ -t 1-6
#$ -l h_rt=08:00:00
#$ -l h_rss=16G,mem_free=16G,h_data=16G
#$ -S /bin/bash
#$ -q bigmem-r8.q
#$ -M ansju8054@met.no
#$ -m ae
#$ -j y
#$ -o /lustre/storeB/users/ansju8054/logs/

# Array job: one task per (case, run), 6 tasks. Submit from the repo root: qsub scripts/scheduling/qsub_case.sh
# Each task writes hourly current and turbulence files to processed/<case>/{current,turbulence}/.

source /modules/rhel9/x86_64/mamba-mf3/etc/profile.d/ppimam.sh
mamba activate structure-mixing-norkyst-analysis

cases=(case1 case2)
runs=(spar semisub wakeref)

i=$((SGE_TASK_ID - 1))
case=${cases[$((i / 3))]}
run=${runs[$((i % 3))]}

echo "Processing $case $run"

echo "  Currents"
python3 scripts/computations/make_current_case.py $run $case

echo "  Turbulence"
python3 scripts/computations/make_turbulence_case.py $run $case
