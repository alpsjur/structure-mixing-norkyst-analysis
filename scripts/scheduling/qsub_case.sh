#!/bin/bash -f
#$ -N case_processed
#$ -cwd -b n
#$ -t 1-6
#$ -tc 1
#$ -l h_rt=08:00:00
#$ -l h_rss=8G,mem_free=8G,h_data=8G
#$ -S /bin/bash
#$ -q bigmem-r8.q
#$ -M ansju8054@met.no
#$ -m ae
#$ -j y
#$ -o /lustre/storeB/users/ansju8054/logs/

# Array job: one task per (case, run), 6 tasks. Submit from the repo root: qsub scripts/scheduling/qsub_case.sh
# Each task writes hourly PEA (0-50 m and 0-150 m), current and turbulence files to
# processed/<case>/{pea50,pea150,current,turbulence}/.
#
# Shared resources: -tc 1 runs one task at a time (raise it to run tasks in parallel), and each task
# asks for 8 GB (PEA holds about 3 GB; the others stream their output). Single-threaded numerics.
# An output is skipped if it is newer than the newest input his file of that case/run, so
# unchanged runs (e.g. wakeref) are not recomputed and a resubmitted job only does what is missing.
# Set FORCE=1 (qsub -v FORCE=1 ...) to recompute everything.

source /modules/rhel9/x86_64/mamba-mf3/etc/profile.d/ppimam.sh
mamba activate structure-mixing-norkyst-analysis

cases=(case1 case2)
runs=(spar semisub wakeref)

i=$((SGE_TASK_ID - 1))
case=${cases[$((i / 3))]}
run=${runs[$((i % 3))]}

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

root=/lustre/storeB/project/nwp/havvind/structure_mixing

up_to_date() {  # up_to_date <output>: true if newer than all his files of this case/run
    [ "${FORCE:-0}" = 1 ] && return 1
    [ -f "$1" ] || return 1
    newest=$(ls -t $root/experiments/$case/$run/norkyst_his_*.nc | head -1)
    [ "$1" -nt "$newest" ]
}

proc=$root/processed/$case
echo "Processing $case $run"

echo "  PEA"
if up_to_date $proc/pea50/pea_${run}_${case}.nc && up_to_date $proc/pea150/pea_${run}_${case}.nc; then
    echo "    up to date, skipping"
else
    python3 scripts/computations/make_pea_case.py $run $case --zmin -50 -150 --zmax 0
fi

echo "  Currents"
if up_to_date $proc/current/current_${run}_${case}.nc; then
    echo "    up to date, skipping"
else
    python3 scripts/computations/make_current_case.py $run $case
fi

echo "  Turbulence"
if up_to_date $proc/turbulence/turbulence_${run}_${case}.nc; then
    echo "    up to date, skipping"
else
    python3 scripts/computations/make_turbulence_case.py $run $case
fi
