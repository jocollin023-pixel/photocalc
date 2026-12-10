#!/bin/bash
# =============================================================================
# run_workflow.sh -- general Delta-SCF exciton / STE / PL workflow (Quantum ESPRESSO)
#
#   CONFIG_FILE=my.cfg ./run_workflow.sh                 # interactive
#   CONFIG_FILE=my.cfg sbatch run_workflow.sh            # SLURM (edit the header)
#   CONFIG_FILE=my.cfg SOC=full ./run_workflow.sh        # one-off override
#
# Steps whose output already contains "JOB DONE" are skipped, so the script can
# be resubmitted after a time-out (restart of a timed-out 02: README section 8).
# Run it in an empty directory per calculation series.
# =============================================================================
#SBATCH --job-name=dscf
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=64
#SBATCH --time=48:00:00

set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

PW=${PW:-"mpirun -np 64 pw.x -nk 1"}
PP=${PP:-"mpirun -np 16 pp.x"}
PY=${PY:-python3}
CONFIG_FILE=${CONFIG_FILE:?set CONFIG_FILE=your.cfg (see config_example.cfg)}
SOC=${SOC:-}                    # optional overrides: none | correction | full
FUNC=${FUNC:-}                  #   pbe | pbe0 | hse
EXX=${EXX:-}
SPIN=${SPIN:-}                  #   triplet | mixed
TEMPS=${TEMPS:-"10 80 150 220 300"}

OPTS="--config $CONFIG_FILE"
[ -n "$SOC" ]  && OPTS="$OPTS --soc $SOC"
[ -n "$FUNC" ] && OPTS="$OPTS --functional $FUNC"
[ -n "$EXX" ]  && OPTS="$OPTS --exx-fraction $EXX"
[ -n "$SPIN" ] && OPTS="$OPTS --spin $SPIN"
MK="$PY $HERE/make_inputs.py"

done_ok () { [ -f "$1" ] && grep -q "JOB DONE" "$1"; }
run_pw () {
    if done_ok "$1.out"; then echo ">> $1 already finished, skipping"
    else echo ">> running $1   ($(date))"; $PW -in "$1.in" > "$1.out"; fi
}

mkdir -p results

# ---- 00: primitive cell -> gap, band-edge k-points (+ SOC correction) --------
done_ok 00_prim_scf.out || $MK prim $OPTS
run_pw 00_prim_scf
[ -f 00_prim_scf_soc.in ] && run_pw 00_prim_scf_soc
$MK info $OPTS --prim-out 00_prim_scf.out          # report gap, edges, supercell

# ---- 01: supercell ground state (edges folded onto Gamma) --------------------
done_ok 01_gs_relax.out || $MK gs $OPTS --prim-out 00_prim_scf.out
run_pw 01_gs_relax

# ---- 02 + 03: Delta-SCF exciton --------------------------------------------
if ! grep -q "relaxed ground state from 01" 02_es_relax.in 2>/dev/null; then
    $MK es $OPTS --gs-out 01_gs_relax.out
fi
run_pw 03_es_scf_at_gs
run_pw 02_es_relax

# ---- 04: ground state at the excited-state geometry -------------------------
[ -f 04_gs_scf_at_es.in ] || $MK gs-at-es $OPTS --es-out 02_es_relax.out
run_pw 04_gs_scf_at_es

# ---- 05: hole / electron / spin densities -------------------------------------
for f in hole electron spin; do
    if [ -f 05_pp_$f.in ] && [ ! -f $f.cube ]; then $PP -in 05_pp_$f.in > 05_pp_$f.out; fi
done

# ---- 06: analysis -------------------------------------------------------------
SOC_ARGS=""
if done_ok 00_prim_scf_soc.out; then
    SOC_ARGS="--soc-sr 00_prim_scf.out --soc-fr 00_prim_scf_soc.out"
fi
$PY $HERE/analyze_dscf.py $SOC_ARGS --temps $TEMPS --outdir results
echo ">> all done ($(date)); see results/summary.txt"
