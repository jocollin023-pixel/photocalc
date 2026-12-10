#!/bin/bash
# =============================================================================
# run_workflow.sh -- Delta-SCF self-trapped exciton + PL workflow, Cs2AgBiBr6
#
# Runs steps 00-05 in order, regenerating each input from the previous output.
# Use it as a SLURM/PBS job script (add your scheduler header below) or run
# interactively. Steps that already finished ("JOB DONE" in the .out file)
# are skipped, so the script can simply be resubmitted after a time-out
# (to restart a timed-out 02 relaxation, see README section 9).
#
#   CONFIG_FILE=my.cfg PW="mpirun -np 128 pw.x -nk 1 -nd 16" ./run_workflow.sh
# =============================================================================
#SBATCH --job-name=ste_cs2agbibr6
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=64
#SBATCH --time=48:00:00

set -euo pipefail

PW=${PW:-"mpirun -np 64 pw.x -nk 1"}
PP=${PP:-"mpirun -np 16 pp.x"}
PY=${PY:-python3}
CONFIG_FILE=${CONFIG_FILE:-}   # settings file (see config_example.cfg); empty = built-in CONFIG
FUNC=${FUNC:-}                 # optional overrides of the config: pbe | pbe0 | hse
EXX=${EXX:-}                   #   exact-exchange fraction
SPIN=${SPIN:-}                 #   triplet | mixed
DO_SOC=${DO_SOC:-1}            # 1 = run the 00 SR/SOC gap correction
OPTS=""
[ -n "$CONFIG_FILE" ] && OPTS="$OPTS --config $CONFIG_FILE"
[ -n "$FUNC" ] && OPTS="$OPTS --functional $FUNC"
[ -n "$EXX" ]  && OPTS="$OPTS --exx-fraction $EXX"
[ -n "$SPIN" ] && OPTS="$OPTS --spin $SPIN"

done_ok () { [ -f "$1" ] && grep -q "JOB DONE" "$1"; }

run_pw () {             # run_pw name
    if done_ok "$1.out"; then
        echo ">> $1 already finished, skipping"
    else
        echo ">> running $1   ($(date))"
        $PW -in "$1.in" > "$1.out"
    fi
}

mkdir -p tmp results

# ---- 00: spin-orbit correction to the gap (primitive cell, PBE) -------------
if [ "$DO_SOC" = "1" ]; then
    $PY make_inputs.py prim $OPTS
    run_pw 00_prim_scf_sr
    run_pw 00_prim_scf_soc
    SOC_ARGS="--soc-sr 00_prim_scf_sr.out --soc-fr 00_prim_scf_soc.out"
else
    SOC_ARGS=""
fi

# ---- 01: ground-state relaxation  ->  E_g(R_g), R_g ----------------------
done_ok 01_gs_relax.out || $PY make_inputs.py gs $OPTS
run_pw 01_gs_relax

# ---- 02 + 03: excited state from the relaxed ground state -----------------
# (re)generated only while 02_es_relax.in is missing or still the ideal-structure
# template; an input you made with --start-from (restart) is left untouched.
if ! grep -q "relaxed ground state from 01" 02_es_relax.in 2>/dev/null; then
    $PY make_inputs.py es --gs-out 01_gs_relax.out $OPTS
fi
run_pw 03_es_scf_at_gs          # E_e(R_g)  vertical absorption
run_pw 02_es_relax              # E_e(R_e)  self-trapped exciton

# ---- 04: ground state at the STE geometry  ->  E_g(R_e) --------------------
if ! done_ok 04_gs_scf_at_es.out; then
    $PY make_inputs.py gs-at-es --es-out 02_es_relax.out $OPTS
fi
run_pw 04_gs_scf_at_es

# ---- 05: hole / electron / spin densities of the STE (cube files) ----------
for f in hole electron spin; do
    [ -f "$f.cube" ] || $PP -in 05_pp_$f.in > 05_pp_$f.out
done

# ---- 06: energies, Huang-Rhys analysis, PL spectra -------------------------
$PY analyze_ste.py $SOC_ARGS --temps 10 80 150 220 300 --outdir results
echo ">> all done ($(date)); see results/summary.txt"
