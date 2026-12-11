#!/bin/bash
# =============================================================================
# run_workflow.sh -- VASP Delta-SCF exciton / STE / PL workflow
#
#   CONFIG_FILE=my.cfg ./run_workflow.sh                      # interactive
#   CONFIG_FILE=my.cfg sbatch run_workflow.sh                 # SLURM (edit header)
#   CONFIG_FILE=my.cfg BANDS=0 ./run_workflow.sh              # skip step 00 (edges from
#                                                             #  config k_vbm/k_cbm or size only)
#   CONFIG_FILE=my.cfg PRIM_OUT=qe/00_prim_scf.out ...        # edges from a pw.x run
#
# Every step is a directory (00_prim, 01_gs, ...). A step whose OUTCAR contains
# "General timing and accounting" is skipped, so the script can simply be
# resubmitted after a time-out; an interrupted relaxation continues from its
# CONTCAR (the old OUTCAR is kept as OUTCAR.partN). Inputs are generated once:
# delete a step directory to regenerate it (e.g. after changing the config).
# POTCARs must be available (potcar_dir in the config) -- they are never shipped.
# =============================================================================
#SBATCH --job-name=dscf-vasp
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=64
#SBATCH --time=48:00:00

set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

VASP_GAM=${VASP_GAM:-"mpirun -np 128 vasp_gam"}   # Gamma-only supercell runs
VASP_STD=${VASP_STD:-"mpirun -np 128 vasp_std"}   # step 00 (k-points)
VASP_NCL=${VASP_NCL:-"mpirun -np 128 vasp_ncl"}   # spin-orbit runs
PY=${PY:-python3}
CONFIG_FILE=${CONFIG_FILE:?set CONFIG_FILE=your.cfg (see config_example.cfg)}
BANDS=${BANDS:-1}               # 1 = run step 00 (band edges of the primitive cell)
PRIM_OUT=${PRIM_OUT:-}          # alternative: pw.x primitive-cell output with eigenvalues
FUNC=${FUNC:-}                  # optional overrides: pbe | pbe0 | hse
EXX=${EXX:-}
SPIN=${SPIN:-}                  # triplet | mixed
SOC=${SOC:-}                    # none | correction | full
TEMPS=${TEMPS:-"10 80 150 220 300"}

OPTS="--config $CONFIG_FILE"
[ -n "$FUNC" ] && OPTS="$OPTS --functional $FUNC"
[ -n "$EXX" ]  && OPTS="$OPTS --exx-fraction $EXX"
[ -n "$SPIN" ] && OPTS="$OPTS --spin $SPIN"
[ -n "$SOC" ]  && OPTS="$OPTS --soc $SOC"
MK="$PY $HERE/make_inputs.py"

done_ok () { [ -f "$1/OUTCAR" ] && grep -q "General timing and accounting" "$1/OUTCAR"; }
run_vasp () {
    local d=$1 cmd n
    if done_ok "$d"; then echo ">> $d already finished, skipping"; return; fi
    if [ ! -f "$d/POTCAR" ]; then
        echo "ERROR: $d/POTCAR missing -- set potcar_dir in $CONFIG_FILE (see $d/POTCAR.spec)"; exit 1
    fi
    if [ -f "$d/OUTCAR" ] && [ -s "$d/CONTCAR" ] && grep -qE '^ *NSW *= *[1-9]' "$d/INCAR"; then
        n=$(find "$d" -maxdepth 1 -name 'OUTCAR.part*' | wc -l | tr -d ' ')
        mv "$d/OUTCAR" "$d/OUTCAR.part$n"
        cp "$d/CONTCAR" "$d/POSCAR"
        echo ">> $d: continuing the relaxation from CONTCAR (old OUTCAR -> OUTCAR.part$n)"
    fi
    case $(cat "$d/VASP_BINARY") in
        gam) cmd=$VASP_GAM ;;
        std) cmd=$VASP_STD ;;
        ncl) cmd=$VASP_NCL ;;
        *) echo "ERROR: unknown $d/VASP_BINARY"; exit 1 ;;
    esac
    echo ">> running $d   ($(date))"
    (cd "$d" && $cmd > vasp.out 2>&1)
    done_ok "$d" || { echo "ERROR: $d did not finish (see $d/vasp.out)"; exit 1; }
}

mkdir -p results

# ---- 00: band edges of the primitive cell (+ SOC run for soc = correction) ---------
EDGES=""
if [ -n "$PRIM_OUT" ]; then
    EDGES="--prim-out $PRIM_OUT"
elif [ "$BANDS" = "1" ]; then
    [ -f 00_prim/INCAR ] || $MK prim $OPTS
    run_vasp 00_prim
    [ -f 00_prim_soc/INCAR ] && run_vasp 00_prim_soc
    EDGES="--bands 00_prim"
fi
$MK info $OPTS $EDGES

# ---- 01: supercell ground state ---------------------------------------------------
[ -f 01_gs/INCAR ] || $MK gs $OPTS $EDGES
run_vasp 01_gs

# ---- 02 + 03: Delta-SCF exciton -------------------------------------------------
if ! grep -q "relaxed ground state from 01" 02_es/INCAR 2>/dev/null; then
    $MK es $OPTS --gs-out 01_gs
fi
run_vasp 03_es_at_gs
run_vasp 02_es

# ---- 04 + 05: ground state and partial charges at the exciton geometry ------------
[ -f 04_gs_at_es/INCAR ] || $MK gs-at-es $OPTS --es-out 02_es
run_vasp 04_gs_at_es
[ -f 05_parchg/WAVECAR ] || cp 02_es/WAVECAR 05_parchg/WAVECAR
run_vasp 05_parchg

# ---- 06: analysis ---------------------------------------------------------------------
SOCARGS=""
[ -n "$SOC" ] && SOCARGS="--soc $SOC"
$PY $HERE/analyze_vasp.py --config "$CONFIG_FILE" $SOCARGS --temps $TEMPS --outdir results
echo ">> all done ($(date)); see results/summary.txt"
