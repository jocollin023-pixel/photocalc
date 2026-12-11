#!/bin/bash
# =============================================================================
# run_workflow.sh -- CP2K Delta-SCF exciton / STE / PL workflow
#
#   CONFIG_FILE=my.cfg ./run_workflow.sh                      # interactive
#   CONFIG_FILE=my.cfg sbatch run_workflow.sh                 # SLURM (edit header)
#   CONFIG_FILE=my.cfg BANDS=0 ./run_workflow.sh              # skip step 00 (edges from
#                                                             #  config k_vbm/k_cbm or size only)
#   CONFIG_FILE=my.cfg PRIM_OUT=qe/00_prim_scf.out ...        # edges from a pw.x run
#
# Steps whose output contains "PROGRAM ENDED AT" are skipped, so the script can
# be resubmitted after a time-out. Run in an empty directory per series.
# CP2K must find its data files (BASIS_*, GTH_POTENTIALS, t_c_g.dat): set
# CP2K_DATA_DIR or copy them into the run directory.
# =============================================================================
#SBATCH --job-name=dscf-cp2k
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=64
#SBATCH --time=48:00:00

set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

CP2K=${CP2K:-"mpirun -np 64 cp2k.psmp"}
PY=${PY:-python3}
CONFIG_FILE=${CONFIG_FILE:?set CONFIG_FILE=your.cfg (see config_example.cfg)}
BANDS=${BANDS:-1}               # 1 = run step 00 (band edges with CP2K k-points)
PRIM_OUT=${PRIM_OUT:-}          # alternative: pw.x primitive-cell output with eigenvalues
FUNC=${FUNC:-}                  # optional overrides: pbe | pbe0 | hse
EXX=${EXX:-}
SPIN=${SPIN:-}                  # triplet | mixed
TEMPS=${TEMPS:-"10 80 150 220 300"}

OPTS="--config $CONFIG_FILE"
[ -n "$FUNC" ] && OPTS="$OPTS --functional $FUNC"
[ -n "$EXX" ]  && OPTS="$OPTS --exx-fraction $EXX"
[ -n "$SPIN" ] && OPTS="$OPTS --spin $SPIN"
MK="$PY $HERE/make_inputs.py"

done_ok () { [ -f "$1" ] && grep -q "PROGRAM ENDED AT" "$1"; }
run_cp2k () {
    if done_ok "$1.out"; then echo ">> $1 already finished, skipping"
    else echo ">> running $1   ($(date))"; $CP2K -i "$1.inp" -o "$1.out"; fi
}

mkdir -p results

# ---- 00: band edges of the primitive cell --------------------------------------
EDGES=""
if [ -n "$PRIM_OUT" ]; then
    EDGES="--prim-out $PRIM_OUT"
elif [ "$BANDS" = "1" ]; then
    done_ok 00_prim_bands.out || $MK prim $OPTS
    run_cp2k 00_prim_bands
    EDGES="--bands prim_bands.bs"
fi
$MK info $OPTS $EDGES

# ---- 01: supercell ground state ---------------------------------------------------
done_ok 01_gs_geo.out || $MK gs $OPTS $EDGES
run_cp2k 01_gs_geo

# ---- 02 + 03: Delta-SCF exciton -------------------------------------------------
if ! grep -q "relaxed ground state from 01" 02_es_geo.inp 2>/dev/null; then
    $MK es $OPTS --gs-out 01_gs_geo.out
fi
run_cp2k 03_es_at_gs
run_cp2k 02_es_geo

# ---- 04 + 05: ground state and cube files at the exciton geometry ------------------
[ -f 04_gs_at_es.inp ] || $MK gs-at-es $OPTS --es-out 02_es_geo.out
run_cp2k 04_gs_at_es
run_cp2k 05_es_cubes

# ---- 06: analysis ---------------------------------------------------------------------
$PY $HERE/analyze_cp2k.py --config "$CONFIG_FILE" --temps $TEMPS --outdir results
echo ">> all done ($(date)); see results/summary.txt"
