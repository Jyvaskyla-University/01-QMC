#!/usr/bin/env bash
# Reproducible software setup WITHOUT root and WITHOUT an existing conda/module stack:
#   micromamba (single static binary)  ->  exact conda lock (GCC, CMake, HDF5, Boost, FFTW, BLAS, Python 3.12)
#   (incl. numpy, scipy, h5py, PySCF)  ->  Nexus/qmca via pip --no-deps  ->  QMCPACK v4.4.0 built WITHOUT MPI.
#
#   PREFIX=$HOME/qmc bash scripts/bootstrap.sh          (or: sbatch scripts/bootstrap.sbatch)
#
# Run it ON A COMPUTE NODE of the cluster you will run on: QMCPACK adds -march=native by default, so the binary
# is tied to the CPU it was compiled on (Oberon = Intel, Ariel = AMD -> build once on each).  For one binary that
# runs on both, use  QMC_MARCH=x86-64-v3  (AVX2; slower than native AVX-512).
# Options (environment variables): PREFIX, QMC_MARCH (default native), JOBS (default nproc),
#   USE_LOCK=0 (solve environment.yml afresh instead of the exact lock), DRYRUN=1 (print the steps only).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PREFIX="${PREFIX:-$HOME/qmc-methane-water}"
QMC_MARCH="${QMC_MARCH:-native}"
JOBS="${JOBS:-$(nproc 2>/dev/null || echo 4)}"
USE_LOCK="${USE_LOCK:-1}"
DRYRUN="${DRYRUN:-0}"
QMCPACK_TAG="v4.4.0"
QMCPACK_SHA="2601d62e353934f1526cab1f67f30b6672b7c76f"          # commit of the v4.4.0 tag
MM="$PREFIX/bin/micromamba"
ENVDIR="$PREFIX/env"
SRC="$PREFIX/qmcpack-src"

run() { echo "+ $*"; if [ "$DRYRUN" != 1 ]; then "$@"; fi; }
say() { echo; echo "=== $*"; }

say "1/6 micromamba ($MM)"
for tool in curl git tar; do command -v "$tool" >/dev/null || { echo "need '$tool' on PATH"; exit 1; }; done
run mkdir -p "$PREFIX/bin"
if [ ! -x "$MM" ] && [ "$DRYRUN" != 1 ]; then
  curl -fsSL -o "$MM" https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 \
    || { command -v bzip2 >/dev/null && curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$PREFIX" bin/micromamba; } \
    || { echo "could not download micromamba (no internet on this node?). Download it elsewhere and place it at $MM"; exit 1; }
  chmod +x "$MM"
fi
export MAMBA_ROOT_PREFIX="$PREFIX/mamba-root"

say "2/6 conda environment in $ENVDIR"
if [ ! -d "$ENVDIR" ]; then
  if [ "$USE_LOCK" = 1 ]; then run "$MM" create -y -p "$ENVDIR" -f "$HERE/conda-linux-64.lock"
  else run "$MM" create -y -p "$ENVDIR" -f "$HERE/environment.yml"; fi
else echo "(exists, skipping)"; fi
MMRUN=("$MM" run -p "$ENVDIR")

say "3/6 Nexus (qmca) -- the only pip package; numpy, scipy, h5py, matplotlib, pytest and PySCF come from the conda lock"
# --no-deps is essential: on CentOS 7 (glibc 2.17) pip cannot use current numpy/h5py wheels and would try to compile them.
run "${MMRUN[@]}" python -m pip install --no-input --no-deps -r "$HERE/requirements-nexus.txt"
run "${MMRUN[@]}" python -c "import numpy, scipy, h5py, matplotlib, pyscf, nexus; print('python stack OK: numpy', numpy.__version__, '| pyscf', pyscf.__version__)"

say "4/6 QMCPACK $QMCPACK_TAG source"
if [ ! -d "$SRC/.git" ]; then run git clone --branch "$QMCPACK_TAG" --depth 1 https://github.com/QMCPACK/qmcpack.git "$SRC"; fi
if [ "$DRYRUN" != 1 ]; then
  got="$(cd "$SRC" && git rev-parse HEAD)"      # not "git -C": the system git on CentOS 7 is 1.8
  [ "$got" = "$QMCPACK_SHA" ] || { echo "QMCPACK commit mismatch: $got != $QMCPACK_SHA"; exit 1; }
  echo "commit $got OK"
fi

say "5/6 build QMCPACK (serial, real, -march=$QMC_MARCH, $JOBS jobs)"
run "${MMRUN[@]}" cmake -S "$SRC" -B "$SRC/build" -DQMC_MPI=0 -DBUILD_UNIT_TESTS=0 -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_PREFIX_PATH="$ENVDIR" -DCMAKE_C_FLAGS="-march=$QMC_MARCH" -DCMAKE_CXX_FLAGS="-march=$QMC_MARCH"
run "${MMRUN[@]}" make -C "$SRC/build" -j"$JOBS" qmcpack convert4qmc
run cp "$SRC/build/bin/qmcpack" "$SRC/build/bin/convert4qmc" "$PREFIX/bin/"

say "6/6 activation script"
if [ "$DRYRUN" != 1 ]; then
cat > "$PREFIX/activate.sh" <<ACT
# source this file (also inside Slurm scripts / before submitting): puts qmcpack, convert4qmc, python3, qmca on PATH
export PATH="$PREFIX/bin:$ENVDIR/bin:\$PATH"
export QMCPACK_SRC="$SRC"
ACT
fi
[ "$DRYRUN" = 1 ] && echo "+ (would write $PREFIX/activate.sh)" || echo "+ wrote $PREFIX/activate.sh"
cat <<MSG

Done.  Next:
  source $PREFIX/activate.sh
  cd $HERE && python3 -m qmcflow doctor
  python3 prepare_orbitals.py --qmcpack-src \$QMCPACK_SRC --convert4qmc $PREFIX/bin/convert4qmc
MSG
