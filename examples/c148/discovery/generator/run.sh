#!/bin/bash
# Run from any directory. Rebuild machine-specific C++ modules as needed.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/core:$PWD"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [ -z "${PYTHON:-}" ]; then
    if [ -x ../.qbs/bin/python ]; then PYTHON=../.qbs/bin/python; else PYTHON=python3; fi
fi
build_modules() {
    local compiler="${CXX:-c++}"
    "$compiler" -std=c++17 -O3 -ffp-contract=off -fPIC -shared core/higher.cpp core/fast.cpp -o "core/numeric.$$"
    "$compiler" -std=c++17 -O3 -ffp-contract=off -fPIC -shared core/triple.cpp -o "core/highprecision.$$"
    mv "core/numeric.$$" core/numeric.so
    mv "core/highprecision.$$" core/highprecision.so
}
if [ "${1:-}" = build ]; then build_modules; exit 0; fi
if ! "$PYTHON" -c 'import base,strong' 2>/dev/null; then build_modules; fi
case "${1:-quick}" in
    quick) exec "$PYTHON" -u replay.py quick ;;
    check) exec "$PYTHON" -m unittest discover -s tests -v ;;
    *) exec "$PYTHON" -u "$@" ;;
esac

