#!/usr/bin/env bash
# Builds a throwaway venv with build123d on nanocct (no OCP installed), using
# build123d's nanocct_prep branch converted by its own tools/convert_to_nanocct.py.
# See REPORT.md next to this file.
#
# usage: setup_nanocct_venv.sh WORKDIR [PYTHON]
#   WORKDIR  scratch folder; gets build123d/ (clone) and venv_nanocct/
#   PYTHON   base interpreter for the venv (3.11..3.14), default: python
#
# Afterwards run py_gearworks from the repo source against it, e.g.
#   PYTHONPATH=<repo>/src WORKDIR/venv_nanocct/Scripts/python.exe -c "import py_gearworks"
# (bin/python instead of Scripts/python.exe on Linux/macOS)
set -euo pipefail

WORK=${1:?usage: setup_nanocct_venv.sh WORKDIR [PYTHON]}
PY=${2:-python}
# last commit verified with py_gearworks (2026-12-09); set to empty for the branch tip
BUILD123D_REF=${BUILD123D_REF-ff3c3ee6}

mkdir -p "$WORK"
cd "$WORK"
WORK=$(pwd)

if [ ! -d build123d ]; then
    git clone -q --filter=blob:none -b nanocct_prep \
        https://github.com/build123d/build123d.git build123d
fi
cd build123d
git checkout -q -- . && git clean -qfd src tests docs examples
[ -n "$BUILD123D_REF" ] && git checkout -q "$BUILD123D_REF"

# 1. convert build123d itself (writes; idempotent)
"$PY" -I tools/convert_to_nanocct.py --apply | tail -1
# 2. the converter leaves pyproject.toml for manual editing: swap the binding
sed -i 's/"cadquery-ocp-novtk >= 8.0, < 8.1",/"nanocct >= 8.0.2, < 8.1",/; /cadquery-ocp-stubs/d' pyproject.toml

# 3. venv with the converted build123d (pulls nanocct; OCP is not installed)
"$PY" -m venv "$WORK/venv_nanocct"
if [ -x "$WORK/venv_nanocct/Scripts/python.exe" ]; then
    VPY="$WORK/venv_nanocct/Scripts/python.exe"
    SITE="$WORK/venv_nanocct/Lib/site-packages"
else
    VPY="$WORK/venv_nanocct/bin/python"
    SITE=$("$VPY" -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")
fi
"$VPY" -m pip install -q --upgrade pip
"$VPY" -m pip install -q . scipy

# 4. build123d imports ocpsvg and ocp_gordon at module level and both are still
#    OCP-only on PyPI: convert the installed copies with the same script
"$PY" -I tools/convert_to_nanocct.py --root "$SITE" ocp_gordon ocpsvg --apply | tail -1

"$VPY" -I -c "import sys, build123d; assert 'OCP' not in sys.modules; print('build123d', build123d.__version__, 'on nanocct, OCP not loaded')"
echo "venv: $WORK/venv_nanocct"
