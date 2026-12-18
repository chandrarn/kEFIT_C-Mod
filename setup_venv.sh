#!/bin/bash
# Build a Python environment for kEFIT and install the kefit package into it.
#
#   ./setup_venv.sh [VENV_DIR] [--force] [--editable]
#
#   VENV_DIR    where to create the environment (default: ~/.venvs/kefit). It must be a folder
#               you can write to; the kEFIT source folder itself can be read-only.
#   --force     delete and rebuild VENV_DIR if it exists
#   --editable  install kefit in editable mode (for developing the code in this folder)
#
# Uses uv (https://docs.astral.sh/uv/) if it is on the PATH, otherwise python3.12 -m venv + pip.
# Python 3.12 is required. If /usr/bin/python3.12 does not exist (e.g. Ubuntu 26.04 ships only
# 3.14), uv uses a Python 3.12 it manages, downloading one if needed; without uv, set
# KEFIT_PYTHON=/path/to/python3.12.
# Installs the exact versions in requirements.txt (including the eqtools wheel in wheels/),
# then kefit itself, then links the system MDSplus Python package into the environment.
# Afterwards:  source VENV_DIR/bin/activate   and run  kefit-run --help
set -euo pipefail
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${KEFIT_PYTHON:-/usr/bin/python3.12}"          # Python 3.12 (override: KEFIT_PYTHON=...)
MDSPLUS_PY="${MDSPLUS_PYTHON:-/usr/local/mdsplus/python}"   # system MDSplus package (override: MDSPLUS_PYTHON=...)
VENV="$HOME/.venvs/kefit"; FORCE=0; EDITABLE=0
for a in "$@"; do
    case "$a" in
        --force) FORCE=1 ;;
        --editable) EDITABLE=1 ;;
        -h|--help) sed -n 2,15p "$0"; exit 0 ;;
        *) VENV="$a" ;;
    esac
done
VENV="$(realpath -m "$VENV")"
if [ -d "$VENV" ]; then
    if [ $FORCE = 1 ]; then rm -rf "$VENV"; else echo "$VENV exists (use --force to rebuild)"; exit 1; fi
fi
cd "$SRC"                                 # requirements.txt refers to ./wheels/... relative to here
# Building kefit writes temporary files (kefit.egg-info) next to pyproject.toml. The source folder
# may be read-only for you (e.g. another user's folder), so a normal install builds from a
# temporary copy of the files it needs. An editable install must use the source folder itself.
if [ $EDITABLE = 1 ]; then
    PKG="-e $SRC"
else
    BUILD="$(mktemp -d "${TMPDIR:-/tmp}/kefit_build.XXXXXX")"
    trap 'chmod -R u+w "$BUILD" 2>/dev/null; rm -rf "$BUILD"' EXIT
    cp -R "$SRC/pyproject.toml" "$SRC/README.md" "$SRC/kefit" "$BUILD/"
    chmod -R u+w "$BUILD"                 # the copy keeps the source's (possibly read-only) modes
    rm -rf "$BUILD/kefit/__pycache__"
    PKG="$BUILD"
fi
# Python 3.12: the system one if present, else (with uv) a uv-managed 3.12
UV=""
if command -v uv > /dev/null; then UV=uv; elif [ -x "$HOME/.local/bin/uv" ]; then UV="$HOME/.local/bin/uv"; fi
if [ ! -x "$PY" ]; then
    if [ -n "$UV" ]; then
        echo "$PY not found: using a uv-managed Python 3.12 (downloaded if needed)"
        PY=3.12
    else
        echo "ERROR: $PY not found. Install uv (https://docs.astral.sh/uv/), or set KEFIT_PYTHON=/path/to/python3.12"
        exit 1
    fi
fi
if [ -n "$UV" ]; then
    echo "creating $VENV with uv"
    "$UV" venv --quiet --python "$PY" "$VENV"
    "$UV" pip install --quiet --python "$VENV/bin/python" --no-deps -r requirements.txt
    "$UV" pip install --quiet --python "$VENV/bin/python" --no-deps $PKG
else
    echo "creating $VENV with python -m venv + pip"
    "$PY" -m venv "$VENV"
    "$VENV/bin/pip" install --quiet --no-deps -r requirements.txt
    "$VENV/bin/pip" install --quiet --no-deps $PKG
fi
# MDSplus is not on PyPI in a version matching the system install: link the system package
echo "$MDSPLUS_PY" > "$VENV/lib/python3.12/site-packages/mdsplus_system.pth"
"$VENV/bin/python" -c "import kefit.cli, MDSplus; print('kefit environment OK:', '$VENV')"
echo "activate with:  source $VENV/bin/activate"
