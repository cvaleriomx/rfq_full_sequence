#!/usr/bin/env bash
# Minimal TRANSOPTR runner for an already compiled installation.
set -eu
src="${TRANSOPTR_SRC:-$HOME/work1/transoptr-master/src}"
if ! [ -d "$src" ]; then
    echo "Set TRANSOPTR_SRC to the directory containing the compiled TRANSOPTR objects" >&2
    exit 1
fi
"${FC:-gfortran}" -std=legacy -finit-local-zero -o optr sy.f "$src"/*.o
exec ./optr
