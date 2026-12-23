#!/usr/bin/env bash
# Load this checkout even if another toolkit version is installed.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg
out=${OUT:-results/mlc-sampling}
mode=${1:-help}
if (($#)); then shift; fi
case "$mode" in
    preview) exec python -u -m dosimetry mlc-sampling --out "$out" "$@" ;;
    run|resume)
        options=(--run --workers "${WORKERS:-6}")
        if [[ "$mode" == resume ]]; then options+=(--resume); fi
        exec python -u -m dosimetry mlc-sampling --out "$out" "${options[@]}" "$@" ;;
    check|plot)
        options=()
        if [[ "$mode" == plot ]]; then options+=(--plot); fi
        exec python -u -m dosimetry mlc-sampling-check "${1:-$out}" "${options[@]}" ;;
    help|--help|-h)
        echo "Usage: bash run-mlc-sampling.sh preview|run|resume|check|plot [options]"
        echo "Defaults: OUT=results/mlc-sampling WORKERS=6"
        exec python -m dosimetry mlc-sampling --help ;;
    *) echo "Unknown mode. See bash run-mlc-sampling.sh help" >&2; exit 2 ;;
esac
