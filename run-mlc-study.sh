#!/usr/bin/env bash
# Use this checkout directly, even when a different version is installed in conda.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg
out=${OUT:-results/mlc-study}
mode=${1:-help}
if (($#)); then shift; fi
case "$mode" in
    preview) exec python -m dosimetry motion-study --out "$out" "$@" ;;
    run|resume)
        options=(--run --workers "${WORKERS:-6}")
        if [[ "$mode" == resume ]]; then options+=(--resume); fi
        if ! command -v egs_app >/dev/null; then
            echo 'Source your EGSnrc setup and check that egs_app is on PATH.' >&2
            exit 1
        fi
        exec python -u -m dosimetry motion-study --out "$out" "${options[@]}" "$@"
        ;;
    check) exec python -u -m dosimetry motion-study-check "${1:-$out}" ;;
    view) exec python tools/linac-viewer/review.py --motion "${1:-bands}" "${@:2}" ;;
    *) echo "Usage: bash run-mlc-study.sh preview|run|resume|check|view [options]"
       echo "Defaults: OUT=results/mlc-study WORKERS=6. Use preview --help for the study design."
       [[ "$mode" == help || "$mode" == --help ]] || exit 1 ;;
esac
