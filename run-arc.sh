#!/usr/bin/env bash
# Launch from a source checkout, including when a different version is installed.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg
mode=${1:-view}
if (($#)); then shift; fi
out=${OUT:-results/arc}
case "$mode" in
    view) exec python tools/linac-viewer/review.py --arc "$@" ;;
    preview) exec python -u -m dosimetry arc --out "${OUT:-results/arc-preview}" "$@" ;;
    run|resume)
        options=(--run --workers "${WORKERS:-6}")
        if [[ "$mode" == resume ]]; then options+=(--resume); fi
        exec python -u -m dosimetry arc --out "$out" "${options[@]}" "$@" ;;
    check) exec python -u -m dosimetry arc-check "${1:-$out}" "${@:2}" ;;
    check-demo) exec python -u -m dosimetry arc-check simulations/arc/demo --display-only ;;
    *)
        echo 'Usage: bash run-arc.sh view [arc-directory] [--seconds 12] [--snapshot frame.png]'
        echo '       bash run-arc.sh preview|run|resume [options]'
        echo '       bash run-arc.sh check [directory]   or   bash run-arc.sh check-demo'
        echo 'View defaults to the included demo. Run defaults to OUT=results/arc WORKERS=6.'
        [[ "$mode" == help || "$mode" == --help ]] || exit 1 ;;
esac
