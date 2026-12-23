#!/usr/bin/env bash
# Use this checkout. Only the built-in example is selected implicitly.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg
mode=${1:-view}
if (($#)); then shift; fi
demo=simulations/ct/demo
target=${OUT:-results/ct-arc}
case "$mode" in
    view)
        source_dir=$demo
        if (($#)) && [[ $1 != -* ]]; then source_dir=$1; shift; fi
        exec python tools/linac-viewer/review.py --arc "$source_dir" "$@" ;;
    make-demo)
        source_dir=${1:-results/ct-input}
        python -m dosimetry ct-demo --out "$source_dir/dicom"
        python -m dosimetry ct-calibrate --dicom "$source_dir/dicom" --reference simulations/ct/inserts.json --out "$source_dir/fit"
        exec python -m dosimetry ct-phantom --dicom "$source_dir/dicom" --centre-volume \
            --calibration "$source_dir/fit/calibration.json" --out "$source_dir/prepared" ;;
    calibrate) exec python -m dosimetry ct-calibrate --out "${OUT:-results/ct-fit}" "$@" ;;
    import)
        exec python -m dosimetry ct-phantom --out "${OUT:-results/ct-phantom}" "$@" ;;
    preview|run)
        phantom=${PHANTOM:-$demo}
        args=(--phantom "$phantom")
        if [[ "$mode" == run ]]; then
            args+=(--run --workers "${WORKERS:-6}")
        else
            target=${OUT:-results/ct-preview}
        fi
        exec python -u -m dosimetry arc --out "$target" "${args[@]}" "$@" ;;
    resume) exec python -u -m dosimetry arc --out "$target" --run --resume --workers "${WORKERS:-6}" "$@" ;;
    compare) exec python simulations/ct/compare.py "$@" ;;
    check) exec python -m dosimetry arc-check "${1:-$target}" "${@:2}" ;;
    check-demo) exec python -m dosimetry arc-check "$demo" --display-only ;;
    check-phantom) exec python -m dosimetry ct-check "${1:-results/ct-phantom}" ;;
    *) echo 'Usage: bash run-ct.sh view [arc-directory] [--layer overlay|hu|density|material|dose]'
       echo '       bash run-ct.sh make-demo [new-directory]'
       echo '       bash run-ct.sh calibrate --dicom DIR --reference FILE'
       echo '       bash run-ct.sh import --dicom DIR --calibration FILE (--centre-volume | --iso-lps-mm X Y Z)'
       echo '       PHANTOM=results/ct-phantom bash run-ct.sh preview|run [--steps 48 --histories 400000]'
       echo '       bash run-ct.sh resume|check|check-demo|check-phantom|compare'
       echo 'View, preview and run default to the included synthetic phantom. Use OUT for new results.'
       [[ "$mode" == help || "$mode" == --help ]] || exit 1 ;;
esac
