"""Command line for the TrueBeam water validation study."""

from pathlib import Path

from .collimation import Field
from .reference import read_json
from .water import from_source, prepare, restore
from .water_analysis import analyze, options
from .water_run import execute


def register_water(sub):
    from .water_benchmark import register_benchmark

    register_benchmark(sub)
    p = sub.add_parser(
        "water-study",
        allow_abbrev=False,
        help="TrueBeam 6X water PDD, profiles, LCPE and source visibility",
        description="Prepare an isolated static research study. Use --run to transport and plot.",
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--run", action="store_true", help="Prepare, transport and analyze"
    )
    mode.add_argument(
        "--resume", action="store_true", help="Finish missing jobs and analyze"
    )
    mode.add_argument(
        "--analyze",
        action="store_true",
        help="Rebuild reports offline with no new transport",
    )
    p.add_argument("--out", type=Path, required=True, help="Study directory")
    p.add_argument("--workers", type=int, default=1, help="Concurrent transport jobs")
    new = p.add_argument_group("New study")
    new.add_argument(
        "--split", type=int, help="Directional photon splitting factor, default 1"
    )
    new.add_argument("--xcse", type=int, help="Water XCSE factor, default 1")
    new.add_argument(
        "--truebeam",
        type=Path,
        nargs="+",
        help="IAEA TrueBeam 6 MV binary, header or common stem",
    )
    new.add_argument(
        "--match",
        type=Path,
        help="Verify phase-space pair and inherit field, default offset and cube from A19 summary.json",
    )
    new.add_argument(
        "--jaws-mm",
        type=float,
        nargs=4,
        metavar=("X1", "X2", "Y1", "Y2"),
        help="At SAD, default centered 100 x 100 mm",
    )
    new.add_argument(
        "--leaves", type=Path, help="JSON array of 60 tip pairs at SAD, default parked"
    )
    new.add_argument(
        "--records", type=int, help="Records per job, multiple of 100 (default 1000000)"
    )
    new.add_argument(
        "--repeats", type=int, help="Disjoint jobs per part (default 8, minimum 2)"
    )
    new.add_argument("--offset", type=int, help="First usable record index (default 1)")
    new.add_argument("--seed", type=int, help="First RANMAR seed (default 11011)")
    new.add_argument(
        "--pitch-mm",
        dest="pitch",
        type=int,
        help="Lateral spacing 1 to 5 mm (default 2)",
    )
    new.add_argument(
        "--dz-mm", dest="dz", type=int, help="Depth spacing 1 to 5 mm (default 2)"
    )
    a = p.add_argument_group("Analysis options, reusable offline")
    a.add_argument(
        "--depths-mm",
        nargs="+",
        type=float,
        help="Profile depths (default 15 50 100 150 200 250). Scan depths added automatically.",
    )
    a.add_argument(
        "--width-mm",
        type=float,
        default=10.0,
        help="PDD square side and cross-profile strip width (default 10)",
    )
    a.add_argument(
        "--slab-mm",
        type=float,
        default=8.0,
        help="Full profile depth bin thickness (default 8)",
    )
    quality = a.add_mutually_exclusive_group()
    quality.add_argument(
        "--tpr2010", type=float, help="Independent TPR20,10 fraction for TG-155"
    )
    quality.add_argument(
        "--dd10x", type=float, help="Independent photon-only %%dd(10)x in percent"
    )
    a.add_argument("--beam", type=Path, help="Comparator beam metadata JSON")
    a.add_argument("--scans", type=Path, help="Normalized toolkit scan CSV")
    a.add_argument(
        "--report",
        type=Path,
        help="Report directory, default OUT/report or OUT/comparison with scans",
    )
    a.add_argument(
        "--export-grid",
        action="store_true",
        help="Also export pooled water.3ddose and grid.json",
    )

    def command(args):
        params = {
            key: getattr(args, key)
            for key in (
                "truebeam",
                "match",
                "leaves",
                "jaws_mm",
                "records",
                "repeats",
                "offset",
                "seed",
                "pitch",
                "dz",
                "split",
                "xcse",
            )
            if getattr(args, key) is not None
        }
        out = args.out
        analysis = {
            "depths": args.depths_mm,
            "width": args.width_mm,
            "slab": args.slab_mm,
            "tpr": args.tpr2010,
            "dd10x": args.dd10x,
            "beam_file": args.beam,
            "scans": args.scans,
        }
        try:
            if args.analyze or args.resume:
                if params:
                    raise ValueError(
                        "Resume and analysis use saved transport settings. Omit new-study flags."
                    )
                w = restore(out)
            else:
                if not args.truebeam:
                    raise ValueError("Supply --truebeam for a new water study")
                if args.workers < 1 or args.workers > 64:
                    raise ValueError("Use 1 to 64 workers")
                if out.exists():
                    raise ValueError(
                        "Output already exists. Use --resume, --analyze or a new --out"
                    )
                field = None
                if args.jaws_mm or args.leaves:
                    field = Field(
                        params.pop("jaws_mm", Field().jaws_mm),
                        read_json(params.pop("leaves"))
                        if args.leaves
                        else Field().tips_mm,
                    )
                params.setdefault("split", 1)
                params.setdefault("xcse", 1)
                w = from_source(params.pop("truebeam"), field=field, **params)
            options(w, **analysis)
            if not (args.analyze or args.resume):
                prepare(w, out)
                if not args.run:
                    print(
                        f"Staged {w.njobs} disjoint water jobs in {out}. Use --resume to run."
                    )
                    return
            if not args.analyze:
                execute(w, out, args.workers)
            report = args.report or out / ("comparison" if args.scans else "report")
            result = analyze(
                out, report=report, export_grid=args.export_grid, **analysis
            )
            print(
                f"Research only | {result['records']:,} records | {len(result['depths_mm'])} profile depths | {report}"
            )
            if fit := result["peak_fit"]:
                print(
                    f"Fitted dmax {fit['dmax_mm']:g} ± {fit['u_dmax_mm']:.2f} mm | 95% bootstrap interval {fit['percentile_95_mm'][0]:.2f}–{fit['percentile_95_mm'][1]:.2f} mm"
                )
            if result["pdd_100_pct"] is not None:
                print(
                    f"Sampled dmax {result['sampled_dmax_mm']:g} mm, PDD(100 mm) {result['pdd_100_pct']:.2f} ± {result['u_pdd_100_pp']:.2f} pp"
                )
            for row in result["clearance"]:
                if row["region"] == "CAX" and row["depth_mm"] == 100:
                    print(
                        f"100 mm depth | CAX to nearest geometric edge {row['min_geometric_clearance_mm']:.2f} mm | {row['screen']}"
                    )
            for row in result["occlusion"]["cax"]:
                if row["depth_mm"] == 100:
                    n = result["occlusion"]["photons_in_1_2_3mm_cores"][1]
                    print(
                        f"Apparent CAX source at 100 mm | {row['classification']} | {n:,} photons in 2 mm core"
                    )
            print(f"rLCPE {result['r_lcpe_mm']:.2f} mm | {result['quality']}")
            for warning in result["warnings"]:
                print("• " + warning)
        except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
            p.error(str(exc))

    p.set_defaults(func=command)
