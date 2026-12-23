"""Water-only EGSnrc transport behind the matched TrueBeam research head."""

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from ..head.deck import block, geo, xyz
from ..head.transport import digest, write_json
from .a19 import box, chamber_media, transport
from .collimation import ALLOY, Field
from .matched import Study
from .matched_run import INPUT, directory
from .matched_run import manifest as matched_manifest
from .reference import read_json
from .truebeam import Beam, inspect, source

SCORER = Path(__file__).with_name("water_score.cpp")
SCHEMA = "dosimetry.water_study.iaea.v1"


@dataclass(frozen=True)
class Water:
    study: Study
    pitch: int = 2
    dz: int = 2
    match_hash: str | None = None

    additional: tuple[Study, ...] = ()
    vr: tuple[int, int] | None = None

    @property
    def studies(self):
        return (self.study,) + self.additional

    @property
    def njobs(self):
        return self.study.repeats * len(self.studies)

    @property
    def parts(self):
        return "+".join(s.beam.part for s in self.studies)

    def job(self, index):
        if not 0 <= index < self.njobs:
            raise ValueError("Unknown water job")
        j, part = divmod(index, len(self.studies))
        return self.studies[part], j

    def seeds(self, index):
        study, j = self.job(index)
        return study.seeds(j)

    def __post_init__(self):
        if self.study.beam is None or self.study.xcse != 1 or self.study.repeats < 2:
            raise ValueError(
                "Use a TrueBeam water study with at least two disjoint repeats per part"
            )
        if self.vr is not None and (
            len(self.vr) != 2
            or any(
                type(n) is not int or not 1 <= n <= cap
                for n, cap in zip(self.vr, (64, 128))
            )
        ):
            raise ValueError("Use integer split 1..64 and XCSE 1..128")
        for key in ("index", "sha256"):
            if len({getattr(s.beam, key) for s in self.studies}) != len(self.studies):
                raise ValueError("Duplicate phase-space part or binary")
        for k, other in enumerate(self.additional, 1):
            if (
                other
                != replace(
                    self.study,
                    beam=other.beam,
                    seed=self.study.seed + k * self.study.repeats,
                )
                or other.beam.field != self.study.beam.field
                or other.beam.offset != self.study.beam.offset
            ):
                raise ValueError("Inconsistent water study parts or seeds")
        if any(
            type(v) != int or v not in (1, 2, 3, 4, 5) for v in (self.pitch, self.dz)
        ):
            raise ValueError("Use a 1, 2, 3, 4 or 5 mm grid")

    @property
    def xy(self):
        # Exact central voxel, partial outer voxels at the walls.
        pos = np.r_[np.arange(self.pitch / 2, 150.0, self.pitch), 150.0]
        return np.r_[-pos[::-1], pos]

    @property
    def depth(self):
        return np.arange(0.0, 301.0, self.dz)

    @property
    def shape(self):
        return (len(self.depth) - 1,) + (len(self.xy) - 1,) * 2

    def metadata(self):
        meta = matched_manifest(self.study)
        data = {
            "schema": SCHEMA,
            "settings": meta["settings"],
            "source": meta["source"],
            "matched_summary_sha256": self.match_hash,
            "pitch_mm": self.pitch,
            "dz_mm": self.dz,
            "scorer_sha256": digest(SCORER),
            "phantom_mm": [300, 300, 300],
            "research_only": True,
        }

        if self.additional:
            data["additional"] = [
                matched_manifest(s)["settings"] for s in self.additional
            ]
        if self.vr is not None:
            data["variance_reduction"] = {
                "split": self.vr[0],
                "xcse": self.vr[1],
                "code": {
                    name: digest(SCORER.with_name(name))
                    for name in ("water_vr.cpp", "water_vr.macros")
                },
            }
        if self.additional or self.vr:
            data["schema"] = SCHEMA[:-1] + "2"
        return data

    def render(self, i):
        s, i = self.job(i)
        a, b = s.seeds(i)
        start, stop = s.interval(i)
        geometry = block(
            "geometry definition",
            box("world", "80 80 140", "air", -45),
            xyz("water", self.xy, self.xy, self.depth - 100.0, "water"),
            *s.beam.field.geometry(),
            geo(
                "linac",
                "genvelope",
                "base geometry = world",
                "inscribed geometries = water y_jaw x_jaw mlc",
                "new indexing style = 1",
            ),
            "simulation geometry = linac",
        )
        return (
            "\n\n".join(
                [
                    f"# Water 6X | part {s.beam.part} | records [{start},{stop}) | {s.beam.sha256}",
                    block("run control", f"ncase = {s.histories}", "nbatch = 10"),
                    block(
                        "rng definition", "type = ranmar", f"initial seeds = {a} {b}"
                    ),
                    geometry,
                    chamber_media(block("alloy", f"density correction file = {ALLOY}")),
                    source(),
                    transport(),
                ]
            )
            + "\n"
        )


def _parse(settings):
    b = settings["beam"]
    beam = Beam(**{**b, "field": Field(**b["field"])})
    return Study(**{**settings, "beam": beam})


def from_source(
    path,
    *,
    match=None,
    field=None,
    offset=None,
    records=1_000_000,
    repeats=8,
    seed=11011,
    pitch=2,
    dz=2,
    split=None,
    xcse=None,
):
    cube = 4.0
    if match is not None:
        if field is not None:
            raise ValueError("Cannot override the field of a matched A19 run")
        doc = read_json(match)
        if doc.get("schema") != "dosimetry.a19_result.iaea.v1":
            raise ValueError("Expected a TrueBeam A19 summary.json")
        other = _parse(doc["settings"])
        if doc["source"] != matched_manifest(other)["source"]:
            raise ValueError(
                "Incompatible A19 source coordinates, intervals or head model"
            )
        field = other.beam.field
        cube = other.cube_mm
        if offset is None:
            offset = other.beam.offset
    paths = path if isinstance(path, (tuple, list)) else (path,)
    if not paths:
        raise ValueError("Supply at least one phase-space file")
    beams = [
        inspect(f, offset=1 if offset is None else offset, field=field)[0]
        for f in paths
    ]
    if match is not None:
        beams.sort(key=lambda b: b.index != other.beam.index)
    beam = beams[0]
    if match is not None and any(
        getattr(beam, key) != getattr(other.beam, key)
        for key in ("index", "records", "sha256", "header_sha256")
    ):
        raise ValueError("IAEA source pair differs from the A19 run")
    s = Study(
        histories=records,
        repeats=repeats,
        seed=seed,
        xcse=1,
        cube_mm=cube,
        energy_mev=None,
        beam=beam,
    )
    additional = tuple(
        replace(s, beam=b, seed=seed + k * repeats) for k, b in enumerate(beams[1:], 1)
    )
    vr = (
        None
        if split is None and xcse is None
        else (1 if split is None else split, 1 if xcse is None else xcse)
    )
    return Water(s, pitch, dz, digest(match) if match else None, additional, vr)


def restore(out):
    meta = read_json(out / "study.json")
    if meta.get("schema") not in (SCHEMA, SCHEMA[:-1] + "2"):
        raise ValueError("Expected a water study")
    vr = meta.get("variance_reduction")
    w = Water(
        _parse(meta["settings"]),
        meta["pitch_mm"],
        meta["dz_mm"],
        meta["matched_summary_sha256"],
        tuple(_parse(settings) for settings in meta.get("additional", [])),
        (vr["split"], vr["xcse"]) if vr else None,
    )
    if w.metadata() != meta:
        raise ValueError("Changed water model, scorer, or study metadata")
    return w


def prepare(w, out):
    from .matched_plot import collimation

    out.mkdir(parents=True, exist_ok=False)
    for i in range(w.njobs):
        folder = directory(out, i)
        folder.mkdir()
        (folder / INPUT).write_text(w.render(i))
    write_json(out / "study.json", w.metadata())
    collimation(out / "collimation.png", w.study.beam.field)
