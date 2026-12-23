"""Import the *cylindrical* 2011 IAEA TrueBeam 6 MV release, in cm and MeV.

The distributed files have no primary identifiers. Each disposable native
source uses consecutive, equal-sized batches as the statistical units.
The input pair is always read-only. No projection, angular cut or recycling.
"""

import hashlib
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..head.deck import block
from ..head.transport import digest
from ..phase_space import DTYPE
from .collimation import Field

# Published byte counts, in IAEA_INDEX order 700..705. $CHECKSUM is a length.
PUBLISHED = (1309442500, 1309605600, 1307564225, 1311933325, 1303510450, 1311278650)
PRIMARY = 1147392000
BATCH = 100
CHUNK = 200_000
SPECIES = ("PHOTONS", "ELECTRONS", "POSITRONS")
SOURCE = "tb6x"


@dataclass(frozen=True)
class Beam:
    path: str
    index: int
    records: int
    sha256: str
    header_sha256: str
    offset: int
    field: Field

    def __post_init__(self):
        if (
            type(self.index) is not int
            or not 700 <= self.index <= 705
            or type(self.records) is not int
            or self.records * 25 != PUBLISHED[self.index - 700]
            or type(self.offset) is not int
            or not 1 <= self.offset < self.records
            or not isinstance(self.field, Field)
            or not Path(self.path).is_absolute()
            or Path(self.path).suffix != ".IAEAphsp"
            or not all(
                re.fullmatch("[a-f0-9]{64}", v)
                for v in (self.sha256, self.header_sha256)
            )
        ):
            raise ValueError(
                "Invalid TrueBeam source metadata, field or offset (minimum 1)"
            )

    def verify(self):
        data = Path(self.path)
        if (
            digest(data.with_suffix(".IAEAheader")) != self.header_sha256
            or digest(data) != self.sha256
        ):
            raise ValueError("The IAEA source pair has changed since staging")

    @property
    def part(self):
        return f"{self.index - 699:02d}"


def _header(path):
    if not 0 < path.stat().st_size <= 65536:
        raise ValueError("Invalid IAEA header size")
    entries = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.partition("//")[0].strip()
        if not line:
            continue
        if line.startswith("$") and line.endswith(":"):
            key = line[1:-1]
            if key in entries:
                raise ValueError(f"Duplicate header section {key}")
            entries[key] = []
        elif entries:
            entries[key].append(line)
        else:
            raise ValueError(
                "Expected the IAEA header. Check for a browser challenge page."
            )

    def get(name):
        if not entries.get(name):
            raise ValueError(f"Missing IAEA {name}")
        return " ".join(entries[name])

    def number(name):
        return int(get(name))

    index = number("IAEA_INDEX")
    if (
        not 700 <= index <= 705
        or not re.search(
            r"TrueBeam\s+6\s*MV photon beam, cylindrical", get("TITLE"), re.IGNORECASE
        )
        or "above the movable upper jaws" not in get("FIELD_SIZE").lower()
        or "parallel to the upper jaws"
        not in get("COORDINATE_SYSTEM_DESCRIPTION").lower()
        or number("FILE_TYPE") != 0
        or number("RECORD_LENGTH") != DTYPE.itemsize
        or number("BYTE_ORDER") != 1234
        or float(get("RECORD_CONSTANT")) != 1.0
        or list(map(int, get("RECORD_CONTENTS").split())) != [1, 1, 1, 1, 1, 1, 0, 0, 0]
    ):
        raise ValueError(
            "Expected the cylindrical 25-byte IAEA TrueBeam 6 MV data, parts 01–06"
        )
    size = number("CHECKSUM")
    counts = [number(key) for key in SPECIES]
    # The published PARTICLES is one larger than the number of whole records.
    if (
        size != PUBLISHED[index - 700]
        or size % 25
        or number("ORIG_HISTORIES") != PRIMARY
        or number("PARTICLES") != size // 25 + 1
        or sum(counts) != number("PARTICLES")
    ):
        raise ValueError(
            "Header disagrees with the published size or counts for this part"
        )
    return index, size, counts


def _chunks(path, offset, n):
    with path.open("rb") as src:
        src.seek(offset * DTYPE.itemsize)
        while n:
            count = min(n, CHUNK)
            rows = np.fromfile(src, dtype=DTYPE, count=count)
            if len(rows) != count:
                raise ValueError("Short phase-space read")
            yield rows
            n -= count


def inspect(path, *, offset=1, field=None):
    """Check the full data, including records beyond this run. Return provenance and a scan."""
    if field is None:
        field = Field()
    data = Path(path).expanduser().absolute()
    if data.suffix in (".IAEAheader", ""):
        data = data.with_suffix(".IAEAphsp")
    if data.suffix != ".IAEAphsp":
        raise ValueError("Supply the downloaded .IAEAphsp, .IAEAheader or common stem")
    header = data.with_suffix(".IAEAheader")
    idx, size, declared = _header(header)
    if data.stat().st_size != size:
        raise ValueError(
            f"IAEA part {idx - 699:02d} needs {size:,} bytes. Check download and header pairing."
        )
    total = size // DTYPE.itemsize
    h = hashlib.sha256()
    counts = np.zeros(4, dtype=np.int64)
    first = None
    backward = flags = grazing = 0
    photon_energy = 0.0
    zmin, zmax = math.inf, -math.inf
    for rows in _chunks(data, 0, total):
        h.update(rows)
        if first is None:
            first = int(rows["type"][0])
            # The first particle of this series has demonstrated type corruption.
            # Reserve record zero for every run, even if the code happens to be valid.
            rows = rows[1:]
        q = np.abs(rows["type"].astype(np.int16))
        if np.any((q < 1) | (q > 3)):
            raise ValueError("Unexpected particle type after the reserved first record")
        counts += np.bincount(q, minlength=4)
        flags += int(np.count_nonzero(rows["E"] < 0))
        backward += int(np.count_nonzero(rows["type"] < 0))
        e, x, y, z, u, v = (rows[k] for k in ("E", "x", "y", "z", "u", "v"))
        if (
            not all(np.isfinite(a).all() for a in (e, x, y, z, u, v))
            or np.any((e <= 0) | (e > 6.5))
            or np.max(np.abs(x)) > 30.4
            or np.max(np.abs(y)) > 30.1
            or z.min() < 17.7
            or z.max() > 27.4
        ):
            raise ValueError(
                "Invalid 6X coordinates, energy or unexpected primary flags"
            )
        photon_energy += float(e[q == 1].sum(dtype=float))
        r2 = u.astype(float) ** 2 + v.astype(float) ** 2
        if np.any(r2 > 1.000002):
            raise ValueError("Nonphysical IAEA direction cosines")
        grazing += int(np.count_nonzero(r2 >= 1))
        zmin, zmax = min(zmin, float(z.min())), max(zmax, float(z.max()))
    if not counts[1] or np.any(abs(counts[1:] - declared) > 3):
        raise ValueError("Particle populations disagree with the header")
    beam = Beam(str(data), idx, total, h.hexdigest(), digest(header), offset, field)
    return beam, {
        "part": beam.part,
        "size_bytes": size,
        "note": "Published count exceeds the binary by one. The first record is reserved. No primary IDs.",
        "mean_photon_energy_MeV_after_first": photon_energy / int(counts[1]),
        "records": total,
        "declared_particles": total + 1,
        "original_primaries": PRIMARY,
        "reserved_first_type": first,
        "counts_after_first": dict(zip(SPECIES, counts[1:].tolist())),
        "negative_w_after_first": backward,
        "near_tangent_after_first": grazing,
        "history_flags_after_first": flags,
        "z_cm_after_first": [zmin, zmax],
        "sha256": beam.sha256,
        "header_sha256": beam.header_sha256,
    }


def source():
    # Axial rotation is exact in the batch copy. Translate in double precision
    # here rather than rounding the shifted z coordinate to a four-byte float.
    return block(
        "source definition",
        block(
            "source",
            "name = cylindrical",
            "library = iaea_phsp_source",
            f"iaea phase space file = {SOURCE}",
            "particle type = all",
        ),
        block(
            "source",
            "name = downstream",
            "library = egs_transformed_source",
            "source name = cylindrical",
            block("transformation", "translation = 0 0 -110"),
        ),
        "simulation source = downstream",
    )


def _job_header(n, counts, energies, bounds):
    # Local normalization is one unit per input record. Do not pass the
    # original upstream electron count to the temporary subset.
    fields = dict(
        IAEA_INDEX=0,
        TITLE="Local 6X record batches",
        FILE_TYPE=0,
        CHECKSUM=n * 25,
        RECORD_CONTENTS="1\n1\n1\n1\n1\n1\n0\n0\n0",
        RECORD_CONSTANT=1,
        RECORD_LENGTH=25,
        BYTE_ORDER=1234,
        ORIG_HISTORIES=n,
        PARTICLES=n,
        **dict(zip(SPECIES, counts)),
        TRANSPORT_PARAMETERS="See input manifest",
        MONTE_CARLO_CODE_VERSION="Geant4",
        MACHINE_TYPE="TrueBeam 6MV",
        GLOBAL_PHOTON_ENERGY_CUTOFF=0.001207,
        GLOBAL_PARTICLE_ENERGY_CUTOFF=0.0001,
        COORDINATE_SYSTEM_DESCRIPTION="cm from target, rotated into toolkit axes",
        BEAM_NAME="6X",
        FIELD_SIZE="Above jaws",
        NOMINAL_SSD="100 cm",
        MC_INPUT_FILENAME="Local slice",
        VARIANCE_REDUCTION_TECHNIQUES="None at source",
        INITIAL_SOURCE_DESCRIPTION="Cylindrical input records, unit weights",
        PUBLISHED_REFERENCE="Phys Med Biol 55 N211",
        AUTHORS="Constantin et al",
        INSTITUTION="See original header",
        LINK_VALIDATION="See original header",
        ADDITIONAL_NOTES=f"Statistical batches of {BATCH} records, no original primary IDs",
        STATISTICAL_INFORMATION_PARTICLES="\n".join(
            f"{num} 1 1 {s / max(num, 1):.9g} {lo if num else 0:.9g} {hi:.9g} {name}"
            for name, num, (s, lo, hi) in zip(SPECIES, counts, energies)
        ),
        STATISTICAL_INFORMATION_GEOMETRY="\n".join(
            f"{lo:.10g} {hi:.10g}" for lo, hi in bounds
        ),
    )
    return "".join(f"${key}:\n{v}\n\n" for key, v in fields.items())


def stage(beam, start, n, folder):
    """Write a bounded scratch IAEA pair for the installed native plugin."""
    if (
        sys.byteorder != "little"
        or start < 1
        or start + n > beam.records
        or n <= 0
        or n % BATCH
    ):
        raise ValueError("Need complete record batches within one little-endian source")
    counts = [0] * 3
    energies = [[0.0, math.inf, 0.0] for _ in SPECIES]
    bounds = [[math.inf, -math.inf] for _ in SPECIES]
    out = folder / (SOURCE + ".IAEAphsp")
    written = 0
    with out.open("xb") as dst:
        for rows in _chunks(Path(beam.path), start, n):
            q = np.abs(rows["type"])
            for i in range(3):
                e = rows["E"][q == i + 1]
                if e.size:
                    counts[i] += int(e.size)
                    s, lo, hi = energies[i]
                    energies[i] = [
                        s + float(e.sum(dtype=float)),
                        min(lo, float(e.min())),
                        max(hi, float(e.max())),
                    ]
            # Header +X is parallel to upper-jaw travel. Map it to toolkit +Y.
            for a, b in (("x", "y"), ("u", "v")):
                rows[a], rows[b] = -rows[b], rows[a].copy()
            for i, key in enumerate(("x", "y", "z")):
                lo, hi = bounds[i]
                bounds[i] = [
                    min(lo, float(rows[key].min())),
                    max(hi, float(rows[key].max())),
                ]
            # The native reader increments its statistical counter on negative E.
            # These markers identify **blocks**, never inferred primary histories.
            rows["E"][(-written) % BATCH :: BATCH] *= -1
            written += len(rows)
            rows.tofile(dst)
    if sum(counts) != n or out.stat().st_size != 25 * n:
        raise ValueError("Incomplete native source")
    out.with_suffix(".IAEAheader").write_text(_job_header(n, counts, energies, bounds))
    return {
        "start_record": start,
        "stop_record": start + n,
        "counts": dict(zip(SPECIES, counts)),
        "input_sha256": beam.sha256,
        "slice_sha256": digest(out),
    }
