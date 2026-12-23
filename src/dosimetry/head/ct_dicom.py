"""Classic axial CT input. Retain geometry, excluding source names, paths and UIDs."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .ct import AIR_RHO, EDGES, numbers, overlap, pack


def _dicom():
    try:
        import pydicom
    except ImportError as exc:
        raise RuntimeError("Install the CT extra with python -m pip install -e '.[ct]'") from exc
    return pydicom


def _orientation(ds):
    values = numbers(ds.ImageOrientationPatient, 6, "ImageOrientationPatient").reshape(2, 3)
    axes = np.rint(values).astype(int)
    if (
        not np.allclose(values, axes, rtol=0, atol=1e-6)
        or axes[:, 2].any()
        or not np.array_equal(axes @ axes.T, np.eye(2))
    ):
        raise ValueError(
            "Only axis-aligned axial CT is supported. Oblique slices require separate resampling."
        )
    return axes


def _header(ds):
    if (
        ds.Modality != "CT"
        or ds.SOPClassUID != _dicom().uid.CTImageStorage
        or int(getattr(ds, "NumberOfFrames", 1)) != 1
    ):
        raise ValueError("Expected classic single-frame CT Image Storage only")
    if (
        ds.SamplesPerPixel != 1
        or ds.PhotometricInterpretation != "MONOCHROME2"
        or str(getattr(ds, "RescaleType", "HU")).upper() != "HU"
        or ("RescaleType" not in ds and ds.ImageType[0] != "ORIGINAL")
    ):
        raise ValueError("Expected MONOCHROME2 CT with HU output units")
    if (
        "LOCALIZER" in ds.ImageType
        or any(k in ds for k in ("ModalityLUTSequence", "RealWorldValueMappingSequence"))
        or getattr(ds, "MultiEnergyCTAcquisition", "NO") != "NO"
    ):
        raise ValueError("Unsupported localizer, multi-energy or LUT input")
    tilt = float(getattr(ds, "GantryDetectorTilt", 0) or 0)
    if (
        getattr(ds, "AnatomicalOrientationType", "BIPED") != "BIPED"
        or not np.isfinite(tilt)
        or abs(tilt) > 1.0e-6
    ):
        raise ValueError("Unsupported anatomical orientation or gantry tilt")
    spacing = numbers(ds.PixelSpacing, 2, "PixelSpacing")
    if spacing.min() <= 0 or ds.Rows < 1 or ds.Columns < 1:
        raise ValueError("Invalid CT dimensions or pixel spacing")
    pose = _orientation(ds)
    position = numbers(ds.ImagePositionPatient, 3, "ImagePositionPatient")
    slope, intercept = numbers([ds.RescaleSlope, ds.RescaleIntercept], 2, "HU scaling")
    if slope <= 0:
        raise ValueError("CT slope must be positive")
    keys = tuple(
        str(getattr(ds, k) or "").strip()
        for k in ("StudyInstanceUID", "SeriesInstanceUID", "FrameOfReferenceUID", "SOPInstanceUID")
    )
    if not all(keys):
        raise ValueError("Missing study, series, frame or instance UID")
    return (
        (keys[:3], ds.Rows, ds.Columns, tuple(spacing), tuple(pose.ravel())),
        keys[3],
        position,
        slope,
        intercept,
    )


def _stack(directory):
    pydicom = _dicom()
    files = sorted(
        p for p in Path(directory).rglob("*") if p.is_file() and not p.name.startswith(".")
    )
    if len(files) < 2:
        raise ValueError("Provide a dedicated directory containing at least two CT slices")
    records = []
    seen = set()
    spacings = []
    for path in files:
        try:
            ds = pydicom.dcmread(path, stop_before_pixels=True)
            header = _header(ds)
        except (pydicom.errors.InvalidDicomError, AttributeError) as exc:
            raise ValueError(
                "Input includes a non-CT file or a missing required DICOM tag"
            ) from exc
        common, uid, position, *_ = header
        if "SpacingBetweenSlices" in ds:
            spacing = float(ds.SpacingBetweenSlices)
            if not np.isfinite(spacing) or spacing <= 0:
                raise ValueError("Invalid SpacingBetweenSlices")
            spacings.append(spacing)
        if records and common != records[0][2][0]:
            raise ValueError("Mixed series, frames, dimensions, spacing or orientations")
        if uid in seen:
            raise ValueError("Duplicate SOP instance")
        seen.add(uid)
        records.append((position[2], path, header))
    records.sort(key=lambda a: a[0])
    positions = np.asarray([r[2][2] for r in records])
    if np.max(abs(positions[:, :2] - positions[0, :2])) > 1.0e-3:
        raise ValueError("Slice origins drift in plane")
    step = (positions[-1, 2] - positions[0, 2]) / (len(records) - 1)
    if (
        step <= 0
        or np.any(np.diff(positions[:, 2]) <= 0)
        or not np.allclose(
            positions[:, 2],
            np.linspace(positions[0, 2], positions[-1, 2], len(records)),
            rtol=0,
            atol=1.0e-3,
        )
    ):
        raise ValueError("Duplicate positions, slice gap or irregular spacing")
    if spacings and not np.allclose(spacings, step, rtol=0, atol=1e-3):
        raise ValueError("SpacingBetweenSlices disagrees with image positions")
    return records, step


def _pixels(path, header):
    ds = _dicom().dcmread(path)
    again = _header(ds)
    if (
        again[:2] != header[:2]
        or not np.array_equal(again[2], header[2])
        or again[3:] != header[3:]
    ):
        raise ValueError("CT changed during conversion")
    raw = ds.pixel_array
    if raw.shape != (ds.Rows, ds.Columns):
        raise ValueError("Unexpected decoded CT dimensions")
    hu = raw.astype(float) * header[3] + header[4]
    padding = np.zeros(raw.shape, dtype=bool)
    if "PixelPaddingRangeLimit" in ds and "PixelPaddingValue" not in ds:
        raise ValueError("Missing pixel padding value")
    if "PixelPaddingValue" in ds:
        lo, hi = sorted(
            [
                int(ds.PixelPaddingValue),
                int(getattr(ds, "PixelPaddingRangeLimit", ds.PixelPaddingValue)),
            ]
        )
        padding = (raw >= lo) & (raw <= hi)
        hu[padding] = -1000.0
    return hu, padding


def convert(directory, folder, cal, *, iso_lps=None, centre_volume=False, pad_air=False):
    if (iso_lps is not None) == bool(centre_volume):
        raise ValueError("Choose either --iso-lps-mm X Y Z or --centre-volume")
    records, dz = _stack(directory)
    common, _, origin, _, _ = records[0][2]
    _, rows, cols, (dr, dc), axes = common
    col, row = np.asarray(axes).reshape(2, 3)
    centre = (
        origin
        + (cols - 1) * dc * col / 2
        + (rows - 1) * dr * row / 2
        + np.array([0.0, 0.0, (len(records) - 1) * dz / 2])
    )
    iso = centre if centre_volume else numbers(iso_lps, 3, "isocentre LPS mm")
    # Rigid signed permutation. Source pixel axis increases along the first IOP vector
    # for increasing column index, along the second for increasing row index.
    transpose = bool(row[0])
    sx, sy = (dr, dc) if transpose else (dc, dr)
    nx, ny = (rows, cols) if transpose else (cols, rows)
    xsign, ysign = (row[0], col[1]) if transpose else (col[0], row[1])
    x = origin[0] + np.arange(nx) * sx * xsign - iso[0]
    z = origin[1] + np.arange(ny) * sy * ysign - iso[1]
    y = iso[2] - (origin[2] + np.arange(len(records)) * dz)
    if any(a.min() - s / 2 > 0 or a.max() + s / 2 < 0 for a, s in ((x, sx), (z, sy), (y, dz))):
        raise ValueError("Isocentre outside scanned volume")
    wx, wz, wy = overlap(x, sx), overlap(z, sy), overlap(y, dz)
    coverage = wz.sum(1)[:, None, None] * wy.sum(1)[None, :, None] * wx.sum(1)[None, None, :]
    if coverage.min() < 1 - 1e-7 and not pad_air:
        raise ValueError(
            "CT does not cover the entire 205 mm cube. Choose a different centre or explicitly use --pad-air."
        )
    outside = np.clip(1 - coverage, 0, 1)
    outside[outside < 1.0e-10] = 0
    hu_out = -1000 * outside
    rho_out = AIR_RHO * outside
    ix = np.flatnonzero(wx.sum(0) > 0)
    iz = np.flatnonzero(wz.sum(0) > 0)
    valid = pad = 0
    lo, hi = np.inf, -np.inf
    # Only decode slices intersecting the cube, one plane at a time.
    for k, (_, path, header) in enumerate(records):
        if not wy[:, k].any():
            continue
        hu, mask = _pixels(path, header)
        if transpose:
            hu, mask = hu.T, mask.T
        hu = hu[np.ix_(iz, ix)]
        mask = mask[np.ix_(iz, ix)]
        rho = np.full_like(hu, AIR_RHO)
        if (~mask).any():
            rho[~mask] = cal.density(hu[~mask])
        valid += int((~mask).sum())
        pad += int(mask.sum())
        if (~mask).any():
            lo = min(lo, float(hu[~mask].min()))
            hi = max(hi, float(hu[~mask].max()))
        for values, target in ((hu, hu_out), (rho, rho_out)):
            slab = wz[:, iz] @ values @ wx[:, ix].T
            for j in np.flatnonzero(wy[:, k]):
                target[:, j, :] += slab * wy[j, k]
    if not valid:
        raise ValueError("Crop contains only padding")
    info = dict(
        shape_src=[len(records), rows, cols],
        spacing_src_mm=[float(dz), float(dr), float(dc)],
        first_centre_lps_mm=origin.tolist(),
        orientation=[int(v) for v in axes],
        isocentre_lps_mm=iso.tolist(),
        centred=bool(centre_volume),
        allow_air_padding=bool(pad_air),
        outside_fraction=float(outside.mean()),
        padding_pixels=pad,
        valid_pixels=valid,
        source_hu_range=[lo, hi],
        source_cropped=any(
            a.min() - s / 2 < EDGES[0] - 1.0e-6 or a.max() + s / 2 > EDGES[-1] + 1.0e-6
            for a, s in ((x, sx), (z, sy), (y, dz))
        ),
    )
    return pack(folder, cal, hu_out, rho_out, info)
