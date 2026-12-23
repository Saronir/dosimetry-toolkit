"""Generate a small, fully artificial, classic CT test series for offline round trips."""

from pathlib import Path

import numpy as np

from .ct_dicom import _dicom


def make_demo(path):
    pydicom = _dicom()
    from pydicom.dataset import FileDataset, FileMetaDataset
    from pydicom.uid import CTImageStorage, ExplicitVRLittleEndian, generate_uid

    path = Path(path)
    path.mkdir(parents=True, exist_ok=False)
    study, series, frame = [generate_uid() for _ in range(3)]
    # Non-square pixels, shifted origin, alternating signed rescale settings and
    # reverse file ordering exercise geometry and radiometry independently.
    nz, ny, nx = 84, 108, 136
    dz, dr, dc = 2.5, 2.0, 1.6
    x = (np.arange(nx) - (nx - 1) / 2) * dc
    p = (np.arange(ny) - (ny - 1) / 2) * dr
    xx, pp = np.meshgrid(x, p)
    for k in range(nz):
        z = (k - (nz - 1) / 2) * dz
        hu = np.full_like(xx, -1000, dtype=np.int16)
        inside = (xx**2 + pp**2 < 92**2) & (abs(z) < 90)
        hu[inside] = 0
        if abs(z) < 80:
            for a, b, r, h in [
                (-33, -6, 20, -740),
                (28, 11, 16, 900),
                (6, -44, 14, 60),
                (-8, 47, 12, -1000),
                (54, -33, 10, -500),
                (-52, 37, 9, 450),
            ]:
                hu[((xx - a) ** 2 + (pp - b) ** 2) <= r**2] = h
        # A superior marker breaks symmetry along the slice axis.
        if 30 < z < 60:
            hu[(xx - 8) ** 2 + (pp + 12) ** 2 <= 10**2] = 900
        meta = FileMetaDataset()
        meta.TransferSyntaxUID = ExplicitVRLittleEndian
        meta.MediaStorageSOPClassUID = CTImageStorage
        meta.MediaStorageSOPInstanceUID = generate_uid()
        file = path / f"slice-{nz - k:03d}.dcm"
        ds = FileDataset(str(file), {}, file_meta=meta, preamble=b"\x00" * 128)
        ds.SOPClassUID = CTImageStorage
        ds.SOPInstanceUID = meta.MediaStorageSOPInstanceUID
        ds.PatientName = "SYNTHETIC^TEST"
        ds.PatientID = "OFFLINE-PHANTOM"
        ds.PatientBirthDate = ""
        ds.PatientSex = ""
        ds.StudyID = "1"
        ds.StudyInstanceUID = study
        ds.SeriesInstanceUID = series
        ds.FrameOfReferenceUID = frame
        ds.StudyDate = "20250101"
        ds.StudyTime = "000000"
        ds.AccessionNumber = ""
        ds.SeriesNumber = 1
        ds.InstanceNumber = nz - k
        ds.Modality = "CT"
        ds.PatientPosition = "HFS"
        ds.ImageType = ["DERIVED", "SECONDARY", "AXIAL"]
        ds.ImageOrientationPatient = [1, 0, 0, 0, 1, 0]
        ds.ImagePositionPatient = [round(float(x[0] + 12), 4), float(p[0] - 8), z + 25]
        ds.PixelSpacing = [dr, dc]
        ds.SliceThickness = dz
        ds.SpacingBetweenSlices = dz
        ds.Rows = ny
        ds.Columns = nx
        ds.SamplesPerPixel = 1
        ds.PhotometricInterpretation = "MONOCHROME2"
        ds.BitsAllocated = 16
        ds.BitsStored = 16
        ds.HighBit = 15
        ds.PixelRepresentation = 1
        slope, intercept = (1, -1024) if k % 2 else (2, -100)
        ds.RescaleType = "HU"
        ds.RescaleSlope = slope
        ds.RescaleIntercept = intercept
        ds.PixelData = ((hu - intercept) // slope).astype("<i2").tobytes()
        if int(pydicom.__version__.split(".")[0]) >= 3:
            ds.save_as(file, enforce_file_format=True)
        else:
            ds.is_little_endian = True
            ds.is_implicit_VR = False
            ds.save_as(file, write_like_original=False)
