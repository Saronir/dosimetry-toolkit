# What the synthetic head tests established

We ran the five static fields twice with the [EGSnrc source at commit bd49a47](https://github.com/nrc-cnrc/EGSnrc/tree/bd49a47aae3938f49f4100b8e018091861408b19). The stock egs_app executable and its geometry, source and scoring libraries were built locally on Linux using GNU C++ and Fortran 14.2. Both runs used the stock 700icru data. The source histogram, geometry and apertures are invented software fixtures. Neither clinical files nor measured machine data were used.

## Geometric comparison

The first run included a second, independent geometry calculation. The Python model tested ray intersections with the focused faces and all traversed rows. A C++ probe loaded the actual input deck and called EGSnrc boundary tracking. Both tested the same 100,000 finite-spot lines in each case, before any scattering or transport.

| Field | Lines with a clear path | Mismatches |
|---|---:|---:|
| Open | 38,880 | 0 |
| Offset jaws | 13,958 | 0 |
| Stepped MLC | 12,560 | 0 |
| Rotated MLC | 12,623 | 0 |
| Closed | 0 | 0 |

All 500,000 field decisions agreed. The same rays were reused across fields. This checks the implementation of the prescribed boundaries. A systematic error in the underlying prescription would require a separate reference to detect.

## Water transport

Each case ran 3,000,000 primary photon histories with each of two first RANMAR seeds, 1802 and 8127. Second seeds range from 9373 to 9377 in table order. The total is 30 million histories. All ten runs finished and produced a 49 × 49 × 40 score with the requested water boundaries, dose and fractional uncertainty arrays. The reference image below comes from seed 1802.

![Water scores from the first five runs](water.png)

| Field | Dose centroid at 20–50 mm depth for seed 1802 (mm) | Same centroid for seed 8127 (mm) | Median relative uncertainty in high-scoring voxels for seed 1802 |
|---|---:|---:|---:|
| Open | (−0.16, −0.13) | (−0.03, +0.04) | 11.4% |
| Offset jaws | (+19.87, −9.82) | (+19.85, −9.97) | 11.9% |
| Stepped MLC | (+17.88, −10.58) | (+17.90, −10.58) | 12.0% |
| Rotated MLC | (+10.66, +17.69) | (+10.78, +17.89) | 11.8% |
| Closed | (+0.55, −0.76) | (−0.62, −0.07) | 70.8% |

Centroids use the whole transverse dose map averaged over the specified slab. High-scoring voxels are at or above half of each field's own maximum voxel value. A dose centroid may differ from a nominal geometric centroid through divergence and scatter.

- The asymmetric jaw field pointed toward the intended (+20, −10) mm quadrant in both repetitions.
- Applying a physical +90° rotation to the stepped dose map before comparing to the rotated map gave Pearson r of 0.99659 and 0.99665. Applying −90° instead gave 0.09821 and 0.09160. The row axis of the array increases toward positive y, so the physical +90° comparison uses `np.rot90(a, -1)`.
- The open central depth curve peaked in the 10–15 mm bin in both runs. This is a coarse bin result for the model.
- The closed/open central slab ratio was 0.507% and 0.399% in the two samples. The score includes transport through thick tungsten and scatter. Its substantial statistical noise and the ideal solid block preclude interpreting it as a machine leakage factor.

For the two-seed comparison, the root mean square of the dose difference divided voxel by voxel by the quadrature sum of the two reported absolute standard errors ranged from 1.002 to 1.006 in the four open or partly open fields. The mask uses voxels positive in both runs whose average is at least half the maximum average in that field. Its selection and the correlation of scores across voxels limit this to a diagnostic. The closed case had only 159 eligible voxels. No fit probability or clinical acceptance criterion is implied.

## Software tests

- 127 Python tests passed with Python 3.12 and the native EGSnrc test enabled. The suite includes older DICOM and log tests on pydicom 2.4.5.
- Both CTest targets passed. The Qt viewer opened all five synthetic apertures offscreen and the C++ reader parsed all five first-run scores.
- A second geometry fixture used a point source, 900 mm SSD and a 37.5° collimator angle. All 10,000 ray decisions matched EGSnrc and the 30,000-history run returned a readable score.
- A package installation test checked the compiled probe and a 10,000-history open field using the installed command.

To rerun the suite in a configured Linux EGSnrc environment, install the testing extras and run from the toolkit root.

```bash
python -m pip install -e '.[logs,test]'
DOSIMETRY_TEST_EGS=1 python -m pytest -q
```

The [head guide](README.md) lists the exact transport commands. The raw grids, engine logs and two-seed comparison are included in the separate results archive. The smaller source package includes the versioned model, decks, aperture files and example plots. No EGSnrc installation or machine-specific binaries ship with the toolkit.
