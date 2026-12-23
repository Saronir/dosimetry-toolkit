# Reference water dose and the Exradin A19

This research workflow links a measured photon output to **one static reference field**. Independently, it can export an A19 geometry for an EGSnrc air-cavity experiment. No clinical output, certificate or treatment unit data ship with the toolkit. The demo uses fabricated readings and scans. No machine parameters are fitted.

## Run the example

From the repository root with Python 3.10+ and the toolkit dependencies, choose new output directories each time.

```bash
export PYTHONPATH="$PWD/src"
python -m dosimetry beam-reference simulations/beam/synthetic.json \
    --scans simulations/beam/scans.csv --out results/beam-demo
python -m dosimetry a19 --out results/chamber
```

Open `results/beam-demo/reference.json` for inputs, hashes, normalized scan series, factors, corrected charge, the repeat standard deviation and reference output. In the example, the A19 fit gives 0.99073675 at a photon-only beam quality of 67%. The result is about 0.666185 cGy/MU **at 10 cm**. This is an arithmetic check only. It does not infer dose at dmax. The chamber command creates a cross-section PNG, a geometry summary and an egs_chamber deck.

To try a grid comparison, generate the toolkit's fabricated parser fixture.

```bash
python -m dosimetry demo-dose --out results/demo.3ddose
python -m dosimetry beam-reference simulations/beam/synthetic.json \
    --scans simulations/beam/scans.csv --water results/demo.3ddose \
    --metadata simulations/beam/grid.json --out results/water-demo
```

The two fabricated datasets intentionally disagree. At 100 mm the example PDD is 66.8% while the grid gives about 70.84%. A single normalization cannot repair a beam-shape discrepancy. If file formatting changes the example hash, inspect the locally generated file before updating a local copy of the metadata.

## Enter measurements

Keep commissioning data and results private. `beam-data/` and `results/` are git-ignored. Copy `template.json` to `beam-data/` and fill in the missing values. The template deliberately fails validation until complete. Use one measurement date (ISO YYYY-MM-DD), machine, beam ID and mode (`flattened` or `FFF`) per record. Keep the reference setup fixed at a central-axis point in liquid water at 100 mm depth, SSD 1000 mm, open 100 × 100 mm field defined at the surface. No solid-water conversion, SAD setup, electron protocol, magnetic field or small-field reference calibration is implemented.

Two mutually exclusive calibration paths are available.

1. For an independently established reference output, replace the entire calibration object with the three fields below. Replace both placeholders. Convert cGy/MU to Gy/MU by dividing by 100. The value must apply to this exact reference point and setup. No correction factors are reapplied.

```json
{"method":"independent_output","report_id":"","Gy_per_MU":null}
```

2. For an A19 worksheet calculation, supply all fields from the template. This implementation covers a subset of TG-51 photon reference dosimetry. Use a qualified, characterized dosimetry system and independently check the worksheet, certificate conventions and uncertainties. No polarity, leakage, recombination, profile, electrometer or calibration value is silently taken from the example.

| Input | Meaning |
|---|---|
| chamber_serial, electrometer_id, certificate_id | Traceable identifiers. Confirm validity and calibration conditions independently. |
| ndw_co60_Gy_per_nC | Absorbed dose to water coefficient from the actual certificate, in Gy/nC. Multiply a Gy/C value by 1e-9. Never substitute nominal exposure sensitivity in R/nC. |
| dd10x_percent | Independently determined photon-only %dd(10)x in percentage points. It differs from clinical PDD(10). The A19 fit requires 63 < q < 86. |
| temperature_C, pressure_kPa | Equilibrated temperature and local absolute pressure. This implementation assumes a 22 °C, 101.33 kPa certificate basis. |
| high_V, low_V | Signed biases with common polarity. This implementation accepts an absolute ratio ≥ 2 and operating magnitude ≤ 300 V. Verify suitability and linear two-voltage response independently. |
| high_nC, opposite_nC, low_nC | Arrays of signed, stabilized charge readings. Same MU, output, environmental and leakage treatment for each reading. Operating bias per certificate, opposite bias at equal magnitude and reduced bias at the operating polarity. No pre-applied temperature or polarity correction. |
| MU_per_reading | Monitor units for **each** reading. The calculation uses means. |
| polarity_policy | Use `correct_to_mean` for a coefficient based on a polarity-corrected reading. Use `match_uncorrected_certificate` only for a matching uncorrected calibration polarity. The measured factor remains visible in both cases. |
| Pelec, Pleak | Independent multiplicative factors. Explicitly enter unity when already included, such as an electrometer calibrated with the chamber or leakage already removed consistently. |
| Prp | Independent multiplicative radial-profile factor or `profile_x` for a flattened beam and a high-resolution axial profile aligned from tip to stem. FFF requires an independent factor. |

The applied equations use signed means H, O, L at high, opposite and reduced bias, and voltage ratio r. The pulsed two-voltage estimate assumes the polarity and leakage behavior permits that ratio. Verify that assumption and Jaffé linearity before use. The code rejects Pion above 1.05. Input bounds are software checks and cannot qualify a chamber.

```text
PTP  = (273.2 + T) / 295.2 × 101.33 / p
Ppol = |(H − O) / (2H)|   when corrected to the polarity mean
Pion = (r − 1) / (r − H/L)
kQ   = 0.9934 + 0.001384 q − 0.00002125 q²
M    = |H| × PTP × Ppol × Pion × Pelec × Pleak × Prp
Dw,Q / MU = M × ND,w,Co60 × kQ / MU_per_reading
```

For `profile_x`, the estimate is the CAX dose divided by the mean axial profile weighted by active gas cross-sectional area. Piecewise linear interpolation and Gaussian integration use the same collecting volume as the geometry export. The profile must span the active length. A sparse profile, detector blurring or misalignment can bias the result. This 1D estimate neglects transverse variation across the bore.

## Scan and grid conventions

Use the exact CSV header in `scans.csv`. Export corrected, normalized water data in the declared coordinate convention. Vendor file decoding and corrections for scanning-detector response are outside this importer. Use field sizes at the water surface in mm. Each row repeats the matching machine and beam IDs. Separate repeated scans into separate datasets. Positions must be unique per series.

| kind | depth_mm | position_mm | value |
|---|---|---|---|
| pdd | water depth | 0 | Percent, include the 100% maximum |
| profile_x, profile_y | fixed depth | signed lateral coordinate | Percent, include CAX at 100 and both sides |
| output_factor | 100 | 0 | Dose/MU ratio to reference at the same depth, e.g. 1 for 10 × 10 cm |

Additional field sizes and output factors are retained for commissioning comparisons. They do not rescale the head, MLC or arc. Only matching reference-field PDD and profiles enter `comparison.csv`. PDD uses the maximum sampled at the supplied depths. Profiles use the interpolated CAX at the scan depth. Differences are simulated minus measured in percentage points.

For an optional static water grid, copy `grid.json` privately. Enter matching measurement provenance, machine, beam, mode and setup, an identifiable simulation model revision, and the SHA-256 from `sha256sum` of the exact unscaled file. Use `dose_to_water_per_source_fluence` or `dose_to_water_per_primary`. The special `fabricated_test_values` convention is for synthetic exercises only. Check the source, medium, field, axes, SSD and normalization against the simulation inputs. A digest binds bytes to your declaration but cannot verify its physics.

The .3ddose edges must be in cm with the first z edge at the water surface, +z downstream and x=y=0 on axis. All requested points must be inside the voxel-centre range. Avoid coarse or noisy reference voxels. The output is a copy in `reference_water.npz` with [z,y,x] dose in Gy/MU. The original file is untouched.

```text
scale = measured Gy/MU at reference / interpolated native score at reference
water grid in Gy/MU = native water grid × scale
```

Native relative uncertainties are preserved separately. They exclude the reference normalization, correlations and measurement uncertainties. The reference point matches by construction. Independent validation needs other points and fields, a full uncertainty budget and review of monitor response, including field-dependent backscatter and source normalization, before any transfer to delivery calculations. No patient or arc dose is calibrated.

## A19 transport experiment

For a three-way comparison with shared histories, see the [matched transport guide](MATCHED.md). The single-cavity geometry test remains available below.

The generated deck puts the chamber axis along +x and its collecting centroid at the origin in a 30 cm water cube. The surface is at z = −10 cm. A synthetic 2 MeV point source at z = −110 cm illuminates 10 × 10 cm at the surface. This is a geometry test. It has no machine-specific spectrum or head. Run from the results directory with EGSnrc configured and egs_chamber built.

```bash
(cd results/chamber && egs_chamber -i a19)
```

The current manufacturer page supplies 0.620 cm³ air volume, 7.1 mm OD, 0.5 mm cylindrical wall, 1.0 mm collector diameter, C552 material and 13.0 mm centroid from the tip. The older 1282-20 sheet supplies the 21.6 mm collector length and lists a different OD and centroid (7.0 mm and 12.8 mm). Check the individual chamber revision. The nose uses fitted conical segments and the rear guard and stem are simplified solid C552. Insulators, cable, detailed guard and electric-field boundaries are unresolved. No buildup cap is used.

Cavity mass uses 0.00120478997 g/cm³ from EGSnrc air_dry_nearsealevel. Check the local density file. The eight labeled gas regions score **dose to air per source normalization**. No certificate coefficient, kQ or instrument corrections should be applied to that score. A Monte Carlo determination of perturbation factors or kQ would require additional matched water and chamber calculations, reference radiation quality and independent validation.

### Verification

Run `pytest -q tests/test_beam_reference.py` for arithmetic, rejection, scan, geometry and scaling tests. With Linux EGSnrc and g++ configured, set `DOSIMETRY_TEST_EGS=1` to include the compiled region test. The probe queries the loaded envelope at four million axial and radial sample points and checks the wall, collector and water surface.

With EGSnrc bd49a47a the probe found 8 air regions, 0.619903 cm³ and a −0.00161 mm centroid offset from numerical integration. A one-million-history test of the exported deck finished with a native cavity score of 3.6050e−12 and 12.437% statistical uncertainty. These checks verify geometry and execution only. No physical instrument comparison has been made.

### Sources

- [Standard Imaging A19 specifications](https://www.standardimaging.com/products/exradin-a19-ion-chamber-waterproof-classic-farmer-0-62cc) and [1282-20 data sheet, p. 2](https://static.standardimaging.com/literature/A19_Farmer_Chamber_DS_1282-20.pdf)
- [Almond et al., TG-51, 1999](https://doi.org/10.1118/1.598691), sections VII and IX, worksheet A
- [McEwen et al., photon addendum, 2014](https://www.aapm.org/pubs/reports/RPT_67_Addendum.pdf), equations 1–3, Table I and radial profile discussion
- [Muir et al., Report 374, 2022](https://doi.org/10.1002/mp.15949), especially section 4.4
- [NRC egs_chamber documentation](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/egs_chamber.html) and [ConeStack geometry](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/classEGS__ConeStack.html)
