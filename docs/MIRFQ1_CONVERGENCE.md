# MIRFQ1 convergence study and test log

## 2026-12-15 · Longitudinal mesh and tracking time step

**Working choice for exploratory runs:** 48 × 48 × 4640 external-field intervals
and 300 steps per RF period. This case took 10.73 minutes. Its capture within
1 MeV ±5% differed by 0.10 percentage points from the same mesh at 568 steps
per period. Use 568 steps for direct comparisons with the 9280 mesh.

**Scope.** These results support the working choice for total capture in this
geometry with space charge off. The energy spread and the fate of individual
particles remain sensitive to the grid. Transverse refinement and finite-current
tracking are still open.

### Fixed conditions

- Source revision `2858bf4` on `study/rfq-phase-acceptance`. WARP 5.0, Python
  3.14.0. The local tracking records are under `outputs/MIRFQ1/runs/`.
- Design `d18c2dcc94a319db`, triangular vanes `652050e664d70f32`, 162 MHz,
  55.2 kV intervane voltage, 2 mm tip radius and 22 mm transverse domain radius.
- Continuous 30 keV proton injection, nominal 10 mA, 1 mm source radius,
  1000 m/s transverse velocity sigma, zero injected energy spread, seed 2026.
  Automatic matching and space charge were off. Current sets the particle weight.
- Five monitors at 0.001, 0.3, 1.0, 2.0 and 2.401 m. Injection lasted five
  RF periods followed by 170 coast periods. Each step injected two macroparticles.
  The runs used the same total injected charge.
- All meshes below have Nx = Ny = 48. Mesh counts refer to intervals.
  The stored field has one more node on each axis. The cached external field
  was reused. Times cover the tracking stage only.

### Run ledger

| Run | Nz | Δz (mm) | Steps/RF requested → used | Δt (ps) | Injected | Tracking (s) | Purpose |
|---|---:|---:|---:|---:|---:|---:|---|
| 007 | 4640 | 0.5217 | 300 → 300 | 20.576 | 3000 | 643.77 | Working reference |
| 008 | 4640 | 0.5217 | 300 → 300 | 20.576 | 3000 | 643.89 | Repeat of 007 |
| 009 | 4640 | 0.5217 | 300 → 300 | 20.576 | 3000 | 653.29 | Repeat of 007 |
| 010 | 2320 | 1.0433 | 300 → 300 | 20.576 | 3000 | 654.58 | Coarser axial grid |
| 011 | 9280 | 0.2608 | 300 → 568 | 10.868 | 5680 | 1339.32 | Finest axial grid |
| 012 | 4640 | 0.5217 | 568 → 568 | 10.868 | 5680 | 1343.37 | Matched time step for 011 |

Runs 007–009 produced byte-identical `crossings.csv` files. They establish
repeatability with one seed and count as one sample. In run 011 the constraint
`tracking.step_fraction_of_field_dz: 0.1` raised the step count automatically.
Runs 011 and 012 both took 99,400 steps. Runs 007–010 took 52,500.

### Exit measurements

Transmission counts each PID once at its first forward crossing of 2.401 m,
including the low-energy tail. Capture requires that same crossing to satisfy
`abs(E / 1 MeV - 1) < tolerance`. Both percentages use **all injected particles**
as the denominator. The last three columns describe the ±5% captured subset.
σE is the population standard deviation about the mean. B₁ is the magnitude
of the mean of exp(iφ), with φ in radians.

| Run | Transmitted | Capture ±1% | Capture ±2% | Capture ±5% | Median E (keV) | σE (keV) | B₁ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 007–009 | 90.43% | 27.93% | 34.00% | 44.83% | 995.57 | 16.80 | 0.894 |
| 010 | 90.20% | 28.53% | 36.23% | 42.60% | 995.93 | 12.30 | 0.937 |
| 011 | 90.69% | 28.03% | 34.23% | 44.75% | 997.20 | 17.44 | 0.887 |
| 012 | 90.76% | 27.68% | 34.42% | 44.93% | 995.58 | 16.71 | 0.895 |

| Run | Transmitted | In ±5% | Below window | Above window | Still inside without exit | Missing without exit |
|---|---:|---:|---:|---:|---:|---:|
| 007–009 | 2713 | 1345 | 1368 | 0 | 201 | 86 |
| 010 | 2706 | 1278 | 1428 | 0 | 201 | 93 |
| 011 | 5151 | 2542 | 2609 | 0 | 377 | 152 |
| 012 | 5155 | 2552 | 2603 | 0 | 380 | 145 |

Particles still in flight can raise transmission if the coast is extended.
The missing category gives no loss location. The last captured particles
crossed by RF period 71 in each distinct case.

### What changed

| Comparison | Held fixed | Change in ±5% capture | Change in σE |
|---|---|---:|---:|
| 010 → 007, Nz 2320 → 4640 | 300 steps/RF, 3000 particles | +2.23 pp | +4.49 keV |
| 012 → 011, Nz 4640 → 9280 | 568 steps/RF, 5680 particles | −0.18 pp | +0.74 keV |
| 007 → 012, 300 → 568 steps/RF | Nz 4640 | +0.10 pp | −0.09 keV |

Changes use unrounded values. The third comparison also changed the number
and timing of injected macroparticles, so it measures combined sensitivity
to time step and sampling. The two spatial comparisons used different time
steps across pairs. They do not establish a formal order of convergence.

**Paired particle check, 012 versus 011.** With the same seed and injection
schedule, 2494 PIDs fell inside ±5% on both meshes. Another 58 qualified only
at 4640 and 48 only at 9280. All 106 changes were between the captured group
and the low-energy tail. The net change of ten particles therefore hides
changes in 1.87% of the injected sample. Among the 2494 common captured
particles the median absolute energy difference was 0.77 keV.

### Earlier reference and on-axis comparison

The historical 1160 case used 150 steps/RF, four particles per step and 200
injection periods. It captured 35,284 of 120,000 particles (29.40%) and
transmitted 96.24%. Its different sampling and distribution of flight times
limit comparisons. The local reanalysis is in `outputs/acceptance_reference/`.

The [stability study](STABILITY.md) used 360 injection phases at 30 keV for
the nominal slice. The scan included only longitudinal motion on the axis.
Its output is in `outputs/MIRFQ1/stability/d18c2dcc94a319db/run_006/`,
a separate numbering sequence from tracking.

| Nz | Cached field ID | On-axis ±5% | 3D CW ±5% |
|---:|---|---:|---:|
| 1160 | `7256fed7fc8c315a` | 27.50% | 29.40% (historical) |
| 2320 | `e8f12c9d87961711` | 40.28% | 42.60% (010) |
| 4640 | `22a5ae01fb3e16f6` | 43.33% | 44.83% (007), 44.93% (012) |
| 9280 | `4885ccf19f40ea4b` | 44.17% | 44.75% (011) |

The ideal two-term axial model gave 82.78%. The remaining difference from
the numerical field needs investigation before using it to rank new designs.

### Reproducing the runs

Copy [the MIRFQ1 case](../configs/mirfq1.yaml) at the recorded revision.
Edit the existing keys below for run 012, leaving the other settings intact.
For the other runs substitute Nz and the **requested** steps from the ledger.

```yaml
external_field:
  mesh: [48, 48, 4640]
tracking:
  particles_per_step: 2
  steps_per_period: 568
  injection_periods: 5
  coast_periods: 170
```

From the checkout root, after saving the copy as `configs/convergence.yaml`, run

```bash
source scripts/activate_rfq.sh
python run_rfq.py configs/convergence.yaml
```

The launcher assigns a new run number. Check the saved `config.yaml`,
`inputs.json` and `particles_final.json` for the actual field, step count and
injected population. Use `metadata.json` for timing, `validation.csv` for
transmission and `populations.csv` for captured beam quality. Recompute narrower
windows from `crossings.csv` and pair PIDs via `entrance_groups.csv`.
The plots are `figures/validation.png` and `figures/acceptance.png` in each run.
Generated data stay in the local, Git-ignored `outputs/` directory.

## 2026-12-15 · Transverse refinement, runs 007 and 013

**The exit beam size is more sensitive to transverse resolution than the
total capture fraction.** Keep the 48 × 48 mesh as a baseline while testing
finer meshes. Neither result establishes transverse convergence.

Run 013 used revision `58e586c` and field `640a6951d3b9d340`. Only Nx and Ny
changed in the saved YAML relative to run 007. Both runs used Nz = 4640,
300 steps/RF (20.576 ps), 3000 particles, seed 2026, five injection periods,
170 coast periods, five monitors and no space charge. To reproduce 013, use
the settings above with `mesh: [64, 64, 4640]` and `steps_per_period: 300`.

| Metric | 007 · 48 × 48 | 013 · 64 × 64 |
|---|---:|---:|
| Transverse spacing (mm) | 0.9167 | 0.6875 |
| Transmitted | 2713 (90.43%) | 2702 (90.07%) |
| Capture ±1% | 838 (27.93%) | 852 (28.40%) |
| Capture ±2% | 1020 (34.00%) | 1041 (34.70%) |
| Capture ±5% | 1345 (44.83%) | 1307 (43.57%) |
| Below / above window | 1368 / 0 | 1395 / 0 |
| Remaining / missing without exit | 201 / 86 | 208 / 90 |
| Captured median energy (keV) | 995.57 | 995.85 |
| Captured σE (keV) | 16.80 | 13.86 |
| Captured B₁ | 0.894 | 0.920 |
| Captured exit RMS x / y (mm) | 0.457 / 0.408 | 0.627 / 0.517 |
| On-axis ±5% at 30 keV, 360 phases | 43.33% | 42.22% |
| Field preparation (s, separate stage) | 45.43 | 55.29 |
| Tracking (s) | 643.77 | 650.96 |

The ±5% window lost 38 particles overall, while the ±1% window gained 14.
Of the captured PIDs, 1296 qualified on both grids, 49 only on 007 and
11 only on 013. For the common particles, σE fell from 16.68 to 13.75 keV.

![RMS beam sizes for common captured particles](figures/mirfq1_transverse_007_013.png)

The figure uses the first forward crossing at each existing monitor for the
same 1296 PIDs. Lines connect observations. At 2.0 m the finer grid gave
a smaller RMS x (0.174 vs 0.270 mm). At 2.401 m the ordering reversed
(0.629 vs 0.459 mm). Exit RMS y also increased from 0.407 to 0.518 mm.
This change persists with identical particle selection. Check both downstream
monitors on the next grids before drawing conclusions about focusing.
Beam size alone does not establish emittance growth.

## 2026-12-15 · Transverse refinement to 96 × 96, run 014

Run 014 used revision `3cc5947` and field `2b65a396be277fca`. The only
change from run 007 was `external_field.mesh: [96, 96, 4640]`. All three
runs used 300 steps/RF (20.576 ps), 3000 injected particles, seed 2026,
five injection periods, 170 coast periods and no space charge.

| Metric | 007 · 48 × 48 | 013 · 64 × 64 | 014 · 96 × 96 |
|---|---:|---:|---:|
| Transverse spacing (mm) | 0.9167 | 0.6875 | 0.4583 |
| Transmitted | 2713 (90.43%) | 2702 (90.07%) | 2686 (89.53%) |
| Capture ±1% | 838 (27.93%) | 852 (28.40%) | 866 (28.87%) |
| Capture ±2% | 1020 (34.00%) | 1041 (34.70%) | 1059 (35.30%) |
| Capture ±5% | 1345 (44.83%) | 1307 (43.57%) | 1302 (43.40%) |
| Below / above window | 1368 / 0 | 1395 / 0 | 1384 / 0 |
| Remaining / missing without exit | 201 / 86 | 208 / 90 | 211 / 103 |
| Captured median energy (keV) | 995.57 | 995.85 | 995.97 |
| Captured σE (keV) | 16.80 | 13.86 | 13.03 |
| Captured B₁ | 0.894 | 0.920 | 0.928 |
| Captured exit RMS x / y (mm) | 0.457 / 0.408 | 0.627 / 0.517 | 0.676 / 0.559 |
| On-axis ±5% at 30 keV, 360 phases | 43.33% | 42.22% | 41.94% |
| Field preparation (s) | 45.43 | 55.29 | 95.02 |
| Tracking (s) | 643.77 | 650.96 | 680.38 |

Between 013 and 014, 1290 PIDs qualified on both grids, 17 only on 013
and 12 only on 014. The net decrease in ±5% capture was five particles
(0.17 percentage points). The ±1% window gained 14 particles.

![RMS beam sizes of particles captured in all three runs](figures/mirfq1_transverse_007_013_014.png)

The figure restricts all three runs to the same 1280 PIDs captured within
±5% on every grid. The earlier two-grid figure used 1296 PIDs. For the
three-grid cohort, refining from 64 to 96 reduced RMS x at 2.0 m from
0.173 to 0.134 mm, but increased it at 2.401 m from 0.633 to 0.680 mm.
Exit RMS y grew from 0.516 to 0.560 mm. The five monitors cannot locate
the waist precisely.

**Decision.** Use 64 × 64 × 4640 for preliminary capture comparisons on
this geometry when the observed 0.17 percentage point difference is
acceptable. Treat transverse sizes as mesh sensitive. A 128 × 128 × 4640
check at 300 steps/RF would test the trend beyond 96. The previously
planned 72 × 72 case remains optional and has not been run.

## 2026-12-15 · Triangulated versus native vanes, runs 014 and 015

Run 015 used revision `c93b9ca`, geometry `f980896a67e3652f` and field
`fe98d6ba0536ffce`. Only `geometry.method` changed from run 014. Both used
96 × 96 × 4640 intervals, 300 steps/RF (20.576 ps), 3000 particles,
seed 2026, 5 + 170 RF periods and no space charge. Both field solves converged.
The native field uses balanced unions of cylinders and boxes. The particle
scraper switched from interpolated polygon faces to stepped circular faces.
This comparison measures the combined effect of both changes.

| Metric | 014 · triangles | 015 · native |
|---|---:|---:|
| Transmitted | 2686 (89.53%) | 2689 (89.63%) |
| Capture ±1% | 866 (28.87%) | 853 (28.43%) |
| Capture ±2% | 1059 (35.30%) | 1084 (36.13%) |
| Capture ±5% | 1302 (43.40%) | 1287 (42.90%) |
| Below / above window | 1384 / 0 | 1402 / 0 |
| Remaining / missing without exit | 211 / 103 | 215 / 96 |
| Captured median energy (keV) | 995.97 | 996.55 |
| Captured σE (keV) | 13.03 | 12.52 |
| Captured B₁ | 0.928 | 0.931 |
| Captured exit RMS x / y (mm) | 0.676 / 0.559 | 0.545 / 0.446 |
| On-axis ±5% at 30 keV, 360 phases | 41.94% | 41.39% |
| Field preparation (s) | 95.02 | 208.53 |
| Tracking (s) | 680.38 | 651.07 |

![Common captured particles for two vane models](figures/mirfq1_geometry_014_015.png)

Of the injected PIDs, 1257 qualified within ±5% in both runs, 45 only in 014
and 30 only in 015. For the common group the native RMS sizes were larger
at 2.0 m (0.235 / 0.306 versus 0.139 / 0.249 mm) and smaller at 2.401 m
(0.550 / 0.447 versus 0.685 / 0.553 mm). At the exit, projected geometric
RMS emittances were 0.966 / 0.862 for triangles and 0.972 / 0.816 mm mrad
for native, calculated as the square root of the population covariance
determinant of position and transverse slope (v transverse divided by vz).
The smaller native spot therefore does not imply a comparable reduction
in emittance. The on-axis change of 0.55 percentage points leaves most of the
gap to the ideal two-term model unexplained. Neither model has been validated
against an independent reference field.

## 2026-12-15 · On-axis longitudinal field and vane tip radius

The reference maps come from runs 014 and 015. Two new external fields were
computed at commit `a907e51` with the same MIRFQ1 design `d18c2dcc94a319db`,
55.2 kV between vanes and 96 × 96 × 4640 mesh cells. Increasing the tip radius
from 2.0 to 2.5 mm also increased the vane width from 4 to 5 mm.
This comparison measures their combined effect. It excludes space charge and
does not predict 3D transmission.

The plots use the peak RF field on the axis at each longitudinal grid point
inside the design. RMS denotes the spatial root mean square over those points.
The ideal curve follows the TRANSOPTR energy equation,
$E_z = V A_{10} k \sin(\int_0^z k(s)\,ds)/2$, reconstructed from
`verification/points_64/fort.75`. The CSV also includes the numerical
derivative of the ideal potential used in Warp preparation. That definition
includes variations of the amplitude and gives 0.8095 MV/m RMS versus
0.8106 MV/m for the energy equation.

| Model | 2.0 mm field ID | 2.5 mm field ID | RMS at 2.0 mm (MV/m) | RMS at 2.5 mm (MV/m) | Change |
|---|---|---|---:|---:|---:|
| Triangles | `2b65a396be277fca` | `a5664512ae5f5030` | 0.6964 | 0.7247 | +4.07% |
| Native | `fe98d6ba0536ffce` | `041912242c67a563` | 0.6965 | 0.7268 | +4.35% |

Both methods show their largest cell RMS increase at z = 102.68 cm in MBA,
with +41.35 kV/m for triangles and +43.86 kV/m for native. At 2.5 mm the
overall RMS remains 10.6% and 10.3% below the ideal value, respectively.

![On-axis fields at 2 mm](figures/ez_20.png)
![On-axis fields at 2.5 mm](figures/ez_25.png)
![Change in cell RMS with coupled radius and width](figures/ez_change.png)

To regenerate the comparison, run the following from the repository root.
For the 2.0 mm cases use copies of the same YAML files with
`tip_radius_mm: 2.0`. Substitute the local output IDs if they differ.

```bash
source scripts/activate_rfq.sh
python run_rfq.py configs/mirfq1_triangles_r25.yaml --field
python run_rfq.py configs/mirfq1_native_r25.yaml --field
base=outputs/MIRFQ1
python scripts/compare_mirfq1_ez.py "$base/design/d18c2dcc94a319db" \
  "$base/fields/triangles/2b65a396be277fca" "$base/fields/triangles/a5664512ae5f5030" \
  "$base/fields/native/fe98d6ba0536ffce" "$base/fields/native/041912242c67a563"
```

The PDF, plots, axial samples, cell RMS and section statistics are written to
`outputs/MIRFQ1/ez_comparison/`.

## 2026-12-15 · Native vane tracking, runs 015 and 016

Run 016 (`b06845e`) used geometry `7d9f85ec7c27aca8` and field
`041912242c67a563`. Only the tip radius changed in the saved YAML, increasing
the width from 4 to 5 mm as well. Both runs used the native model, 55.2 kV,
96 × 96 × 4640 intervals, 300 steps/RF, 5 + 170 periods, seed 2026 and no
space charge. Percentages use all 3000 injected particles and the first
forward crossing at 2.401 m. Energy windows are centered on 1 MeV.

| Metric | 015 · 2 mm | 016 · 2.5 mm |
|---|---:|---:|
| Transmitted | 2689 (89.63%) | 2758 (91.93%) |
| Capture ±1% | 853 (28.43%) | 1096 (36.53%) |
| Capture ±2% | 1084 (36.13%) | 1568 (52.27%) |
| Capture ±5% | 1287 (42.90%) | 1736 (57.87%) |
| Below / above ±5% | 1402 / 0 | 1022 / 0 |
| Remaining / missing without exit | 215 / 96 | 201 / 41 |
| Median energy within ±5% (keV) | 996.55 | 1004.75 |
| RMS energy spread within ±5% (keV) | 12.52 | 9.94 |
| B₁ within ±5% | 0.931 | 0.972 |
| RMS x / y within ±5% (mm) | 0.545 / 0.446 | 0.606 / 0.495 |
| Tracking (s) | 651.07 | 645.61 |

![Phase acceptance and exit energy for runs 015 and 016](figures/mirfq1_radius_015_016.png)

Both runs captured 1272 common particle IDs within ±5%. Run 016 gained
464 IDs (456 previously below the window) and lost 15 to the low-energy
tail. Every sampled particle in the 90–270 degree entrance phase bins
qualified in run 016. The larger captured population also had larger RMS
sizes. These results apply to the combined change in radius and width at
one seed and mesh resolution.

## 2026-12-16 · Native tracking at 3.0 mm, run 017

The original field stage stopped at the body clearance check. The endpoint
exceeded the nominal 18 mm by 3.4e-16 m due to roundoff. The corrected
check uses actual cylinder centers at interval midpoints, giving 0.329 µm
minimum radial margin to the body limit. The aperture check still applies.
Geometry `ddd5325d8a626af6` and field `39d3581bbea41fc3` used the settings
of run 016 with a 3 mm radius and 6 mm width. The field converged to
0.00357 V residual with 0.7529 MV/m spatial RMS on axis.

Of 3000 particles, 2794 crossed the exit (93.13%). Counts within ±1%, ±2%
and ±5% of 1 MeV were 1425 (47.50%), 1750 (58.33%) and 2092 (69.73%).
702 exited below the ±5% window, 190 remained without an exit and 16 were
missing. The ±5% population had median energy 1003.16 keV, standard
deviation 12.73 keV, B₁ 0.957 and transverse RMS sizes 0.686 / 0.453 mm.
Relative to 016 the wider capture came with higher energy spread. Both runs
exclude space charge. The current minimum aperture check rejects 3.25 mm.

## 2026-12-16 · Coupled native radius and width sweep, runs 018–020

The new clearance check supersedes the minimum aperture rule in run 017.
See [geometry details](PHYSICS.md). The flat back remains at 18 mm and width
equals twice the radius. All three maps converged below 0.02 V. Conditions
match 017 (96 × 96 × 4640, 300 steps/RF, 3000 injected protons, seed 2026,
55.2 kV and no space charge). The numbers below use the first forward
crossing at 2.401 m and percentages of the injected sample. The gap includes
adjacent step faces and measures transverse clearance at common z.

| Run | Radius (mm) | Field | Gap (mm) | RMS Ez (MV/m) | Residual (V) |
|---|---:|---|---:|---:|---:|
| 018 | 3.25 | `6e78db146bd4070a` | 3.829 | 0.7645 | 0.00182 |
| 019 | 3.50 | `064749d187ee6a48` | 3.682 | 0.7755 | 0.00518 |
| 020 | 4.00 | `f98658c79bd0712d` | 3.389 | 0.7954 | 0.00469 |

| Run | Transmitted | ±1% | ±2% | ±5% | σE within ±5% (keV) | Below / remaining / missing |
|---|---:|---:|---:|---:|---:|---:|
| 017 | 93.13% | 47.50% | 58.33% | 69.73% | 12.73 | 702 / 190 / 16 |
| 018 | 93.43% | 35.80% | 58.70% | 72.73% | 13.94 | 621 / 185 / 12 |
| 019 | 93.90% | 32.17% | 61.67% | 76.47% | 15.51 | 523 / 182 / 1 |
| 020 | 94.23% | 36.93% | 56.47% | 79.47% | 17.16 | 443 / 173 / 0 |

![Native radius sweep](figures/mirfq1_native_radii.png)

Among runs 015–020, 3 mm captured the most particles at 1 MeV ±1%,
3.5 mm at ±2%, and 4 mm at ±5%. Width varied with radius. The best
sampled radius depends on the acceptance window. Check mesh sensitivity
and space charge before choosing a final geometry.

```bash
source scripts/activate_rfq.sh
python run_rfq.py configs/mirfq1_native_r325.yaml
python run_rfq.py configs/mirfq1_native_r35.yaml
python run_rfq.py configs/mirfq1_native_r40.yaml
python scripts/compare_native_radii.py outputs/MIRFQ1/runs/run_0{15,16,17,18,19,20}
```

Substitute local run IDs on a fresh installation. The comparison writes
a CSV and PNG to `outputs/MIRFQ1/native_radii/`.

## 2026-12-16 · Field-only boundary study based on run 020

The native radius was 4 mm, width 8 mm and intervane voltage 55.2 kV.
The transverse half-widths of 22, 33, 44 and 66 mm correspond to 96, 144,
192 and 288 intervals per full transverse dimension. All cases use 4640
longitudinal intervals from −10 to 2410.565 mm. Steps are 0.458333 mm
transversely and 0.5216735 mm longitudinally. No particles or space charge.

- D uses 18 mm vanes and zero potential on all six outer faces.
- N extends the vanes to the transverse walls and uses zero normal derivative
  on all exposed faces including both z ends. This is a reflecting boundary,
  distinct from a floating conductor or an open boundary at infinity.
- F22 keeps the 18 mm vanes and changes only the four transverse faces to Neumann.
- S22 extends the vanes with transverse Neumann and grounded z ends.

All runs used Warp MultiGrid3D on one quadrant with exact reflection in x
and y. The positive XZ and YZ cuts of D22 agree with the original full run
020 potential to within 5.3e-8 V. Extended boxes cross the numerical wall by
one step to avoid a coincident face. Only the part inside the domain is solved.
The wall nodes inside the vanes were checked at ±27.6 kV at mid-length.

![Potential slices](figures/potentials.png)

Metrics cover z from 0 to 2400.565 mm. The ideal KT reference uses the
64-point TRANSOPTR harmonics as in the earlier field comparison, with
potential V A10 cos(ψ)/2, energy-gain field V A10 k sin(ψ)/2 and G = V A01
in SI units. G is half the difference of the x and y second derivatives of
potential at the axis. Each relative difference uses RMS of pointwise
differences divided by the reference RMS. The core metric uses the vector
field over all grid points within 2 mm of the axis. Axis cuts use double
precision. Core differences use the saved single precision potential.

| Case | Residual (V) | Ez RMS (MV/m) | ΔEz vs D22 (%) | ΔG vs D22 (%) | ΔE core vs D22 (%) | ΔEz vs KT (%) |
|---|---:|---:|---:|---:|---:|---:|
| D22 | 0.004687 | 0.795400 | 0.000000 | 0.00000 | 0.00000 | 5.52407 |
| D33 | 0.004687 | 0.795395 | 0.000614 | 0.02274 | 0.02239 | 5.52421 |
| D44 | 0.004687 | 0.795394 | 0.000713 | 0.02599 | 0.02559 | 5.52423 |
| D66 | 0.004687 | 0.795394 | 0.000752 | 0.02696 | 0.02655 | 5.52424 |
| N22 | 0.004776 | 0.795392 | 0.001031 | 0.05957 | 0.05848 | 5.52431 |
| N33 | 0.006510 | 0.795389 | 0.001410 | 0.07561 | 0.07424 | 5.52438 |
| N44 | 0.006519 | 0.795389 | 0.001442 | 0.07997 | 0.07853 | 5.52438 |
| N66 | 0.006519 | 0.795389 | 0.001449 | 0.08212 | 0.08064 | 5.52439 |
| S22 | 0.004776 | 0.795392 | 0.001031 | 0.04614 | 0.04544 | 5.52431 |
| F22 | 0.004687 | 0.795394 | 0.000799 | 0.03763 | 0.03705 | 5.52426 |

![Boundary sensitivity](figures/boundaries.png)
![Exit fields](figures/exit_fields.png)

The ideal RMS values are 7.5873 kV, 0.81057 MV/m and 2.8532 GV/m².
The on-axis Ez RMS magnitude is about 1.87% lower in Warp. The profile
difference is 5.52% relative to KT, with its largest absolute deviation near
224.31 cm. The N66 minus D22 gradient difference peaks near 240.01 cm
at 0.03984 GV/m². The pointwise maximum in the 50–2350 mm interior is
0.00232 GV/m². Retain D22 for on-axis field studies at this resolution.
Check the longitudinal boundary separately for fringe-sensitive studies.
Small differences at the solver tolerance should not be used to rank designs.
No tracking or beam performance conclusions were drawn.

To reproduce from the repository root with the existing 020 artifacts, run

```bash
source scripts/activate_rfq.sh
for r in 22 33 44 66; do
    python scripts/mirfq1_boundaries.py D "$r"
    python scripts/mirfq1_boundaries.py N "$r"
done
python scripts/mirfq1_boundaries.py F 22
python scripts/mirfq1_boundaries.py S 22
python scripts/compare_mirfq1_boundaries.py
```

The isolated outputs under `outputs/MIRFQ1/boundary_study` include each
quadrant potential in volts (x,y,z), axis and plane data, comparison.csv,
core.csv, regions.csv and axis.csv. They are separate from tracking maps.

## 2026-12-18 · External conductor fill depth, runs 014, 021 and 022

Runs 021 and 022 reuse the design `d18c2dcc94a319db` and triangle geometry
`652050e664d70f32` from run 014. Tip radius 2 mm, width 4 mm, finite vanes
ending at 18 mm, D22 boundaries, grid 96 × 96 × 4640 and solver tolerance
0.02 V. The CW tracking samples used 3000 macroparticles, seed 2026, five injection
periods and 170 subsequent periods at 300 steps per period, without space
charge. Both new runs used the same local revision based on `b620523`.
The two input YAML files differ only in `external_field.dfill`.

Warp uses the fill depth in grid steps to select interior nodes at fixed
electrode voltage. The full external potential maps for depths 4 and 5
differ at 394,590 of 43,667,169 nodes. All changed nodes lie in the metal
according to the swept triangular geometry. The largest absolute change is
3.49e-8 V. At the stored nodes within a radius of 2 mm from the beam axis,
all three electric field components are identical for depths 4 and 5 from
z = 0 to 2.400565 m. Relative to the depth-2 baseline, the vector field
RMS difference there is 0.00744 V/m (1.91e-7% of the baseline RMS).
At x = 11.917 mm, y = 0, z = 999.960 mm the interior potential is
27599.996463 V at depth 2, 27599.999999971 V at depth 4 and 27600 V at depth 5.

Exit counts use the first forward crossing of z = 2.401 m. Percentages
refer to all injected protons. The energy spread is for the ±5% group.
The three counts in the penultimate column give the low-energy transmitted
tail, survivors without a forward exit, and missing particles without a forward
exit. The high-energy transmitted tail is empty for all three runs.

| Run | dfill | Field | Residual (V) | Transmitted | ±1% (%) | ±2% (%) | ±5% (%) | σE (keV) | Low / remaining / missing | Tracking (s) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 014 | 2 | `2b65a396be277fca` | 0.0068867 | 2686 | 28.87 | 35.30 | 43.40 | 13.0271 | 1384 / 211 / 103 | 680 |
| 021 | 4 | `3add7cdde6f6ee6f` | 0.0009293 | 2686 | 28.87 | 35.30 | 43.40 | 13.0271 | 1384 / 211 / 103 | 717 |
| 022 | 5 | `827083b49eb7205c` | 0.0009293 | 2686 | 28.87 | 35.30 | 43.40 | 13.0271 | 1384 / 211 / 103 | 724 |

Depths 4 and 5 had 0 changes in the exit classifications by particle ID. The paired exit energy difference had an RMS of 0 eV and a maximum absolute value of 0 eV.
Depths 2 and 4 had 0 changes in the exit classifications by particle ID. The paired exit energy difference had an RMS of 1.57291 eV and a maximum absolute value of 63.0527 eV.

![Axial field differences and capture versus energy window](figures/mirfq1_dfill.png)

The five-plane crossing tables for runs 021 and 022 are byte-identical (14,601 events). Final survivor IDs, positions and velocities also match exactly in the saved arrays.

The comparison covers this grid, seed and external electrostatic solve.
Run the following commands from the repository root with the RFQ environment active.

```bash
python run_rfq.py configs/mirfq1_triangles_dfill4.yaml
python run_rfq.py configs/mirfq1_triangles_dfill5.yaml
python scripts/view_potential.py 21 --z 1000 --span 120
python scripts/view_potential.py 22 --z 1000 --span 120
```

Use the newly assigned run numbers on another installation.

## Template for the next entry

- Date, branch, commit, project and run ID
- Question, reference run and changed settings
- Actual field ID, mesh, time step, particle count, seed and space charge
- Transmission, capture windows, energy spread, B₁ and tracking time
- Remaining and missing particles, limitations, decision and next test
