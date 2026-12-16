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

## Template for the next entry

- Date, branch, commit, project and run ID
- Question, reference run and changed settings
- Actual field ID, mesh, time step, particle count, seed and space charge
- Transmission, capture windows, energy spread, B₁ and tracking time
- Remaining and missing particles, limitations, decision and next test
