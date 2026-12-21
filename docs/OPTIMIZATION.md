# Genetic optimization of the RFQ design

[Project home](../README.md) · [Design guide](../rfq_transop_design/README.md) · [Stability](STABILITY.md) · [Validation](VALIDATION.md)

The optimizer evolves the section schedule with a constrained NSGA-II and sends
the best designs to Warp. Run it from the checkout root in the `warp_2`
environment:

```bash
source scripts/activate_rfq.sh
python run_rfq.py mirfq1.yaml --optimize mirfq1_ga.yaml
```

The first argument is the base case. [configs/mirfq1_ga.yaml](../configs/mirfq1_ga.yaml)
holds the search settings. With the defaults, the search takes two to two and a half
hours on eight cores. Tracking the three best designs and the baseline takes another 15 to 20 minutes.

## How each design is evaluated

| Step | Applied to | Cost per design | Result |
|---|---|---|---|
| TRANSOPTR design | Every candidate | About 70 s | Energy, phase, envelope, surface field, length |
| Warp field and on-axis scan | Feasible candidates | Geometry and a 48 × 48 × 4640 field, about 45 s | Capture objective |
| Tracking | The `promotion.count` best captures on the final front, plus the baseline if requested | About 12 min with the default overrides | Transmission and capture at the exit plane |

The capture objective is the fraction of RF phases at the nominal injection
energy that leave within `diagnostics.capture_tolerance` of the target energy.
The particles follow the beam axis through the Warp field of the actual vanes.
The scan is the one `--stability` uses ([longitudinal.py](../rfq_transop_design/longitudinal.py)).
It has no transverse motion or space charge.
`search_field.mesh` sets the search field. The tracked candidates use the case mesh.

## Space charge in the search

With `search_tracking.enabled: true`, every feasible design is also tracked in
CW through its search field, and that exit capture replaces the on-axis scan as
the capture objective. The scan is still recorded as `capture_warp_axis_pct`.
[configs/mirfq1_ga_rz.yaml](../configs/mirfq1_ga_rz.yaml) uses this:

```bash
python run_rfq.py mirfq1.yaml --optimize mirfq1_ga_rz.yaml
```

| Step | Applied to | Cost per design | Result |
|---|---|---|---|
| TRANSOPTR design | Every candidate | About 70 s | Feasibility |
| Warp field and on-axis scan | Feasible candidates | About 90 s with native vanes | Recorded axis capture |
| RZ tracking, 10 mA | Feasible candidates | 4–8 min, one core, about 1 GB | Capture objective, transmission, exit phase width and longitudinal emittance |
| 3D tracking, 10 mA | Promoted designs and the baseline | 8–14 h | Final results |

`search_tracking.overrides` is merged over `candidate_overrides` and the search
field mesh. In `mirfq1_ga_rz.yaml` it selects the axisymmetric self-field
(`space_charge.solver: rz`, mesh 64), the mean vane profile as wall and
30 000 particles. On MIRFQ1, mesh 64 gives the capture of the converged meshes
within about one point but underestimates the transverse emittance by about
25 % (study in `outputs/MIRFQ1/optimization/run_002/carga_espacial_rz/`). `search_tracking.workers` bounds the
simultaneous runs. A design whose tracking fails is infeasible.

Each search run gets the usual `outputs/<project>/runs/run_NNN/` folder. Its
case is in `search_cases/<design>.yaml` and its log in
`search_tracking/<design>.log`. The record columns start with `search_`, for
example `search_capture_pct` and `search_run`. Unless
`keep_runs_off_front` is true, the cleanup deletes the crossing tables of the
search runs off the final front; their summaries and figures stay.

**The search uses the Warp field because the two-term field ranked designs
in the wrong order.** In a test of five MIRFQ1 designs at 96 × 96 × 4640, the
baseline scored lowest with the two-term field and highest with Warp:

| Design | Two-term | Warp | Length |
|---|---:|---:|---:|
| Baseline | 82.8 % | 41.9 % | 2.40 m |
| Candidate 7 | 92.5 % | 16.1 % | 2.69 m |
| Candidate 1 | 89.2 % | 20.6 % | 2.74 m |
| Candidate 4 | 86.7 % | 20.0 % | 3.30 m |
| Candidate 5 | 74.4 % | 27.5 % | 2.24 m |

The candidates had larger apertures than the baseline, but the same 2 mm tip
radius. The 3D vane field then departs further from the two-term field. The
two-term capture is still recorded, and the right panel of `pareto.png`
compares the two models across the search.

## Objectives and constraints

NSGA-II maximizes the capture and minimizes the RFQ length. The capture is
the on-axis Warp scan, or the tracked capture when `search_tracking` is enabled. The result
is a front of compromises, not a single winner. TRANSOPTR decides feasibility.
Only feasible designs receive a Warp field. A design is feasible when all of
these hold:

| Constraint | Source | Setting |
|---|---|---|
| Final energy within tolerance | `phase_validation.json` | `beam.energy_tolerance_mev` in the case |
| Phase and refinement checks passed | `phase_validation.json` | `phase_control` in the case |
| TRANSOPTR envelope inside the aperture | `beam_optics_summary.json` | `constraints.max_occupancy` |
| Peak surface field | κV/a at the smallest aperture | `constraints.max_kilpatrick`, `constraints.field_enhancement` |
| Length | `phase_validation.json` | `constraints.max_length_m` (optional) |

Feasible designs always rank above infeasible ones. Among infeasible designs,
the smaller total violation ranks higher. Failed designs rank last, for example when the phase
does not converge or the Warp field fails.

The surface field estimate is deliberately simple. With κ = 1.36, the MIRFQ1
baseline sits at 1.79 times the Kilpatrick field (13.58 MV/m at 162 MHz). Its
smallest aperture is 3.09 mm, in the MA section. The default limit of 1.8
therefore prevents a higher voltage unless the aperture opens with it.
Set `max_kilpatrick` and `field_enhancement` to your own criterion, or set
`max_kilpatrick: null` to rely on the voltage cap alone.

## Genes

Each entry under `genes` is a dotted path in the case and a `[min, max]` range.
Integer bounds make an integer gene. `{scale: [low, high]}` sets the bounds as
multiples of the base case value. The default voltage gene uses `scale: [0.8, 1.5]`,
so the search never exceeds 1.5 times the voltage chosen in the case,
whatever that voltage is. The baseline value must lie in the range.
Genes in blocks that do not reach the design stage are rejected, for example
`geometry`, `external_field` or `tracking`. The defaults cover the voltage, the
RM entrance, every `nfsp` target and the MS, MB and MBA lengths. They also cover
the intermediate targets `phi_ms_deg`, `m_mb` and `phi_mb_deg` ([design guide](../rfq_transop_design/README.md#how-the-design-develops)).

The first generation contains the baseline and a Latin hypercube sample.
Offspring come from binary tournaments, simulated binary crossover and
polynomial mutation. The search evaluates each distinct design once.

## Candidate overrides

`candidate_overrides` is merged into the base case for every candidate and for
the baseline. The defaults match runs 018–022: a 96 × 96 × 4640 field and 3000
macroparticles over five injection periods. Settings outside the design stage,
such as the mesh or the tracking length, keep the search results reusable.
Changing a design setting here changes every design hash.

## Outputs

Each search creates `outputs/<project>/optimization/run_NNN/`:

| File | Content |
|---|---|
| `settings.yaml`, `base_case.yaml`, `metadata.json` | Effective settings, base case with overrides, commit and duration |
| `evaluations.csv` | Every evaluation: generation, genes, metrics, violation and design folder |
| `generations.csv` | Feasible count, best capture and shortest length per generation |
| `population.csv` | The final population |
| `pareto_front.csv` | Nondominated feasible designs over the whole search |
| `candidates/*.yaml` | Complete case files for the tracked designs |
| `tracking.csv`, `tracking/*.log` | Tracked runs: exit transmission, capture, phase width and longitudinal emittance |
| `search_cases/`, `search_tracking/` | Case files and logs of the search tracking, when enabled |
| `pareto.png` | Search front with the baseline, and two-term against Warp capture |
| `summary.json` | Counts, baseline metrics, tracked results and what the cleanup deleted |

Designs, geometries, fields and runs go to the usual hashed folders. To track
a design again, or with other settings, pass its case file to the launcher:

```bash
python run_rfq.py outputs/MIRFQ1/optimization/run_001/candidates/rank_01_id57.yaml
```

Repeating a search with the same seed reuses every finished design and field,
so an interrupted search restarts quickly. Each design the search runs keeps
only its last `iterations/cell_*` folder; the earlier TRANSOPTR cell runs hold
over 90% of a design folder and nothing reads them afterwards. The design folder names hash absolute paths, so the cache
is lost if the repository moves. The optimizer moves the exit plane
in each candidate file to that design's length. A design left marked `running` by a killed
process is reported as failed. Delete that folder before repeating the search.

## Practical notes

- Set `promotion.count: 0` to stop after the search.
- After tracking, `cleanup.off_front: true` deletes the `fieldmap.h5` and the
  geometry folder of every design off the final front. Fields and vanes are
  about 90% of a search's disk use. The front and the baseline keep theirs, and
  a later run recomputes a deleted map or geometry when it needs it. Set
  `cleanup.off_front: false` to keep everything.
- `workers` sets the simultaneous TRANSOPTR designs. `search_field.workers` limits
  simultaneous Warp solutions, which need the most memory.
  `promotion.workers` sets the simultaneous tracking runs.
- To track any design from `evaluations.csv`, copy a candidate file and set its genes.
  Move the last entry of `diagnostics.planes_m` to just past that design's length.
- The base case uses triangulated vanes. Native vanes give the same result at
  the same tip radius: tracking without space charge captured 98.2 % with both
  methods for id355 of `run_002`, and 43.4 % (triangles) against 42.9 % (native)
  for the baseline. Runs 018–020 captured 73–79 % with native vanes because they
  used a 3.25–4 mm tip radius instead of 2 mm, not because of the method.
- The search ranks reference designs at zero current. Check the chosen design with
  `--stability` and with space charge before adopting it.
