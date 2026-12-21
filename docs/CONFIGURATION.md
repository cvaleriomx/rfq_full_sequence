# MIRFQ1 configuration and run management

[Project home](../README.md) · [Complete YAML](../configs/mirfq1.yaml) · [Parameter conversion](../src/rfq_pipeline/case.py)

Start with a copy of the complete case. The launcher looks for the file at
the supplied path first and then under `configs/`. Run from the checkout root.
The examples below show individual edits to that copy.

```bash
cp configs/mirfq1.yaml configs/my_study.yaml
python run_rfq.py my_study.yaml --design
```

## Optional potential boundaries

The main example uses the S22 boundary arrangement. Merge these entries
into the existing YAML sections, keeping the mesh and beam settings.

```yaml
geometry:
  extend_to_boundary: true
  body_radius_mm: 18.0
external_field:
  boundaries:
    transverse: neumann
    longitudinal_min: dirichlet
    longitudinal_max: dirichlet
space_charge:
  boundaries:
    transverse: dirichlet
    longitudinal_min: neumann
    longitudinal_max: neumann
```

Each entry accepts `dirichlet` (zero potential) or `neumann` (zero normal
derivative). The transverse setting applies to the four exposed side faces.
The longitudinal settings apply independently at the lower and upper z limits.
Particle absorption is separate. Extended RF vanes require transverse Neumann
because the electrodes remain biased at the wall. Both geometry methods use
the domain half-width as the effective body radius when extended. The same
metal extent is used by the scraper and any grounded self-field electrodes.
The Warp solver extends metal one cell beyond the wall to avoid coincident
faces. The exported geometry stops at the wall.

Older files without these keys retain finite vanes and all-Dirichlet external
boundaries. For D22 set `extend_to_boundary: false` and change the external
transverse setting to `dirichlet`. Omitted self-field entries default to the
values above. Fully Neumann space charge requires grounded electrodes.

## Parameters and units

| Key | Default | Meaning |
|---|---|---|
| `project.name` | MIRFQ1 | Output group. Start with a letter or digit and use letters, digits, dots, underscores or hyphens. |
| `beam.energy_initial_mev` | 0.030 | Proton kinetic energy used by both design and tracking. |
| `beam.energy_sigma_ev` | 0 | CW Gaussian energy spread in eV, truncated at four sigma. |
| `matching.enabled` | false | Fit entrance Twiss parameters for continuous injection at z = 0. |
| `matching.method` | minimax | Minimize worst transverse Bmag across stable periods. |
| `matching.emittance_n_mm_mrad` | inferred | Optional normalized RMS emittances in x, y order. |
| `transoptr.f65_gradient` | false | Use the local RFQSC element including the A10 gradient. |
| `diagnostics.phase_bins`, `diagnostics.energy_bins` | 12 each | First-plane acceptance histogram sizes. |
| `beam.energy_target_mev` | 1.000 | Design target and center of the analysis energy window. |
| `beam.energy_tolerance_mev` | 0.010 | Absolute design tolerance in MeV. |
| `beam.current_ma` | 10 | CW source current. The TRANSOPTR reference beam follows its own input deck. |
| `beam.radius_mm` | 1 | Radius of the uniform transverse disk at injection. |
| `beam.transverse_velocity_sigma_mps` | 1000 | Standard deviation of each Gaussian transverse velocity component in m/s. |
| `beam.initialization`, `beam.longitudinal_full_width_deg` | template_twiss, 90 | TRANSOPTR input optics and full phase width. WARP injects continuously. |
| `rf.frequency_mhz` | 162 | Shared frequency, converted to Hz. |
| `rf.vane_voltage_kv` | 55.2 | Peak voltage difference between X and Y electrodes, converted to volts. |
| `rf.tracking_phase_deg` | −90 | Sine phase in TRANSOPTR. The WARP cosine phase is −180°. |
| `geometry.method` | triangles | Choose `triangles` or `native`. |
| `geometry.tip_radius_mm`, `body_radius_mm` | 2, 18 | Circular tip radius and outer radial extent. |
| `geometry.arc_points` | 12 | Arc subdivisions in the reference mesh. Use an even value of at least four for native electrodes. |
| `external_field.dfill` | 4 | Depth in grid steps used by Warp to fix the external electrode potential at interior nodes. Changing it selects a separate field map for tracking. |
| `external_field.mesh` | [48, 48, 1160] | Numbers of intervals in x, y and z. Transverse counts must be even. |
| `external_field.domain_radius_mm`, `z_min_mm` | 22, −10 | Transverse half-width of the rectangular domain and upstream limit. The downstream limit is 20 mm beyond the metal. |
| `external_field.solver_tolerance_v`, `solver_max_iters` | 0.02, 1000 | DC multigrid convergence threshold and iteration limit. |
| `tracking.mode`, `random_seed` | continuous, 2026 | Serial CW proton source and random number seed. |
| `tracking.particles_per_step` | 4 | New macroparticles per injection step. |
| `tracking.steps_per_period` | 150 | Minimum number of steps per RF period. |
| `tracking.injection_periods`, `coast_periods` | 200, 170 | RF periods with injection, followed by periods with the source off and RF on. |
| `tracking.injection_z_m` | 0 | Beginning of the injection slice in meters. |
| `tracking.scraper` | vanes | `vanes` removes particles that enter the four 3D vanes. `mean_profile` removes them once their radius reaches the mean vane tip distance at their z, an axisymmetric aperture like the `mean_profile` rz self-field wall. It uses WARP's Fortran absorbing radius `top.prwallz`, constant over each z cell of the 3D grid, and is much faster than the vane scraper. |
| `tracking.step_fraction_of_field_dz` | 0.1 | Spatial time-step constraint using the initial particle speed. |
| `space_charge.enabled` | false | Enable the self-field calculation for a positive beam current. |
| `space_charge.vanes` | native | Ground the four native vanes when enabled. Use `none` to omit internal conductors from the self-field calculation. With `solver: rz`, use `none` or `mean_profile`. |
| `space_charge.solver` | 3d | `3d` solves the self-field on the full transport grid. `rz` solves it on an axisymmetric r–z grid; particles, the RF map and the vane scraper stay 3D. |
| `space_charge.mesh` | [32, 32, 4200] | WARP transport grid, also used for the self-field solve. With `solver: rz`, the first entry sets the radial resolution: radial cells = nx × outer radius / transverse field width. |
| `space_charge.refinement` | none | Only with `solver: rz`. `{radius_mm: 5, factor: [2, 1]}` adds a WARP child mesh from the axis out to the first coarse node at or beyond `radius_mm`, refined by `factor` in r and z. |
| `space_charge.scraper_mesh` | [32, 32] | Only with `solver: rz`. Transverse size of the 3D transport grid that WARP keeps for the vane scraper. WARP allocates full 3D arrays on this grid, so it stays independent of `mesh`. |
| `diagnostics.planes_m` | [0.001, 0.3, 1.0, 2.0, 2.401] | Distinct increasing crossing positions strictly inside the field domain. |
| `diagnostics.capture_tolerance` | 0.05 | Fractional half-width around the target energy, equivalent to ±5%. |

The optional [stability settings](STABILITY.md) only apply to
`--stability`. They leave the design, field and CW tracking inputs unchanged.

See [CW acceptance and matching](CW_MATCHING.md) for these options and
the [TRANSOPTR guide](../rfq_transop_design/README.md) for
`transoptr`, `iteration`, `phase_control`, `sections`, `exit`, `beam_diagnostics`
and the synchronous phase program. Use YAML booleans and numeric values.
The unified and standalone interfaces use different key names and units.

## Three common studies

1. **Change current.** Keep `project.name` and change `beam.current_ma`.
   With space charge off, this rescales current diagnostics. For a study of
   forces due to the beam, enable space charge. Keep the seed and source
   sampling fixed when comparing two currents.
2. **Compare electrode models.** Change `geometry.method` to `native` and
   run the full command. Keep the same profiles, voltage and grid. Compare
   `warp_design_comparison.json` and the dimensional on-axis fields.
3. **Include grounded electrodes with an existing triangular RF map.**
   Keep `geometry.method: triangles`, set `space_charge.enabled: true`
   and `space_charge.vanes: native`. This uses the same applied field.
   The scraper now follows the stepped native surface. Include this change
   when interpreting small differences in losses.

## Reuse and provenance

| Change | Earliest stage that needs new output |
|---|---|
| Beam energy, frequency, voltage, design phase, design sections or template contents | Design |
| Tip size, effective body size, extension, domain radius with extended vanes, arc sampling or geometry method | Geometry |
| External mesh, RF boundaries, other box dimensions or DC solver settings | Field |
| Source current, radius, spread, matching, particle count, tracking step, self-field settings or planes | Tracking |

The first three stages identify inputs with a 16-character digest. The design
key includes the converted design parameters, resolved paths and template hash.
An RFQ source override also contributes its content hash.
The geometry key includes the design identifier. The field key includes the
geometry identifier. Reuse requires a completed stage and its primary product.
The launcher does not hash the solver binaries, code changes or every generated
file. Use a new project name when those change. Avoid concurrent preparation of
the same stage in one project.

Saved field maps created before the fill-depth option used Warp’s default of 2.
To reproduce those solves, set `external_field.dfill: 2` explicitly.

Tracking always allocates a new run, including after a failed run. Use
`--analysis --run 3` to regenerate analysis files for a completed run.
The current YAML chooses the project. The saved run configuration supplies
the target and tolerance. Editing today's tolerance cannot change an earlier
run's classification. Preserve original files when exploring alternate cuts.

The [workflow implementation](../src/rfq_pipeline/workflow.py) starts WARP
stages in separate processes. The [data guide](DATA_CONTRACTS.md) lists the
files to retain when moving a study.
