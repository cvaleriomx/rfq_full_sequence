# Designing the RFQ with TRANSOPTR

[Project home](../README.md) · [Español](README.es.md) · [Installation](../docs/INSTALLATION.md) · [Field model](../docs/PHYSICS.md)

The design stage builds a sequence of cells, runs TRANSOPTR to obtain energy
feedback and verifies a complete reference trajectory. Its principal handoff
to WARP is the sampled aperture profile in `vane_geometry.csv`. Run commands
from the repository root.

```bash
python run_rfq.py mirfq1.yaml --design
```

Find the stage directory printed by the launcher under
`outputs/MIRFQ1/design/<id>/`. It contains the generated `design.yaml`.
Use that file for auxiliary tools that expect a design-only YAML instead
of the unified [case file](../configs/mirfq1.yaml).

## How the design develops

[design_rfq.py](design_rfq.py) generates trial cells and TRANSOPTR inputs.
[sections.py](sections.py) prescribes focusing, modulation and synchronous
phase. [phase_control.py](phase_control.py) samples the field and adjusts
the trial geometry to control phase error. The example uses a 220-cell
iteration limit, a 0.15° trial tolerance, up to 12 trials and 16 field
points per cell. The schedule is a starting design for optimization.

| Section | Recorded MIRFQ1 count | Function |
|---|---:|---|
| RM | 4 | Radial matching with modulation 1 and phase −90°. The aperture shrinks from 12 mm. |
| MS | 20 | Increase focusing toward B = 12 and modulation toward 1.08. |
| MB | 50 | Move toward modulation 1.25 and phase −45°. |
| MBA | 25 | Approach B = 10, modulation 1.8 and phase −30°. |
| MA | 28 | Continue acceleration to the reference energy criterion. Its length can change. |
| TC | 1 | Smoothly end the modulation. |
| OM | 3 | Open the unmodulated electrodes to the RM entrance radius. |
| FF | 1 | Sample the approximate downstream fringe over 1 cm without metal. |

This example has 127 regular cells and 132 design records including the exit.
The `nfsp` schedule uses `ms_cells_after_rm`, `mb_cells`, `mba_cells`,
`B_peak` and `B_acc`. Three optional keys set intermediate targets:
`phi_ms_deg` (default −88°) ends MS, and `m_mb` (1.25) and `phi_mb_deg` (−45°)
end MB. Omitting them keeps these values and the cached designs.
The alternative `fsp` schedule uses SH, GB and ACC
with `sh_cells`, `gb_cells` and the RM focusing strength. Check the resulting
`sections.json` and `rfq_sections.png` whenever you change the schedule.

### Exit opening

For the default three equivalent cells, the OM length is
$3\beta_{\rm TC}\lambda/2$, using the speed at the end of TC.
Let $u$ range from zero to one across the entire opening. The sampled radius is

$$a(u)=a_i+(a_f-a_i)(10u^3-15u^4+6u^5).$$

Its first and second derivatives vanish at both ends. The recorded opening
was about 12.835 cm long and expanded from about 4.49 mm to 12 mm.
Set `exit.final_aperture_cm` to `rm_entrance` to follow the entrance radius.
With `opening_cells: 0`, the constant unmodulated section uses
`unmodulated_length_cm`. The FF envelope belongs to the reference model.
For the numerical field, the mesh extends into vacuum beyond the metal.

## Read the results

| File | Interpretation |
|---|---|
| `phase_validation.json`, `phase_validation.png` | Complete-pass energy, phase, refinement, section counts and exit opening |
| `history.csv` | Cell construction history from successive trials |
| `verification/points_*/` | Effective data decks and complete-pass results at each sampling density |
| `table1.txt`, `table_pipeline.txt` | Designer table and pipeline-format table |
| `fort.75`, `sy.f` | Dense RF coefficients and generated TRANSOPTR calling program |
| `vane_geometry.csv`, `vane_geometry.png` | Ideal tip coordinates and metal flags |
| `beam_input.json` | Declared and effective input quantities after conversion |
| `beam_optics.csv`, `beam_phase_advance.csv` | Projected optics and regular-cell pair advances |
| `beam_optics_summary.json`, `beam_optics.png` | Section maxima, critical positions, plots and warnings |

[verify_phase.py](verify_phase.py) repeats the final pass at the base
density, twice and four times that density when the 9,999-node limit allows.
It requires at least two resolutions. The combined refinement check uses
a maximum phase error of 0.5° and a final energy difference of at most
0.001 MeV between the two finest resolutions. Check `target_reached`
separately. The example energy goal is 1 MeV ±0.010 MeV. A reference
trajectory can pass these checks even when the beam exceeds the aperture.

## Beam input and optics

The `template_twiss` option reads Twiss parameters and geometric emittances
from the parameter block in [the input deck](../configs/mirfq1_transoptr.dat).
The dimensions on the fourth line serve as a fallback. For a prescribed
full width $\Delta\phi$ in degrees, the reference half-length is
$v\Delta\phi/(720 f)$. A 90° full width at 30 keV and 162 MHz gives
1.850 mm. The conversion preserves longitudinal alpha and emittance,
adjusts beta and records the effective correlations. The WARP CW source
separately samples transverse positions and velocities at each time step.

The sample transverse emittances are 0.003 cm·rad and the transverse beta
values are 31.5 and 33.6 cm. For the 90° case the effective longitudinal
beta is about 69.83 cm, compared with 47.27 cm in the template. Check
`beam_input.json` for the actual values in a run.

To regenerate optical diagnostics without rerunning the design, substitute
the printed design directory for the example shell variable.

```bash
design_dir="outputs/MIRFQ1/design/REPLACE_WITH_ID"
python -m rfq_transop_design.beam_diagnostics "$design_dir/design.yaml"
```

Keep the matching history, sections, geometry and verification files together.
The following conventions matter when reading the plots.

- Occupancy equals `envelope_multiplier` times the envelope divided by aperture.
  FF has no metal and is excluded. Confirm `envelope_convention` before using
  sigma terminology. The limits under `beam_diagnostics` produce warnings.
- The code converts the phases in `fort.81` and `fort.83` from turns to degrees.
  Pair advances exclude section crossings and exit sections. They describe
  transported optics and differ from the RF synchronous phase.
- Projected Twiss parameters use second moments. Normalized emittance includes
  the relativistic factor βγ. Coupling and large longitudinal widths limit the
  interpretation of projected optics and local linear energy conversions.
- For Bmag, provide an independent matched reference CSV with columns
  `z_cm,x_alpha,x_beta_cm,y_alpha,y_beta_cm`. In the uncoupled case, Bmag = 1
  indicates matched Twiss parameters. Results remain undefined outside the
  reference range or when no reference exists.

## Fixed-geometry studies

For a paired mode-5 comparison with local two-cell eigenphases, tune
depression, Hofmann coordinates, separatrices and a phase-energy scan,
run `python run_rfq.py mirfq1.yaml --stability`. The [stability guide](../docs/STABILITY.md)
explains the assumptions and the resolution checks. Use `periods.csv`
for this study. The legacy `Sig0T` and `Sig0L` table fields are empirical
reporting quantities and are excluded from the calculation.


Use the completed design directory from the previous example. Choose separate
output directories if retaining multiple comparisons.

```bash
python -m rfq_transop_design.compare_bunch_widths "$design_dir/design.yaml" --output outputs/width_study
python -m rfq_transop_design.compare_current "$design_dir/design.yaml" --prepare-only --output outputs/current_inputs
python -m rfq_transop_design.compare_current "$design_dir/design.yaml" --current-ma 1 --emittance-n-rms 0.25 --output outputs/current_study
```

The width comparison uses a fixed cell history and the effective baseline
deck, then tests 180° and 90° full widths. Earlier zero-current runs at these
widths both gave 1.00425 MeV at 64 points per cell. This checks reference
energy sensitivity. Capture requires particle tracking.

The current comparison uses TRANSOPTR mode 5 with one bunch per RF period.
The bunch charge is $I/f$, about 6.173 pC at 1 mA and 162 MHz. Mode 5 uses
native dimensions of $\sqrt{5}$ times RMS and native geometric emittance of
five times RMS. For normalized RMS emittance in mm·mrad without an extra π,

$$\epsilon_{\rm native}[\mathrm{cm\,rad}]
=5\epsilon_{n,\rm rms}[\mathrm{mm\,mrad}]10^{-4}/(\beta\gamma).$$

The longitudinal template emittance retains its native convention. Both
runs use the [local RFQSC routine](transoptr/README.md) and the same initial
matrix. Check the generated input values, `comparison.json`, `comparison.csv`,
`refinement_comparison.csv` and `comparison.png`.

| Previously recorded quantity | 0 mA | 1 mA |
|---|---:|---:|
| Reference kinetic energy (MeV) | 1.00420 | 1.00418 |
| Exit RMS energy spread (keV) | 4.177 | 7.464 |
| Exit RMS length (mm) | 0.3820 | 0.3243 |
| Maximum native x occupancy | 1.800 | 1.795 |
| Maximum native y occupancy | 1.559 | 1.609 |

The equivalent envelope exceeded the aperture in both runs. These bunched
reference studies cannot establish the transmission of a continuous beam.

## Background reading from the original design notes

- [Zhang et al., PRAB 23, 042003](https://journals.aps.org/prab/abstract/10.1103/PhysRevAccelBeams.23.042003)
- [Beam Dynamics of the TRIUMF ISAC RFQ](https://proceedings.jacow.org/l96/PAPERS/TUP32.pdf)
- [Beam Dynamics Studies on the ISAC RFQ](https://proceedings.jacow.org/pac97/papers/pdf/2W028.PDF)
- [HSI RFQ Upgrade](https://proceedings.jacow.org/ipac2016/papers/mopoy016.pdf)
- [TRI-BN-22-07](https://beamphys.triumf.ca/~oshelb/physnotes/RFQISAC/RFQ.pdf)
