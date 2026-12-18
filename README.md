# RFQ simulation with TRANSOPTR and WARP

[Español](README.es.md) · [Installation](docs/INSTALLATION.md) · [Optimization](docs/OPTIMIZATION.md) · [Configuration](docs/CONFIGURATION.md) · [Physics](docs/PHYSICS.md) · [Data formats](docs/DATA_CONTRACTS.md) · [Validation](docs/VALIDATION.md) · [Troubleshooting](docs/TROUBLESHOOTING.md)

Design a radio-frequency quadrupole (RFQ), build four vane electrodes, solve for their
electric field, and track a continuous proton beam through the RFQ. The main example,
**MIRFQ1**, starts at 30 keV and targets 1 MeV at 162 MHz. The RFQ bunches the
incoming beam. The TRANSOPTR reference calculation and WARP particle tracking use
different beam descriptions, explained in the [design guide](rfq_transop_design/README.md).

## Choose a starting point

| Goal | Requirements | First command from the repository root |
|---|---|---|
| Check the Python installation in a few seconds | Python dependencies | `python -m rfq_pipeline --config configs/isac2_quick.toml all` |
| Generate and verify a MIRFQ1 design | Python and compiled TRANSOPTR | `python run_rfq.py mirfq1.yaml --design` |
| [Study stability, separatrices and on-axis acceptance](docs/STABILITY.md) | TRANSOPTR and optional cached WARP fields | `python run_rfq.py mirfq1.yaml --stability` |
| Run the full MIRFQ1 study | Python, TRANSOPTR and accelerator WARP | `python run_rfq.py mirfq1.yaml` |
| [Optimize the design with a genetic algorithm](docs/OPTIMIZATION.md) | TRANSOPTR and accelerator WARP | `python run_rfq.py mirfq1.yaml --optimize mirfq1_ga.yaml` |
| Reprocess an existing numbered run | Python and local tracking results | `python run_rfq.py mirfq1.yaml --analysis --run 1` |

The quick ISAC2 example builds an analytical field from a supplied table. It skips
particle tracking. The [installation guide](docs/INSTALLATION.md) covers macOS,
Ubuntu, Conda, and the external solvers.

## Run MIRFQ1

With the dependencies installed and the `warp_2` Miniforge environment available,
run these commands from the checkout.

```bash
source scripts/activate_rfq.sh
python run_rfq.py mirfq1.yaml
```

Edit [configs/mirfq1.yaml](configs/mirfq1.yaml) to change the case. The default
uses triangulated vanes, 55.2 kV between the X and Y pairs, 10 mA nominal current
and **space charge off**. The current sets the macroparticle weight. Enable
`space_charge.enabled` to include the beam's electric field.

The default run injects 120,000 macroparticles and advances 55,500 steps.
See [CW acceptance and automatic matching](docs/CW_MATCHING.md) to classify
existing crossings by exit energy, fit entrance Twiss parameters, or check
the optional TRANSOPTR longitudinal gradient. The example keeps its five monitors.

For a short entry test, copy the YAML, set `tracking.injection_periods` to
`1` and `tracking.coast_periods` to `0`, and pass the copy to the launcher.
Expect empty downstream monitors in this test. A full space-charge run solves
Poisson at each step and can take many hours.

## Run one stage at a time

```bash
python run_rfq.py mirfq1.yaml --design
python run_rfq.py mirfq1.yaml --geometry
python run_rfq.py mirfq1.yaml --field
python run_rfq.py mirfq1.yaml --tracking
python run_rfq.py mirfq1.yaml --analysis
```

| Stage | What to check before continuing |
|---|---|
| Design | In `phase_validation.json`, check both the target energy and refinement flags. Review beam clearance separately. |
| Geometry | Inspect `vanes_3d.png`, the four STL files and the end of the metal in `vanes_manifest.json`. |
| Field | Check the residual in `warp_preparation.json` and the on-axis comparison in `warp_design_comparison.png`. |
| Tracking | Monitor `simulation.log`. Check injection count, monitor positions and residuals if space charge is on. |
| Analysis | Read `summary.json` and `validation.csv`. Inspect the current plateau, phase distribution and exit energy in `figures/validation.png`. |

With no stage flag, the launcher prepares missing inputs, starts a new tracking run
and analyzes it. A single stage requires completed upstream products. The first
three stages reuse matching results even when selected explicitly. Each tracking
invocation creates a new numbered folder. Analysis defaults to the latest completed
tracking run and uses its saved YAML. To select a specific run, use
`--analysis --run 2` for `run_002`.

## Find and reproduce results

```text
outputs/MIRFQ1/
├── design/<id>/                 TRANSOPTR inputs, profiles and verification
├── geometry/<id>/               vane meshes and manifest
├── fields/triangles/<id>/       normalized field and comparison
├── fields/native/<id>/          alternative field when requested
└── runs/run_001/
    ├── config.yaml              saved case
    ├── inputs.json              effective settings and input paths
    ├── metadata.json            commit, working tree status, versions and duration
    ├── simulation.log
    ├── particles_final.npz
    ├── particles_final.json
    ├── crossings.csv
    ├── crossings.png
    ├── validation.csv
    ├── summary.json
    └── figures/validation.png
```

The launcher prints each working directory. Generated outputs stay local.
Archive the run and its upstream inputs together. See [data formats](docs/DATA_CONTRACTS.md)
for units and [configuration](docs/CONFIGURATION.md) for reuse rules.

**Transmission and capture answer different questions.** Transmission counts
injected particles that crossed a plane in the forward direction. Capture adds
an energy window around the target. For example, the reference run recorded
96.24% crossing the exit and 29.40% within 5% of 1 MeV. These are finite-run
results without space charge. See [validation and limitations](docs/VALIDATION.md)
before comparing them to another design.

## Project map

- [run_rfq.py](run_rfq.py) launches the [workflow](src/rfq_pipeline/workflow.py).
  [case.py](src/rfq_pipeline/case.py) converts the case into stage inputs.
- [TRANSOPTR design](rfq_transop_design/README.md) covers phase control, the exit
  opening, Twiss initialization, beam diagnostics and fixed-geometry studies.
- [Geometry](src/rfq_pipeline/geometry), [fields](src/rfq_pipeline/fields),
  [tracking](src/rfq_pipeline/tracking), [space charge](src/rfq_pipeline/space_charge)
  and [diagnostics](src/rfq_pipeline/diagnostics) contain the physics routines.
- [Table-based design](src/rfq_pipeline/design) reads historical input tables.
  [Standalone commands](docs/STANDALONE.md) cover ISAC2 and the earlier MIRFQ1 interfaces.
- [Historical 110-cell case](benchmarks/reference_110/README.md) and
  [Coulomb surrogate example](examples/surrogate_coulomb/README.md) are separate studies.
- [Tests](tests) and the [CI workflow](.github/workflows/ci.yml) describe the automated checks.
