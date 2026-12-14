# Standalone commands and historical examples

[Project home](../README.md) · [Design guide](../rfq_transop_design/README.md) · [Data formats](DATA_CONTRACTS.md)

Run these commands from the repository root after installation. They use
the earlier YAML and TOML interfaces with fixed output directories.
Running a command again can replace previous results in the same directory.
Use [the unified workflow](../README.md) for automatically numbered CW runs.

## ISAC2 analytical example

The [source table](../data/designs/isac2/table1.txt) has one initial row
and 87 physical cells spanning 2.0582 m. The quick and production cases
use the same source and different sampling densities.

```bash
python -m rfq_pipeline --config configs/isac2_quick.toml all
```

This writes normalized tables, coefficients, tip profiles, an analytical
field, symmetry checks and plots to `outputs/isac2_quick/`. Inspect
`pipeline_summary.json` and `field_diagnostics.png`. To run in smaller steps:

```bash
cfg=configs/isac2_quick.toml
python -m rfq_pipeline --config "$cfg" validate-design
python -m rfq_pipeline --config "$cfg" coefficients
python -m rfq_pipeline --config "$cfg" vanes
python -m rfq_pipeline --config "$cfg" fieldmap
python -m rfq_pipeline --config "$cfg" validate-field
python -m rfq_pipeline --config "$cfg" plot-field
python -m rfq_pipeline --config "$cfg" track --dry-run
```

The `vanes` command exports profiles. Use `warp-vanes` with a compatible
MIRFQ1 configuration for solid electrodes and a DC solve. The `all` command
ends with field diagnostics. The track dry run reads the saved map and
computes sampling and memory estimates without importing WARP.

For finer sampling, run
`python -m rfq_pipeline --config configs/isac2_production.toml all`.
Review the [production grid](../configs/isac2_production.toml) first.
Rebuild all derived files if the source table changes. Keep
`design_provenance.json` with the table and its hash.

To compare an independently generated DC solution of **the same design**,
provide an increasing on-axis CSV covering the full z range with columns
`z_m,ez_vpm_per_v`. Replace the example path below.

```bash
python -m rfq_pipeline --config configs/isac2_quick.toml compare-fields /path/to/warp_dc_axis.csv
```

Check the sign, amplitude and normalized shape. A shape match can hide
a factor-of-two normalization error.

## MIRFQ1 design and 3D field

The standalone design YAML looks up `runoptr.sh` on PATH. Make sure the
[TRANSOPTR environment](INSTALLATION.md) is ready first.

```bash
export PATH="$PWD/scripts:$PATH"
python -m rfq_transop_design.design_rfq configs/mirfq1_sections.yaml
python -m rfq_pipeline --config configs/mirfq1_warp.toml warp-vanes --dry-run
python -m rfq_pipeline --config configs/mirfq1_warp.toml warp-vanes
```

This uses `outputs/mirfq1_sections/vane_geometry.csv` and produces a
triangular field under `outputs/mirfq1_warp/`. To prepare the alternative
native field under `outputs/mirfq1_native/`, run the following command.

```bash
python -m rfq_pipeline --config configs/mirfq1_native.toml warp-vanes
```

The older `transoptr_smoke.yaml` and `mirfq1_transoptr.yaml` files include
machine-specific launcher paths. Adjust those paths in a copy before use.

## Standalone tracking

| TOML under configs/ | Map | Injection | Self-field |
|---|---|---|---|
| `mirfq1_warp.toml` | Triangles | Single load | Off |
| `mirfq1_native.toml` | Native | Single load | Off |
| `mirfq1_cw.toml` | Triangles | Continuous | Off |
| `mirfq1_cw_sc.toml` | Triangles | Continuous | Grounded native vanes |
| `mirfq1_cw_sc_native.toml` | Native | Continuous | Grounded native vanes |

Select a configuration after creating its map. For example:

```bash
cfg=configs/mirfq1_cw.toml
python -m rfq_pipeline --config "$cfg" track --dry-run
python -m rfq_pipeline --config "$cfg" track
```

The single-load example injects the initial population once. The CW examples
include plane diagnostics and record repeated injections. For short smoke
tests, copy the TOML under `configs/`, select a unique `project.output_dir`,
and set one injection period and zero coast periods. The separate YAML
launcher analyzes completed numbered runs. It does not scan these legacy directories.
