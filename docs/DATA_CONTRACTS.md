# Data formats and units

[Project home](../README.md) · [Physics](PHYSICS.md) · [Validation](VALIDATION.md)

## Design inputs

The unified [MIRFQ1 case](../configs/mirfq1.yaml) generates TRANSOPTR inputs.
The standalone [ISAC2 table](../data/designs/isac2/table1.txt) is a separate
whitespace-delimited input. Preserve the header and cell labels as strings.
The first row describes the initial condition with `Cell=0` and `Z=0`.

| Table column | Meaning | Unit |
|---|---|---|
| Cell | Cell label, including any terminal suffix | text |
| V | Intervane voltage | kV |
| Wsyn | Synchronous kinetic energy | MeV |
| A10 | Supplied longitudinal coefficient | dimensionless |
| Phi | Synchronous phase | degrees |
| a | Minimum aperture | cm |
| m | Modulation | dimensionless |
| L, Z | Cell length and end position | cm |

Retain optional columns for provenance. The analytical pipeline derives
coefficients from the geometry and records the supplied A10 separately.
Its `fort.75` export uses z in cm, A01 in cm⁻², A10 dimensionless and k in
cm⁻¹. The sectioned designer produces its own dense `fort.75`.

## Geometry

The sectioned designer writes `vane_geometry.csv`. Geometry generation
reads `z_cm`, `x_plus_cm`, `x_minus_cm`, `y_plus_cm`, `y_minus_cm` and
`metal_profile`. The plus coordinates must be positive, the minus coordinates
negative, and z finite and strictly increasing over the metal. The design
comparison also uses `A10` and `spatial_phase_rad`.

`vanes_manifest.json` records the source profile hash, dimensions, conductor
IDs, voltages and mesh filenames. Keep it beside all four NPZ meshes.
The arrays `vertices_m` and `faces` use meters and zero-based vertex indices.
STL exports use outward normals and meter-valued coordinates. Check the unit
setting in the CAD viewer. Native solids are reconstructed from profile rings.

## External field

The analytical HDF5 writer labels its format `rfq-fieldmap-v1`. The WARP
writer supplies geometry and normalization attributes. Both use the following
datasets. The first axis of a 3D array is x, the second y, the third z.

| HDF5 path | Shape | Unit |
|---|---|---|
| `axes/x_m`, `axes/y_m`, `axes/z_m` | One vector per axis | m |
| `fields/phi_per_v` | (Nx, Ny, Nz) | V per V of intervane amplitude |
| `fields/ex_vpm_per_v`, `fields/ey_vpm_per_v`, `fields/ez_vpm_per_v` | (Nx, Ny, Nz) | V/m per V of intervane amplitude |

Nx, Ny and Nz count **nodes**. A WARP mesh of 48 × 48 × 1160 intervals
produces 49 × 49 × 1161 nodes. To inspect the applied
map from a numbered run, replace the run number below if necessary.

```python
from pathlib import Path
import json
import h5py

run = Path("outputs/MIRFQ1/runs/run_001")
settings = json.loads((run / "inputs.json").read_text())
with h5py.File(settings["field_path"]) as h:
    x, y, z = (h[f"axes/{axis}_m"][:] for axis in "xyz")
    ez = h["fields/ez_vpm_per_v"]
    assert ez.shape == (len(x), len(y), len(z))
    on_axis = ez[abs(x).argmin(), abs(y).argmin(), :]
    peak_rf_vpm = on_axis * settings["intervane_voltage_v"]
    print(abs(peak_rf_vpm).max())
```

The on-axis CSV interface uses the header `z_m,ez_vpm_per_v`. Supply
increasing z values and cover the full comparison domain.

## Numbered runs

| File | Contents |
|---|---|
| `config.yaml` | User case saved at launch |
| `inputs.json` | Converted inputs, resolved field and manifest paths |
| `metadata.json` | Stage, status, UTC start, elapsed seconds, Python and package versions, Git commit and working tree status |
| `simulation.log` | Standard output and error from the stage process |
| `particles_final.npz` | Particles remaining in the domain, with x_m, y_m, z_m, vx_mps, vy_mps, vz_mps and CW pid |
| `particles_final.json` | Sampling, number injected, field bounds, survivor and crossing counts, self-field diagnostics when enabled |
| `crossings.csv` | One record per detected crossing, including reverse crossings |
| `crossings.png` | Raw current and forward phase histograms when events exist |
| `validation.csv`, `summary.json` | Per-plane measures after analysis. For the captured particles: phase centre, RMS and 90 % half width (`phase_*_deg`), energy RMS and 90 % half width (`energy_*_keV`), and the RMS longitudinal emittance in degrees of the RF period times keV (`eps_long_rms_deg_keV`) |
| `figures/validation.png` | Smoothed current, phases, bunching and last-plane phase–energy scatter |
| `matching.json` | Fitted entrance Twiss parameters and mismatch when matching is enabled |
| `populations.csv`, `entrance_groups.csv` | Exit-conditioned statistics and first-plane particle labels |
| `acceptance_*.csv`, `figures/acceptance.png` | [Phase and energy acceptance](CW_MATCHING.md) |

### Crossing columns

`t_cross` is time in seconds. `x,y,z` are in meters, and `vx,vy,vz` in m/s.
`pid` identifies a macroparticle within a run. `dir` is +1 for increasing z
and −1 for decreasing z. `phase_deg` includes the WARP phase offset and lies
in [0, 360). `weight` is the number of protons represented by the particle.

### Analysis columns

`forward` counts unique forward PIDs. `duplicate` counts further forward events
and `reverse` counts all reverse events. `first` and `last` are zero-based RF
period indices among the selected first forward crossings. Energies are in MeV.
Undefined metrics for empty planes appear as empty CSV cells or JSON null.
The [analysis implementation](../src/rfq_pipeline/diagnostics/analysis.py)
assumes equal weights and a proton rest mass.

To transfer a study, keep the numbered run, its design, geometry and field
folders, and the original template. Resolved paths may refer to the original
computer. Analysis of an existing run uses the saved case, particle JSON, final NPZ and
crossing CSV without reopening the field.
