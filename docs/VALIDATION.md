# Validation and interpretation

[Project home](../README.md) · [Physics](PHYSICS.md) · [Data formats](DATA_CONTRACTS.md)

## Automated checks

Run from the root in the environment you intend to use.

```bash
python -m unittest discover -s tests -v
python -m rfq_pipeline --config configs/isac2_quick.toml all
```

The [CI job](../.github/workflows/ci.yml) runs these commands with Python
3.12 on Ubuntu. Read the skipped-test count. Local accelerator checks require
WARP. The [drift test](../tests/test_cw.py) sends 192 particles through two
planes with and without space charge. The [electrode test](../tests/test_native_vanes.py)
checks opposite map biases, zero initial self-potential and grounded metal
with a charged beam. Neither test tracks a full RFQ.

## What to check in a new study

1. Record the commit, YAML, input template and solver builds. Check the beam
   species, energy, RF timing, voltage convention and units.
2. Check the final reference pass, phase residuals, aperture and optics warnings.
   Inspect the metal end separately from the fringe region.
3. Verify field signs, finite values, outer boundary placement and mesh
   convergence. Check both amplitude and shape on axis. The analytical
   `validate-field` command samples up to nine z planes for finiteness and
   transverse parity. Inspect the full array for production studies.
4. Run an entrance test and check the number injected, particle IDs and
   signed current. Set the last diagnostic upstream of the absorbing boundary.
5. Vary transverse and longitudinal resolution independently. Then refine
   the RF step and particle count. Repeat with several seeds. Compare the
   same planes and steady-state time windows. Record tolerances before
   comparing runs.
6. Increase injection and coast duration separately. Confirm the exit current
   reaches a plateau and assess the low-energy tail. Repeat the convergence
   study with space charge on, including the self-field grid and boundaries.

## Metrics

At each monitor the analyzer selects the first forward crossing per PID.
Let $N$ be the number injected, $F$ this set of forward crossings, and $K_0$
the configured target kinetic energy. All tracked macroparticles have equal weight.

- Transmission is $100|F|/N$ percent.
- Energy-window capture is $100|\{i\in F: |K_i/K_0-1|<\delta\}|/N$ percent.
  With $K_0=1$ MeV and $\delta=0.05$, the strict bounds are 0.95 and 1.05 MeV.
  The same target applies to upstream planes. Zero capture near injection is expected.
- $B_1=|\langle e^{i\phi}\rangle_F|$ is the first harmonic of the phase
  distribution. Two equally populated bunches separated by 180° can give a small
  value. Inspect the histogram as well.
- The signed current in one period is $ewf(N_+-N_-)$ in amperes, counting
  all crossings including repeats. The analysis figure uses a centered five-period
  average. Integrated particle fractions and plateau currents can differ.

Crossings use linear interpolation between consecutive states matched by PID.
A particle removed before the second snapshot can escape detection. Keep
monitors more than one maximum flight step from absorbing surfaces where possible.
An exit count below the injected count can include particles still in flight.
Use dedicated loss data to attribute losses to specific surfaces.

## Recorded MIRFQ1 example

These local results document the implementation at the time of the study.
They are comparison points, not acceptance thresholds. Generated study files
are excluded from Git. Different solver builds can change the last digits.

| Check | Recorded result |
|---|---|
| TRANSOPTR reference energy, 16 / 32 / 64 points per cell | 1.00426 / 1.00425 / 1.00428 MeV |
| Total modeled length including fringe | 2.400565 m |
| DC residual, triangles / native | 0.000841 / 0.000969 V |
| Relative RMS axial deviation from two-term design, triangles / native | 14.15% / 15.28% |
| CW injection | 120,000 particles, 200 RF periods plus 170 coast periods |
| First forward crossings at 2.401 m | 115,484 (96.24%) |
| First crossings within the energy window | 35,284 (29.40% of all injected particles) |
| Median energy of all forward exit particles | 0.22753 MeV |
| Median energy within the window | 0.99733 MeV |
| Particles remaining at the final step | 333 |

The CW reference used the triangular field at 30 keV, 162 MHz, 55.2 kV and
10 mA nominal current with space charge disabled. Its large low-energy
population explains the separation between transmission and capture.
The 333 particles inside the domain at the end do not count particles that
already passed through the exit.

A separate native-field entrance test with grounded electrodes and a
32 × 32 × 4200 transport mesh advanced 600 macroparticles for 150 steps.
It started at zero self-potential and ended with a residual near 0.000054 V.
It covered one RF period. Full space-charge transmission and spatial
convergence remain open validation tasks.
