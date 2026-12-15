# Stability and longitudinal acceptance on a fixed RFQ

From the checkout root, run

```bash
python run_rfq.py mirfq1.yaml --stability
```

This command builds or reuses the sectioned design, freezes the vane profile and
runs TRANSOPTR at zero and finite current. It uses the [local RFQSC element](../rfq_transop_design/transoptr/README.md)
for both passes, including the A10 gradient even when the original design used
the installed element. The study creates a separate numbered folder under
`outputs/MIRFQ1/stability/<design-id>/`. It leaves the design and particle runs
intact. The normal workflow skips this study. There are no extra WARP monitors.

## Inputs

The code uses the uncoupled mode-5 MIRFQ template. A single ellipsoid carries
the entire charge per RF period, Q = I/f. The full native phase width comes
from `beam.longitudinal_full_width_deg` (90° in MIRFQ1). Native diameters are
twice the native half-axes, which are √5 times RMS. The template longitudinal
emittance and correlations follow the existing design convention. This source
differs from the continuous WARP injection. The CW matching flag has no effect
on the paired ellipsoids.

| Setting under `stability` | Default | Meaning |
| --- | --- | --- |
| `current_ma` | `beam.current_ma` | Positive current paired with 0 mA, independent of the WARP space charge switch |
| `emittance_n_mm_mrad` | From template | Common transverse normalized RMS emittance, without an extra π. The template value is native geometric emittance in cm rad times βγ × 10000/5. Specify a common value explicitly for unequal transverse emittances. |
| `phase_samples` | 360 | Even count over one RF cycle including the reference phase |
| `energy_samples` | 21 | Odd count including both endpoints and nominal kinetic energy |
| `energy_half_range_ev` | 1500 | Half-width around nominal injection energy |
| `phase_refinement_deg` | 1 | Numerical tolerance for each eigenphase on the two finest verification grids |
| `compare_cached_meshes` | true | Include completed grids with the same geometry, domain and solver settings as the case field |

To repeat at 1 mA, copy the example, uncomment `current_ma: 1.0` under
`stability` and pass the copy to the launcher. The study uses separate
directories for each invocation. Its `config.yaml`, `comparison.json`,
`metadata.json` and subdirectories record the inputs and run status.

## Reading the optics

Start with `stability.json` and `stability.png`. The phase and energy checks
apply to the synchronous trajectory only. Read `comparison.csv` for native
aperture occupancy. In the paired study the envelope multiplier is one.
Once a native half-axis reaches the metal or the phase half-width exceeds
180°, the linear model no longer describes the full bunch. All following
periods have `within_envelope_limits=false`. This flag is conservative.
No particle is removed by the envelope calculation.

### Two-cell phase advance

`periods.csv` uses overlapping pairs within one regular section. RM and exit
elements are excluded. Every pair starts and ends at a cell boundary. At
each boundary a cubic spline evaluates each cumulative 2×2 block of
`fort.envelope` in the fixed entrance momentum convention. The code checks
for coupling, equal field tables and identical effective decks except for
charge. For each plane it forms

$$
P=M(s_{i+2})M(s_i)^{-1},\qquad
\cos\sigma=\frac{\mathrm{tr}(P)}{2\sqrt{\det P}}.
$$

The sign of the upper-right entry selects the branch of the angle.
A nonpositive determinant aborts the study. If either cumulative determinant
differs from one by more than 0.01, the pair is excluded. The 1% guard and
1° refinement tolerance are numerical choices. Marginal and hyperbolic
blocks have no reported real oscillatory phase. An elliptic block must
agree across both refinements and currents are checked separately.
`resolved` requires all three axes. `resolved_before_limits` additionally
requires that the envelope still fits. Changes in the local optics and a
mismatched input can give strongly varying maps. A hyperbolic local block
alone cannot prove global instability in an accelerating RFQ.

### Hofmann coordinates

For each transverse axis t the report gives σₗ/σₜ, the tune depressions
σ/σ₀, projected emittance ratio εₗ/εₜ at the midpoint and their product
(εₗσₗ)/(εₜσₜ). A value of one for this last quantity indicates equipartition
in the uncoupled model. The table flags crossings of 1:2, 1:1 and 2:1
between adjacent resolved periods in the same section. Check
`within_envelope_limits` before interpreting them. The plot marks points
after a limit with crosses.

The 0.9–1.4 emittance-ratio range follows [Zhang, IPAC 2021](https://proceedings.jacow.org/ipac2021/papers/mopab207.pdf).
It is a design guideline. The reference lines carry no growth rates or
stop-band widths. Quantitative stability boundaries require a chart for
the appropriate emittance ratio and distribution. The code never declares
a design safe based on a crossing or its absence.

## Local bucket and entrance scan

`buckets.csv`, `separatrices.csv` and `buckets.png` describe the local
zero-current separatrix. At each controlled cell exit, freeze the programmed
phase, reference energy and averaged gradient G = πqVA₁₀/(4L).
With phase in radians and kinetic energy in MeV the Hamiltonian is

$$
H=\frac{h}{2}(\Delta W)^2+G(\sin\phi-\phi\cos\phi_s),
\qquad h=\frac{2\pi}{\lambda mc^2(\beta\gamma)^3}.
$$

The curve through the saddle at −φₛ gives the two branches ±ΔW.
The CSV stores the positive branch. Unmodulated cells have zero bucket
area. The smooth approximation omits rapid changes in the coefficients.
See the [USPAS longitudinal equations](https://www.classe.cornell.edu/~hoff/LECTURES/23USPAS/notes07.pdf)
and [RFQ bunching procedure](https://proceedings.jacow.org/HB2012/papers/weo3b04.pdf).

`acceptance.png` and `acceptance_<model>.csv` use a separate on-axis
integration from z = 0 through the end of the design. Each trial starts
at an offset from `rf.tracking_phase_deg`. A symmetric kick–drift–kick
integrator advances kinetic energy and time of flight. The design model
uses the same A10 k sin(ψ)/2 axial law as RFQSC. The map calculation
samples the stored normalized Ez at x = y = 0 with linear interpolation.
The RF sine convention corresponds to the WARP cosine with its −90° offset.
The test counts energies within `diagnostics.capture_tolerance` at the exit.
Trajectories that reach nonpositive energy stop and count outside the window.

`acceptance_comparison.csv` separates the fraction of sampled phases at
nominal energy from the uniform phase–energy grid fraction. The change in
classification compares integration samplings for one field. Compare
different map rows to evaluate mesh sensitivity. These scans omit transverse
motion, vane interception, collective fields and CW time weighting. Use
[CW particle tracking](CW_MATCHING.md) to measure actual capture.

### Optional mesh comparison

Generate the configured map once with `--geometry` followed by `--field`.
For each additional mesh change only `external_field.mesh` in a copy of
the YAML, keep the project name and run `--field` again. Return to the
original case and run `--stability`. The study checks the profile hash,
axis order and voltage normalization. Without the configured cached map
it runs just the analytical scan. Changing the mesh can also change the
tracking time step, so check it separately in any CW comparison.

## MIRFQ1 example results

With the supplied 162 MHz example, the common normalized transverse RMS
emittance inferred from the TRANSOPTR template was 0.04798 mm mrad. The
following local comparison used 32 and 64 field points per cell, with the
same frozen electrode geometry in both current runs.

| Current | Resolved two-cell windows versus 0 mA | Resolved before envelope limits | Peak native occupancy x / y |
| --- | ---: | ---: | ---: |
| 1 mA | 91 / 119 | 91 | 0.73 / 0.82 |
| 10 mA | 69 / 119 | 1 | 1.42 / 1.59 |

At zero current all 119 windows were elliptic in all three planes. In the
10 mA calculation the longitudinal half-width first exceeded 180° near
7.9 cm and the envelope first reached the aperture near 40.6 cm. These
locations identify limitations of the input ellipsoid model. A CW loss
location would require particle tracking.

The independent zero-current axial scan used the triangle geometry, 360
phases and 21 energies from 28.5 to 31.5 keV. The values below refer to
the 30 keV slice and the 0.95–1.05 MeV exit window.

| Axial field | Fraction of phases in window |
| --- | ---: |
| Two-term design | 82.8% |
| WARP 48 × 48 × 1160 | 27.5% |
| WARP 48 × 48 × 2320 | 40.3% |
| WARP 48 × 48 × 4640 | 43.3% |
| WARP 48 × 48 × 9280 | 44.2% |
| WARP 96 × 96 × 2320 | 39.2% |

Increasing the phase sample count to 1440 at nominal energy changed these
fractions by at most 0.21 percentage points. The spread between meshes is
larger. Recheck the shortlisted fields with transverse refinement and
continuous particle tracking before ranking designs by capture.
