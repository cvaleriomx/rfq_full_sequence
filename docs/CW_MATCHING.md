# CW acceptance and automatic matching

The [MIRFQ1 example](../configs/mirfq1.yaml) retains continuous injection
and five monitors. All population statistics use the recorded crossings.
There is no extra Warp monitor or per-step diagnostic.

## Reprocess saved data

From the repository root, select an existing run with its own saved configuration.

```bash
python run_rfq.py mirfq1.yaml --analysis --run 1
```

The analysis reads `crossings.csv`, `particles_final.json`, `particles_final.npz`
(with particle IDs) and `config.yaml`. It refreshes the reports in that run.
Only the first forward crossing per particle and monitor enters the new tables.
The last monitor defines each particle's population at every earlier monitor.

| Population | Meaning |
| --- | --- |
| captured | Exit kinetic energy satisfies `abs(E / target - 1) < capture_tolerance` |
| low, high | Exit energy below or above the window, including the corresponding edge |
| remaining | No forward exit recorded and still present in the final snapshot |
| missing | No forward exit recorded and absent from the final snapshot |

The low-energy tail counts toward transmission. Missing IDs give no loss position.
Check `summary.json` for the population counts and `exit_observed`. A short
entry test cannot establish the final capture efficiency. Increase coast time
if significant numbers are still in flight.

* `populations.csv` reports counts, energy and transverse spreads and
  B₁ = |mean(exp(iφ))| by population at each monitor.
* `entrance_groups.csv` links particle IDs to measured first-plane phase,
  kinetic energy and exit classification.
* `acceptance_phase.csv`, `acceptance_energy.csv` and
  `acceptance_phase_energy.csv` give counts and percentages within each
  first-plane bin. Empty bins have undefined percentages and appear gray
  in `figures/acceptance.png`. The existing `validation.csv` uses all
  injected particles as its denominator.
* Use `diagnostics.phase_bins` and `diagnostics.energy_bins` to set the
  resolution (12 each by default). These are histogram bins, independent
  of the number of monitors. Check the observed counts before interpreting
  sparse bins. The sampled distribution limits the measured acceptance.

## Compare two sources

Copy the example and edit the existing keys. To isolate matching, change only
`matching.enabled` in the copy and keep the same seed, map, current and duration.

```bash
cp configs/mirfq1.yaml matched.yaml
# Set matching.enabled to true in matched.yaml before running.
python run_rfq.py mirfq1.yaml
python run_rfq.py matched.yaml
```

The default method is `minimax`. It requires continuous injection at z = 0
and the verified TRANSOPTR design. The fit uses the finest available
`fort.envelope` and the regular cell boundaries in `history.csv`. For each
transverse plane it interpolates the cumulative linear maps, normalizes
their determinant to one and forms overlapping two-cell periods. It pulls
the periodic ellipses of stable periods back to the entrance and minimizes
the largest Bmag (half the trace of the inverse target ellipse times the
trial ellipse, both at unit emittance). A perfect fit gives one.
`matching.json` records Twiss parameters, excluded unstable periods and the
worst mismatch before and after fitting. The workflow stops if no stable
period is available.

The source scales a uniform disk and correlates its slopes with position
using independent Gaussian noise. By default each geometric RMS emittance
is estimated as half the original radius times the transverse velocity
spread divided by the nominal speed. For measured normalized RMS emittances
set `matching.emittance_n_mm_mrad` to an array in x, y order. Verify these
inputs against the source. A smaller linear mismatch alone cannot predict
capture in nonlinear RF fields or with space charge.

To sample a wider energy range, set `beam.energy_sigma_ev` to a positive
value such as 300 for a 30 keV beam. The Gaussian is truncated at four
standard deviations, which must be below the nominal energy. The time
step and first monitor spacing account for the fastest allowed proton.
Zero keeps the original source. The first monitor can already show some
energy variation due to the RF field. Matching and source spread reuse the
same design and field when all other settings are unchanged.

## Longitudinal check

In a separate copy set `transoptr.f65_gradient` to true to select the
[local RFQSC element](../rfq_transop_design/transoptr/README.md).
The default uses the installed element. A custom source override and this
flag are mutually exclusive. Changing the element creates a separate design
cache entry and affects downstream geometry and field reuse.

```bash
python run_rfq.py mirfq1.yaml --design
python run_rfq.py gradient.yaml --design
python -m rfq_transop_design.check_f65 "$BASE_DESIGN" "$GRADIENT_DESIGN"
```

Set the two shell variables to the design folders printed by the first
two commands. The check uses the finest verification grid and integrates
the on-axis time and energy equations and their first variations with
DOP853. It reports the final kinetic energy, M55 and absolute M55 error
for each design. Use a singly charged positive beam at zero current and
A10 equal to zero at both ends. This tests the linear longitudinal response
independently of Warp tracking.
