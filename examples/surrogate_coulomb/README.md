# Coulomb surrogate example

[Project home](../../README.md) · [Español](README.es.md) · [Dependencies](requirements.txt)

This standalone example trains a neural network to predict electrostatic
observables for a sampled distribution of charge. It runs separately from
the RFQ simulation. It does not replace WARP's field solver or track a beam.

## Run the demonstration

From the repository root, activate a Python environment and run:

```bash
cd examples/surrogate_coulomb
python -m pip install -r requirements.txt
python ejecutar_demo.py
```

The default demonstration generates 300 configurations with 2,000
macroparticles each. `python ejecutar_demo.py --full` uses 500 configurations
with 20,000 particles each. The default output directory is `resultados/demo/`.
Look for `dataset_coulomb.npz`, `modelo_subrogado.joblib`, `metricas.json` and
`paridad.png`. Inspect the parity plots and errors for each observable as
well as the global variance-weighted test score.

## Inputs and predictions

One row represents a complete physical configuration. The seven input
columns are three one-hot geometry indicators, charge in nC and three
lengths in mm. A Gaussian with 3 nC and widths 2.5, 3.5 and 5 mm becomes
`[0, 1, 0, 3.0, 2.5, 3.5, 5.0]`.

| Geometry | Indicator | Lengths |
|---|---|---|
| Uniform sphere | 1, 0, 0 | Common radius |
| 3D Gaussian | 0, 1, 0 | Standard deviations along x, y, z |
| Uniform ellipsoid, KV-like spatial projection | 0, 0, 1 | Semi-axes |

The third distribution describes spatial density only. It has no complete
four-dimensional transverse KV phase-space model. By default, the ten
targets are the aligned electric-field component at 0.5, 1 and 2 times each
respective axis scale, plus the potential at the origin. Fields use V/m and
potential uses volts. The compressed dataset stores `X`, `y` and
`metadata_json`. Inspect the latter for feature order, softening, seed,
parameter ranges and sampling count.

## Run the steps separately

Stay in the example directory. Choose the macroparticle count after a
convergence study. Keep it fixed across training examples.

```bash
python estudio_convergencia.py --particles 1024,2048,5000,10000,20000
python generar_dataset.py --samples 500 --particles 10000 --output datos/dataset_coulomb.npz
python entrenar_modelo.py --dataset datos/dataset_coulomb.npz --output resultados/modelo_subrogado.joblib
python predecir.py --model resultados/modelo_subrogado.joblib --geometry gaussian --charge-nc 3.0 --a-mm 2.5 --b-mm 3.5 --c-mm 5.0
python predecir.py --model resultados/modelo_subrogado.joblib --geometry sphere --charge-nc 2.0 --a-mm 5.0
python graficar_campo_eje_y.py --model resultados/modelo_subrogado.joblib --geometry gaussian --charge-nc 3.0 --a-mm 2.5 --b-mm 3.5 --c-mm 5.0 --output resultados/campo_eje_y.png
```

The plot mirrors the three positive y probes by odd symmetry and inserts
zero at the center. The connecting lines are visual guides. To predict a
field at arbitrary coordinates, include the observation point in the model
inputs and train on spatial samples.

## Numerical limits

The generator assigns charge Q/N to each macroparticle. Octant reflections
reduce dipole noise. Common random samples per geometry reduce variation
between configurations. The default Plummer softening fraction is 1.25.
The optional `--include-energy` flag adds a pairwise calculation with
quadratic cost. Test it on small samples first.

The model has no input for particle count or softening. Changing either
setting changes the training labels. Check predictions against direct
calculations within the training range before drawing conclusions.

The example was inspired by [Edelen et al., Physical Review Accelerators and Beams 23, 044601](https://doi.org/10.1103/PhysRevAccelBeams.23.044601).
