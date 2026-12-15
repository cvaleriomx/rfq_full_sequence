# Installation on macOS and Ubuntu

[Project home](../README.md) · [Troubleshooting](TROUBLESHOOTING.md)

Use a Bash or Zsh terminal and keep the checkout available. The main launcher,
design modules, templates and examples run from the repository root.

```bash
git clone https://github.com/cvaleriomx/rfq_full_sequence.git
cd rfq_full_sequence
```

## Python core

Choose one installation route. The first creates a Conda environment with
the optional example dependencies. The second uses an existing Python 3.11+
environment, such as one that already contains accelerator WARP.

```bash
conda env create -f environment.yml
conda activate rfq_pipeline_core
```

Or install into the current environment.

```bash
python -m pip install -e .
```

The [package definition](../pyproject.toml) lists NumPy, pandas, PyYAML,
h5py, SciPy and Matplotlib. Both routes support the table-based example and analysis.
On a headless machine, use `export MPLBACKEND=Agg`.

```bash
python run_rfq.py --help
python -m unittest discover -s tests -v
python -m rfq_pipeline --config configs/isac2_quick.toml all
```

Check `outputs/isac2_quick/pipeline_summary.json`. WARP-dependent tests skip
when `warpoptions` is unavailable. Run the [validation checks](VALIDATION.md)
again in the accelerator environment.

## Accelerator WARP

The field and transport steps require the accelerator code with its compiled
Fortran modules. A package named `warp` alone does not establish compatibility.
Use your lab's working accelerator installation. The core environment file
leaves this external dependency to the user.

```bash
conda activate warp_2
python -m pip install -e .
python - <<'PY'
from rfq_pipeline.geometry.warp_vanes import load_warp
wp = load_warp(serial=True)
print(wp.__file__)
for name in ("MultiGrid3D", "Triangles", "Box", "ZCylinder", "ParticleScraper", "addnewegrd"):
    print(name, hasattr(wp, name))
PY
```

The default case requires `Triangles`. Native construction uses `Box` and
`ZCylinder`. The tracking workflow runs in serial mode. Before launching a long
run, check the capabilities and run the short entry test in the [README](../README.md).

## TRANSOPTR

The design stage needs a working TRANSOPTR build and compatible Fortran
objects. The repository includes a launcher and a separate RFQSC source file,
not a full TRANSOPTR distribution. Compile the external source with the precision,
compiler and architecture appropriate to your installation.

On macOS with Homebrew, install GCC if gfortran is absent. On Ubuntu, install
the Fortran compiler and build tools if needed.

```bash
# macOS
brew install gcc
```

```bash
# Ubuntu
sudo apt update
sudo apt install gfortran build-essential
```

Point the included [launcher](../scripts/runoptr.sh) at the directory containing
the compiled `.o` files. Replace the example path with yours.

```bash
export TRANSOPTR_SRC="$HOME/work1/transoptr-master/src"
export FC=gfortran
command -v "$FC"
ls "$TRANSOPTR_SRC"/*.o | head
python run_rfq.py mirfq1.yaml --design
```

The launcher compiles the generated `sy.f` with `-std=legacy -finit-local-zero`,
links the objects and executes `./optr` in the working directory for each trial.
For a custom build, set `transoptr.command` to the path of a compatible wrapper.
It must read the generated inputs and write TRANSOPTR outputs in the current
trial directory. Keep custom compiler flags in that wrapper.

## Convenience activation

From the root, `source scripts/activate_rfq.sh` activates `warp_2` when
`$HOME/miniforge3/bin/activate` exists. Set `RFQ_ENV` first to choose another
environment. For Conda installed elsewhere, activate the environment manually.
The script adds the local source directories to `PYTHONPATH`, includes
`/opt/homebrew/bin` on PATH and configures headless Matplotlib. It does not
install packages or compile TRANSOPTR. Reapply environment settings in each
new shell.
