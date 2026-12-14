# Troubleshooting

[Installation](INSTALLATION.md) · [Configuration](CONFIGURATION.md) · [Project home](../README.md)

## Python imports fail

Run from the checkout root. Check `python -c "import sys; print(sys.executable)"`
and install the project with `python -m pip install -e .` in that interpreter.
The designer and `run_rfq.py` also need the checkout files. A missing `yaml`
module means PyYAML is absent. For a headless session, set `MPLBACKEND=Agg`
and choose a writable `MPLCONFIGDIR`.

## WARP is missing or the wrong module loads

Check `python -c "import warpoptions; import warp; print(warp.__file__)"`.
Use an accelerator WARP environment with a compatible Python version and
compiled modules. Check the [capability probe](INSTALLATION.md) before a
large run. A passing core test suite may have skipped the WARP tests.

## TRANSOPTR fails on the first cell

Read the design's `simulation.log` and the trial's `stdout.txt`. Check
`command -v gfortran`, the executable permission on the configured launcher,
the template path, and the `.o` files in `TRANSOPTR_SRC`. Rebuild objects if
the compiler, operating system, precision or CPU architecture changed.
The bundled launcher avoids a dependency on GNU getopt. A custom wrapper
must preserve the trial working directory and generate fresh output files.

## The launcher requests an earlier stage

A changed input may have produced a different directory identifier. Run
the requested stage first or use the command without stage flags for a full
study. Review `inputs.json` before assuming an old map belongs to this design.
For interrupted jobs marked `running`, first establish whether a process is
still active. Use a fresh project name to rerun without damaging another job.

## The field seems twice as large or has the wrong sign

Check the normalized HDF5 units. Multiply by the X-to-Y voltage difference
once. In the static solution the X pair is positive and the Y pair negative.
Check the sine-to-cosine phase conversion and time origin. Ground all internal
conductors in the self-field solve. Compare the dimensional on-axis signal
as well as the normalized curves.

## No exit events or unexpected current

Check the source and planes against the map bounds. The first plane must be
beyond the full injection slice. Confirm the run covers the flight time,
including the slow tail. In a one-period entry test, downstream planes will
usually be empty. Inspect `crossings.csv` by PID and direction. A zero nominal
current gives zero-weight current diagnostics even if particles cross.
For positive-current self-field runs, inspect solver convergence throughout
`simulation.log`.

## The analysis selected the wrong run

Check `project.name` and specify `--analysis --run 2` for `run_002`.
Only completed numbered runs qualify. Standalone TOML runs use different
folders. Analysis reads the saved configuration. Editing the current YAML
does not change the earlier beam or energy cut.

## The job takes too long or exhausts memory

Test a short source duration first. Keep the source and plane geometry valid
when changing the time step. Inspect the field plan before increasing grid
resolution. Map storage estimates exclude solver work arrays, conductors,
particles and snapshots. Every space-charge step solves Poisson. Compare
runtime per step on the target machine before scaling up.
