"""Run one Warp stage per interpreter to isolate global Fortran state."""
import json
from pathlib import Path
import sys

from .config import PipelineConfig
from .warp_vanes import build_geometry, prepare_warp
from .tracking import run_warp_tracking


def execute(stage, folder):
    data = json.loads((folder / "inputs.json").read_text())
    if stage == "tracking":
        run_warp_tracking(data.pop("field_path"), folder / "particles_final.npz", data)
        return
    geometry_dir = data.pop("geometry_dir", None)
    config = PipelineConfig(folder / "inputs.json", folder, {
        "project": {"output_dir": str(folder)}, "warp_vanes": data})
    if stage == "geometry":
        build_geometry(config)
    elif stage == "field":
        prepare_warp(config, geometry_dir=geometry_dir)
    else:
        raise ValueError(stage)


if __name__ == "__main__":
    execute(sys.argv[1], Path(sys.argv[2]))
