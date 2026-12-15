"""Five independently runnable stages for MIRFQ-style CW studies."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version, PackageNotFoundError
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

import yaml

from .case import load_case, parameters


STAGES = ("design", "geometry", "field", "tracking", "analysis")


def key(*items):
    return sha256(json.dumps(items, sort_keys=True, default=str).encode()).hexdigest()[:16]


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str)+"\n")


def new_run(base):
    base.mkdir(parents=True, exist_ok=True)
    numbers = [int(p.name[4:]) for p in base.glob("run_*") if p.name[4:].isdigit()]
    number = max(numbers, default=0) + 1
    while True:
        folder = base / f"run_{number:03d}"
        try:
            folder.mkdir()
            return folder
        except FileExistsError:
            number += 1


def metadata(root):
    def git(*args):
        try:
            return subprocess.check_output(["git", *args], cwd=root, text=True,
                                           stderr=subprocess.DEVNULL).strip()
        except (OSError, subprocess.CalledProcessError):
            return None
    packages = {}
    for name in ("numpy", "scipy", "pandas", "h5py", "matplotlib", "PyYAML", "warp"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = None
    return dict(started_utc=datetime.now(timezone.utc).isoformat(), python=sys.version,
                packages=packages, commit=git("rev-parse", "HEAD"),
                git_status=git("status", "--porcelain"))


def launch(root, stage, folder, inputs, case):
    folder.mkdir(parents=True, exist_ok=True)
    if (folder / "metadata.json").exists():
        previous = json.loads((folder / "metadata.json").read_text())
        if previous["status"] == "running":
            raise RuntimeError(f"Stage already marked running in {folder}")
    info = metadata(root)
    info.update(stage=stage, status="running")
    meta = folder / "metadata.json"
    save(meta, info)
    (folder / "config.yaml").write_text(yaml.safe_dump(case, sort_keys=False))
    save(folder / "inputs.json", inputs)
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join([str(root / "src"), str(root), env.get("PYTHONPATH", "")])
    env["MPLBACKEND"] = "Agg"
    args = ["rfq_pipeline.stages", stage, str(folder)]
    if stage == "design":
        path = folder / "design.yaml"
        path.write_text(yaml.safe_dump(dict(inputs, output_dir=str(folder))))
        args = ["rfq_transop_design.design_rfq", str(path)]
    log = folder / "simulation.log"
    print(f"{stage} → {log}", flush=True)
    start = monotonic()
    try:
        with log.open("w") as stream:
            result = subprocess.run([sys.executable, "-u", "-m", *args], env=env,
                                    cwd=folder, stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f"{stage} failed. See {log}")
        info["status"] = "complete"
    finally:
        if info["status"] == "running":
            info["status"] = "failed"
        info["seconds"] = monotonic()-start
        save(meta, info)


def completed(folder):
    path = folder / "metadata.json"
    return path.exists() and json.loads(path.read_text()).get("status") == "complete"


def workflow(root, path, stage=None, number=None):
    case = load_case(path)
    base = root / "outputs" / case["project"]["name"]
    runs = base / "runs"
    if stage == "analysis":
        choices = sorted((p for p in runs.glob("run_*") if p.name[4:].isdigit() and completed(p)),
                         key=lambda p: int(p.name[4:]))
        if number is not None:
            choices = [p for p in choices if int(p.name[4:]) == number]
        if not choices:
            raise ValueError(f"No completed run in {runs}")
        run = choices[-1]
    else:
        d, g, f, t = parameters(case, root)
        template = Path(d["transoptr"]["template_data"])
        hashes = [sha256(template.read_bytes()).hexdigest()]
        if d["transoptr"].get("rfq_source_override"):
            hashes.append(sha256(Path(d["transoptr"]["rfq_source_override"]).read_bytes()).hexdigest())
        design = base / "design" / key(d, *hashes)
        profiles = design / "vane_geometry.csv"
        geometry = base / "geometry" / key(design.name, g)
        field = base / "fields" / g["geometry_method"] / key(geometry.name, f)
        manifest = geometry / "vanes_manifest.json"
        stages = [
            ("design", design, d, profiles),
            ("geometry", geometry, dict(g, profiles=str(profiles)), manifest),
            ("field", field, dict(g, **f, profiles=str(profiles), geometry_dir=str(geometry)),
             field / "fieldmap.h5"),
        ]
        for name, folder, inputs, product in stages:
            if completed(folder) and product.exists():
                print(f"{name} ✓ {folder}", flush=True)
            elif stage is None or name == stage:
                launch(root, name, folder, inputs, case)
                if not product.exists():
                    raise RuntimeError(f"Missing {product}")
            else:
                raise ValueError(f"Run --{name} first for this configuration")
            if name == stage:
                return folder
        if "matching" in t:
            from .tracking import proton_speed, PROTON_REST_ENERGY_EV
            from .tracking.matching import match
            t["matched_twiss"] = match(design, t, proton_speed(t["kinetic_energy_ev"]),
                                       PROTON_REST_ENERGY_EV)
        run = new_run(runs)
        if "matched_twiss" in t:
            save(run/"matching.json", t["matched_twiss"])
        t.update(field_path=str(field / "fieldmap.h5"), geometry_manifest=str(manifest))
        launch(root, "tracking", run, t, case)
        if stage == "tracking":
            return run
    from .diagnostics.analysis import analyze
    analyze(run)
    return run


def main(root):
    parser = argparse.ArgumentParser(description="RFQ · diseño, geometría, campo, transporte y análisis",
                                     allow_abbrev=False)
    parser.add_argument("case", type=Path, help="YAML path or filename in configs/")
    group = parser.add_mutually_exclusive_group()
    for stage in STAGES:
        group.add_argument("--"+stage, dest="stage", action="store_const", const=stage)
    parser.add_argument("--run", type=int, help="Run number for --analysis (default latest completed)")
    args = parser.parse_args()
    if args.run is not None and args.stage != "analysis":
        parser.error("--run requires --analysis")
    path = args.case if args.case.exists() else root / "configs" / args.case
    try:
        print(workflow(root, path.resolve(), args.stage, args.run))
    except (OSError, ValueError, RuntimeError, KeyError, yaml.YAMLError) as exc:
        parser.error(str(exc))
