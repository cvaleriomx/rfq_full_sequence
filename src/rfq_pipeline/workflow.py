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


def stability_maps(field, compare_meshes):
    """Select completed maps with identical geometry, box and solver settings."""
    def fixed(folder):
        data = json.loads((folder/"inputs.json").read_text())
        mesh = tuple(data.pop(k) for k in ("nx", "ny", "nz"))
        return data, mesh

    if not completed(field) or not (field/"fieldmap.h5").exists():
        return {}
    settings, mesh = fixed(field)
    choices = {mesh:field/"fieldmap.h5"}
    if compare_meshes:
        for folder in sorted(field.parent.iterdir()):
            if completed(folder) and (folder/"fieldmap.h5").exists() and (folder/"inputs.json").exists():
                other, shape = fixed(folder)
                if other == settings:
                    choices.setdefault(shape, folder/"fieldmap.h5")
    return {"warp_"+"x".join(map(str,k)):choices[k] for k in sorted(choices)}


def plan(root, case):
    """Return the cached design, geometry and field stages and the tracking inputs.

    Each stage is (name, folder, inputs, product). Folder names hash the inputs,
    so identical settings reuse earlier results.
    """
    base = root / "outputs" / case["project"]["name"]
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
    return stages, t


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
        stages, t = plan(root, case)
        design, field = stages[0][1], stages[2][1]
        manifest = stages[1][3]
        for name, folder, inputs, product in stages:
            if completed(folder) and product.exists():
                print(f"{name} ✓ {folder}", flush=True)
            elif stage is None or name == stage or (stage == "stability" and name == "design"):
                launch(root, name, folder, inputs, case)
                if not product.exists():
                    raise RuntimeError(f"Missing {product}")
            else:
                raise ValueError(f"Run --{name} first for this configuration")
            if name == stage:
                return folder
            if name == "design" and stage == "stability":
                from rfq_transop_design.stability import study
                maps = stability_maps(field, case.get("stability", {}).get("compare_cached_meshes", True))
                dest = new_run(base/"stability"/design.name)
                info = dict(metadata(root), stage=stage, status="running")
                save(dest/"metadata.json", info)
                (dest/"config.yaml").write_text(yaml.safe_dump(case, sort_keys=False))
                print(f"Stability study → {dest}", flush=True)
                try:
                    report = study(design, dest, case, maps)
                    info["status"] = "complete"
                finally:
                    if info["status"] == "running":
                        info["status"] = "failed"
                    save(dest/"metadata.json", info)
                print(f"Resolved periods: {report['resolved_all_axes']}/{report['periods']}"
                      f" ({report['resolved_before_limits']} before envelope limits)")
                for warning in report["warnings"]:
                    print("Warning:", warning)
                return dest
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
    group.add_argument("--stability", dest="stage", action="store_const", const="stability",
                       help="Compare fixed RFQ optics, local buckets and axial acceptance")
    for stage in STAGES:
        group.add_argument("--"+stage, dest="stage", action="store_const", const=stage)
    parser.add_argument("--run", type=int, help="Run number for --analysis (default latest completed)")
    parser.add_argument("--optimize", type=Path, metavar="GA_YAML",
                        help="Evolve the design with NSGA-II and track the best candidates")
    args = parser.parse_args()
    if args.run is not None and args.stage != "analysis":
        parser.error("--run requires --analysis")
    if args.optimize is not None and args.stage is not None:
        parser.error("--optimize runs its own stages; omit the stage flag")
    path = args.case if args.case.exists() else root / "configs" / args.case
    try:
        if args.optimize is not None:
            from .optimization.genetic import optimize
            ga = args.optimize if args.optimize.exists() else root / "configs" / args.optimize
            print(optimize(root, path.resolve(), ga.resolve()))
            return
        print(workflow(root, path.resolve(), args.stage, args.run))
    except (OSError, ValueError, RuntimeError, KeyError, yaml.YAMLError) as exc:
        parser.error(str(exc))
