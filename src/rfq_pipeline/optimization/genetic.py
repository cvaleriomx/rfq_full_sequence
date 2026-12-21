"""Evolve the RFQ section schedule with NSGA-II, then track the best designs.

1. Every candidate: TRANSOPTR design. Its energy, phase, envelope and surface
   field decide feasibility.
2. Every feasible candidate: geometry and a Warp field, then an on-axis CW
   scan through the 3D axial field. The two-term scan is recorded for
   comparison only: on MIRFQ1 it ranked designs opposite to the Warp field.
3. With search_tracking enabled, every feasible candidate is also tracked in
   CW through the search field, usually with the axisymmetric RZ self-field.
   The capture objective is then that tracked capture instead of the on-axis
   scan.
4. Objectives: capture (maximized) and length (minimized). The best few on
   the Pareto front get the standard tracking and analysis.

Every design, geometry, field and run reuses the hashed folders of the
standard workflow, so repeating a search with the same seed is fast.
"""
from concurrent.futures import ThreadPoolExecutor
from threading import BoundedSemaphore
from copy import deepcopy
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic

import numpy as np
import pandas as pd
from scipy.optimize import brentq
import yaml

from rfq_transop_design.design_rfq import load_config as load_design
from rfq_transop_design.longitudinal import map_axis, scan
from rfq_transop_design.sections import SCHEDULE_DEFAULTS

from ..case import load_case
from ..diagnostics.analysis import LONGITUDINAL
from ..workflow import completed, launch, metadata, new_run, plan, save
from . import nsga2

# Case blocks that parameters() removes before the design stage. A gene there
# would not change the TRANSOPTR objectives the search relies on.
NOT_DESIGN = ("project", "geometry", "external_field", "tracking", "space_charge",
              "diagnostics", "stability", "matching")
FAILED = 1e6

DEFAULTS = dict(
    seed=2026, population=24, generations=15, workers=8,
    crossover=dict(probability=.9, eta=15.), mutation=dict(probability=None, eta=20.),
    objective=dict(phase_samples=360, energy_samples=3, energy_half_range_ev=1500.),
    constraints=dict(max_occupancy=1., max_kilpatrick=1.8, field_enhancement=1.36,
                     max_length_m=None),
    search_field=dict(mesh=[48, 48, 4640], workers=3),
    search_tracking=dict(enabled=False, workers=6, overrides={}, keep_runs_off_front=False),
    promotion=dict(count=3, workers=4, include_baseline=True),
    candidate_overrides={},
    cleanup=dict(off_front=True),
)


def merge(base, updates):
    out = deepcopy(base)
    for k, v in (updates or {}).items():
        out[k] = merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def load_settings(path):
    raw = yaml.safe_load(Path(path).read_text()) or {}
    unknown = set(raw) - set(DEFAULTS) - {"genes"}
    if unknown:
        raise ValueError(f"Unknown optimization keys: {sorted(unknown)}")
    settings = merge(DEFAULTS, raw)
    if not raw.get("genes"):
        raise ValueError("The optimization file needs a genes block")
    if settings["population"] < 4 or settings["population"] % 2:
        raise ValueError("population must be an even number of at least 4")
    if settings["generations"] < 1 or settings["workers"] < 1:
        raise ValueError("generations and workers must be positive")
    return settings


def kilpatrick_mv_per_m(frequency_mhz):
    """Kilpatrick field from f = 1.643 E^2 exp(-8.5/E), f in MHz and E in MV/m."""
    return brentq(lambda e: 1.643*e*e*math.exp(-8.5/e) - frequency_mhz, .5, 500.)


def surface_field_mv_per_m(vane_voltage_kv, min_aperture_cm, enhancement):
    """Peak vane surface field estimated as kappa V / a at the smallest aperture."""
    return enhancement * vane_voltage_kv / min_aperture_cm / 10


class Genes:
    """Map a [0, 1] genome to case values.

    A gene is [min, max], or {scale: [low, high]} for bounds proportional to the
    base case value. Integer [min, max] bounds make an integer gene.
    """

    def __init__(self, spec, base):
        self.paths = list(spec)
        self.base = base
        self.baseline_values = [self.read(base, p) for p in self.paths]
        bounds, integer = [], []
        for (path, value), reference in zip(spec.items(), self.baseline_values):
            if path.split(".")[0] in NOT_DESIGN:
                raise ValueError(f"Gene {path} does not change the design stage")
            if isinstance(value, dict) and set(value) == {"scale"}:
                value = value["scale"]
                if not (isinstance(value, (list, tuple)) and len(value) == 2 and reference > 0):
                    raise ValueError(f"Gene {path} needs scale: [low, high] and a positive base value")
                bounds.append([reference*value[0], reference*value[1]])
                integer.append(False)
            elif isinstance(value, (list, tuple)) and len(value) == 2:
                bounds.append(value)
                integer.append(all(isinstance(x, int) for x in value))
            else:
                raise ValueError(f"Gene {path} needs [min, max] or scale: [low, high]")
        self.lo = np.array([b[0] for b in bounds], float)
        self.hi = np.array([b[1] for b in bounds], float)
        self.integer = np.array(integer)
        if np.any(self.lo >= self.hi):
            raise ValueError("Every gene needs min < max")
        for path, value, lo, hi in zip(self.paths, self.baseline_values, self.lo, self.hi):
            if not lo <= value <= hi:
                raise ValueError(f"Baseline {path} = {value} lies outside [{lo:g}, {hi:g}]")

    @staticmethod
    def read(case, path):
        *parents, leaf = path.split(".")
        node = case
        for key in parents:
            node = node.get(key, {})
        if leaf in node:
            return node[leaf]
        if parents == ["sections"] and leaf in SCHEDULE_DEFAULTS:
            return SCHEDULE_DEFAULTS[leaf]
        raise ValueError(f"Gene {path} is not in the base case")

    def decode(self, u):
        values = self.lo + np.clip(u, 0, 1)*(self.hi-self.lo)
        return tuple(int(round(v)) if i else round(float(v), 4)
                     for v, i in zip(values, self.integer))

    def encode(self, values):
        return (np.asarray(values, float)-self.lo)/(self.hi-self.lo)

    def apply(self, values):
        case = deepcopy(self.base)
        for path, value, integer in zip(self.paths, values, self.integer):
            value = int(value) if integer else float(value)  # plain types for YAML and hashing
            *parents, leaf = path.split(".")
            node = case
            for key in parents:
                node = node.setdefault(key, {})
            # Unchanged values keep their original form, so the baseline reuses cached designs.
            if value == self.read(self.base, path):
                continue
            node[leaf] = value
        return case


def finest_field(design):
    folders = sorted((design/"verification").glob("points_*"), key=lambda p: int(p.name[7:]))
    if not folders:
        raise ValueError(f"No verified field table in {design}")
    return np.loadtxt(folders[-1]/"fort.75")


def axis_capture(field, cfg, options, tolerance, axial=None):
    """Percentage of RF phases at the nominal energy that reach target ± tolerance."""
    nphase, nenergy = int(options["phase_samples"]), int(options["energy_samples"])
    frame = scan(field, cfg, tolerance, float(options["energy_half_range_ev"]),
                 nphase, nenergy, axial)
    return 100*frame.in_window.to_numpy().reshape(nenergy, nphase)[nenergy//2].mean()


def design_metrics(design, settings, tolerance):
    check = json.loads((design/"phase_validation.json").read_text())
    optics = json.loads((design/"beam_optics_summary.json").read_text())
    history = pd.read_csv(design/"history.csv")
    cfg = load_design(design/"design.yaml")
    rf, limits = cfg["rf"], settings["constraints"]
    a_min = float(history.a_cm.min())
    field = surface_field_mv_per_m(rf["vane_voltage_kv"], a_min, limits["field_enhancement"])
    return dict(
        status="ok", error="",
        capture_two_term_pct=axis_capture(finest_field(design), cfg, settings["objective"], tolerance),
        length_m=check["length_m"], cells=check["cells"],
        energy_mev=check["resolutions"][-1]["energy_mev"],
        energy_target_mev=check["energy_target_mev"],
        target_reached=bool(check["target_reached"]),
        phase_passed=bool(check["phase_and_refinement_passed"]),
        max_occupancy=max(optics["x"]["max_occupancy"], optics["y"]["max_occupancy"]),
        a_min_mm=10*a_min, surface_field_mv_m=field,
        kilpatrick=field/kilpatrick_mv_per_m(rf["frequency_hz"]/1e6))


def violation(record, limits):
    """Sum of normalized constraint violations. Zero means feasible."""
    if record["status"] != "ok":
        return FAILED
    total = 0.
    if not record["target_reached"]:
        total += 1 + abs(record["energy_mev"]/record["energy_target_mev"]-1)
    if not record["phase_passed"]:
        total += 1
    total += max(0., record["max_occupancy"]/limits["max_occupancy"]-1)
    if limits.get("max_kilpatrick"):
        total += max(0., record["kilpatrick"]/limits["max_kilpatrick"]-1)
    if limits.get("max_length_m"):
        total += max(0., record["length_m"]/limits["max_length_m"]-1)
    return total


def objectives(record):
    # Infeasible designs have no capture; constrained domination ranks them by violation.
    capture = record.get("capture_objective_pct")
    if record["status"] != "ok" or capture is None or not np.isfinite(capture):
        return np.array([np.inf, np.inf])
    return np.array([-capture, record["length_m"]])


def warp_capture(root, case, settings, tolerance):
    """Prepare geometry and field, then scan the beam axis with the Warp field."""
    stages, _ = plan(root, case)
    for name, folder, inputs, product in stages:
        if not (completed(folder) and product.exists()):
            launch(root, name, folder, inputs, case)
    design = stages[0][1]
    table = finest_field(design)
    axial = map_axis(stages[2][3], design/"vane_geometry.csv", table[:, 0])
    return dict(field=stages[2][1].name,
                capture_warp_axis_pct=axis_capture(table, load_design(design/"design.yaml"),
                                                   settings["objective"], tolerance, axial))


def prune_iterations(design):
    """Keep only the last TRANSOPTR cell run of a finished design.

    The design reads that cell while it runs; nothing reads the earlier cells
    afterwards, and they hold over 90% of the folder.
    """
    for cell in sorted((design/"iterations").glob("cell_*"))[:-1]:
        shutil.rmtree(cell)


def clear_off_front(base, records, keep):
    """Delete the Warp maps and vanes of the designs off the final front.

    Their metrics stay in evaluations.csv and their field folders keep the small
    files. A later run that needs a deleted map or geometry recomputes it.
    """
    def field(record):
        name = record.get("field")
        return next(base.glob(f"fields/*/{name}"), None) if isinstance(name, str) else None

    def geometry(folder):
        return Path(json.loads((folder/"inputs.json").read_text())["geometry_dir"])

    kept = {field(r) for r in keep} - {None}
    drop = {field(r) for r in records} - {None} - kept
    freed = maps = vanes = 0
    for folder in drop:
        path = folder/"fieldmap.h5"
        if path.exists():
            freed += path.stat().st_size
            path.unlink()
            maps += 1
    for folder in {geometry(f) for f in drop} - {geometry(f) for f in kept}:
        if folder.exists():
            freed += sum(p.stat().st_size for p in folder.rglob("*") if p.is_file())
            shutil.rmtree(folder)
            vanes += 1
    return dict(fieldmaps=maps, geometries=vanes, freed_gb=round(freed/1e9, 2))


def short(exc):
    return (str(exc).splitlines() or [type(exc).__name__])[0][:300]


def search_track(root, case, length_m, out, name):
    """CW tracking of one feasible design through its search field."""
    path = out/"search_cases"/f"{name}.yaml"
    path.parent.mkdir(exist_ok=True)
    path.write_text(yaml.safe_dump(fit_planes(case, length_m), sort_keys=False))
    logs = out/"search_tracking"
    logs.mkdir(exist_ok=True)
    result = track(root, path, logs/f"{name}.log")
    if result["track_status"] != "ok":
        raise RuntimeError(result["track_error"])
    return {f"search_{k}": v for k, v in result.items() if k != "track_status"}


def evaluate(root, case, field_case, settings, tolerance, gate, track_case=None,
             track_gate=None, out=None):
    """Design every candidate; solve the Warp field only for feasible ones.

    With track_case, feasible designs are also tracked through the search
    field and that capture becomes the objective.
    """
    try:
        stages, _ = plan(root, case)
    except Exception as exc:
        return dict(design="", status="failed", error=short(exc))
    _, folder, inputs, product = stages[0]
    try:
        if not (completed(folder) and product.exists()):
            launch(root, "design", folder, inputs, case)
            prune_iterations(folder)
        record = dict(design=folder.name, **design_metrics(folder, settings, tolerance))
    except Exception as exc:  # any failure makes the candidate infeasible
        return dict(design=folder.name, status="failed", error=short(exc))
    if violation(record, settings["constraints"]) == 0:
        try:
            with gate:  # bounds simultaneous Warp solutions and their memory
                record.update(warp_capture(root, field_case, settings, tolerance))
        except Exception as exc:
            record.update(status="failed", error="field: "+short(exc))
            return record
        if track_case is None:
            record["capture_objective_pct"] = record["capture_warp_axis_pct"]
            return record
        try:
            with track_gate:
                record.update(search_track(root, track_case, record["length_m"], out, folder.name))
            record["capture_objective_pct"] = record["search_capture_pct"]
        except Exception as exc:
            record.update(status="failed", error="tracking: "+short(exc))
    return record


class Search:
    def __init__(self, root, base, genes, settings, out):
        self.root, self.base, self.genes, self.settings, self.out = root, base, genes, settings, out
        self.tolerance = float(base["diagnostics"]["capture_tolerance"])
        self.records, self.cache = [], {}
        self.gate = BoundedSemaphore(max(1, settings["search_field"]["workers"]))
        self.field = {"external_field": {"mesh": list(settings["search_field"]["mesh"])}}
        tracking = settings["search_tracking"]
        self.tracking = merge(self.field, tracking["overrides"]) if tracking["enabled"] else None
        self.track_gate = BoundedSemaphore(max(1, tracking["workers"]))

    def evaluate(self, U, generation):
        """Evaluate a batch, running each distinct design once."""
        values = [self.genes.decode(u) for u in U]
        jobs = {}
        with ThreadPoolExecutor(self.settings["workers"]) as pool:
            for v in values:
                if v not in self.cache and v not in jobs:
                    case = self.genes.apply(v)
                    track_case = None if self.tracking is None else merge(case, self.tracking)
                    jobs[v] = pool.submit(evaluate, self.root, case, merge(case, self.field),
                                          self.settings, self.tolerance, self.gate,
                                          track_case, self.track_gate, self.out)
            for v, job in jobs.items():
                self.cache[v] = job.result()
        batch = []
        for v in values:
            record = dict(id=len(self.records), generation=generation,
                          **dict(zip(self.genes.paths, v)), **self.cache[v])
            record["violation"] = violation(record, self.settings["constraints"])
            self.records.append(record)
            batch.append(record)
        pd.DataFrame(self.records).to_csv(self.out/"evaluations.csv", index=False)
        F = np.array([objectives(r) for r in batch])
        G = np.array([r["violation"] for r in batch])
        return F, G, [r["id"] for r in batch]

    def offspring(self, U, rank, crowd, rng):
        cross, mut = self.settings["crossover"], self.settings["mutation"]
        seen = set(self.cache)
        children = []
        for _ in range(50*len(U)):
            if len(children) == len(U):
                break
            a, b = nsga2.tournament(rank, crowd, rng), nsga2.tournament(rank, crowd, rng)
            for child in nsga2.sbx(U[a], U[b], rng, cross["eta"], cross["probability"]):
                child = nsga2.mutate(child, rng, mut["eta"], mut["probability"])
                v = self.genes.decode(child)
                if v not in seen and len(children) < len(U):
                    seen.add(v)
                    children.append(child)
        while len(children) < len(U):  # small integer spaces can run out of new designs
            children.append(nsga2.mutate(U[rng.integers(len(U))], rng, mut["eta"], 1.))
        return np.array(children)

    def run(self):
        s = self.settings
        rng = np.random.default_rng(s["seed"])
        n = s["population"]
        U = nsga2.latin_hypercube(n, len(self.genes.paths), rng)
        U[0] = self.genes.encode(self.genes.baseline_values)
        history = []
        for generation in range(s["generations"]):
            start = monotonic()
            if generation == 0:
                F, G, ids = self.evaluate(U, 0)
            else:
                rank, crowd = nsga2.rank_and_crowding(F, G)
                children = self.offspring(U, rank, crowd, rng)
                Fc, Gc, idc = self.evaluate(children, generation)
                U, F, G, ids = (np.vstack([U, children]), np.vstack([F, Fc]),
                                np.r_[G, Gc], ids+idc)
                keep = nsga2.select(F, G, n)
                U, F, G, ids = U[keep], F[keep], G[keep], [ids[i] for i in keep]
            feasible = G == 0
            front = [ids[i] for i in nsga2.nondominated_sort(F, G)[0]] if feasible.any() else []
            row = dict(generation=generation, seconds=monotonic()-start,
                       feasible=int(feasible.sum()), population=n, front=len(front),
                       best_capture_pct=float(-F[feasible, 0].min()) if feasible.any() else None,
                       shortest_m=float(F[feasible, 1].min()) if feasible.any() else None)
            history.append(row)
            pd.DataFrame(history).to_csv(self.out/"generations.csv", index=False)
            pd.DataFrame({"id": ids, "violation": G}).to_csv(self.out/"population.csv", index=False)
            kind = "tracked" if self.tracking is not None else "on-axis Warp"
            best = "none feasible" if row["best_capture_pct"] is None else (
                f"best {kind} capture {row['best_capture_pct']:.1f} %, shortest {row['shortest_m']:.3f} m")
            print(f"Generation {generation+1}/{s['generations']}: {row['feasible']}/{n} feasible, "
                  f"{best}, {row['seconds']:.0f} s", flush=True)
        return self.front()

    def front(self):
        """Nondominated feasible records over the whole search, one per design."""
        table = pd.DataFrame(self.records)
        table = table[table.violation == 0].drop_duplicates("design")
        if table.empty:
            return table
        F = np.array([objectives(r) for r in table.to_dict("records")])
        first = nsga2.nondominated_sort(F, np.zeros(len(F)))[0]
        return table.iloc[first].sort_values("length_m")


def fit_planes(case, length_m):
    """Move the last diagnostic plane to this design's exit.

    The case planes belong to the base design. The exit plane is placed at the
    end of the metal, rounded up to the millimetre, inside the 1 cm fringe of
    the field map. Intermediate planes that no longer fit are dropped.
    """
    case = deepcopy(case)
    planes = list(case["diagnostics"]["planes_m"])
    exit_m = math.ceil(round(length_m*1000, 6))/1000
    if exit_m <= length_m:
        exit_m += .001
    case["diagnostics"]["planes_m"] = [p for p in planes[:-1] if p < exit_m-.01] + [exit_m]
    return case


def write_candidate(out, label, case):
    path = out/"candidates"/f"{label}.yaml"
    path.parent.mkdir(exist_ok=True)
    path.write_text(yaml.safe_dump(case, sort_keys=False))
    return path


def track(root, path, log):
    """Run the standard workflow in its own process and read the exit plane."""
    env = dict(os.environ, MPLBACKEND="Agg")
    with log.open("w") as stream:
        result = subprocess.run([sys.executable, "-u", str(root/"run_rfq.py"), str(path)],
                                cwd=root, env=env, stdout=stream, stderr=subprocess.STDOUT)
    lines = [x for x in log.read_text().splitlines() if x.strip()]
    if result.returncode or not lines:
        return dict(track_status="failed", track_error=f"see {log}")
    run = Path(lines[-1].strip())
    exit_plane = json.loads((run/"summary.json").read_text())["planes"][-1]
    return dict(track_status="ok", run=str(run), capture_pct=exit_plane["capture_pct"],
                transmission_pct=exit_plane["transmission_pct"],
                **{k: exit_plane.get(k) for k in LONGITUDINAL})


def parallel(function, items, workers):
    with ThreadPoolExecutor(max(1, workers)) as pool:
        return list(pool.map(lambda item: function(*item), items))


def choose(front, baseline, promotion):
    """The highest Warp captures on the front, then the baseline if requested."""
    if not promotion["count"]:
        return []
    ranked = front.sort_values(["capture_objective_pct", "length_m"], ascending=[False, True])
    rows = [dict(label=f"rank_{i+1:02d}_id{r['id']}", **r)
            for i, r in enumerate(ranked.head(promotion["count"]).to_dict("records"))]
    chosen = {r["design"] for r in rows}
    if promotion["include_baseline"] and baseline["violation"] == 0 and baseline["design"] not in chosen:
        rows.append(dict(baseline, label="baseline"))
    return rows


def clear_search_runs(records, keep):
    """Delete the crossing tables of tracked search runs off the final front.

    Their summary, validation table, figures and logs stay; about 27 of the
    29 MB of an RZ run are the crossing tables.
    """
    kept = {r.get("search_run") for r in keep}
    freed = runs = 0
    for run in {r.get("search_run") for r in records} - kept:
        if not isinstance(run, str):
            continue
        for name in ("crossings.csv", "entrance_groups.csv"):
            path = Path(run)/name
            if path.exists():
                freed += path.stat().st_size
                path.unlink()
        runs += 1
    return dict(search_runs=runs, freed_gb=round(freed/1e9, 2))


def plot(out, records, front):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    table = pd.DataFrame(records)
    ok = table[table.violation == 0]
    bad = table[(table.violation > 0) & (table.status == "ok")]
    tracked = "search_capture_pct" in table
    label = "Tracked capture, search field [%]" if tracked else "On-axis capture, Warp field [%]"
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    ax = axes[0]
    points = ax.scatter(ok.length_m, ok.capture_objective_pct, c=ok.generation, cmap="viridis", s=18)
    fig.colorbar(points, ax=ax, label="Generation")
    if len(front):
        ax.plot(front.length_m, front.capture_objective_pct, "-o", c="C3", mfc="none", label="Pareto front")
    base = table.iloc[0]
    if base.violation == 0:
        ax.plot(base.length_m, base.capture_objective_pct, "*", c="k", ms=14, label="Baseline")
    ax.set_xlabel("RFQ length [m]")
    ax.set_ylabel(label)
    ax.set_title(f"{len(ok)} feasible, {len(bad)} infeasible designs")
    ax.legend()
    ax = axes[1]
    x, xlabel = (("capture_warp_axis_pct", "On-axis capture, Warp field [%]") if tracked else
                 ("capture_two_term_pct", "On-axis capture, two-term field [%]"))
    ax.scatter(ok[x], ok.capture_objective_pct, c=ok.generation, cmap="viridis", s=18)
    if base.violation == 0:
        ax.plot(base[x], base.capture_objective_pct, "*", c="k", ms=14)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(label)
    ax.set_title("Model agreement on feasible designs")
    fig.tight_layout()
    fig.savefig(out/"pareto.png", dpi=150)
    plt.close(fig)


def optimize(root, case_path, settings_path):
    settings = load_settings(settings_path)
    load_case(case_path)  # validates the base file itself
    base = merge(yaml.safe_load(Path(case_path).read_text()), settings["candidate_overrides"])
    genes = Genes(settings["genes"], base)
    out = new_run(root/"outputs"/base["project"]["name"]/"optimization")
    info = dict(metadata(root), stage="optimization", status="running",
                base_case=str(case_path), settings_file=str(settings_path))
    save(out/"metadata.json", info)
    (out/"settings.yaml").write_text(yaml.safe_dump(settings, sort_keys=False))
    (out/"base_case.yaml").write_text(yaml.safe_dump(base, sort_keys=False))
    print(f"Optimization → {out}", flush=True)
    start = monotonic()
    try:
        search = Search(root, base, genes, settings, out)
        front = search.run()
        front.to_csv(out/"pareto_front.csv", index=False)
        summary = dict(evaluations=len(search.records), designs=len(search.cache),
                       pareto_size=len(front), baseline=search.records[0])
        rows = choose(front, search.records[0], settings["promotion"]) if len(front) else []
        if rows:
            print(f"Tracking {len(rows)} candidates", flush=True)
            logs = out/"tracking"
            logs.mkdir(exist_ok=True)
            jobs = []
            for row in rows:
                case = fit_planes(genes.apply(tuple(row[p] for p in genes.paths)), row["length_m"])
                row["case"] = str(write_candidate(out, row["label"], case))
                jobs.append((root, Path(row["case"]), logs/f"{row['label']}.log"))
            for row, result in zip(rows, parallel(track, jobs, settings["promotion"]["workers"])):
                row.update(result)
            tracked = pd.DataFrame(rows)
            tracked.to_csv(out/"tracking.csv", index=False)
            summary["tracked"] = tracked[[c for c in (
                "label", "length_m", "capture_two_term_pct", "capture_warp_axis_pct",
                "search_capture_pct", "search_transmission_pct", "search_phase_rms_deg",
                "search_eps_long_rms_deg_keV", "phase_rms_deg", "eps_long_rms_deg_keV",
                "track_status", "capture_pct", "transmission_pct", "run") if c in tracked]].to_dict("records")
        plot(out, search.records, front)
        if settings["cleanup"]["off_front"]:
            keep = front.to_dict("records")+[search.records[0]]
            summary["cleanup"] = clear_off_front(out.parent.parent, search.records, keep)
            if not settings["search_tracking"]["keep_runs_off_front"]:
                summary["cleanup"].update(clear_search_runs(search.records, keep))
            print(f"Cleanup: {summary['cleanup']}", flush=True)
        save(out/"summary.json", summary)
        info["status"] = "complete"
    finally:
        if info["status"] == "running":
            info["status"] = "failed"
        info["seconds"] = monotonic()-start
        save(out/"metadata.json", info)
    return out
