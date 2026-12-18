"""Fixed-geometry RFQ stability study for the unified case launcher."""
import json

import numpy as np
import pandas as pd

from .compare_current import compare
from .design_rfq import load_config
from .longitudinal import buckets, map_axis, scan
from .periodic import periods, refinement


def template_emittance(design, beam):
    """Convert mode-5 native cm rad to normalized RMS mm mrad."""
    twiss = json.loads((design/"beam_input.json").read_text()).get("planes", {})
    if not {"x", "y"} <= twiss.keys():
        raise ValueError("Set stability.emittance_n_mm_mrad for a dimensions-only source")
    x, y = [twiss[a]["emittance_cm_rad"] for a in "xy"]
    if not np.isclose(x, y, rtol=1e-6, atol=0):
        raise ValueError("Specify a common stability.emittance_n_mm_mrad for unequal emittances")
    e = beam["energy_initial_mev"]/beam["mass_mev"]
    return x*1e4*np.sqrt(e*(2+e))/5


def read_pair(out, points):
    folders = [out/name/"verification"/f"points_{points}" for name in ("zero_current", "with_current")]
    for file in ("fort.75", "sy.f"):
        if (folders[0]/file).read_bytes() != (folders[1]/file).read_bytes():
            raise ValueError(f"Current pair differs in {file}")
    decks = [(folder/"data.dat").read_text().split() for folder in folders]
    q0, qi = [float(deck.pop(5)) for deck in decks]
    if decks[0] != decks[1] or q0 != 0 or qi <= 0:
        raise ValueError("Expected identical effective decks except for bunch charge")
    frames = [pd.read_csv(folder/"fort.envelope", sep=r"\s+", skiprows=[1]).drop_duplicates("s")
              for folder in folders]
    return np.loadtxt(folders[0]/"fort.75"), *frames


def acceptance(design, out, cfg, opts, tolerance, grids, maps):
    """Compare identical phase and energy samples on both finest field samplings."""
    nphase = int(opts.get("phase_samples", 360))
    nenergy = int(opts.get("energy_samples", 21))
    half = float(opts.get("energy_half_range_ev", 1500))
    rows = []
    for label, path in [("two_term", None), *maps.items()]:
        samples = []
        for field in grids:
            axial = map_axis(path, design/"vane_geometry.csv", field[:, 0]) if path else None
            samples.append(scan(field, cfg, tolerance, half, nphase, nenergy, axial))
        coarse, fine = samples
        fine.to_csv(out/f"acceptance_{label}.csv", index=False)
        nominal = fine.in_window.to_numpy().reshape(nenergy, nphase)[nenergy//2]
        ref = fine.output_mev.iloc[len(fine)//2]
        rows.append(dict(model=label, field_path=str(path or ""), nominal_phase_pct=100*nominal.mean(),
                         grid_pct=100*fine.in_window.mean(), reference_mev=ref,
                         stopped=int(fine.output_mev.isna().sum()),
                         classification_change_pct=100*(fine.in_window != coarse.in_window).mean(),
                         reference_change_kev=1e3*abs(ref-coarse.output_mev.iloc[len(coarse)//2])))
    results = pd.DataFrame(rows)
    results.to_csv(out/"acceptance_comparison.csv", index=False)
    return results


def analyze(design, out, opts, tolerance, maps):
    cfg = load_config(out/"zero_current"/"config.yaml")
    history = pd.read_csv(out/"zero_current"/"history.csv")
    comparison = json.loads((out/"comparison.json").read_text())
    if comparison["prepared_only"] or (
            (out/"with_current"/"history.csv").read_bytes() != (out/"zero_current"/"history.csv").read_bytes()):
        raise ValueError("Expected a completed fixed-geometry study")
    checks = [json.loads((out/name/"phase_validation.json").read_text())
              for name in ("zero_current", "with_current")]
    points = [r["points_per_cell"] for r in checks[0]["resolutions"]][-2:]
    if len(points) != 2 or points != [r["points_per_cell"] for r in checks[1]["resolutions"]][-2:]:
        raise ValueError("Need two matching refinement levels")
    grids, frames = [], []
    for count in points:
        field, zero, beam = read_pair(out, count)
        frames.append(periods(history, zero, beam))
        grids.append(field)
    limit = float(opts.get("phase_refinement_deg", 1.0))
    if not np.isfinite(limit) or limit <= 0:
        raise ValueError("phase_refinement_deg must be positive")
    tunes = refinement(frames[1], frames[0], limit)
    sizes, contours = buckets(history, zero, field, cfg)
    sizes.to_csv(out/"buckets.csv", index=False)
    contours.to_csv(out/"separatrices.csv", index=False)
    results = acceptance(design, out, cfg, opts, tolerance, grids, maps)
    emit = comparison["cases"][1]["input_x_normalized_rms_mm_mrad"]
    current = comparison["cases"][1]["average_current_ma"]
    notes = []
    if not all(c["target_reached"] and c["phase_and_refinement_passed"] for c in checks):
        notes.append("Reference trajectory failed energy or phase refinement.")
    bounds = {}
    tunes["within_envelope_limits"] = True
    for record in comparison["cases"]:
        name = record["case"]
        optics = pd.read_csv(out/name/"beam_optics.csv")
        hits = optics[(optics.x_occupancy >= 1) | (optics.y_occupancy >= 1)]
        wide = optics[optics.phase_width_linear_deg > 180]
        bounds[name] = dict(first_aperture_cm=float(hits.z_cm.iloc[0]) if len(hits) else None,
                            first_over_180_cm=float(wide.z_cm.iloc[0]) if len(wide) else None,
                            max_half_width_deg=float(optics.phase_width_linear_deg.max()))
        if len(hits):
            notes.append(f"{name} envelope reaches the vane aperture. Particle loss is absent from mode 5.")
        if len(wide):
            notes.append(f"{name} longitudinal half-width exceeds 180 degrees.")
        for exceeded in (hits, wide):
            if len(exceeded):
                tunes["within_envelope_limits"] &= tunes.z_end_cm < exceeded.z_cm.iloc[0]
    tunes.to_csv(out/"periods.csv", index=False)
    if not tunes.resolved.all():
        notes.append("Some periods have no reliable real phase in one or more planes. Inspect periods.csv.")
    ratio_band = tunes.zhang_emit_band_x & tunes.zhang_emit_band_y
    if not ratio_band.all():
        notes.append("The 0.9 to 1.4 emittance-ratio guideline does not cover all periods.")
    if not maps:
        notes.append("No matching cached Warp field. Only the analytical model was scanned.")
    if len(maps) > 1:
        notes.append("Check mesh dependence before using the on-axis energy window as an objective.")
    summary = dict(envelope_checks=bounds, mode5_current_ma=current, normalized_rms_mm_mrad=emit,
                   bunch_width_deg=cfg["beam"]["longitudinal_full_width_deg"],
                   phase_limit_deg=limit, points_per_cell=points,
                   reference_passed=all(c["target_reached"] and c["phase_and_refinement_passed"] for c in checks),
                   periods=len(tunes), resolved_all_axes=int(tunes.resolved.sum()),
                   resolved_before_limits=int((tunes.resolved & tunes.within_envelope_limits).sum()),
                   resolved_by_axis={a:int(tunes[f"resolved_{a}"].sum()) for a in "xyl"},
                   within_emittance_guideline=int(ratio_band.sum()),
                   acceptance=json.loads(results.to_json(orient="records")),
                   capture_tolerance=tolerance, warnings=notes,
                   scope="Local linear mode-5 maps and zero-current on-axis scans. No CW capture prediction.")
    from .stability_plots import plot_study
    plot_study(out, tunes, sizes, contours, results, current)
    (out/"stability.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return summary


def study(design, out, case, maps):
    cfg = load_config(design/"design.yaml")
    if not cfg.get("sections", {}).get("enabled") or cfg["transoptr"]["runner"] != "optr":
        raise ValueError("Stability needs a sectioned TRANSOPTR design")
    opts = case.get("stability", {})
    current = float(opts.get("current_ma", case["beam"]["current_ma"]))
    if not np.isfinite(current) or current <= 0:
        raise ValueError("Set stability.current_ma above zero to compare against zero current")
    emit = opts.get("emittance_n_mm_mrad")
    if emit is None:
        emit = template_emittance(design, cfg["beam"])
    width = cfg["beam"]["longitudinal_full_width_deg"]
    if width is None or not 0 < width <= 360:
        raise ValueError("Set a positive mode-5 full phase width of up to 360 degrees")
    compare(design/"design.yaml", out, current, float(emit), width_deg=width)
    return analyze(design, out, opts, case["diagnostics"]["capture_tolerance"], maps)
