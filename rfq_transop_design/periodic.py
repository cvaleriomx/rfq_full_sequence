"""Local two-cell phase advances from uncoupled TRANSOPTR maps."""
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline


def advances(maps, determinant_tolerance=0.01):
    """Use M(s2) M(s0)^-1 for each pair of successive cells."""
    det = np.linalg.det(maps)
    if not np.isfinite(det).all() or np.any(det <= 0):
        raise ValueError("Invalid cumulative transfer determinant")
    error = np.maximum(abs(det[:-2]-1), abs(det[2:]-1))
    pairs = maps[2:] @ np.linalg.inv(maps[:-2])
    cosine = np.trace(pairs, axis1=1, axis2=2)/(2*np.sqrt(np.linalg.det(pairs)))
    status = np.full(len(error), "elliptic", dtype=object)
    status[np.abs(cosine) >= 1-1e-8] = "marginal"
    status[np.abs(cosine) > 1+1e-8] = "hyperbolic"
    status[error > determinant_tolerance] = "determinant_error"
    angle = np.rad2deg(np.arccos(np.clip(cosine, -1, 1)))
    angle[pairs[:, 0, 1] < 0] = 360-angle[pairs[:, 0, 1] < 0]
    angle[status != "elliptic"] = np.nan
    return angle, status, error, cosine


def periods(history, zero, current):
    """Analyze overlapping same-section periods, excluding matchers and exits."""
    edges = np.r_[0., history.Z_cm.to_numpy()]
    starts = history.section.isin(["MS", "MB", "MBA", "MA", "SH", "GB", "ACC"])
    idx = np.flatnonzero(starts & (history.section == history.section.shift(-1)))
    if not len(idx):
        raise ValueError("Design needs at least one regular two-cell period")
    cells = history.iloc[idx]
    table = pd.DataFrame(dict(first_cell=cells.cell.to_numpy(), section=cells.section.to_numpy(),
                              z_start_cm=edges[idx], z_end_cm=edges[idx+2]))
    z = edges[:idx[-1]+3]
    off = [f"m{i+1}{j+1}" for i in range(6) for j in range(6) if i//2 != j//2]
    for label, env in (("zero", zero), ("beam", current)):
        if not np.allclose(env[off], 0, atol=1e-8):
            raise ValueError("Cross-plane coupling requires 6D normal modes")
        if env.s.iloc[0] > z[0] or env.s.iloc[-1] < z[-1]:
            raise ValueError("Envelope does not cover the regular RFQ")
        for axis, i in zip("xyl", (1, 3, 5)):
            cols = [f"m{j}{k}" for j in (i, i+1) for k in (i, i+1)]
            maps = CubicSpline(env.s, env[cols].to_numpy().reshape(-1, 2, 2))(z)
            angles, status, error, cosine = advances(maps)
            table[f"{label}_{axis}_deg"] = angles[idx]
            table[f"{label}_{axis}_status"] = status[idx]
            table[f"{label}_{axis}_det_error"] = error[idx]
            table[f"{label}_{axis}_half_trace_normalized"] = cosine[idx]
    for axis in "xyl":
        table[f"eta_{axis}"] = table[f"beam_{axis}_deg"]/table[f"zero_{axis}_deg"]
    for axis in "xy":
        ratio = table.beam_l_deg/table[f"beam_{axis}_deg"]
        emit = np.interp(edges[idx+1], current.s, current["z-emittance"])
        transverse = np.interp(edges[idx+1], current.s, current[f"{axis}-emittance"])
        valid = (emit > 0) & (transverse > 0)
        eps = np.divide(emit, transverse, out=np.full(len(idx), np.nan), where=valid)
        table[f"ratio_l_{axis}"] = ratio
        table[f"emittance_l_{axis}"] = eps
        table[f"equipartition_{axis}"] = eps*ratio
        table[f"zhang_emit_band_{axis}"] = (eps >= .9) & (eps <= 1.4)
    return table


def resonance_crossings(table):
    """Flag line crossings only between resolved, adjacent pairs in the same section."""
    for axis in "xy":
        ratio = table[f"ratio_l_{axis}"].where(table.resolved)
        for resonance, suffix in ((.5, "1_2"), (1., "1_1"), (2., "2_1")):
            d = ratio-resonance
            contiguous = (table.first_cell.diff() == 1) & (table.section == table.section.shift())
            table[f"cross_{axis}_{suffix}"] = contiguous & (d*d.shift() <= 0)
    return table


def refinement(fine, coarse, tolerance_deg):
    """Only comparable oscillatory phases can establish numerical agreement."""
    if not fine[["first_cell", "section"]].equals(coarse[["first_cell", "section"]]):
        raise ValueError("Mismatched periods in refinement")
    for axis in "xyl":
        ok = np.ones(len(fine), bool)
        for label in ("zero", "beam"):
            name = f"{label}_{axis}"
            error = abs(fine[name+"_deg"]-coarse[name+"_deg"])
            fine[name+"_delta_deg"] = error
            fine[name+"_status_changed"] = fine[name+"_status"] != coarse[name+"_status"]
            ok &= error <= tolerance_deg
        fine[f"resolved_{axis}"] = ok
    fine["resolved"] = fine[["resolved_x", "resolved_y", "resolved_l"]].all(axis=1)
    return resonance_crossings(fine)
