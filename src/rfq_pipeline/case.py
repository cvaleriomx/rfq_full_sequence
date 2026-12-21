"""Translate one case into the existing TRANSOPTR and Warp inputs."""
from copy import deepcopy
from pathlib import Path
import re

import yaml

from .boundaries import boundaries, RF_DEFAULTS, SC_DEFAULTS
from .fields import DEFAULT_DFILL


def load_case(path):
    case = yaml.safe_load(Path(path).read_text())
    name = case["project"]["name"]
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
        raise ValueError("Invalid project.name")
    if case["geometry"]["method"] not in ("native", "triangles"):
        raise ValueError("geometry.method must be native or triangles")
    if case["tracking"]["mode"] != "continuous":
        raise ValueError("The unified workflow supports continuous proton tracking")
    return case


def parameters(case, root):
    design = deepcopy(case)
    for key in ("project", "geometry", "external_field", "tracking", "space_charge", "diagnostics"):
        design.pop(key)
    design.pop("stability", None)
    matching = design.pop("matching", {})
    rf = design["rf"]
    rf["frequency_hz"] = rf.pop("frequency_mhz") * 1e6
    beam = design["beam"]
    current = beam.pop("current_ma") * 1e-3
    radius = beam.pop("radius_mm") * 1e-3
    sigma = beam.pop("transverse_velocity_sigma_mps")
    runner = design["transoptr"]
    if runner.pop("f65_gradient", False):
        if runner.get("rfq_source_override"):
            raise ValueError("Use f65_gradient or a custom RFQ source, not both")
        runner["rfq_source_override"] = str(root / "rfq_transop_design/transoptr/RFQSC.f")
    if "/" in runner["command"]:
        runner["command"] = str((root / runner["command"]).resolve())
    runner["template_data"] = str((root / runner["template_data"]).resolve())
    g = case["geometry"]
    geometry = dict(geometry_method=g["method"], tip_radius_m=g["tip_radius_mm"]*1e-3,
                    body_radius_m=g["body_radius_mm"]*1e-3, arc_points=g["arc_points"],
                    intervane_voltage_v=rf["vane_voltage_kv"]*1e3)
    field = dict(case["external_field"])
    field.setdefault("dfill", DEFAULT_DFILL)
    field["nx"], field["ny"], field["nz"] = field.pop("mesh")
    field["domain_radius_m"] = field.pop("domain_radius_mm")*1e-3
    field["z_min_m"] = field.pop("z_min_mm")*1e-3
    bc = boundaries(field)
    # Omit historical defaults so existing geometry and field keys remain reusable.
    field.pop("boundaries", None)
    if bc != RF_DEFAULTS:
        field["boundaries"] = bc
    extend = g.get("extend_to_boundary", False)
    if not isinstance(extend, bool):
        raise ValueError("geometry.extend_to_boundary must be true or false")
    if extend:
        if bc["transverse"] != "neumann":
            raise ValueError("Extended biased vanes require external_field.boundaries.transverse: neumann")
        geometry.update(extend_to_boundary=True, body_radius_m=field["domain_radius_m"])
    sc = case["space_charge"]
    sc_bc = boundaries(sc, self_field=True)
    if sc["enabled"] and sc["vanes"] == "none" and set(sc_bc.values()) == {"neumann"}:
        raise ValueError("Space charge with all-Neumann boundaries requires grounded vanes")
    nx, ny, nz = sc["mesh"]
    solver = sc.get("solver", "3d")
    allowed = {"3d": ("none", "native"), "rz": ("none", "mean_profile")}
    if solver not in allowed:
        raise ValueError("space_charge.solver must be 3d or rz")
    if sc["vanes"] not in allowed[solver]:
        raise ValueError(f"space_charge.vanes must be {' or '.join(allowed[solver])} with solver {solver}")
    if solver == "rz" and sc_bc["transverse"] != "dirichlet":
        raise ValueError("The rz self-field solver requires a grounded outer wall")
    scraper_mesh = sc.get("scraper_mesh")
    if scraper_mesh is not None:
        if solver != "rz":
            raise ValueError("space_charge.scraper_mesh applies only with solver rz")
        if (len(scraper_mesh) != 2 or any(isinstance(n, bool) or not isinstance(n, int) or n < 4
                                          for n in scraper_mesh)):
            raise ValueError("space_charge.scraper_mesh must be two integers of at least 4")
    if case["tracking"].get("scraper", "vanes") not in ("vanes", "mean_profile"):
        raise ValueError("tracking.scraper must be vanes or mean_profile")
    refinement = sc.get("refinement")
    if refinement is not None:
        if solver != "rz":
            raise ValueError("space_charge.refinement applies only with solver rz")
        factor = refinement.get("factor", [2, 1]) if isinstance(refinement, dict) else None
        refined = refinement.get("radius_mm") if isinstance(refinement, dict) else None
        if (isinstance(refined, bool) or not isinstance(refined, (int, float)) or not refined > 0
                or not isinstance(factor, list) or len(factor) != 2
                or any(isinstance(n, bool) or not isinstance(n, int) or n < 1 for n in factor)
                or factor == [1, 1]):
            raise ValueError("space_charge.refinement needs radius_mm > 0 and factor [r, z] of integers "
                             "of at least 1, not both 1")
    tracking = dict(case["tracking"])
    if sc_bc != SC_DEFAULTS:
        tracking["boundaries"] = sc_bc
    # Omit the 3D default so existing tracking inputs stay unchanged.
    if solver != "3d":
        tracking["space_charge_solver"] = solver
    if scraper_mesh is not None:
        tracking["scraper_mesh"] = list(scraper_mesh)
    if refinement is not None:
        tracking["rz_refinement"] = dict(radius_m=refinement["radius_mm"]*1e-3,
                                         factor_r=factor[0], factor_z=factor[1])
    spread = float(beam.pop("energy_sigma_ev", 0))
    if spread != 0:
        tracking["energy_sigma_ev"] = spread
    if matching.get("enabled", False):
        tracking["matching"] = matching
    tracking.update(kinetic_energy_ev=beam["energy_initial_mev"]*1e6,
                    beam_current_a=current, beam_radius_m=radius,
                    transverse_velocity_sigma_mps=sigma, rf_frequency_hz=rf["frequency_hz"],
                    intervane_voltage_v=geometry["intervane_voltage_v"],
                    rf_phase_deg=rf["tracking_phase_deg"]-90, serial=True,
                    space_charge=sc["enabled"], space_charge_vanes=sc["vanes"],
                    solver_nx=nx, solver_ny=ny, solver_nz=nz,
                    planes_m=case["diagnostics"]["planes_m"])
    return design, geometry, field, tracking
