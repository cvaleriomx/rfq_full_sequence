from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np

from ..boundaries import apply_boundaries, boundaries


PROTON_REST_ENERGY_EV = 938.27208816e6
LIGHT_SPEED_MPS = 299_792_458.0


def proton_speed(energy_ev: float) -> float:
    gamma = 1.0 + energy_ev / PROTON_REST_ENERGY_EV
    beta = np.sqrt(1.0 - gamma**-2)
    return float(beta * LIGHT_SPEED_MPS)


def tracking_plan(field_path: str | Path, tracking: dict) -> dict:
    with h5py.File(field_path, "r") as h5:
        rf_geometry = h5.attrs.get("geometry_method", "triangles" if "geometry_manifest" in h5.attrs else "external")
        sc_geometry = tracking.get("space_charge_vanes", "none")
        sc_solver = tracking.get("space_charge_solver", "3d")
        allowed = {"3d": ("none", "native"), "rz": ("none", "mean_profile")}
        if sc_solver not in allowed:
            raise ValueError("space_charge_solver must be 3d or rz")
        if sc_geometry not in allowed[sc_solver]:
            raise ValueError(f"space_charge_vanes must be {' or '.join(allowed[sc_solver])} "
                             f"with the {sc_solver} solver")
        if not tracking.get("space_charge", False):
            sc_geometry, sc_solver = "none", "3d"
        if sc_geometry == "mean_profile" and not tracking.get("geometry_manifest"):
            raise ValueError("The mean vane profile requires geometry_manifest")
        if sc_geometry == "native":
            if not tracking.get("geometry_manifest"):
                raise ValueError("Grounded vanes require geometry_manifest")
            manifest = json.loads(Path(tracking["geometry_manifest"]).read_text())
            if "profile_sha256" in h5.attrs and h5.attrs["profile_sha256"] != manifest.get("source_sha256"):
                raise ValueError("RF map and grounded electrodes use different profiles")
        x = h5["axes/x_m"][:]
        y = h5["axes/y_m"][:]
        z = h5["axes/z_m"][:]
        field_shape = h5["fields/ex_vpm_per_v"].shape
        component_bytes = sum(h5[f"fields/{name}_vpm_per_v"].dtype.itemsize for name in ("ex","ey","ez"))
    energy = float(tracking["kinetic_energy_ev"])
    spread = float(tracking.get("energy_sigma_ev", 0))
    if not 0 <= 4*spread < energy:
        raise ValueError("Require 0 <= 4 * energy_sigma_ev < kinetic_energy_ev")
    if spread and tracking.get("mode") != "continuous":
        raise ValueError("Energy spread requires continuous injection")
    speed = proton_speed(energy)
    fastest = proton_speed(energy + 4*spread)
    dt = float(tracking.get("step_fraction_of_field_dz", 1.0)) * float(z[1] - z[0]) / fastest
    if tracking.get("matching", {}).get("enabled") and "matched_twiss" not in tracking:
        raise ValueError("Run the unified workflow to prepare matched Twiss parameters")
    if "matched_twiss" in tracking:
        for axis, grid in zip("xy", (x, y)):
            fit = tracking["matched_twiss"][axis]
            if 2*np.sqrt(fit["emittance_m_rad"]*fit["beta_m"]) >= min(-grid[0],grid[-1]):
                raise ValueError("Matched injection disk exceeds the field domain")
    mode = tracking.get("mode", "single")
    if mode not in ("single", "continuous"):
        raise ValueError("Unknown tracking mode")
    if mode == "continuous":
        from .continuous import cw_plan
        extra = cw_plan(tracking, z, fastest, dt)
        dt = extra["dt_s"]
    else:
        extra = {"particles": int(tracking["particles"])}
        travel = float(z[-1] - z[0])
        extra["steps"] = int(np.ceil(travel / (speed * dt))) + 1
    steps = extra["steps"]
    return {
        "mode": mode,
        "rf_geometry": rf_geometry,
        "space_charge_vanes": sc_geometry,
        "space_charge_solver": sc_solver,
        **extra,
        "field_shape": list(field_shape),
        "field_bounds_m": {"x": [float(x[0]), float(x[-1])], "y": [float(y[0]), float(y[-1])], "z": [float(z[0]), float(z[-1])]},
        "kinetic_energy_ev": float(tracking["kinetic_energy_ev"]),
        "energy_sigma_ev": spread,
        "speed_m_per_s": speed,
        "dt_s": dt,
        "space_charge": bool(tracking.get("space_charge", False)),
        "rf_frequency_hz": float(tracking["rf_frequency_hz"]),
        "intervane_voltage_v": float(tracking["intervane_voltage_v"]),
        "rf_cycles_simulated": float(steps * dt * float(tracking["rf_frequency_hz"])),
        "estimated_field_memory_mib": float(np.prod(field_shape) * component_bytes / 1024**2),
    }


def run_warp_tracking(field_path: str | Path, output_path: str | Path, tracking: dict) -> dict:
    """Track a proton bunch or continuous source through the external RFQ field."""
    try:
        from ..geometry.warp_vanes import load_warp
        wp = load_warp(bool(tracking.get("serial", True)))
    except ImportError as exc:
        raise RuntimeError(
            "Warp no está disponible. Activa el ambiente warp_2 o usa track --dry-run."
        ) from exc

    plan = tracking_plan(field_path, tracking)
    rng = np.random.default_rng(int(tracking.get("random_seed", 2026)))
    with h5py.File(field_path, "r") as h5:
        x_axis = h5["axes/x_m"][:]
        y_axis = h5["axes/y_m"][:]
        z_axis = h5["axes/z_m"][:]
        ex = h5["fields/ex_vpm_per_v"][:]
        ey = h5["fields/ey_vpm_per_v"][:]
        ez = h5["fields/ez_vpm_per_v"][:]

    wp.top.lprntpara = False
    wp.top.lpsplots = False
    wp.top.nesmult = 1
    protons = wp.Species(type=wp.Proton, charge_state=1, name="protons")
    protons.ekin = float(tracking["kinetic_energy_ev"])
    protons.ibeam = float(tracking.get("beam_current_a", 0.0))
    cw = plan["mode"] == "continuous"
    wp.top.npmax = plan.get("particles_per_step", plan["particles"])
    if cw:
        wp.top.inject = 0
        wp.top.ssnpid = wp.nextpid()
    wp.derivqty()

    rz = plan["space_charge_solver"] == "rz"
    # Warp allocates full 3D arrays on the transport grid. With the rz solver
    # that grid only serves the vane scraper, so it keeps a fixed transverse
    # size. The RZ grid is a separate MultiGridRZ (nr, ny=0, nz) built in
    # space_charge.rz_solver; solver_nx sets its radial resolution.
    if rz:
        nx, ny = (int(n) for n in tracking.get("scraper_mesh", (32, 32)))
    else:
        nx, ny = int(tracking.get("solver_nx", 32)), int(tracking.get("solver_ny", 32))
    wp.w3d.nx, wp.w3d.ny = nx, ny
    wp.w3d.nz = int(tracking.get("solver_nz", 64))
    plan["transport_mesh"] = [nx, ny, int(wp.w3d.nz)]
    wp.w3d.xmmin, wp.w3d.xmmax = float(x_axis[0]), float(x_axis[-1])
    wp.w3d.ymmin, wp.w3d.ymmax = float(y_axis[0]), float(y_axis[-1])
    wp.w3d.zmmin, wp.w3d.zmmax = float(z_axis[0]), float(z_axis[-1])
    apply_boundaries(wp, boundaries(tracking, self_field=True))
    wp.top.pbound0 = wp.absorb
    wp.top.pboundnz = wp.absorb
    wp.top.pboundxy = wp.absorb
    wp.top.fstype = 7 if bool(tracking.get("space_charge", False)) else -1
    wp.top.dt = plan["dt_s"]
    grounded = plan["space_charge_vanes"] == "native"
    if grounded:
        from ..space_charge import grounded_solver
        solver = grounded_solver(wp, tracking)
    elif rz:
        # The transport grid stays 3D for the vane scraper; only the self-field is RZ.
        from ..space_charge import rz_solver
        solver = rz_solver(wp, tracking, x_axis, y_axis, z_axis)
        for child in getattr(solver, "children", []):
            plan["rz_child_mesh"] = [int(child.nx), int(child.nz)]
            plan["rz_child_rmax_m"] = float(child.xmmax)
    wp.package("w3d")
    wp.generate()
    wp.top.vbeamfrm = 0.0  # generate() may reset the window to the beam speed
    if grounded or rz:
        plan["vane_bias_v"] = 0.0
        plan["empty_sc_peak_v"] = float(np.max(np.abs(solver.getphi())))
        if not plan["empty_sc_peak_v"] < 1e-9:
            raise RuntimeError("Nonzero space charge field before injection")
    if cw:
        wp.top.pgroup.sw[0] = plan["macro_weight"]
    scraper = None
    if tracking.get("geometry_manifest"):
        plan["scraper"] = tracking.get("scraper", "vanes")
        if plan["scraper"] == "mean_profile":
            # Fortran z-dependent absorbing radius; no ParticleScraper.
            from ..space_charge import mean_profile_wall
            mean_profile_wall(wp, tracking["geometry_manifest"])
        else:
            from ..geometry.warp_vanes import load_scraper_conductors
            conductors = load_scraper_conductors(
                wp, tracking["geometry_manifest"], native=grounded or plan["rf_geometry"] == "native")
            scraper = wp.ParticleScraper(conductors, lsavecondid=True)

    times = np.arange(plan["steps"] + 2, dtype=float) * wp.top.dt
    signal = float(tracking["intervane_voltage_v"]) * np.cos(
        2.0 * np.pi * float(tracking["rf_frequency_hz"]) * times
        + np.deg2rad(float(tracking.get("rf_phase_deg", 0.0)))
    )
    wp.addnewegrd(
        zs=float(z_axis[0]),
        ze=float(z_axis[-1]),
        dx=float(x_axis[1] - x_axis[0]),
        dy=float(y_axis[1] - y_axis[0]),
        xs=float(x_axis[0]),
        ys=float(y_axis[0]),
        time=times,
        data=signal,
        ex=ex,
        ey=ey,
        ez=ez,
    )

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if cw:
        from .continuous import run_continuous
        plan.update(run_continuous(wp, protons, tracking, plan, rng,
                                   output_path.with_name("crossings.csv")))
    else:
        count = int(tracking["particles"])
        radius = float(tracking["beam_radius_m"])
        radial = radius * np.sqrt(rng.random(count))
        angle = 2.0 * np.pi * rng.random(count)
        x = radial * np.cos(angle)
        y = radial * np.sin(angle)
        injection_z = float(tracking.get("injection_z_m", float(z_axis[0]) + 0.25 * (z_axis[1] - z_axis[0])))
        if not z_axis[0] < injection_z < z_axis[-1]:
            raise ValueError("injection_z_m must be inside the field domain")
        z = np.full(count, injection_z)
        transverse_sigma = float(tracking.get("transverse_velocity_sigma_mps", 0.0))
        vx = rng.normal(0.0, transverse_sigma, count)
        vy = rng.normal(0.0, transverse_sigma, count)
        total_speed = plan["speed_m_per_s"]
        vz = np.sqrt(np.maximum(total_speed**2 - vx**2 - vy**2, 0.0))
        protons.addparticles(x=x, y=y, z=z, vx=vx, vy=vy, vz=vz, lallindomain=True)
        wp.step(int(plan["steps"]))

    final = {
        "x_m": protons.getx(),
        "y_m": protons.gety(),
        "z_m": protons.getz(),
        "vx_mps": protons.getvx(),
        "vy_mps": protons.getvy(),
        "vz_mps": protons.getvz(),
    }
    if cw:
        final["pid"] = protons.getssn()
    np.savez_compressed(output_path, **final)
    if grounded or rz:
        plan["last_sc_residual_v"] = float(max([solver.mgerror]
                                               + [child.mgerror for child in getattr(solver, "children", [])]))
        plan["last_sc_peak_v"] = float(np.max(np.abs(solver.getphi())))
    summary = dict(plan)
    summary["vane_scraper_installed"] = scraper is not None or plan.get("scraper") == "mean_profile"
    summary.update({"surviving_particles": int(len(final["x_m"])), "output": str(output_path)})
    output_path.with_suffix(".json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
