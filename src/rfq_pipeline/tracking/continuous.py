"""Serial CW source and plane diagnostics adapted from warp_sim."""
import csv
import numpy as np

E_CHARGE = 1.602176634e-19


def cw_plan(cfg, z, speed, mesh_dt):
    n = int(cfg["particles_per_step"])
    frequency = float(cfg["rf_frequency_hz"])
    resolution = int(cfg["steps_per_period"])
    periods = int(cfg["injection_periods"])
    coast = int(cfg.get("coast_periods", 0))
    current = float(cfg["beam_current_a"])
    source = float(cfg["injection_z_m"])
    planes = list(map(float, cfg["planes_m"]))
    if min(n, frequency, resolution, periods, mesh_dt, speed) <= 0 or coast < 0:
        raise ValueError("Invalid CW duration, sampling or source rate")
    if current < 0 or (cfg.get("space_charge") and current == 0):
        raise ValueError("Space charge requires positive proton current")
    if not cfg.get("serial", True):
        raise ValueError("CW diagnostics require serial Warp")
    samples = max(resolution, int(np.ceil(1 / (frequency * mesh_dt))))
    dt = 1 / (frequency * samples)
    if not (z[0] < source and planes and planes == sorted(set(planes))
            and source + speed * dt < planes[0] and planes[-1] < z[-1]):
        raise ValueError("Order source, full injection slice, distinct planes and boundary inside the map")
    return dict(dt_s=dt, steps=(periods + coast) * samples,
                steps_per_period=samples, injection_steps=periods * samples,
                particles=n * periods * samples, particles_per_step=n,
                macro_weight=current * dt / (E_CHARGE * n),
                planes_m=planes, injection_z_m=source)


def inject(beam, cfg, plan, rng):
    n = plan["particles_per_step"]
    radius = float(cfg["beam_radius_m"])
    radial = radius * np.sqrt(rng.random(n))
    angle = rng.uniform(0, 2*np.pi, n)
    vx, vy = rng.normal(0, cfg["transverse_velocity_sigma_mps"], (2, n))
    speed = plan["speed_m_per_s"]
    spread = cfg.get("energy_sigma_ev", 0)
    if spread:
        from . import PROTON_REST_ENERGY_EV, LIGHT_SPEED_MPS
        offsets = rng.standard_normal(n)
        outside = abs(offsets) > 4
        while outside.any():
            offsets[outside] = rng.standard_normal(outside.sum())
            outside = abs(offsets) > 4
        gamma = 1 + (cfg["kinetic_energy_ev"] + spread*offsets)/PROTON_REST_ENERGY_EV
        speed = LIGHT_SPEED_MPS*np.sqrt(1 - gamma**-2)
    if "matched_twiss" in cfg:
        from .matching import ellipse_samples
        fit = cfg["matched_twiss"]
        x, xp = ellipse_samples(2*radial*np.cos(angle)/radius,
                                vx/cfg["transverse_velocity_sigma_mps"], fit["x"])
        y, yp = ellipse_samples(2*radial*np.sin(angle)/radius,
                                vy/cfg["transverse_velocity_sigma_mps"], fit["y"])
        vz = speed/np.sqrt(1+xp*xp+yp*yp)
        vx, vy = xp*vz, yp*vz
    else:
        x, y = radial*np.cos(angle), radial*np.sin(angle)
    vz2 = speed**2 - vx**2 - vy**2
    if np.any(vz2 <= 0):
        raise ValueError("Transverse speed exceeds injection speed")
    vz = np.sqrt(vz2)
    z = plan["injection_z_m"] + rng.random(n) * vz * plan["dt_s"]
    beam.addparticles(x=x, y=y, z=z,
                      vx=vx, vy=vy, vz=vz, lallindomain=True)


def snapshot(beam):
    # Warp can reorder or remove particles in-place during a step.
    ids = np.asarray(beam.getssn(), dtype=np.int64).reshape(-1).copy()
    state = np.column_stack([beam.getx(), beam.gety(), beam.getz(),
                             beam.getvx(), beam.getvy(), beam.getvz()])
    return ids, state


def crossings(before, after, planes, t, dt):
    old, a = before
    new, b = after
    if np.array_equal(old, new):
        ids = old
    else:
        ids, i, j = np.intersect1d(old, new, assume_unique=True, return_indices=True)
        a, b = a[i], b[j]
    for plane in planes:
        mask = (a[:, 2] < plane) != (b[:, 2] < plane)
        if not mask.any():
            continue
        start = a[mask]
        delta = b[mask] - start
        fraction = (plane - start[:, 2]) / delta[:, 2]
        for pid, f, row, dz in zip(ids[mask], fraction, start + fraction[:, None]*delta, delta[:, 2]):
            row[2] = plane
            yield (t + f*dt, *row, int(pid), 1 if dz > 0 else -1)


def run_continuous(wp, beam, cfg, plan, rng, path):
    counts = {z: [0, 0] for z in plan["planes_m"]}
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("t_cross x y z vx vy vz pid dir phase_deg weight".split())
        for step in range(plan["steps"]):
            if step < plan["injection_steps"]:
                inject(beam, cfg, plan, rng)
            before = snapshot(beam)
            t = float(wp.top.time)
            wp.step(1)
            for event in crossings(before, snapshot(beam), counts, t, plan["dt_s"]):
                counts[event[3]][int(event[-1] < 0)] += 1
                phase = (360 * plan["rf_frequency_hz"] * event[0] + cfg.get("rf_phase_deg", 0)) % 360
                writer.writerow((*event, phase, plan["macro_weight"]))
    plot_crossings(path, plan["rf_frequency_hz"])
    return {"crossings_csv": str(path), "forward_backward_counts": counts}


def plot_crossings(path, frequency):
    """Net current per complete RF period and forward phase density per plane."""
    import matplotlib.pyplot as plt
    import pandas as pd

    data = pd.read_csv(path)
    if data.empty:
        return
    fig, (current, phase) = plt.subplots(2, 1, figsize=(10, 7), constrained_layout=True)
    for z, group in data.groupby("z"):
        label = f"{z:g} m"
        index = np.floor(group.t_cross.to_numpy() * frequency).astype(int)
        charge = group.weight * group.dir * E_CHARGE
        amps = np.bincount(index, weights=charge) * frequency
        current.step(np.arange(len(amps)), amps * 1e3, where="mid", label=label)
        phase.hist(group.loc[group.dir == 1, "phase_deg"], bins=72, range=(0, 360),
                   histtype="step", label=label)
    current.set(xlabel="Periodo RF", ylabel="Corriente neta [mA]")
    phase.set(xlabel="Fase RF [grados]", ylabel="Cruces hacia delante")
    current.legend()
    phase.legend()
    fig.savefig(path.with_suffix(".png"), dpi=150)
    plt.close(fig)
