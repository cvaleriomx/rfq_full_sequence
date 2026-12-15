"""Summarize CW crossings in a completed run using its saved parameters."""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from ..continuous import E_CHARGE
from ..tracking import LIGHT_SPEED_MPS, PROTON_REST_ENERGY_EV


def analyze(folder):
    case = yaml.safe_load((folder / "config.yaml").read_text())
    cfg = json.loads((folder / "particles_final.json").read_text())
    target = case["beam"]["energy_target_mev"]
    tolerance = case["diagnostics"]["capture_tolerance"]
    data = pd.read_csv(folder / "crossings.csv", float_precision="round_trip")
    speed2 = data.vx**2 + data.vy**2 + data.vz**2
    data["energy"] = PROTON_REST_ENERGY_EV * 1e-6 * ((1-speed2/LIGHT_SPEED_MPS**2)**-.5-1)
    data["period"] = np.floor(data.t_cross * cfg["rf_frequency_hz"]).astype(int)
    scale = cfg["macro_weight"] * E_CHARGE * 1000 * cfg["rf_frequency_hz"]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    rows = []
    for z in cfg["planes_m"]:
        events = data[data.z == z]
        first = events[events.dir == 1].sort_values("t_cross").drop_duplicates("pid")
        energy = first.energy
        captured = first[abs(energy/target - 1) < tolerance]
        current = events.groupby("period").dir.sum().reindex(
            range(round(cfg["rf_cycles_simulated"])), fill_value=0) * scale
        axes[0, 0].plot(current.rolling(5, center=True, min_periods=1).mean(), label=f"{z:g} m")
        if len(first):
            axes[0, 1].hist(first.phase_deg, bins=72, range=(0, 360), histtype="step", density=True)
        rows.append(dict(z=z, forward=len(first), reverse=int((events.dir < 0).sum()),
                         duplicate=int((events.dir == 1).sum())-len(first),
                         transmission_pct=100*len(first)/cfg["particles"],
                         capture_pct=100*len(captured)/cfg["particles"],
                         B1=abs(np.exp(1j*np.deg2rad(first.phase_deg)).mean()) if len(first) else None,
                         K_median_MeV=energy.median(), K_max_MeV=energy.max(),
                         captured_median_MeV=captured.energy.median(),
                         first=first.period.min(), last=first.period.max()))
    result = pd.DataFrame(rows)
    result.to_csv(folder / "validation.csv", index=False)
    axes[0, 0].set(xlabel="Periodo RF", ylabel="Corriente neta [mA] · media de 5 periodos")
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].set(xlabel="Fase RF [°]", ylabel="Densidad de fase [1/°]")
    axes[1, 0].plot(result.z, result.B1, "o-")
    axes[1, 0].set(xlabel="Posición [m]", ylabel="Factor de agrupamiento B₁", ylim=(0, 1))
    axes[1, 1].scatter(first.phase_deg, energy, s=1, alpha=.15)
    axes[1, 1].axhspan(target*(1-tolerance), target*(1+tolerance), color="green", alpha=.13)
    axes[1, 1].set(xlabel=f"Fase a {z:g} m [°]", ylabel="Energía [MeV]")
    sc = "con" if cfg["space_charge"] else "sin"
    fig.suptitle(f"{case['project']['name']} · {cfg['rf_frequency_hz']/1e6:g} MHz · {sc} carga espacial")
    figures = folder / "figures"
    figures.mkdir(exist_ok=True)
    fig.savefig(figures / "validation.png", dpi=160)
    plt.close(fig)
    summary = dict(particles=cfg["particles"], remaining=cfg["surviving_particles"],
                   target_mev=target, capture_tolerance=tolerance,
                   planes=json.loads(result.to_json(orient="records")))
    from .acceptance import analyze_populations
    summary["acceptance"] = analyze_populations(folder, data, cfg, case)
    (folder / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(result.to_string(index=False))
