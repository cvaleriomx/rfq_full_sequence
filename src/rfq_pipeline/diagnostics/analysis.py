"""Summarize CW crossings in a completed run using its saved parameters."""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from ..continuous import E_CHARGE
from ..tracking import LIGHT_SPEED_MPS, PROTON_REST_ENERGY_EV


LONGITUDINAL = ("phase_center_deg", "phase_rms_deg", "phase_90_deg",
                "energy_rms_keV", "energy_90_keV", "eps_long_rms_deg_keV")


def longitudinal(phase_deg, energy_mev):
    """Widths in RF phase and energy of one bunch, and its RMS emittance.

    Phases are taken about their circular mean, so a bunch that straddles
    0/360 degrees stays whole. The 90 % values are the half widths about the
    mean that hold 90 % of the particles. The emittance is
    sqrt(<dphi²><dW²> - <dphi dW>²) in degrees of the RF period times keV.
    """
    phase, energy = np.asarray(phase_deg, float), np.asarray(energy_mev, float)
    if len(phase) < 2:
        return dict.fromkeys(LONGITUDINAL)
    center = np.angle(np.exp(1j*np.deg2rad(phase)).mean(), deg=True) % 360
    dphi = (phase - center + 180) % 360 - 180
    dphi -= dphi.mean()
    dw = 1000*(energy - energy.mean())
    cov = np.cov(dphi, dw, bias=True)
    return dict(phase_center_deg=float(center), phase_rms_deg=float(np.sqrt(cov[0, 0])),
                phase_90_deg=float(np.percentile(abs(dphi), 90)),
                energy_rms_keV=float(np.sqrt(cov[1, 1])),
                energy_90_keV=float(np.percentile(abs(dw), 90)),
                eps_long_rms_deg_keV=float(np.sqrt(max(np.linalg.det(cov), 0.))))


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
                         **longitudinal(captured.phase_deg, captured.energy),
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
