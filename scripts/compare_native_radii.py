"""Summarize comparable MIRFQ1 native runs with a 1 MeV target and 5% window."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rfq_pipeline.tracking import LIGHT_SPEED_MPS, PROTON_REST_ENERGY_EV


def read(path):
    return json.loads(path.read_text())


def measure(folder):
    cfg = read(folder / "inputs.json")
    field = Path(cfg.pop("field_path")).parent
    manifest = read(Path(cfg.pop("geometry_manifest")))
    report = read(field / "warp_preparation.json")
    summary = read(folder / "summary.json")
    if (read(folder / "metadata.json")["status"] != "complete"
            or not report["solver_converged"] or manifest["geometry_method"] != "native"
            or summary["target_mev"] != 1 or summary["capture_tolerance"] != .05):
        raise ValueError(f"Incompatible or incomplete run {folder}")
    params = read(field / "inputs.json")
    radius = params.pop("tip_radius_m")
    if radius != manifest["tip_radius_m"]:
        raise ValueError("Geometry and field radii differ")
    params.pop("geometry_dir")
    params.pop("profiles")
    axis = pd.read_csv(field / "warp_dc_axis.csv")
    end = pd.read_csv(manifest["source"]).z_cm.max() / 100
    ez = axis.loc[axis.z_m.between(0, end), "ez_vpm_per_v"]*cfg["intervane_voltage_v"]/1e6
    data = pd.read_csv(folder / "crossings.csv", float_precision="round_trip")
    z = cfg["planes_m"][-1]
    out = data[(data.z == z) & (data.dir == 1)].sort_values("t_cross").drop_duplicates("pid")
    beta2 = (out.vx**2 + out.vy**2 + out.vz**2)/LIGHT_SPEED_MPS**2
    energy = PROTON_REST_ENERGY_EV*1e-3*((1-beta2)**-.5-1)
    count = summary["particles"]
    populations = pd.read_csv(folder / "populations.csv")
    cap = populations[(populations.z_m == z) & (populations.population == "captured")].iloc[0]
    row = dict(run=folder.name, radius_mm=radius*1000, field=field.name,
               ez_rms_mv_m=np.sqrt(np.mean(ez**2)), transmitted=len(out), transmission=100*len(out)/count)
    for tol in (1, 2, 5):
        n = int((abs(energy-1000) < 10*tol).sum())
        row[f"n{tol}"] = n
        row[f"capture{tol}"] = 100*n/count
    if row["n5"] != cap["count"] or len(out) != summary["planes"][-1]["forward"]:
        raise ValueError(f"Inconsistent exit counts for {folder}")
    row.update(median_kev=cap.median_mev*1000, sigma_kev=cap.std_mev*1000,
               B1=cap.B1, x_mm=cap.rms_x_mm, y_mm=cap.rms_y_mm)
    return row, (cfg, params, manifest["source_sha256"], count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument("--out", type=Path, default=Path("outputs/MIRFQ1/native_radii"))
    args = parser.parse_args()
    rows, settings = zip(*(measure(d) for d in args.runs))
    if any(s != settings[0] for s in settings):
        raise ValueError("Different fields, profiles or tracking settings")
    table = pd.DataFrame(rows).sort_values("radius_mm")
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "native_radii.csv", index=False)
    print(table.round(4).to_string(index=False))
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), layout="constrained")
    for ax, ylabel, series in zip(axes.flat,
            ["Partículas inyectadas [%]", "RMS longitudinal [MV/m]",
             "Dispersión de energía [keV]", "Tamaño RMS [mm]"],
            [[("transmission","Transmisión"), ("capture5","±5 %"), ("capture2","±2 %"),
              ("capture1","±1 %")], [("ez_rms_mv_m","")], [("sigma_kev","")],
             [("x_mm","X"), ("y_mm","Y")]]):
        for (key,label), color in zip(series, ["#203952","#007d95","#d86017","#755798"]):
            ax.plot(table.radius_mm, table[key], "o-", color=color, label=label)
        ax.grid(axis="y", alpha=.25)
        ax.spines[["right","top"]].set_visible(False)
        ax.set(ylabel=ylabel, xticks=table.radius_mm, xlabel="Radio de punta [mm]")
        if len(series) == 4:
            ax.set_ylim(10, 101)
            ax.legend(ncol=4, loc="lower center", fontsize=8, frameon=False, columnspacing=1)
        elif len(series)>1:
            ax.legend(ncol=2, fontsize=8, frameon=False)
    fig.suptitle("MIRFQ1  ·  Vanes nativos con ancho igual al diámetro", fontsize=15)
    fig.supxlabel("Paneles inferiores calculados para partículas en 1 MeV ±5 %", fontsize=10)
    fig.savefig(args.out / "native_radii.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
