"""Exit-conditioned CW statistics using only stored monitor events."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


GROUPS = ("all", "captured", "low", "high", "remaining", "missing")
COLORS = ("#213247", "#00796b", "#d85f22", "#8c51a4", "#3478bf", "#777777")


def classify(events, planes, target, tolerance, survivors):
    """The last configured monitor defines transmission, regardless of later losses."""
    first = (events.loc[events.dir == 1].sort_values("t_cross")
             .drop_duplicates(["z", "pid"]).copy())
    last = first[first.z == planes[-1]].set_index("pid")
    delta = last.energy / target - 1
    groups = pd.Series(np.where(abs(delta) < tolerance, "captured",
                                np.where(delta < 0, "low", "high")), index=last.index)
    first["group"] = first.pid.map(groups).fillna(
        pd.Series(np.where(first.pid.isin(survivors), "remaining", "missing"), index=first.index))
    return first


def group_stats(first, planes):
    rows = []
    for z in planes:
        plane = first[first.z == z]
        for label in GROUPS:
            g = plane if label == "all" else plane[plane.group == label]
            b = abs(np.exp(1j*np.deg2rad(g.phase_deg)).mean()) if len(g) else np.nan
            rows.append(dict(z_m=z, population=label, count=len(g), B1=b,
                             median_mev=g.energy.median(), std_mev=g.energy.std(ddof=0),
                             rms_x_mm=g.x.std(ddof=0)*1e3, rms_y_mm=g.y.std(ddof=0)*1e3))
    return pd.DataFrame(rows)


def acceptance_table(entrance, labels):
    samples = np.column_stack([entrance[name].to_numpy(dtype=float) for name, _ in labels])
    edges = [e for _, e in labels]

    def count(mask):
        return np.histogramdd(samples[mask], bins=edges)[0].astype(int).ravel()

    sizes = tuple(len(e)-1 for e in edges)
    idx = np.indices(sizes).reshape(len(edges), -1)
    columns = {}
    for i, (name, e) in enumerate(labels):
        columns[name+"_lo"] = e[idx[i]]
        columns[name+"_hi"] = e[idx[i]+1]
    table = pd.DataFrame(columns)
    table["observed"] = count(np.ones(len(samples), dtype=bool))
    for label in GROUPS[1:]:
        table[label] = count((entrance.group == label).to_numpy())
    denominator = table.observed.replace(0, np.nan)
    table["transmission_pct"] = 100*(table.captured + table.low + table.high)/denominator
    table["capture_pct"] = 100*table.captured/denominator
    return table


def analyze_populations(folder, data, cfg, case):
    opts = case["diagnostics"]
    planes = cfg["planes_m"]
    target = case["beam"]["energy_target_mev"]
    tolerance = opts["capture_tolerance"]
    nphase, nenergy = int(opts.get("phase_bins",12)), int(opts.get("energy_bins",12))
    if min(nphase,nenergy) < 1:
        raise ValueError("Use positive acceptance bin counts")
    with np.load(folder/"particles_final.npz") as final:
        survivors = final["pid"].astype(np.int64).ravel()
    first = classify(data, planes, target, tolerance, survivors)
    stats = group_stats(first, planes)
    stats.to_csv(folder/"populations.csv", index=False)
    entrance = first[first.z == planes[0]].copy()
    entrance["energy_kev"] = entrance.energy*1000
    phase = ("phase_deg", np.linspace(0,360,nphase+1))
    # Collapse a monoenergetic sample to one bin instead of implying an energy scan.
    energy_span = np.ptp(entrance.energy_kev.to_numpy()) if len(entrance) else 0.
    bins = nenergy if energy_span > 1e-9 else 1
    energy = ("energy_kev", np.histogram_bin_edges(entrance.energy_kev.to_numpy(dtype=float), bins=bins))
    by_phase = acceptance_table(entrance, [phase])
    by_energy = acceptance_table(entrance, [energy])
    joint = acceptance_table(entrance, [phase,energy])
    by_phase.to_csv(folder/"acceptance_phase.csv", index=False)
    by_energy.to_csv(folder/"acceptance_energy.csv", index=False)
    joint.to_csv(folder/"acceptance_phase_energy.csv", index=False)
    entrance[["pid","phase_deg","energy_kev","group"]].to_csv(folder/"entrance_groups.csv",index=False)
    figures = folder/"figures"
    figures.mkdir(exist_ok=True)
    fig, ax = plt.subplots(2,2,figsize=(11,7),layout="constrained")
    for group, color in zip(GROUPS,COLORS):
        g = stats[stats.population == group]
        if g["count"].sum():
            ax[0,0].plot(g.z_m,g.B1,"o-",label=group,color=color)
    ax[0,0].set(xlabel="Position [m]",ylabel="First harmonic B₁",ylim=(-.03,1.03))
    if len(first):
        ax[0,0].legend(fontsize=8,ncol=2)
    for axis, frame, (name,edges), title in (
            (ax[0,1],by_phase,phase,"Phase [deg]"), (ax[1,0],by_energy,energy,"Energy [keV]")):
        axis.stairs(frame.transmission_pct,edges,color=COLORS[0],label="Transmitted")
        axis.stairs(frame.capture_pct,edges,color=COLORS[1],label="Captured")
        axis.set(xlabel=title,ylabel="Fraction of first-plane sample [%]",ylim=(0,105))
        axis.legend(fontsize=8)
    image = ax[1,1].pcolormesh(phase[1],energy[1],joint.capture_pct.to_numpy().reshape(nphase,bins).T,
                                cmap="viridis",vmin=0,vmax=100)
    ax[1,1].set(xlabel="Phase [deg]",ylabel="Energy [keV]",facecolor="#eeeeee")
    fig.colorbar(image,ax=ax[1,1],label="Captured [%] · gray = empty")
    exit_seen = bool((first.z == planes[-1]).any())
    title = f"Measured acceptance at {planes[0]:g} m · classified at {planes[-1]:g} m"
    if not exit_seen:
        title = "No forward exit crossings recorded · check tracking duration"
    fig.suptitle(title)
    fig.savefig(figures/"acceptance.png",dpi=160)
    plt.close(fig)
    return {"exit_observed":exit_seen, "first_plane_m":planes[0], "classification_plane_m":planes[-1],
            "unobserved_at_first_plane":cfg["particles"]-len(entrance),
            "energy_span_kev":float(energy_span),
            "first_plane_groups":{k:int((entrance.group == k).sum()) for k in GROUPS[1:]}}
