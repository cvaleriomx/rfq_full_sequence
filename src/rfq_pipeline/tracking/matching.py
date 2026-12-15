"""Minimize the worst transverse Bmag over stable two-cell periods."""
from pathlib import Path

import numpy as np
import pandas as pd


def periodic_targets(maps):
    """Pull periodic unit-emittance ellipses back to the RFQ entrance."""
    det = np.linalg.det(maps)
    if not np.isfinite(det).all() or np.any(det <= 0):
        raise ValueError("Invalid transverse transfer matrices")
    # Remove small determinant errors from interpolation and printed precision.
    maps = maps / np.sqrt(det)[:, None, None]
    back = np.linalg.inv(maps[:-2])
    periods = maps[2:] @ back
    cosine = np.trace(periods, axis1=1, axis2=2)/2
    stable = np.abs(cosine) < 1-1e-8
    if not stable.any():
        raise ValueError("No stable focusing period for transverse matching")
    m = periods[stable]
    sine = np.copysign(np.sqrt(1-cosine[stable]**2), m[:, 0, 1])
    alpha = (m[:, 0, 0]-m[:, 1, 1])/(2*sine)
    beta = m[:, 0, 1]/sine
    sigma = np.array([[beta, -alpha], [-alpha, (1+alpha**2)/beta]]).transpose(2, 0, 1)
    inv = back[stable]
    return inv @ sigma @ inv.transpose(0, 2, 1), stable


def minimax(targets, baseline_beta_cm):
    from scipy.optimize import minimize

    # Bmag = trace(target^-1 @ ellipse)/2, convex in (alpha,beta>0).
    inv = np.linalg.inv(targets)
    def scores(a, b):
        return .5*(inv[:, 0, 0]*b - 2*inv[:, 0, 1]*a + inv[:, 1, 1]*(1+a*a)/b)

    a, b = -targets[0, 0, 1], targets[0, 0, 0]
    result = minimize(lambda p: p[2], [a, b, max(scores(a,b))], method="SLSQP",
                      bounds=[(None,None),(1e-8,None),(1-1e-8,None)],
                      constraints={"type":"ineq","fun":lambda p: p[2]-scores(*p[:2])},
                      options={"ftol":1e-10,"maxiter":500})
    a, b, limit = result.x
    worst = float(max(scores(a,b)))
    baseline = float(max(scores(0,baseline_beta_cm)))
    if not result.success or not np.isfinite(worst) or worst > min(limit, baseline)+1e-6:
        raise ValueError(f"Transverse matching failed: {result.message}")
    return dict(alpha=float(a), beta_m=float(b*.01), worst_bmag=worst, original_bmag=baseline)


def match(design, cfg, speed, rest_ev):
    options = cfg["matching"]
    if options.get("method","minimax") != "minimax" or cfg.get("injection_z_m",0) != 0:
        raise ValueError("Minimax matching requires injection at the RFQ entrance z=0")
    design = Path(design)
    files = list((design/"verification").glob("points_*/fort.envelope"))
    if not files:
        raise ValueError("Matching requires verified TRANSOPTR transfer matrices")
    path = max(files, key=lambda f: int(f.parent.name.split("_")[-1]))
    env = pd.read_csv(path, sep=r"\s+", skiprows=[1]).drop_duplicates("s")
    history = pd.read_csv(design/"history.csv")
    body = history[~history.section.isin(["RM","TC","OM","UM","FF"])]
    z = body.Z_cm.to_numpy()[1:-1]
    if len(z)<3 or z[0]<env.s.min() or z[-1]>env.s.max():
        raise ValueError("Insufficient coverage of the regular RFQ body")
    rms = cfg["beam_radius_m"]/2
    slope = cfg["transverse_velocity_sigma_mps"]/speed
    if min(rms, slope) <= 0:
        raise ValueError("Matching requires positive beam radius and velocity spread")
    bg = np.sqrt((1+cfg["kinetic_energy_ev"]/rest_ev)**2-1)
    emit = np.asarray(options.get("emittance_n_mm_mrad", [rms*slope*bg*1e6]*2), float)
    if emit.shape != (2,) or not np.isfinite(emit).all() or min(emit)<=0:
        raise ValueError("Expected two positive normalized RMS emittances")
    report = {"method":"minimax", "reference":str(path), "periods":len(z)-2}
    for j, axis in enumerate("xy"):
        indices = (2*j+1, 2*j+2)
        maps = np.stack([np.interp(z,env.s,env[f"m{i}{k}"])
                         for i in indices for k in indices],axis=1).reshape(-1,2,2)
        targets, stable = periodic_targets(maps)
        fit = minimax(targets, 100*rms/slope)
        fit.update(emittance_n_mm_mrad=float(emit[j]), emittance_m_rad=float(emit[j]*1e-6/bg),
                   stable_periods=int(stable.sum()), excluded_starts_cm=z[:-2][~stable].tolist())
        report[axis] = fit
    return report


def ellipse_samples(unit_disk, noise, twiss):
    """Scale a unit-variance disk coordinate and independent Gaussian to x,x'."""
    b, e = twiss["beta_m"], twiss["emittance_m_rad"]
    return np.sqrt(e*b)*unit_disk, np.sqrt(e/b)*(noise-twiss["alpha"]*unit_disk)
