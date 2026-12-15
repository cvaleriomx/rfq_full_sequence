"""Check longitudinal M55 by integrating the time/energy variational equations."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline


def reference(table, energy, mass, voltage, frequency, phase):
    """Integrate in cm and MeV for protons with zero on-axis potential at both ends."""
    z, _, a, k = table.T
    if max(abs(a[0]), abs(a[-1])) > 1e-9:
        raise ValueError("M55 check requires A10=0 at both boundaries")
    spline = CubicSpline(z, np.column_stack([a,k]), bc_type="clamped")
    w = 2*np.pi*frequency/2.997925e10

    def bg(e):
        return np.sqrt(e*(e+2*mass))/mass

    def beta(e):
        return bg(e)/(1+e/mass)

    def rhs(s, y):
        ct, e, psi, dct, de = y
        a10, wave = spline(s)
        theta = w*ct+np.deg2rad(phase)
        gain = .5*voltage*a10*wave*np.sin(psi)
        return (1/beta(e), gain*np.sin(theta), wave,
                -de/(mass*bg(e)**3), gain*np.cos(theta)*w*dct)

    initial = (0., energy, 0., -1/beta(energy), 0.)
    sol = solve_ivp(rhs, (z[0],z[-1]), initial, method="DOP853", rtol=1e-10,
                    atol=1e-12, max_step=.04)
    if not sol.success:
        raise RuntimeError(sol.message)
    _, e, _, dct, _ = sol.y[:, -1]
    return float(e), float(-beta(e)*dct)


def check(folder):
    cfg = yaml.safe_load((folder/"design.yaml").read_text())
    rf = cfg["rf"]
    p = max((folder/"verification").glob("points_*"),key=lambda f:int(f.name.split("_")[-1]))
    values = (p/"data.dat").read_text().splitlines()[0].split()
    if float(values[4]) != 1 or float(values[5]) != 0:
        raise ValueError("Use a singly charged positive reference at zero current")
    energy, ref = reference(np.loadtxt(p/"fort.75"), float(values[0]), float(values[3]),
                            rf["vane_voltage_kv"]*.001, rf["frequency_hz"], rf["tracking_phase_deg"])
    row = pd.read_csv(p/"fort.envelope",sep=r"\s+",skiprows=[1]).iloc[-1]
    return dict(design=str(folder), reference_energy_mev=energy, transoptr_energy_mev=row.E,
                reference_m55=ref, transoptr_m55=row.m55, absolute_error=abs(row.m55-ref))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("design", type=Path, nargs="+")
    print(json.dumps([check(folder) for folder in parser.parse_args().design], indent=2))
