"""Frozen zero-current buckets and nonlinear on-axis RFQ acceptance."""
from hashlib import sha256

import h5py
import numpy as np
import pandas as pd
from scipy.integrate import simpson
from scipy.optimize import brentq

from .book_pages_23_32 import rf_wavelength_cm


def separatrix(phi_s, gradient, slip, samples=257):
    """Return absolute RF phase [rad] and positive energy offset [MeV]."""
    if not (-np.pi/2 <= phi_s < 0 and gradient > 0 and slip > 0):
        raise ValueError("Need a stable accelerating phase, positive gradient and slip")
    saddle = -phi_s

    def depth(phi):
        return np.sin(saddle) - np.sin(phi) - (saddle-phi)*np.cos(phi_s)

    lower = saddle - 2*np.pi
    if not np.isclose(phi_s, -np.pi/2, atol=1e-12, rtol=0):
        lower = brentq(depth, lower, phi_s)
    phase = np.linspace(lower, saddle, samples)
    height = np.sqrt(2 * gradient / slip * np.maximum(depth(phase), 0))
    height[[0, -1]] = 0
    peak = np.sqrt(2 * gradient / slip * depth(phi_s))
    return phase, height, peak


def buckets(history, env, field, cfg):
    """Freeze the synchronous program and two-term coefficients at cell exits."""
    beam, rf = cfg["beam"], cfg["rf"]
    mass = beam["mass_mev"]
    wavelength = rf_wavelength_cm(rf["frequency_hz"])
    rows, contours = [], []
    for c in history.itertuples():
        if not c.phase_match:
            continue
        e = np.interp(c.Z_cm, env.s, env.E)
        bg = np.sqrt(e*(e+2*mass))/mass
        beta = bg/(1+e/mass)
        slip = 2*np.pi/(wavelength*mass*bg**3)
        a10 = np.interp(c.Z_cm, field[:, 0], field[:, 2])
        gradient = np.pi*beam["charge_state"]*c.V_kV*1e-3*a10/(4*c.L_cm)
        phi = np.deg2rad(c.Phi_deg)
        row = dict(cell=c.cell, section=c.section, z_cm=c.Z_cm, energy_mev=e,
                   phi_s_deg=c.Phi_deg, a10=a10, gradient_mev_cm=gradient,
                   bucket_width_deg=0., bucket_length_mm=0., half_height_kev=0.,
                   area_kev_deg=0.)
        if gradient > 0 and -np.pi/2 <= phi < 0:
            phase, height, peak = separatrix(phi, gradient, slip)
            width = np.rad2deg(phase[-1]-phase[0])
            row.update(left_deg=np.rad2deg(phase[0]), right_deg=np.rad2deg(phase[-1]),
                       bucket_width_deg=width, bucket_length_mm=10*beta*wavelength*width/360,
                       half_height_kev=1000*peak, area_kev_deg=2e3*simpson(height, x=np.rad2deg(phase)))
            contours.append(pd.DataFrame(dict(cell=c.cell, section=c.section,
                                              phase_deg=np.rad2deg(phase), delta_mev=height)))
        rows.append(row)
    if not contours:
        raise ValueError("No accelerating cells with a longitudinal bucket")
    return pd.DataFrame(rows), pd.concat(contours, ignore_index=True)


def track_axis(field, energy, phase, mass, voltage, frequency, axial=None):
    """Integrate ct and kinetic energy in cm, MeV, radians. No transverse motion."""
    z, _, a10, k = field.T
    dz = np.diff(z)
    if (not np.isfinite(field).all() or np.any(dz <= 0) or mass <= 0
            or np.any(np.asarray(energy) <= 0)):
        raise ValueError("Invalid field table, mass or input energy")
    wave = 2*np.pi/rf_wavelength_cm(frequency)
    psi = np.r_[0., np.cumsum(dz*(k[:-1]+k[1:])/2)]
    gain = voltage*(.5*a10*k*np.sin(psi) if axial is None else axial)
    inputs = np.broadcast_arrays(np.asarray(energy, float), np.asarray(phase, float))
    w, theta = (np.array(value, copy=True) for value in inputs)
    # Symmetric half kicks on either side of each time-of-flight drift.
    for i, step in enumerate(dz):
        w += .5*step*gain[i]*np.sin(theta)
        w[w <= 0] = np.nan
        theta += wave*step*(mass+w)/np.sqrt(w*(2*mass+w))
        w += .5*step*gain[i+1]*np.sin(theta)
        w[w <= 0] = np.nan
    return w


def scan(field, cfg, tolerance, half_range_ev, nphase, nenergy, axial=None):
    beam, rf = cfg["beam"], cfg["rf"]
    e0, target = beam["energy_initial_mev"], beam["energy_target_mev"]
    if not (0 < half_range_ev < e0*1e6 and 0 < tolerance < 1
            and nphase >= 4 and nphase % 2 == 0 and nenergy >= 3 and nenergy % 2 == 1):
        raise ValueError("Use positive sub-nominal energy range, fractional tolerance, "
                         "even phase samples >=4 and odd energy samples >=3")
    phase = np.arange(nphase)*360./nphase - 180
    offsets = np.linspace(-half_range_ev, half_range_ev, nenergy)
    angles, energies = np.meshgrid(phase, e0+offsets*1e-6)
    out = track_axis(field, energies, np.deg2rad(angles+rf["tracking_phase_deg"]),
                     beam["mass_mev"], rf["vane_voltage_kv"]*1e-3*beam["charge_state"],
                     rf["frequency_hz"], axial)
    return pd.DataFrame(dict(delta_phase_deg=angles.ravel(), injection_kev=energies.ravel()*1000,
                             output_mev=out.ravel(), in_window=(abs(out/target-1)<tolerance).ravel()))


def map_axis(path, profile, z_cm):
    """Sample the applied field at x=y=0 using Warp's linear grid interpolation."""
    with h5py.File(path, "r") as h:
        if (h.attrs.get("profile_sha256") != sha256(profile.read_bytes()).hexdigest()
                or h.attrs.get("axis_order") != "xyz"
                or h.attrs.get("normalization") != "per V_intervane"):
            raise ValueError("RF map must match the vane profile, xyz order and voltage convention")
        x, y, z = [h[f"axes/{a}_m"][:] for a in "xyz"]
        if any(np.any(np.diff(a) <= 0) or not a[0] < 0 < a[-1] for a in (x, y)):
            raise ValueError("RF map must straddle the beam axis")
        if np.any(np.diff(z) <= 0) or z[0]*100 > z_cm[0] or z[-1]*100 < z_cm[-1]-1e-8:
            raise ValueError("RF map does not cover the design")
        i, j = np.searchsorted(x, 0), np.searchsorted(y, 0)
        ex = x[i]/(x[i]-x[i-1])
        ey = y[j]/(y[j]-y[j-1])
        block = h["fields/ez_vpm_per_v"][i-1:i+1, j-1:j+1, :]
        values = np.einsum("i,j,ijk->k", [ex, 1-ex], [ey, 1-ey], block)
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite axial field")
        return np.interp(z_cm, z*100, values/100)
