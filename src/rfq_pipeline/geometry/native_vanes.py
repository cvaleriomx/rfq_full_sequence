"""Stepped Warp electrodes from the same profile rings as the RF map."""
import json
from pathlib import Path

import numpy as np


def union_balanced(parts):
    if not parts:
        raise ValueError("Empty native electrode")
    if len(parts) == 1:
        return parts[0]
    mid = len(parts) // 2
    return union_balanced(parts[:mid]) + union_balanced(parts[mid:])


def profile(vertices, item):
    """Recover physical tip positions from the polygon rings, including old maps."""
    axis = 0 if item["name"].startswith("x") else 1
    sign = 1 if item["name"].endswith("plus") else -1
    z, index = np.unique(vertices[:, 2], return_inverse=True)
    tips = np.full(len(z), np.inf)
    np.minimum.at(tips, index, sign * vertices[:, axis])
    return axis, sign, z, tips


def transverse_gap(x, y, radius, *, stepped):
    """Minimum same-z tip gap for two perpendicular vanes (unsigned apertures)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if (x.shape != y.shape or x.ndim != 1 or len(x) < 2 or
            not np.isfinite(radius) or radius <= 0 or
            not np.isfinite([x, y]).all() or min(x.min(), y.min()) <= 0):
        raise ValueError("Expected positive finite radius and aligned aperture profiles")
    if stepped:
        # Closed segment ends also share a plane with the neighboring segment.
        x, y = (x[:-1]+x[1:])/2, (y[:-1]+y[1:])/2
        gap = np.hypot(x+radius, y+radius).min()
        if len(x) > 1:
            gap = min(gap, np.hypot(x[1:]+radius, y[:-1]+radius).min(),
                      np.hypot(x[:-1]+radius, y[1:]+radius).min())
    else:
        # Project the origin onto each linear segment of the center separation.
        # Circular arcs bound the inscribed polygonal faces conservatively.
        a, b = x[:-1]+radius, y[:-1]+radius
        dx, dy = np.diff(x), np.diff(y)
        norm = dx*dx + dy*dy
        t = np.divide(-(a*dx+b*dy), norm, out=np.zeros_like(a), where=norm>0)
        t = np.clip(t, 0, 1)
        gap = np.hypot(a+t*dx, b+t*dy).min()
    return float(gap - 2*radius)


def check_clearance(profiles, radius, *, stepped):
    gaps = {}
    for nx, (ax, x) in profiles.items():
        for ny, (ay, y) in profiles.items():
            if ax != 0 or ay != 1:
                continue
            gap = transverse_gap(x, y, radius, stepped=stepped)
            if gap <= 16*np.finfo(float).eps*radius:
                raise ValueError(f"{nx} and {ny} touch or overlap (gap {gap*1000:.6g} mm)")
            gaps[f"{nx}/{ny}"] = gap
    return gaps


def native_conductors(wp, manifest_path, *, grounded, padding=0.):
    """Yield bounded groups to limit Warp's grid-intersection work per union."""
    path = Path(manifest_path)
    manifest = json.loads(path.read_text())
    r = manifest["tip_radius_m"]
    body = manifest["body_radius_m"] + padding
    profiles = {}
    nodes = None
    for item in manifest["conductors"]:
        with np.load(path.parent / item["mesh"]) as data:
            axis, sign, z, tips = profile(data["vertices_m"], item)
        if nodes is not None and not np.array_equal(nodes, z):
            raise ValueError("Native vane profiles require identical z nodes")
        nodes = z
        if (not np.isfinite([body, r]).all() or r <= 0 or not np.isfinite(tips).all()
                or tips.min() <= 0 or tips.max()+r >= body):
            raise ValueError("Need positive tips and radius with tip + radius < body_radius_m")
        profiles[item["name"]] = (axis, tips)
    check_clearance(profiles, r, stepped=True)
    for item in manifest["conductors"]:
        axis, tips = profiles[item["name"]]
        sign = 1 if item["name"].endswith("plus") else -1
        voltage = 0.0 if grounded else item["voltage_v"]
        centers = (tips[:-1] + tips[1:]) / 2 + r
        for start in range(0, len(z)-1, 16):
            pieces = []
            for i in range(start, min(start+16, len(z)-1)):
                dz = float(z[i+1]-z[i])
                center = float(centers[i])
                common = dict(zcent=float((z[i]+z[i+1])/2),
                              voltage=voltage, condid=item["condid"])
                coord = "xcent" if axis == 0 else "ycent"
                tip = wp.ZCylinder(r, length=dz, **{coord: sign*center}, **common)
                if center + r > body:
                    # Trim only the unused rear of the cylinder at the flat back.
                    # Oversize other dimensions to avoid coincident CSG surfaces.
                    clip = wp.Box(xsize=2*body, ysize=2*body, zsize=2*dz, **common)
                    tip = tip * clip
                pieces.append(tip)
                width = body-center
                x, y = (width, 2*r) if axis == 0 else (2*r, width)
                pieces.append(wp.Box(xsize=x, ysize=y, zsize=dz,
                                     **{coord: sign*(body+center)/2}, **common))
            yield union_balanced(pieces)
