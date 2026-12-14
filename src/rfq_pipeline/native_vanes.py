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


def native_conductors(wp, manifest_path, *, grounded):
    """Yield bounded groups to limit Warp's grid-intersection work per union."""
    path = Path(manifest_path)
    manifest = json.loads(path.read_text())
    r = manifest["tip_radius_m"]
    body = manifest["body_radius_m"]
    for item in manifest["conductors"]:
        with np.load(path.parent / item["mesh"]) as data:
            axis, sign, z, tips = profile(data["vertices_m"], item)
        voltage = 0.0 if grounded else item["voltage_v"]
        if np.min(tips) <= r or np.max(tips) + 2*r > body:
            raise ValueError("Native tips must clear adjacent poles and fit inside body_radius_m")
        for start in range(0, len(z)-1, 16):
            pieces = []
            for i in range(start, min(start+16, len(z)-1)):
                dz = float(z[i+1]-z[i])
                center = float((tips[i]+tips[i+1])/2 + r)
                common = dict(zcent=float((z[i]+z[i+1])/2),
                              voltage=voltage, condid=item["condid"])
                coord = "xcent" if axis == 0 else "ycent"
                pieces.append(wp.ZCylinder(r, length=dz, **{coord: sign*center}, **common))
                width = body-center
                x, y = (width, 2*r) if axis == 0 else (2*r, width)
                pieces.append(wp.Box(xsize=x, ysize=y, zsize=dz,
                                     **{coord: sign*(body+center)/2}, **common))
            yield union_balanced(pieces)
