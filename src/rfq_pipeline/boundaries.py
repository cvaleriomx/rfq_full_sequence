"""Potential boundary conditions, independent of particle absorption."""
RF_DEFAULTS = dict(transverse="dirichlet", longitudinal_min="dirichlet", longitudinal_max="dirichlet")
SC_DEFAULTS = dict(transverse="dirichlet", longitudinal_min="neumann", longitudinal_max="neumann")


def boundaries(section, *, self_field=False):
    defaults = SC_DEFAULTS if self_field else RF_DEFAULTS
    values = section.get("boundaries", {})
    label = "space_charge" if self_field else "external_field"
    if not isinstance(values, dict) or values.keys() - defaults.keys():
        raise ValueError(f"{label}.boundaries expects keys {', '.join(defaults)}")
    for key, value in values.items():
        if value not in ("dirichlet", "neumann"):
            raise ValueError(f"{label}.boundaries.{key} must be dirichlet or neumann")
    return {**defaults, **values}


def apply_boundaries(wp, settings):
    w = wp.w3d
    w.boundxy = getattr(wp, settings["transverse"])
    w.bound0 = getattr(wp, settings["longitudinal_min"])
    w.boundnz = getattr(wp, settings["longitudinal_max"])
