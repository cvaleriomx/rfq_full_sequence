# Field and beam models

[Configuration](CONFIGURATION.md) · [Validation](VALIDATION.md) · [Data formats](DATA_CONTRACTS.md)

## Voltage and phase

The longitudinal coordinate is z. The X pair shares the positive DC bias and
the Y pair shares the negative bias. For the default intervane amplitude
$V_0=55.2$ kV, the static boundary potentials are +27.6 and −27.6 kV.
The saved map represents one volt of X-to-Y difference. WARP applies

$$
\mathbf E_{\rm RF}(\mathbf r,t)=V_0\,\mathbf E_{\rm map}(\mathbf r)
\cos(2\pi f t+\phi_W),\qquad \phi_W=\phi_T-90^\circ .
$$

The sine phase $\phi_T$ and cosine phase $\phi_W$ must use the same time
origin. The map is static. The model scales it with RF time dependence and
does not calculate a full electromagnetic cavity mode.

## Two-term field

The [historical table workflow](STANDALONE.md) derives the two-term
Kapchinsky–Teplyakov coefficients from aperture $a$, modulation $m$ and
cell length $L$. The table reader converts centimeters to meters. With
$k=\pi/L$ and modified Bessel function $I_0$,

$$
A_{10}=\frac{m^2-1}{m^2 I_0(ka)+I_0(kma)},\qquad
A_{01}=\frac{1-A_{10}I_0(ka)}{a^2}.
$$

The normalized potential at $r=\sqrt{x^2+y^2}$ is

$$
\frac{\Phi}{V_0}=\frac12\left[A_{01}(x^2-y^2)+
 A_{10}I_0(kr)\cos\psi(z)\right].
$$

Spatial phase advances by π per regular cell. The analytical map generator
interpolates the coefficient nodes and differentiates the sampled potential.
The sectioned MIRFQ1 design has its own dense phase and exit profiles.
Its on-axis comparison differentiates the interpolated design potential.

## Electrode field and particle interception

Both 3D methods use the same metal profile. The [outer boundary settings](CONFIGURATION.md#optional-potential-boundaries)
are independent for the RF map and the self-field. The main example extends
the vanes to the side walls, uses zero normal derivative on exposed transverse
faces and grounds the longitudinal ends. WARP MultiGrid3D solves Laplace's equation
with the electrode biases, then the code evaluates $-\nabla\Phi/V_0$.
The normalized field is loaded once through `addnewegrd`.

- **Triangles** sweeps polygonal semicircles with rectangular backs and flat
  end caps. `wp.Triangles` receives closed meshes with clockwise exterior winding.
- **Native** takes the mean of successive tip apertures. Each interval
  combines a longitudinal `ZCylinder` and a `Box`. Balanced unions group
  up to 16 intervals. Each interval has constant aperture, so the longitudinal
  boundary is stepped. STL exports show the interpolated reference surface.

The vane width remains twice the transverse tip radius. The center of the
circular tip must lie inside the outer body limit. Warp clips any excess
rear cylinder material at that limit, leaving the front arc unchanged.
The minimum aperture alone does not determine whether adjacent vanes
intersect. For each X/Y pair the transverse clearance is
`hypot(ax + r, ay + r) - 2*r`, with positive local radial apertures.
New manifests store the four minima in `transverse_gap_m`. Native checks
include both sides of shared step faces. Swept meshes use a conservative
circular bound minimized over each linear interval. These checks detect
contact at common z and do not establish an electrical breakdown margin.

The particle scraper tests a matching analytic or polygonal surface.
A native RF map or grounded native vanes selects the stepped scraper.
There is no metal in the downstream FF region.

## Space charge

With self-fields enabled, WARP computes the contribution from the simulated
charge density. With native vanes grounded, the field decomposition is

$$
\nabla^2\Phi_{\rm SC}=-\rho/\epsilon_0,\qquad
\Phi_{\rm SC}|_{\rm metal}=0,\qquad
\mathbf E_{\rm total}=\mathbf E_{\rm RF}-\nabla\Phi_{\rm SC}.
$$

The homogeneous boundary includes the induced response of the conductors.
Applying the RF bias again in this solve would double count the external
field. The default tracking mesh has transverse Dirichlet and longitudinal Neumann
boundaries. Particles encounter absorbing domain boundaries. The lab frame
stays fixed for continuous injection. With `vanes: none`, space charge uses
the transport solver without internal grounded vanes.

With `space_charge.solver: rz`, the self-field comes from WARP's axisymmetric
multigrid solver, as in ring-of-charge codes. Particles, the RF map and the
vane scraper remain 3D. The radial spacing equals the transverse spacing that
`space_charge.mesh` would give on the field domain. The radial grid ends at a
grounded wall at the largest radius inside that domain. Particles beyond that
radius, in the corners of the square domain between the vanes, are lost: their
charge falls outside the radial grid and would corrupt the solve. The 3D transport grid,
which serves only the scraper, keeps `space_charge.scraper_mesh` transversely.
Refining the radial grid therefore does not grow the 3D arrays WARP allocates.
With `vanes: mean_profile`, a grounded surface of revolution follows the mean
distance of the four vane tips from the axis at each z. The x and y vanes are
modulated in antiphase, so the mean removes the cell-to-cell ripple of a single
vane while keeping the entrance flare and the section changes. The solver
captures only the axisymmetric part of the image field. The gaps between the
vanes make the true equivalent radius larger, so a full surface at the mean tip
distance overestimates the image force. A self-field step costs about 10 ms on
a 16 × 4200 mesh, against about 1 s for the 32 × 32 × 4200 3D solve.

## Continuous source and timing

For proton kinetic energy $K$, the source uses
$\gamma=1+K/(m_pc^2)$ and $v_0=c\sqrt{1-\gamma^{-2}}$.
By default particles start in a uniform disk. Independent Gaussian transverse velocities
set $v_z=\sqrt{v_0^2-v_x^2-v_y^2}$. The injection slice spans
$[z_{\rm inj},z_{\rm inj}+v_z\Delta t)$, sampled uniformly on each step.

With [automatic matching](CW_MATCHING.md), the disk is scaled separately
in each plane and the sampled slopes determine the longitudinal velocity
through $v_z=v_0/\sqrt{1+x'^2+y'^2}$. With energy spread, the source
computes each particle's speed from its sampled energy and uses the fastest
allowed injection speed in the step count below.

For a requested minimum $N_{\rm RF}$ and field spacing $\Delta z$, the
actual number of steps per period is

$$
N=\max\left(N_{\rm RF},\left\lceil\frac{v_0}{f\,s\,\Delta z}\right\rceil\right),
\qquad \Delta t=1/(fN),
$$

where $s$ is `step_fraction_of_field_dz`. Check time-step convergence at
the highest beam speed too. Each of the $n$ macroparticles injected per
step represents $w=I\Delta t/(en)$ protons. With the default parameters,
$N=150$, $\Delta t\approx41.15$ ps and $w\approx642131$.
The 90° reference width in TRANSOPTR does not restrict the CW injection phases.

## Inspecting the external vane potential

From the repository root, select a completed tracking run with a saved Warp map.

```bash
source scripts/activate_rfq.sh
python scripts/view_potential.py 20 --z 1000 --span 120
```

The viewer reads the run's field path and multiplies the normalized potential
by its intervane amplitude. It displays the signed static RF amplitude in kV,
without time modulation or the beam self-field. The transverse cut snaps to
the nearest z node. XZ and YZ pass through the axis. Use the slider, arrow
keys or click either longitudinal plot to move the cut. The toolbar shows
the nearest grid potential under the cursor. Toggle the transverse contours
with the checkbox. Both z and span are in mm.

A second window shows the signed on-axis longitudinal field Ez(0, 0, z)
in MV/m over the entire map. It stays independent of the slice controls.
Use `--project outputs/NAME` for a different case. Add `--save potential.png`
to save only the potential figure without opening either window. No solver
is started.
