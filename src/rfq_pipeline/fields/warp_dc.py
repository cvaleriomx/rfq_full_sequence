"""Static electrode solve and normalized external field."""
from pathlib import Path
import json
import h5py
import numpy as np
import pandas as pd

from . import DEFAULT_DFILL
from ..boundaries import apply_boundaries, boundaries
from ..geometry.warp_vanes import build_geometry, load_conductors, load_warp, read_profiles


def prepare_warp(config,dry_run=False, *, geometry_dir=None):
    s=config.section('warp_vanes'); data=read_profiles(config.resolve(s['profiles']))
    nx,ny,nz=[int(s[k]) for k in ('nx','ny','nz')]
    radius=float(s['domain_radius_m']); zmin=float(s.get('z_min_m',data[0,0]-.01));zmax=float(s.get('z_max_m',data[-1,0]+.02))
    bc = boundaries(s)
    extended = s.get("extend_to_boundary", False)
    if extended and (bc["transverse"] != "neumann" or radius != s["body_radius_m"]):
        raise ValueError("Extended vanes require transverse Neumann and body radius equal to domain radius")
    if min(nx,ny,nz)<4 or nx%2 or ny%2 or zmin>=data[0,0] or zmax<=data[-1,0] or (not extended and radius<=float(s['body_radius_m'])):
        raise ValueError('Use even nx/ny, >=4 intervals, and a domain enclosing the complete metal')
    method = s.get("geometry_method", "triangles")
    if method not in ("native", "triangles"):
        raise ValueError("geometry_method must be native or triangles")
    if method == "native" and int(s.get("arc_points",12)) % 2:
        raise ValueError("Use even arc_points to preserve the native tip position")
    plan={'geometry_method':method,'shape':[nx+1,ny+1,nz+1],'bounds_m':[[-radius,radius],[-radius,radius],[zmin,zmax]],
          'spacing_m':[2*radius/nx,2*radius/ny,(zmax-zmin)/nz],
          'metal_z_m':[float(data[0,0]),float(data[-1,0])],
          'field_storage_mib':4*8*(nx+1)*(ny+1)*(nz+1)/1024**2,
          'purpose':'DC geometry/field preparation; mesh convergence and beam acceptance still required'}
    dfill = s.get("dfill", DEFAULT_DFILL)
    if isinstance(dfill, bool) or not isinstance(dfill, (int, float)) or not np.isfinite(dfill) or dfill < 0:
        raise ValueError("dfill must be a finite, nonnegative number of grid steps")
    plan["dfill"] = dfill
    plan["boundaries"] = bc
    plan["extend_to_boundary"] = extended
    if dry_run:return plan
    config.output_dir.mkdir(parents=True,exist_ok=True)
    # Never leave an old field paired with newly generated conductors after a failure.
    (config.output_dir/'fieldmap.h5').unlink(missing_ok=True)
    if geometry_dir is None:
        build_geometry(config)
        geometry_dir = config.output_dir
    manifest_path = Path(geometry_dir) / 'vanes_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("geometry_method","triangles") != method:
        raise ValueError("Geometry method differs from prepared vanes")
    if manifest.get("extend_to_boundary", False) != extended or manifest["body_radius_m"] != s["body_radius_m"]:
        raise ValueError("Vane extension differs from prepared geometry")
    wp=load_warp(bool(s.get('serial',True)))
    wp.top.lprntpara=False;wp.top.lpsplots=False
    wp.w3d.nx,wp.w3d.ny,wp.w3d.nz=nx,ny,nz
    wp.w3d.xmmin=wp.w3d.ymmin=-radius;wp.w3d.xmmax=wp.w3d.ymmax=radius
    wp.w3d.zmmin=zmin;wp.w3d.zmmax=zmax
    apply_boundaries(wp, bc)
    solver=wp.MultiGrid3D(mgtol=float(s.get('solver_tolerance_v',.01)),mgmaxiters=int(s.get('solver_max_iters',500)))
    wp.registersolver(solver)
    conductors=load_conductors(wp,manifest_path,padding=max(plan["spacing_m"][:2]) if extended else 0.)
    for conductor in conductors:
        solver.installconductor(conductor, dfill=dfill)
    wp.package('w3d');wp.generate();wp.fieldsolve()
    residual=float(solver.mgerror)
    report={**plan,'solver_residual_v':residual,'solver_converged':bool(np.isfinite(residual) and residual<=float(s.get('solver_tolerance_v',.01))),
            'manifest':str(manifest_path),'boundary_condition':', '.join(f'{k}={v}' for k,v in bc.items()),
            'beam_dynamics_validated':False}
    (config.output_dir/'warp_preparation.json').write_text(json.dumps(report,indent=2)+'\n')
    if not report['solver_converged']:raise RuntimeError('Warp DC solver did not converge; inspect warp_preparation.json')
    phi=np.asarray(wp.getphi()).copy()
    if phi.shape!=(nx+1,ny+1,nz+1):raise ValueError(f'Unexpected Warp potential shape {phi.shape}')
    voltage=float(s['intervane_voltage_v']);axes=[np.linspace(-radius,radius,nx+1),np.linspace(-radius,radius,ny+1),np.linspace(zmin,zmax,nz+1)]
    fields=[-d for d in np.gradient(phi/voltage,*axes,edge_order=2)]
    # One-sided finite differences do not preserve Warp's exact normal condition.
    if bc["transverse"] == "neumann":
        fields[0][[0, -1], :, :] = 0.
        fields[1][:, [0, -1], :] = 0.
    if bc["longitudinal_min"] == "neumann":
        fields[2][:, :, 0] = 0.
    if bc["longitudinal_max"] == "neumann":
        fields[2][:, :, -1] = 0.
    if not np.isfinite(phi).all():raise ValueError('Non-finite Warp potential')
    with h5py.File(config.output_dir/'fieldmap.incomplete.h5','w') as h:
        h.attrs.update(geometry_method=method,profile_sha256=manifest['source_sha256'],source='Warp MultiGrid3D conductor DC solution',axis_order='xyz',normalization='per V_intervane',geometry_manifest=str(manifest_path) if manifest_path.parent != config.output_dir else 'vanes_manifest.json')
        h.attrs["dfill"] = dfill
        h.attrs["boundaries"] = json.dumps(bc)
        h.attrs["extend_to_boundary"] = extended
        for name,axis in zip('xyz',axes):h.create_dataset('axes/'+name+'_m',data=axis)
        for name,field in zip(['phi_per_v','ex_vpm_per_v','ey_vpm_per_v','ez_vpm_per_v'],[phi/voltage,*fields]):
            h.create_dataset('fields/'+name,data=field,compression='gzip',shuffle=True)
    (config.output_dir/'fieldmap.incomplete.h5').replace(config.output_dir/'fieldmap.h5')
    pd.DataFrame({'z_m':axes[2],'ez_vpm_per_v':fields[2][nx//2,ny//2]}).to_csv(config.output_dir/'warp_dc_axis.csv',index=False)
    from ..diagnostics import plot_field_diagnostics
    plot_field_diagnostics(config.output_dir/'fieldmap.h5',config.output_dir/'warp_dc_field.png')
    report['fieldmap']=str(config.output_dir/'fieldmap.h5')
    report['design_comparison']=compare_design_axis(config)
    (config.output_dir/'warp_preparation.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


def compare_design_axis(config):
    """Compare the DC solution with the dense design potential on axis."""
    source=pd.read_csv(config.resolve(config.section('warp_vanes')['profiles']))
    z=source.z_cm.to_numpy()*.01
    reference_phi=.5*source.A10.to_numpy()*np.cos(source.spatial_phase_rad.to_numpy())
    with h5py.File(config.output_dir/'fieldmap.h5') as h:
        axis=h['axes/z_m'][:];shape=h['fields/ez_vpm_per_v'].shape
        ez=h['fields/ez_vpm_per_v'][shape[0]//2,shape[1]//2,:]
    reference=-np.gradient(np.interp(axis,z,reference_phi,left=0.,right=0.),axis,edge_order=2)
    selected=(axis>=z[0])&(axis<=z[-1]); residual=ez[selected]-reference[selected]
    scale=float(np.sqrt(np.mean(reference[selected]**2)))
    report={'reference':'Derivative of dense design on-axis two-term potential',
            'relative_rms_error':float(np.sqrt(np.mean(residual**2))/max(scale,1e-30)),
            'correlation':float(np.corrcoef(ez[selected],reference[selected])[0,1]),
            'physical_equivalence_validated':False,
            'note':'Finite circular pole faces and grounded boundary differ from ideal two-term electrodes; grid and boundary convergence still required.'}
    (config.output_dir/'warp_design_comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(11,4));ax.plot(axis,reference,label='Diseño, potencial de dos términos');ax.plot(axis,ez,'--',label='Warp DC, conductores')
    ax.set_xlabel('z [m]');ax.set_ylabel('Ez / V_intervane [1/m]');ax.legend();fig.tight_layout();fig.savefig(config.output_dir/'warp_design_comparison.png');plt.close(fig)
    return report
