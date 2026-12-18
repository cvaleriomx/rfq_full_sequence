"""Closed vane solids and DC field preparation using accelerator Warp."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd


def load_warp(serial=True):
    # Warp exposes this supported option before importing its MPI layer.
    import warpoptions
    warpoptions.ignoreUnknownArgs = True
    warpoptions.quietImport = True
    warpoptions.parser.set_defaults(serial=serial)
    import warp
    return warp


def read_profiles(path):
    frame = pd.read_csv(path)
    required = ['z_cm','x_plus_cm','x_minus_cm','y_plus_cm','y_minus_cm','metal_profile']
    if not set(required).issubset(frame):
        raise ValueError('Use vane_geometry.csv exported by the sectioned designer')
    metal = frame.metal_profile.astype(str).str.lower().map({'true':True,'false':False})
    if metal.isna().any():
        raise ValueError('Invalid metal_profile flags')
    data = frame.loc[metal, required[:-1]].to_numpy(float)*.01
    if len(data)<2 or not np.isfinite(data).all() or np.any(np.diff(data[:,0])<=0):
        raise ValueError('Invalid metal profile coordinates')
    if np.any(data[:,[1,3]]<=0) or np.any(data[:,[2,4]]>=0):
        raise ValueError('Vanes must lie on their specified side of the axis')
    return data


def sweep_mesh(z, tips, radius, body_radius, arc_points=12, axis='x', sign=1):
    """Semicircular pole face with a rectangular back, swept along z.

    End caps close the metal at RM entrance and UM exit; no FF metal is added.
    Returned triangles have Warp's documented clockwise exterior winding.
    """
    if radius<=0 or body_radius<=max(tips)+radius or arc_points<4:
        raise ValueError('Body must extend beyond tip+radius, with >=4 arc samples')
    theta=np.linspace(-np.pi/2,np.pi/2,arc_points+1)
    cross=np.stack([tips[:,None]+radius*(1-np.cos(theta))[None,:],
                    np.broadcast_to(radius*np.sin(theta),(len(z),len(theta)))],axis=-1)
    backs=np.broadcast_to([[body_radius,radius],[body_radius,-radius]],(len(z),2,2))
    xy=np.concatenate([cross,backs],axis=1)
    xy[:,:,0]*=sign
    if axis=='y': xy=xy[:,:,::-1]
    rings=np.concatenate([xy,np.broadcast_to(z[:,None,None],(*xy.shape[:2],1))],axis=-1)
    nr,nv=rings.shape[:2]; vertices=rings.reshape(-1,3)
    faces=[]
    for i in range(nr-1):
        for j in range(nv):
            a=i*nv+j;b=i*nv+(j+1)%nv;c=(i+1)*nv+j;d=(i+1)*nv+(j+1)%nv
            faces.extend([[a,b,d],[a,d,c]])
    # Convex cross sections allow fan caps.
    for j in range(1,nv-1):
        faces.extend([[0,j+1,j],[(nr-1)*nv,(nr-1)*nv+j,(nr-1)*nv+j+1]])
    faces=np.array(faces,dtype=np.int64)
    tri=vertices[faces]
    volume=np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])).sum()/6
    if volume>0: faces=faces[:,[0,2,1]]
    validate_mesh(vertices,faces)
    return vertices,faces


def validate_mesh(vertices,faces):
    tri=vertices[faces]
    area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)
    if not np.isfinite(tri).all() or np.any(area<=1e-18):
        raise ValueError('Degenerate/non-finite vane mesh')
    edges=np.sort(np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]),axis=1)
    _,counts=np.unique(edges,axis=0,return_counts=True)
    if np.any(counts!=2): raise ValueError('Vane is not a closed two-manifold')


def build_geometry(config):
    s=config.section('warp_vanes'); source=config.resolve(s['profiles'])
    data=read_profiles(source)
    radius=float(s['tip_radius_m']); body=float(s['body_radius_m'])
    from .native_vanes import check_clearance
    profiles = {name: (i//2, abs(data[:,i+1])) for i,name in
                enumerate(("x_plus","x_minus","y_plus","y_minus"))}
    gaps = check_clearance(profiles, radius, stepped=s.get("geometry_method") == "native")
    output=config.output_dir;output.mkdir(parents=True,exist_ok=True)
    items=[]
    for name,column,axis,sign in [('x_plus',1,'x',1),('x_minus',2,'x',-1),('y_plus',3,'y',1),('y_minus',4,'y',-1)]:
        v,f=sweep_mesh(data[:,0],abs(data[:,column]),radius,body,int(s.get('arc_points',12)),axis,sign)
        path=output/(name+'.npz');np.savez_compressed(path,vertices_m=v,faces=f)
        items.append({'name':name,'mesh':path.name,'condid':len(items)+1,
                      'voltage_v':float(s['intervane_voltage_v'])/2*(1 if axis=='x' else -1),
                      'vertices':len(v),'triangles':len(f)})
    manifest={'geometry_method':s.get('geometry_method','triangles'),'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
              'units':'m','winding':'clockwise viewed from exterior (Warp Triangles)',
              'tip_radius_m':radius,'body_radius_m':body,'metal_z_m':[float(data[0,0]),float(data[-1,0])],
              'geometry_model':('Stepped ZCylinder and Box unions, midpoint tips, no FF metal'
                                if s.get('geometry_method') == 'native' else
                                'Swept semicircular tip and rectangular body; flat end caps, no FF metal'),
              'transverse_gap_m':gaps,'conductors':items,'physical_validation':'not performed'}
    if s.get("extend_to_boundary"):
        manifest["extend_to_boundary"] = True
    (output/'vanes_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    export_geometry_views(output)
    return manifest


def load_conductors(wp,manifest_path,*,padding=0.):
    path=Path(manifest_path);manifest=json.loads(path.read_text()); objects=[]
    if manifest.get("geometry_method") == "native":
        from .native_vanes import native_conductors
        return list(native_conductors(wp, path, grounded=False, padding=padding))
    for item in manifest['conductors']:
        with np.load(path.parent/item['mesh']) as d:
            vertices = d["vertices_m"]
            if padding:
                # Keep STL and scraper at the wall, avoid coincident faces in Warp.
                axis = 0 if item["name"].startswith("x") else 1
                along = vertices[:, axis]
                back = np.abs(along) == manifest["body_radius_m"]
                along[back] += np.sign(along[back])*padding
            triangles=np.asfortranarray(vertices[d['faces']].transpose(2,1,0))
        objects.append(wp.Triangles(triangles,voltage=item['voltage_v'],condid=item['condid']))
    return objects


def load_scraper_conductors(wp,manifest_path,*,native=False):
    """Fast inside tests for stepped circular or swept polygonal electrodes."""
    path=Path(manifest_path);manifest=json.loads(path.read_text());objects=[]
    from .native_vanes import profile
    radius=manifest['tip_radius_m'];body=manifest['body_radius_m']
    for item in manifest['conductors']:
        with np.load(path.parent/item['mesh']) as d: vertices=d['vertices_m']
        axis,sign,z,tips=profile(vertices,item)
        transverse=np.unique(vertices[:,1-axis])
        theta=np.arcsin(np.clip(transverse/radius,-1,1))
        front=radius*(1-np.cos(theta))
        class SweptScraper(wp.Assembly):
            def __init__(self,axis,sign,z,tips,transverse,front,item):
                self.axis,self.sign,self.znodes,self.tips=axis,sign,z,tips
                self.transverse,self.front=transverse,front
                wp.Assembly.__init__(self,v=0.,condid=item['condid'],generatord=self.signed_distance)
            def signed_distance(self,xcent,ycent,zcent,n,x,y,z,distance):
                along=(x if self.axis==0 else y)*self.sign
                across=y if self.axis==0 else x
                if native:
                    # Same stepped circular faces as the ZCylinder + Box union.
                    i=np.clip(np.searchsorted(self.znodes,z,side="right")-1,0,len(self.tips)-2)
                    face=(self.tips[i]+self.tips[i+1])/2+radius-np.sqrt(np.maximum(0,radius**2-across**2))
                else:
                    face=np.interp(z,self.znodes,self.tips)+np.interp(across,self.transverse,self.front)
                distance[:]=np.maximum.reduce([face-along,along-body,abs(across)-radius,self.znodes[0]-z,z-self.znodes[-1]])
            def getextent(self):
                return wp.ConductorExtent([-body,-body,float(self.znodes[0])],[body,body,float(self.znodes[-1])],[0.,0.,0.])
        objects.append(SweptScraper(axis,sign,z,tips,transverse,front,item))
    return objects


def export_geometry_views(output):
    """STL uses outward normals; NPZ retains the clockwise winding for Warp."""
    import struct
    import matplotlib.pyplot as plt
    output=Path(output);manifest=json.loads((output/'vanes_manifest.json').read_text())
    fig=plt.figure(figsize=(12,5));ax=fig.add_subplot(111,projection='3d')
    for i,item in enumerate(manifest['conductors']):
        with np.load(output/item['mesh']) as d:
            v,f=d['vertices_m'],d['faces']
        tri=v[f[:,[0,2,1]]]
        normals=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);normals/=np.linalg.norm(normals,axis=1)[:,None]
        records=np.zeros(len(tri),dtype=[('normal','<f4',(3,)),('vertices','<f4',(3,3)),('attribute','<u2')])
        records['normal']=normals;records['vertices']=tri
        with (output/(item['name']+'.stl')).open('wb') as stream:
            stream.write(b'RFQ vane, units metres'.ljust(80,b' '));stream.write(struct.pack('<I',len(tri)));stream.write(records.tobytes())
        nz=len(np.unique(v[:,2]));rings=v.reshape(nz,-1,3)
        ax.plot_surface(rings[:,:,2],rings[:,:,0]*1000,rings[:,:,1]*1000,rstride=max(1,nz//120),cstride=1,color=['#dc7443','#c25230','#4285b4','#326790'][i],alpha=.85)
    ax.set_xlabel('z [m]');ax.set_ylabel('x [mm]');ax.set_zlabel('y [mm]');ax.set_box_aspect((4,1,1))
    ax.set_title('Cuatro vanes cerradas — extremos planos; escalas de ejes diferentes')
    fig.tight_layout();fig.savefig(output/'vanes_3d.png');plt.close(fig)
