"""Compare on-axis fields from the MIRFQ1 boundary study. No tracking."""
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from mirfq1_boundaries import OUT, BASE, DESIGN, RADII, read

CASES = [f"{m}{r}" for m in "DN" for r in RADII] + ["S22", "F22"]
KEYS = ("phi_kV", "Ez_MVm", "G_GVm2")


def rms(a):
    return np.sqrt(np.mean(np.square(a),axis=0))


def ideal(z, voltage):
    # Same energy-gain harmonic as in compare_mirfq1_ez.py. Input lengths in cm.
    t, a, b, k = np.loadtxt(DESIGN/"verification/points_64/fort.75").T
    u = np.clip(z*100, t[0], t[-1])
    wave = CubicSpline(t, k, bc_type="clamped")
    integ = wave.antiderivative()
    psi = integ(u)-integ(t[0])
    amp = voltage/2*CubicSpline(t, b, bc_type="clamped")(u)
    g = voltage*CubicSpline(t, a, bc_type="clamped")(u)*1e4
    return np.column_stack([amp*np.cos(psi)/1e3, amp*wave(u)*100*np.sin(psi)/1e6, g/1e9])


def main():
    ref = read(BASE/"warp_preparation.json")
    cfg = read(BASE/"inputs.json")
    z = np.linspace(*ref["bounds_m"][2], cfg["nz"]+1)
    sel = (z>=0) & (z<=ref["metal_z_m"][1]+.01)
    voltage = cfg["intervane_voltage_v"]
    fields = {"KT":ideal(z,voltage)}
    meta = {}
    for name in CASES:
        path = OUT/name/"axis.npz"
        if not path.exists():
            print("pending",name)
            continue
        with np.load(path) as a:
            x, px, py = a["x"], a["px"], a["py"]
            h = x[1]
            np.testing.assert_allclose(a["z"],z,rtol=0,atol=1e-14)
            np.testing.assert_allclose(h,ref["spacing_m"][0],rtol=1e-12,atol=0)
            assert a["residual"] <= cfg["solver_tolerance_v"]
            np.testing.assert_array_equal(px[0],py[0])
            if name == "D22":
                with h5py.File(BASE/"fieldmap.h5") as f:
                    p = f["fields/phi_per_v"]
                    for line, old in [(px,p[48:,48,:]),(py,p[48,48:,:])]:
                        np.testing.assert_allclose(line, voltage*old, rtol=0, atol=1e-5)
            # G = (phi_xx - phi_yy)/2 on the axis, using even reflection.
            fields[name] = np.column_stack([px[0]/1e3,-np.gradient(px[0],z)/1e6,
                                            (px[1]-py[1])/h**2/1e9])
            meta[name] = dict(mesh_xy=2*(len(x)-1),residual_V=float(a["residual"]))
    rows = []
    traces = {"z_mm":z[sel]*1000}
    for name, f in fields.items():
        row = dict(case=name,**meta.get(name,{}))
        for i,key in enumerate(KEYS):
            traces[name+"_"+key] = f[sel,i]
            row[key] = rms(f[sel,i])
            for target in ("D22","KT"):
                b = fields[target][sel,i]
                diff = f[sel,i]-b
                row[key+"_vs_"+target+"_pct"] = 100*rms(diff)/rms(b)
                row[key+"_max_abs_vs_"+target] = max(abs(diff))
        rows.append(row)
    table = pd.DataFrame(rows).set_index("case")
    print(table.round(7).to_string())
    if len(fields) != len(CASES)+1:
        return
    table.to_csv(OUT/"comparison.csv")
    pd.DataFrame(traces).to_csv(OUT/"axis.csv",index=False)
    regions = {"all":sel,"entrance":sel & (z<.05),"interior":sel & (z>=.05) & (z<2.35),
               "exit":sel & (z>=2.35)}
    rows = []
    for left,right in [(name,"D22") for name in CASES]+[("F22","S22"),("S22","N22"),
              ("D66","D44"),("N66","N44"),("N66","D66")]:
        for region,mask in regions.items():
            diff = fields[left][mask]-fields[right][mask]
            row = dict(left=left,right=right,region=region)
            for i,key in enumerate(KEYS):
                row[key+"_max_abs"] = np.max(abs(diff[:,i]))
                row[key+"_rms"] = rms(diff[:,i])
                row[key+"_pct_global"] = 100*rms(diff[:,i])/rms(fields[right][sel,i])
            rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/"regions.csv",index=False)
    beam_region(z,sel)
    plot(table,fields,z,sel)
    maps(z)
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout="constrained")
    for ax,i,limits,title in zip(axes,[1,2],[(222,227),(237.5,240.1)],
            ["Ez [MV/m]","Gradiente cuadrupolar [GV/m²]"]):
        for name,color,style in [("KT","#293043","-"),("D22","#0075a5","-"),
                                 ("S22","#57983e","-."),("N66","#d76017","--")]:
            ax.plot(z[sel]*100,fields[name][sel,i],style,color=color,label=name)
        ax.set(xlim=limits,xlabel="z [cm]",ylabel=title)
        keep = sel & (z*100>=limits[0]) & (z*100<=limits[1])
        values = np.concatenate([f[keep,i] for f in fields.values()])
        ax.set_ylim(values.min()-.08*np.ptp(values),values.max()+.19*np.ptp(values))
        ax.legend(ncol=4,fontsize=8,loc="upper center",frameon=False)
        ax.grid(alpha=.2)
    axes[1].axvline(239.0565,color="gray",lw=1,ls=":")
    fig.suptitle("MIRFQ1   ·   Transición final y salida   ·   Línea vertical al final del metal")
    fig.savefig(OUT/"exit_fields.png",dpi=160)


def beam_region(z,sel):
    # Potential saved in float32. Reconstruct a symmetric core before differencing.
    h = read(BASE/"warp_preparation.json")["spacing_m"][0]
    n = int(.002/h)+1
    r = np.arange(-n,n+1)*h
    mask = (r[:,None]**2+r[None,:]**2 <= .002**2)
    rows = []
    for name in CASES:
        q = np.load(OUT/name/"potential_V.npy",mmap_mode="r")[:n+1,:n+1,:].astype(float)
        v = np.pad(q, ((n,0),(n,0),(0,0)),mode="reflect")
        e = -np.stack(np.gradient(v,h,h,z,edge_order=2))[:,mask,:][:,:,sel]
        if name == "D22":
            ref = e
        row = dict(case=name)
        for key,sl in [("total",slice(None)),("transverse",slice(2)),("longitudinal",slice(2,3))]:
            diff = e[sl]-ref[sl]
            row[key+"_pct"] = 100*np.sqrt(np.sum(diff**2)/np.sum(ref[sl]**2))
            row[key+"_max_Vm"] = np.sqrt(np.sum(diff**2,axis=0)).max()
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/"core.csv",index=False)


def plot(table,fields,z,sel):
    fig,axs=plt.subplots(2,2,figsize=(12,7.5),layout="constrained")
    for ax in axs.flat:
        ax.grid(axis="y",alpha=.25)
        ax.spines[["top","right"]].set_visible(False)
    for mode,label,color in [("D","Vanes de 18 mm · tierra","#0075a5"),
                              ("N","Vanes extendidos · Neumann","#d76017")]:
        data = table.loc[[mode+str(r) for r in RADII]]
        axs[0,0].plot(RADII,data.Ez_MVm,"o-",color=color,label=label)
        for key,ls in [("Ez_MVm","-"),("G_GVm2","--")]:
            vals = data[key+"_vs_D22_pct"]
            axs[0,1].plot(RADII,vals,"o"+ls,color=color,label=mode+" · "+key.split("_")[0])
    axs[0,0].axhline(table.loc["KT","Ez_MVm"],color="#293043",ls=":",label="Ideal TRANSOPTR")
    axs[0,0].legend(frameon=False,fontsize=9,loc="center")
    axs[0,0].set(ylabel="RMS de Ez [MV/m]",title="Campo longitudinal sobre el eje")
    axs[0,1].legend(frameon=False,fontsize=9,ncol=2)
    axs[0,1].set(title="Diferencia RMS frente a D22",ylabel="Diferencia relativa [%]")
    for ax in axs[0]:
        ax.set(xticks=RADII,xlabel="Semiancho del dominio [mm]")
    for name,color,ls in [("KT","#293043","-"),("D22","#0075a5","-"),("N66","#d76017","--")]:
        axs[1,0].plot(z*100,fields[name][:,1],ls,color=color,label=name)
    axs[1,0].set(xlim=(95,108),title="Transición",ylabel="Ez [MV/m]",xlabel="z [cm]")
    axs[1,0].legend(ncol=3,fontsize=9,frameon=False,loc="upper center")
    axs[1,0].margins(y=.22)
    for name in ["D66","N22","N66","S22","F22"]:
        axs[1,1].plot(z[sel]*100,(fields[name]-fields["D22"])[sel,1]*1000,label=name)
    axs[1,1].set(title="Cambio local respecto a D22",xlabel="z [cm]",ylabel="ΔEz [kV/m]",xlim=(0,240.1))
    axs[1,1].legend(ncol=3,fontsize=8,frameon=False)
    fig.suptitle("MIRFQ1   ·   Fronteras del dominio a paso de malla constante",fontsize=16)
    fig.savefig(OUT/"boundaries.png",dpi=160)


def maps(z):
    fig, axes = plt.subplots(2, 4, figsize=(12, 6.5), layout="constrained")
    index = int(np.argmin(abs(z-1)))
    for row, mode in enumerate(("D","N")):
        for ax, r in zip(axes[row], RADII):
            name = mode+str(r)
            q = np.load(OUT/name/"potential_V.npy",mmap_mode="r")[:,:,index].copy()
            full = np.pad(q, ((len(q)-1,0), (len(q)-1,0)), mode="reflect")
            x = np.linspace(-r,r,len(full))
            image = ax.pcolormesh(x,x,full.T/1000,cmap="RdBu_r",vmin=-27.6,vmax=27.6,
                                  shading="nearest")
            ax.contour(x,x,full.T/1000,levels=np.arange(-25,26,5),colors="k",
                       linewidths=.36,alpha=.6,linestyles="solid")
            ax.set(aspect="equal",xticks=[-r,0,r],yticks=[-r,0,r],title=name,
                   xlim=(-r,r),ylim=(-r,r))
            if row:
                ax.set_xlabel("x [mm]")
            if r==22:
                ax.set_ylabel(("18 mm · Tierra" if not row else "Extendidos · Neumann")+"\ny [mm]")
    fig.colorbar(image,ax=axes,label="Potencial [kV]",shrink=.86)
    fig.suptitle(f"Potencial transversal a z = {z[index]*1000:.2f} mm   ·   Cada columna muestra el dominio completo")
    fig.savefig(OUT/"potentials.png",dpi=160)


if __name__ == "__main__":
    main()
