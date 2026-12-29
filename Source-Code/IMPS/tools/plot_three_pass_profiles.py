"""Plot only archived IMPS states. Does not import or invoke either solver."""
import argparse
import json
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FuncFormatter

def read_case(root):
    passes=[]
    for k in range(3):
        directory=root/f"iter_{k:03d}"
        with Dataset(directory/"state.nc") as st, Dataset(directory/"transport/transport.nc") as ds:
            assert st.coupling_iteration==k
            assert int(ds["time/t_diagnostics_valid"][-1])==1 and int(ds["time/t_iter_idx"][-1])==0
            assert str(ds["time/t_geometry_file"][-1])==st.geometry_file
            s=np.array(st["s"][:]); rho=np.array(ds["grid/rho"][:])
            f=np.array(ds["grid/midpoints"][:])
            assert np.allclose(st["rho"][:],rho) and np.allclose(f,(rho[1:]+rho[:-1])/2)
            q=np.array(ds["species/Q_MW_H"][-1]) # total power through face, MW
            a=float(ds["geo/a_minor"][...])
            with Dataset(st.geometry_file) as eq:
                assert np.isclose(a,float(eq["Aminor_p"][...]),rtol=1e-8)
            A=np.array(ds["geo/area"][:])*a*a # dimensional magnetic surface area
            assert (A>0).all()
            Ti=np.array(ds["species/T_H"][-1])
            coll=np.array(ds["species/Sp_coll_H"][-1,:-1])*float(ds["norms/P_ref_MWm3"][...]) # MW/m3
            dV=a**3*float(ds["grid/drho"][...])/np.array(ds["time/t_G_fac"][-1,:-1])
            integral=float(ds["species/Sp_coll_int_MW_H"][-1])
            assert np.isclose(np.dot(coll,dV),integral,rtol=5e-12)
            assert np.isclose(q[-1],integral,rtol=1e-8)
            target=np.array(st["transport_target_pressure"][:]); p_used=np.array(st["equilibrium_input_pressure"][:])
            if k:
                np.testing.assert_allclose(p_used,passes[-1]["target"],atol=1e-8)
                np.testing.assert_allclose(passes[0]["rho"],rho)
            passes.append(dict(s=s,rho=rho,face=f,target=target,used=p_used,T=Ti,flux=1000*q/A,
                               source=1000*coll,Q=q,area=A))
    np.testing.assert_allclose(passes[0]["used"],40000*(1-passes[0]["s"]),atol=1.e-7)
    return passes

def fmt(val,pos=None):
    if abs(val)<1e-12: return "0"
    return f"{val:.3g}"

def plot(root,out):
    a=read_case(root)
    mode = "Fixed-boundary" if json.loads((root/"result.json").read_text())["fixed_boundary"] else "Free-boundary"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.6,"axes.labelcolor":"#23374b",
                         "xtick.color":"#415568","ytick.color":"#415568","axes.edgecolor":"#9cadb9",
                         "axes.unicode_minus":True,"pdf.fonttype":42,"savefig.facecolor":"white"})
    fig=plt.figure(figsize=(12.4,8.65),facecolor="white")
    gs=fig.add_gridspec(2,2,left=.084,right=.973,top=.806,bottom=.103,wspace=.225,hspace=.50)
    fig.text(.084,.960,"W7-X  |  Equilibrium–transport iteration",fontsize=23,weight="bold",color="#163450",va="top")
    fig.text(.085,.908,f"{mode} VMEC  /  T3D–ReLU     •     Hydrogen profiles at the end of each transport pass",
             fontsize=11.2,color="#526b7d")
    fig.add_artist(Line2D([.084,.973],[.887,.887],transform=fig.transFigure,color="#d8e2e8",lw=1.0))
    colors=["#007695","#d87821","#573b88"]
    styles=["-",(0,(6,3)),(0,(1.4,2.7))]
    markers=["o","s","D"]
    widths=[2.5,1.9,1.55]
    leg=[Line2D([],[],color="#343f49",lw=1.85,ls="--",label="Initial VMEC (A only)")]
    for k in range(3):
        leg.append(Line2D([],[],label=f"Pass {k+1}",color=colors[k],ls=styles[k],marker=markers[k],
                          mfc="white",ms=5.0,lw=widths[k],mew=1.2))
    fig.legend(handles=leg,bbox_to_anchor=(.080,.880),loc="upper left",ncol=4,frameon=False,
               handlelength=3.1,columnspacing=2.45,borderaxespad=0,fontsize=10.3)
    titles=["Total plasma pressure","Hydrogen ion temperature","Hydrogen ion heat flux","Electron-to-ion collisional heating"]
    ylabels=[r"$p$   [kPa]",r"$T_i$   [keV]",r"$\langle q_{i,n}\rangle_A$   [kW m$^{-2}$]",r"$S_{e\to i}$   [kW m$^{-3}$]"]
    # Difference insets have separate units to expose small changes.
    specs=[("target",a[0]["s"]**.5,1e-3,1.,"Pa",[.60,.61,.33,.29]),
           ("T",a[0]["rho"],1.,1000.,"eV",[.12,.17,.33,.29]),
           ("flux",a[0]["face"],1.,1000.,r"W m$^{-2}$",[.12,.65,.32,.25]),
           ("source",a[0]["rho"][:-1],1.,1000.,r"W m$^{-3}$",[.15,.18,.33,.29])]
    delta_report={}
    for j,(key,x,mul,delta_mul,delta_unit,in_pos) in enumerate(specs):
        ax=fig.add_subplot(gs[j//2,j%2]);ax.set_axisbelow(True)
        ax.grid(axis="y",lw=.65,color="#e0e7eb")
        for side in ("right","top"): ax.spines[side].set_visible(False)
        ax.tick_params(length=3,pad=4)
        ax.text(0,1.075,chr(65+j),fontsize=10.2,weight="bold",color="white",transform=ax.transAxes,
                bbox=dict(boxstyle="round,pad=.27",fc="#244b63",ec="none"),va="center")
        ax.text(.066,1.075,titles[j],fontsize=14.4,fontweight="bold",color="#17364b",transform=ax.transAxes,va="center")
        ax.set_ylabel(ylabels[j]);ax.set_xlabel(r"Normalized radius, $\rho$")
        ax.set_xlim(0,1 if j==0 else .7)
        ax.set_xticks(np.arange(0,1.01,.2) if j==0 else [0,.1,.2,.3,.4,.5,.6,.7])
        if j==0:
            ax.axvspan(.7,1,color="#e8f0f3",alpha=.65,lw=0)
            ax.axvline(.7,color="#72939b",lw=1,ls=(0,(3,2)))
            ax.text(.71,.045,r"$\rho=0.7$",fontsize=9.5,transform=ax.get_xaxis_transform(),color="#3b626a",
                    bbox=dict(fc="#f3f7f8",ec="none",pad=.8))
            ax.plot(x,a[0]["used"]*mul,color="#343f49",lw=1.95,ls=(0,(5,3)),zorder=2)
        for k,v in enumerate(a):
            y=v[key]*mul
            offset=(3+4*k,15) if j==0 else (k,3)
            ax.plot(x,y,color=colors[k],ls=styles[k],lw=widths[k],marker=markers[k],mfc="white",
                    mec=colors[k],mew=1.25,ms=5.,markevery=offset,zorder=3+k)
        if j==0: ax.set_ylim(0,50)
        elif j==1: ax.set_ylim(.74,1.53)
        else: ax.set_ylim(bottom=0,top=max(np.max(v[key])*mul for v in a)*1.13)
        # Box stays wholly inside main axes; inset displays the actual signed delta.
        ins=ax.inset_axes(in_pos,zorder=10)
        dy=(a[-1][key]-a[0][key])*delta_mul
        ins.set_facecolor("#fcfdff");ins.patch.set_alpha(.98)
        limit=max(abs(dy).max(),1e-12)
        ins.axhline(0,color="#a6b4c2",lw=.65,ls="--")
        ins.plot(x,dy,color=colors[2],lw=1.25)
        ins.set_xlim(0,1 if j==0 else .7)
        ins.set_ylim(min(0.,float(dy.min()))-.10*limit,max(0.,float(dy.max()))+.12*limit)
        ins.set_xticks([0,1] if j==0 else [0,.7]);ins.yaxis.set_major_locator(MaxNLocator(nbins=3))
        ins.yaxis.set_major_formatter(FuncFormatter(fmt))
        ins.tick_params(axis="both",labelsize=7.2,pad=1.2,length=2,width=.5,color="#8494a1")
        for edge in ins.spines.values():edge.set_color("#b7c7d5");edge.set_linewidth(.7)
        ins.set_title("Pass 3 − 1  ["+delta_unit+"]",fontsize=8.4,color=colors[2],pad=3,loc="left",weight="medium",
                      bbox=dict(fc="white",ec="none",pad=.5,alpha=.93))
        delta_report[key]={"max_abs_3_minus_1":float(abs(dy).max()),"max_abs_3_minus_2":float(abs(a[-1][key]-a[1][key]).max()*delta_mul),"unit":delta_unit}
    fig.text(.084,.032,"A: shaded region = pressure extension outside the transport domain.    C: outward power per magnetic-surface area.    D: evolved shells only.",
             fontsize=9.3,color="#536b7b")
    fig.savefig(out/"imps_w7x_three_pass_profiles.png",dpi=210)
    fig.savefig(out/"imps_w7x_three_pass_profiles.pdf")
    plt.close(fig)
    (out/"diagnostics.json").write_text(json.dumps(delta_report,indent=2)+"\n")

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("run",type=Path);ap.add_argument("output",type=Path)
    a=ap.parse_args(); a.output.mkdir(exist_ok=True,parents=True)
    plot(a.run,a.output)
