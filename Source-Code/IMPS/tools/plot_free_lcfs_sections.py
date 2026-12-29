"""Postprocess three archived symmetric free-boundary VMEC surfaces. No solver calls."""
import argparse
import csv
from pathlib import Path
import hashlib
import json
import numpy as np
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read_states(root):
    with (root/"convergence.csv").open() as f:
        rows=list(csv.DictReader(f))
    result=json.loads((root/"result.json").read_text())
    assert len(rows)==3 and result["updates"]==2 and result["status"]=="converged" and not result["fixed_boundary"]
    out=[]
    for i,row in enumerate(rows):
        with Dataset(root/f"iter_{i:03d}/state.nc") as st:
            path=Path(st.geometry_file)
            sha=st.geometry_sha256
        parent=root/("equilibrium_initial" if i==0 else f"iter_{i-1:03d}/equilibrium_update")
        assert path.parent.resolve()==parent.resolve()
        assert digest(path)==sha==row["geometry_sha256"]
        with Dataset(path) as w:
            assert int(w["ier_flag"][...])==0 and int(w["lfreeb__logical__"][...])==1
            assert int(w["lasym__logical__"][...])==0 and int(w["nfp"][...])==5
            assert len(w["phi"])==25 and np.isclose(w["phi"][-1],-2.205)
            m,n,wR,wZ=(np.array(w[v][:],float) for v in ("xm","xn","rmnc","zmns"))
            assert np.allclose(n%5,0) and wR[-1].shape==m.shape==n.shape==wZ[-1].shape
            out.append((m,n,wR[-1],wZ[-1],sha))
    assert Path(result["equilibrium"]).resolve()==path.resolve()
    return out

def surface(state,theta,phi):
    m,n,cr,cz,_=state
    phase=theta[:,None]*m-np.deg2rad(phi)*n
    return np.stack((np.cos(phase)@cr,np.sin(phase)@cz),axis=1)

def plot(root,dest):
    states=read_states(root); phi=[0,12,24,36]
    theta=np.linspace(0,2*np.pi,1441); degrees=np.rad2deg(theta)
    C=["#253a50","#068083","#be5824"]
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.7,"axes.labelcolor":"#203c52",
                         "xtick.color":"#43596a","ytick.color":"#43596a","axes.edgecolor":"#afc1ca",
                         "axes.linewidth":.8,"pdf.fonttype":42,"savefig.facecolor":"white"})
    fig=plt.figure(figsize=(14,9.0),facecolor="white")
    fig.text(.072,.958,"W7-X EIM  |  Free-boundary LCFS cross-sections",fontsize=23.7,weight="bold",color=C[0])
    fig.text(.073,.918,"Three archived VMEC equilibria at fixed external coil currents. Physical toroidal angle spans half of one 72° field period.",fontsize=12,color="#4a6375")
    fig.add_artist(Line2D([.073,.973],[.902,.902],transform=fig.transFigure,color="#ccd8df",lw=.9))
    handles=[Line2D([],[],color=C[0],lw=3,label="Initial equilibrium"),
             Line2D([],[],color=C[1],lw=2.4,ls="--",label="Pressure update 1"),
             Line2D([],[],color=C[2],lw=1.2,ls=(0,(1,3.1)),marker="o",mfc="white",ms=4.,label="Pressure update 2")]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.07,.896),borderaxespad=0,
               ncol=3,frameon=False,handlelength=3.4,columnspacing=3.)
    sec=fig.add_gridspec(1,4,left=.075,right=.973,top=.815,bottom=.477,wspace=.16)
    sub1=fig.add_gridspec(1,4,left=.075,right=.973,top=.367,bottom=.269,wspace=.16)
    sub2=fig.add_gridspec(1,4,left=.075,right=.973,top=.194,bottom=.091,wspace=.16)
    fig.text(.075,.404,"First update: displacement from initial LCFS [mm]",fontsize=13.2,color=C[1],weight="bold")
    fig.text(.075,.227,"Second update: displacement from update 1 [µm]",fontsize=13.2,color=C[2],weight="bold")
    rows=[]
    for k,ang in enumerate(phi):
        ax=fig.add_subplot(sec[0,k]); S=[surface(st,theta,ang) for st in states]
        for st,xy in zip(states,S):
            np.testing.assert_allclose(xy[0],xy[-1],atol=1e-11)
            np.testing.assert_allclose(surface(st,theta,ang+72),xy,atol=1e-11)
        ax.set_aspect("equal",adjustable="box");ax.set_xlim(4.45,6.40);ax.set_ylim(-1.04,1.04)
        ax.set_xticks([4.5,5.,5.5,6.]);ax.set_yticks([-1,-.5,0,.5,1])
        ax.set_title(r"$\phi$ = "+str(ang)+"°",fontsize=15,color=C[0],weight="bold",pad=6)
        ax.grid(color="#e1e8ec",lw=.55);ax.set_axisbelow(True)
        if k==0: ax.set_ylabel("Z [m]")
        else: ax.tick_params(labelleft=False)
        ax.set_xlabel("R [m]",labelpad=2)
        for l,xy in enumerate(S):
            kw=({"lw":2.9},{"lw":1.9,"ls":"--"},{"lw":1.05,"ls":(0,(1,3.1)),"marker":"o",
                "ms":3.5,"mfc":"white","mew":1.05,"markevery":(37,130)})[l]
            ax.plot(xy[:,0],xy[:,1],color=C[l],**kw)
        maxima=[]
        for l,gs,ymax,unit in [(1,sub1,12.,1e3),(2,sub2,.9,1e6)]:
            y=np.linalg.norm(S[l]-S[l-1],axis=1)*unit
            maxima.append(float(y.max()))
            a=fig.add_subplot(gs[0,k]);a.plot(degrees,y,color=C[l],lw=1.8)
            a.set_xlim(0,360);a.set_ylim(0,ymax)
            a.set_xticks([0,90,180,270,360]);a.set_yticks([0,5,10] if l==1 else [0,.4,.8])
            a.grid(axis="y",lw=.5,color="#dde5eb")
            for name in ("top","right"):a.spines[name].set_visible(False)
            a.tick_params(length=3,labelsize=8.8,pad=2)
            if k>0:a.tick_params(labelleft=False)
            if l==1:a.tick_params(labelbottom=False)
            if l==2:a.set_xlabel(r"VMEC poloidal angle $\theta$ [°]",fontsize=9.6,labelpad=2)
            a.set_title("max  "+(f"{y.max():.2f} mm" if l==1 else f"{y.max():.3f} µm"),loc="right",fontsize=9.1,color=C[l],pad=1.9)
        rows.append(dict(toroidal_angle_deg=ang,max_step_1_mm=maxima[0],max_step_2_um=maxima[1]))
    fig.text(.075,.022,"Upper panels: actual R–Z contours at equal aspect ratio.  Lower panels: |Δ(R,Z)| at equal VMEC angles, including tangential relabeling; these are not normal fluid displacements.",fontsize=9.0,color="#536c7a")
    dest.mkdir(exist_ok=True,parents=True)
    fig.savefig(dest/"imps_w7x_eim_free_lcfs_sections.png",dpi=205)
    fig.savefig(dest/"imps_w7x_eim_free_lcfs_sections.pdf")
    plt.close(fig)
    (dest/"lcfs_sections_metrics.json").write_text(json.dumps({"wout_sha256":[st[-1] for st in states],"sections":rows},indent=2)+"\n")
    print(json.dumps(rows))
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("run",type=Path);ap.add_argument("out",type=Path)
    opts=ap.parse_args();plot(opts.run.resolve(),opts.out.resolve())
