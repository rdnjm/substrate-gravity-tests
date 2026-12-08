"""Figure uhecr_lattice_crpropa_followup.png: pair-production threshold prescriptions and source-cutoff scan.

    python make_followup_figure.py [--results results] [--fu results_followup] [--out ../../figures/uhecr_lattice_crpropa_followup.png]
Inputs: results/bounds.csv (symmetric split, 5 Dec 2026 main run) and, in results_followup/, bounds_pair_asym.csv,
bounds_pair_li.csv, bounds_cut_sym.csv, bounds_cut_asym.csv, scan_cut_sym.csv.gz, scan_cut_asym.csv.gz (run_followup.sh).
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import make_crpropa_figure as mcf          # standalone rcParams, ORDER, summary()
import matplotlib.pyplot as plt


def panel_letter(ax, l):
    ax.text(-0.14, 1.04, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def prep(bf, sf):
    """Combined bounds of the cutoff scan, with the Lorentz-invariant photon ratio (log_a = -6.5 row: no
    emission is open there) and the flag 'excluded without LIV' (LI photons above the Auger limit)."""
    B = pd.read_csv(bf); B = B[B.criterion == "combined"].copy()
    B["fam"] = B.model.str.split("_").str[0]; B["lecut"] = B.model.str.split("_").str[1].astype(float)
    S = pd.read_csv(sf)
    lo = S[np.isclose(S.log_a, -6.5)][["species", "model", "fp", "Rgam"]].rename(columns={"Rgam": "Rgam_LI"})
    B = B.merge(lo, on=["species", "model", "fp"], how="left"); B["li_excluded"] = B.Rgam_LI > 1
    return B

def make_fu_fig(BB, CA2, CS=None, out="crpropa_followup.png"):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    fig=plt.figure(figsize=(7.2,3.8))
    axA=fig.add_axes([0.085,0.125,0.27,0.775]); axB=fig.add_axes([0.45,0.125,0.25,0.775]); axC=fig.add_axes([0.74,0.125,0.25,0.775],sharey=axB)
    ORD=mcf.ORDER; ypos=np.arange(len(ORD))[::-1]
    PM=[("sym","#9a9a9a",0.22,"o","white","symmetric split (v8)"),("asym","#1f5fa8",0.0,"o","#1f5fa8","exact threshold"),("li","#000000",-0.22,"s","white","no LIV in γγ → e⁺e⁻")]
    for (sp,fp),y in zip(ORD,ypos):
        for pm,col,dy,mk,mf,_ in PM:
            m_,lo_,hi_=mcf.summary(BB[pm],"all",sp,fp,"combined")
            hi2=3.2 if not np.isfinite(hi_) else hi_
            axA.plot([lo_,hi2],[y+dy]*2,"-",color=col,lw=1.3 if pm=="asym" else 0.9)
            if np.isfinite(m_): axA.plot(m_,y+dy,mk,color=col,mfc=mf,mec=col,ms=3.6,zorder=3)
    axA.set_yticks(ypos); axA.set_yticklabels([f"{sp} ({'100' if fp==1 else '10'} %)" for sp,fp in ORD])
    axA.set_xlim(-5,3.2); axA.set_ylim(-0.7,len(ORD)-0.3); axA.axvline(0,color="0.85",lw=0.6,zorder=0)
    axA.set_xlabel("bound on log10(a / l_P)"); axA.set_title("Pair-production threshold", loc="left")
    axA.legend(handles=[Line2D([],[],color=c_,marker=mk,mfc=mf,lw=1,ms=3.6,label=l) for _,c_,_,mk,mf,l in PM],loc="upper right",frameon=False,fontsize=5.5)
    FAM=[("ce2.4","#1f5fa8","γ = 2.4, exp. cutoff"),("ch2.4","#c0661a","γ = 2.4, sharp cutoff"),("ce1.0","#3a8a3a","γ = 1.0, exp. cutoff")]
    floors={"p":-1.22,"Fe":2.27}
    for ax,sp in ((axB,"p"),(axC,"Fe")):
        for fam,col,_ in FAM:
            for fp,ls in ((1.0,"-"),(0.1,"--")):
                g=CA2[(CA2.fam==fam)&(CA2.species==sp)&(CA2.fp==fp)].sort_values("lecut")
                ok=g.viable & ~g.li_excluded
                ax.plot(g.lecut,np.where(ok,g.persistent,np.nan),ls,color=col,lw=1.3 if fp==1 else 0.9)
                if fp==1.0:
                    hi=ok & (g.Rgam_LI>0.3)
                    ax.plot(g.lecut[hi],g.persistent[hi],"o",color=col,mfc="white",ms=3.2,zorder=3)
                    ax.plot(g.lecut[g.li_excluded],np.full(g.li_excluded.sum(),-6.45),"v",color=col,ms=3.5,mfc="white")
        if CS is not None:
            g=CS[(CS.fam=="ce2.4")&(CS.species==sp)&(CS.fp==1.0)].sort_values("lecut")
            ok=g.viable & ~g.li_excluded
            ax.plot(g.lecut,np.where(ok,g.persistent,np.nan),":",color="#7a7a7a",lw=1.1)
        ax.axhline(floors[sp],color="0.5",lw=0.6,ls=(0,(1,2)))
        ax.text(22.05,floors[sp]+0.12,"threshold at the\nobserved energy",fontsize=5.3,color="0.4",ha="right",va="bottom")
        ax.set_xlim(18.4,22.1); ax.set_ylim(-6.7,3.6); ax.set_xlabel("log10(E_cut / Z eV)")
        ax.set_title({"p":"Protons","Fe":"Iron"}[sp]+": source cutoff", loc="left")
    plt.setp(axC.get_yticklabels(),visible=False)
    axB.set_ylabel("bound on log10(a / l_P)  (excluded above)")
    h1=[Line2D([],[],color=c_,lw=1.3,label=l) for _,c_,l in FAM]
    if CS is not None: h1.append(Line2D([],[],color="#7a7a7a",ls=":",lw=1.1,label="γ = 2.4 exp., symmetric split"))
    axB.legend(handles=h1,loc="lower left",frameon=False,fontsize=5.2)
    h2=[Line2D([],[],color="k",lw=1.3,label="100 % of reference bin"),Line2D([],[],color="k",lw=0.9,ls="--",label="10 %"),
        Line2D([],[],color="k",marker="o",mfc="white",lw=0,ms=3.2,label="LI photons ≥ 30 % of limit"),
        Line2D([],[],color="k",marker="v",mfc="white",lw=0,ms=3.5,label="excluded without LIV")]
    axC.legend(handles=h2,loc="lower left",frameon=False,fontsize=5.2)
    for ax,l in ((axA,"a"),(axB,"b"),(axC,"c")): panel_letter(ax,l)
    fig.savefig(out,dpi=300); return fig


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(here, "results"))
    ap.add_argument("--fu", default=os.path.join(here, "results_followup"))
    ap.add_argument("--out", default=os.path.join(here, "..", "..", "figures", "uhecr_lattice_crpropa_followup.png"))
    a = ap.parse_args()
    f = lambda n: os.path.join(a.fu, n)
    BB = {"sym": pd.read_csv(os.path.join(a.results, "bounds.csv")), "asym": pd.read_csv(f("bounds_pair_asym.csv")),
          "li": pd.read_csv(f("bounds_pair_li.csv"))}
    CA2 = prep(f("bounds_cut_asym.csv"), f("scan_cut_asym.csv.gz"))
    CS = prep(f("bounds_cut_sym.csv"), f("scan_cut_sym.csv.gz"))
    make_fu_fig(BB, CA2, CS, a.out)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
