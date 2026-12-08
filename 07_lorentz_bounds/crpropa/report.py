"""Figures and summary.md for 05_analyse.py."""
import json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kit_config as C
import analysis as AN

COL = {"p": "#1f77b4", "He": "#ff7f0e", "N": "#2ca02c", "Si": "#9467bd", "Fe": "#8c564b"}


def _fmt(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "none in scan"
    if np.isneginf(x):
        return f"< {C.LOG_A_GRID[0]:.1f}"
    return f"{x:+.2f}"


def write(outdir, scan, bounds, li, boot, runs, LI, em):
    aug = AN.auger_spectrum()
    # --- Fig 1: LI spectra (E^3 J), each species normalised at the reference bin
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    lc = 0.5 * (AN.EDGES[1:] + AN.EDGES[:-1])
    m = aug["J"] > 0
    E = 10 ** aug["log10E"][m]
    ax.errorbar(aug["log10E"][m], aug["J"][m] * E ** 3, yerr=[aug["J_err_lo"][m] * E ** 3, aug["J_err_up"][m] * E ** 3],
                fmt="ko", ms=3, label="Auger (PRD 102 062005)")
    ref = aug["J"][np.isclose(aug["log10E"], C.REF_BIN)][0]
    for sp in COL:
        if (sp, "main") not in LI:
            continue
        h = LI[(sp, "main")]
        hb = h.reshape(-1, 10).sum(1)                         # 0.1-dex bins
        cb = AN.EDGES[:-1].reshape(-1, 10)[:, 0] + 0.05
        dE = 10 ** (cb + 0.05) - 10 ** (cb - 0.05)
        J = hb / dE
        i = np.argmin(abs(cb - C.REF_BIN))
        J = J * ref / J[i] if J[i] > 0 else J
        ax.plot(cb, J * (10 ** cb) ** 3, color=COL[sp], label=f"{sp} (LI, main source)")
    ax.set_yscale("log"); ax.set_xlim(18.4, 20.6)
    ax.set_xlabel("log10(E / eV)"); ax.set_ylabel("E^3 J  [eV^2 km^-2 sr^-1 yr^-1]")
    ax.set_title("Lorentz-invariant propagation, normalised at 10^19.65 eV")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig_li_spectra.png"), dpi=200); plt.close(fig)

    # --- Fig 2: TS and photon ratio vs log a (main model, s = 1)
    for v in scan["variant"].unique():
        fig, axs = plt.subplots(1, 2, figsize=(10, 4))
        for sp in COL:
            for fp, ls in ((1.0, "-"), (0.1, "--")):
                g = scan[(scan.variant == v) & (scan.species == sp) & (scan.model == "main") & (scan.fp == fp)
                         & np.isclose(scan.escale, 1.0)].sort_values("log_a")
                if g.empty:
                    continue
                axs[0].plot(g.log_a, np.maximum(g.TS, 1e-3), ls, color=COL[sp], label=f"{sp}, fp={fp:g}")
                axs[1].plot(g.log_a, np.maximum(g.Rgam, 1e-6), ls, color=COL[sp], label=f"{sp}, fp={fp:g}")
        axs[0].axhline(C.TS_THRESHOLD, color="gray", lw=0.8); axs[1].axhline(1.0, color="gray", lw=0.8)
        axs[0].set_yscale("log"); axs[1].set_yscale("log")
        axs[0].set_xlabel("log10(a / l_P)"); axs[1].set_xlabel("log10(a / l_P)")
        axs[0].set_ylabel("spectrum TS (bins >= 10^19.75 eV)"); axs[1].set_ylabel("photon flux / Auger SD limit (max of 10, 20, 40 EeV)")
        axs[0].set_title(f"variant '{v}', main source model"); axs[1].set_title("photons (attenuation only)")
        axs[1].legend(fontsize=6, frameon=False, ncol=2)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, f"fig_scan_{v}.png"), dpi=200); plt.close(fig)

    # --- summary tables
    lines = ["# CRPropa LIV scan: summary", "",
             "Quoted bound = **persistent** bound: the lowest grid value of log10(a/l_P) above which every grid point "
             f"is excluded (grid {C.LOG_A_GRID[0]:.1f} .. {C.LOG_A_GRID[-1]:.1f}, step 0.1); smaller a is allowed. "
             "'main' = gamma 2.4, E_cut Z x 10^21.5 eV, m = 0, nominal energy scale. 'weakest' = the largest (least "
             "constraining) value over the six source models and the +-14 % energy scale; 'none' = some variant "
             "leaves an allowed region at the top of the grid. Criteria: spec (TS >= 3.84), gam (photon flux above an "
             "Auger SD limit, attenuation only), gam_regen (regeneration upper bracket), frac (photon-fraction limits), "
             "combined = spec OR gam OR no model flux left in the 10^19.65 eV reference bin.", ""]
    def pfmt(x):
        if x is None or (isinstance(x, float) and np.isnan(x)):
            return "none"
        return f"<= {C.LOG_A_GRID[0]:.1f}" if x <= C.LOG_A_GRID[0] + 1e-9 else f"{x:+.1f}"
    for v in bounds["variant"].unique():
        lines += [f"## Channel variant `{v}`: {json.dumps(C.CHANNEL_VARIANTS.get(v, {}))}", "",
                  "| species | fp | criterion | main | weakest | strongest | first crossing (main) |",
                  "|---|---|---|---|---|---|---|"]
        for sp in COL:
            for fp in C.FP_VALUES:
                for cr in ("combined", "spec", "gam", "gam_regen", "frac"):
                    g = bounds[(bounds.variant == v) & (bounds.species == sp) & (bounds.fp == fp) & (bounds.criterion == cr)]
                    if g.empty:
                        continue
                    main = g[(g.model == "main") & np.isclose(g.escale, 1.0)]
                    xm = main.persistent.values[0] if len(main) else np.nan
                    fc = main.log_a_bound.values[0] if len(main) else np.nan
                    vals = g.persistent.values
                    weakest = np.nan if np.isnan(vals).any() else vals.max()
                    strongest = np.nanmin(vals) if np.isfinite(vals).any() else np.nan
                    lines.append(f"| {sp} | {fp:g} | {cr} | {pfmt(xm)} | {pfmt(weakest)} | {pfmt(strongest)} | "
                                 f"{'' if cr == 'combined' else _fmt(fc)} |")
        lines.append("")
    if boot is not None and len(boot):
        lines += ["## Bootstrap (MC statistics; main model, s = 1)", "", "| variant | species | fp | spec: mean +- sd | gam: mean +- sd |", "|---|---|---|---|---|"]
        for (v, sp, fp), g in boot.groupby(["variant", "species", "fp"]):
            def ms(x):
                x = x[np.isfinite(x)]
                return f"{x.mean():+.2f} +- {x.std(ddof=1):.2f} (n={x.size})" if x.size > 1 else "n/a"
            lines.append(f"| {v} | {sp} | {fp:g} | {ms(g.spec.values)} | {ms(g.gam.values)} |")
        lines.append("")
    lines += ["## Lorentz-invariant reference (main model)", "",
              "| species | fp | F_gamma(>10 EeV) / limit | (>20) | (>40) | n_eff ref bin | n_eff > 10^19.7 | n_eff > 10^20 |",
              "|---|---|---|---|---|---|---|---|"]
    for _, r in li[li.model == "main"].iterrows():
        lines.append(f"| {r.species} | {r.fp:g} | {r['R2_10EeV']:.3g} | {r['R2_20EeV']:.3g} | {r['R2_40EeV']:.3g} | "
                     f"{r['neff_ref']:.0f} | {r['neff_gt19.7']:.0f} | {r['neff_gt20.0']:.0f} |")
    lines += ["", "## Runs", "", "| species | range | N | chunks | hadron arrivals | photon records |", "|---|---|---|---|---|---|"]
    for (sp, rg), r in sorted(runs.items()):
        lines.append(f"| {sp} | {rg} | {r['meta']['N']} | {r['meta']['chunks']} | {len(r['h']['E'])} | {len(r['g']['E'])} |")
    open(os.path.join(outdir, "summary.md"), "w").write("\n".join(lines) + "\n")
