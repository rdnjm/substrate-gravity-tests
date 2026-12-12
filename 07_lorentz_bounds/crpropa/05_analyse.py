"""Step 5 (any machine with numpy/scipy/pandas/matplotlib): bounds from the LI CRPropa runs.

    python 05_analyse.py --runs out --em em_tables.npz --out results [--boot 10]

Criteria, for each channel variant, species, source model, proton/species fraction fp and energy scale s:
  spec : TS = -2 Delta lnL of the Auger bins 10^19.75-10^20.35 (Ncorr, Table VI) for the LIV-induced change
         of the species' spectrum shape, relative to the LI spectrum of the same source model (assumed to fit,
         mu_LI = N_obs), the species carrying a fraction fp of the 10^19.65 bin (as criteria() in
         uhecr_longrange_bounds.py, but deficits are counted as well as excesses). Excluded if TS >= 3.84.
  gam  : integral photon flux above 10/20/40 EeV over the Auger SD 95 % limits (alpha = 2), the species
         normalised to fp x Auger flux in the 10^19.65 bin. Excluded if the ratio exceeds 1 at any energy.
         gam_regen: the same with the e -> e gamma regeneration upper bracket.
  frac : photon fraction over the paper's fraction limits 1.6/1.2/3.2 % (alpha = 2).
Outputs: results/scan.csv, results/li_reference.csv, results/bounds.csv, results/summary.md, figures.
"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import kit_config as C
import analysis as AN


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="out")
    ap.add_argument("--em", default="em_tables.npz")
    ap.add_argument("--out", default="results")
    ap.add_argument("--variants", default=",".join(C.CHANNEL_VARIANTS))
    ap.add_argument("--species", default=",".join(C.SPECIES))
    ap.add_argument("--boot", type=int, default=0, help="bootstrap replicas (main model, s = 1)")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--dump-hist", default=None, help="npz file for main-model histograms (tests)")
    ap.add_argument("--grid", default=None, help="comma list of log_a (default: kit_config.LOG_A_GRID)")
    ap.add_argument("--sources-json", default=None, help="JSON file of extra source models added to kit_config.SOURCES")
    ap.add_argument("--models", default=None, help="comma list of source models to evaluate (default: all)")
    ap.add_argument("--escale", default=None, help="comma list of energy-scale factors (default: kit_config.ESCALE)")
    ap.add_argument("--no-report", action="store_true", help="skip summary.md and figures")
    ap.add_argument("--cool", default="ystar", choices=["ystar", "ystar_dp", "rate", "full", "full3"],
                    help="nucleon cooling: fixed fraction y* (liv_injection, default), photon cascade (vc_cool), or competing "
                         "photon + pion cascade (vc_cool2); cascade modes use the 'all' channel set only")
    ap.add_argument("--kernel", default="nominal", choices=["nominal", "pointlike", "dipole4"])
    ap.add_argument("--pion", default="on", choices=["on", "off"])
    a = ap.parse_args()
    if a.sources_json:
        C.SOURCES.update(json.load(open(a.sources_json)))
    models = list(C.SOURCES) if a.models is None else a.models.split(",")
    escales = C.ESCALE if a.escale is None else tuple(float(x) for x in a.escale.split(","))
    if a.boot and "main" not in models:
        sys.exit("--boot needs the main model")
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    runs = AN.load_runs(a.runs)
    em = AN.EMTables(a.em)
    aug, lim = AN.auger_spectrum(), AN.photon_limits()
    species = [s for s in a.species.split(",") if (s, "near") in runs or (s, "far") in runs]
    if ("p", "near") not in runs:
        sys.exit("proton runs are required (cooled nucleons are propagated with them)")
    g0 = C.LOG_A_GRID if a.grid is None else [float(x) for x in a.grid.split(",")]
    grid = [float(x) for x in g0 if np.any(np.isclose(em.la[1:], x))]
    variants = a.variants.split(",")
    print(f"[analyse] runs {sorted(runs)}  grid {grid[0]}..{grid[-1]} ({len(grid)})  variants {variants}", flush=True)

    # per-run precomputation: arrival-bin and injection-bin indices
    nQ = len(AN.QN_EDGES) - 1

    def per_m(fn):
        """run_factor depends on the model only through its evolution index m: one array per m, shared."""
        cache, out = {}, {}
        for mo, s in C.SOURCES.items():
            if s["m"] not in cache:
                cache[s["m"]] = fn(mo)
            out[mo] = cache[s["m"]]
        return out
    P = {}
    for key, r in runs.items():
        h, g, m = r["h"], r["g"], r["meta"]
        Eo_g = g["E"] / (1 + g["z"])
        lg = np.log10(np.maximum(Eo_g, 1))
        fi, fj = em.locate(lg, g["z"])
        def ib(x):
            i = np.floor((x - AN.LE_LO) / AN.DLE).astype(int)
            return np.where((i >= 0) & (i < AN.NB), i, -1)
        def iq(E0):
            i = np.searchsorted(AN.QN_EDGES, np.log10(E0)) - 1
            return np.where((i >= 0) & (i < nQ), i, -1)
        P[key] = dict(meta=m, lh=np.log10(h["E"]), E0h=h["E0"], E0g=g["E0"], fi=fi, fj=fj,
                      ibh=ib(np.log10(h["E"])), ibg=ib(lg), iqh=iq(h["E0"]), iqg=iq(g["E0"]),
                      fh=per_m(lambda mo: AN.run_factor(h["E0"], h["X0"], m, mo)),
                      fg=per_m(lambda mo: AN.run_factor(g["E0"], g["X0"], m, mo)))
    pkeys = [k for k in P if k[0] == "p"]
    ms = sorted({v["m"] for v in C.SOURCES.values()})
    rng = np.random.default_rng(a.seed)

    def mat(iq, ib, w):
        """(nQ, NB) matrix: sum of weights by injection bin and arrival bin."""
        ok = (iq >= 0) & (ib >= 0)
        return np.bincount(iq[ok] * AN.NB + ib[ok], weights=w[ok], minlength=nQ * AN.NB).reshape(nQ, AN.NB)

    def x_cum(sp, mo, which, surv=None, mult=None):
        """Cumulative-in-E0 arrival matrix of the species' own runs (hadrons or photons x survival)."""
        A, Z = C.SPECIES[sp]
        M = np.zeros((nQ, AN.NB))
        for k in P:
            if k[0] != sp:
                continue
            d = P[k]
            if which == "h":
                w = AN.Q(d["E0h"], A, Z, mo) * d["fh"][mo]
                if mult is not None: w = w * mult[k][0]
                M += mat(d["iqh"], d["ibh"], w)
            else:
                w = AN.Q(d["E0g"], A, Z, mo) * d["fg"][mo] * surv[k]
                if mult is not None: w = w * mult[k][1]
                M += mat(d["iqg"], d["ibg"], w)
        return np.cumsum(M, axis=0)

    def p_mat(m_ev, which, surv=None, mult=None):
        """Proton-run matrix without Q: arrivals per unit nucleon-injection density, by injection bin."""
        mo = next(n for n, v in C.SOURCES.items() if v["m"] == m_ev)
        M = np.zeros((nQ, AN.NB))
        for k in pkeys:
            d = P[k]
            if which == "h":
                w = d["fh"][mo].copy()
                if mult is not None: w = w * mult[k][0]
                M += mat(d["iqh"], d["ibh"], w)
            else:
                w = d["fg"][mo] * surv[k]
                if mult is not None: w = w * mult[k][1]
                M += mat(d["iqg"], d["ibg"], w)
        return M

    def cut_index(A, thr):
        """Number of injection bins lying entirely at E0 <= A thr (the bin containing A thr is handled
        event by event in partial())."""
        if not np.isfinite(thr):
            return nQ
        return int(np.searchsorted(AN.QN_EDGES, np.log10(A * thr), side="right") - 1)

    def partial(sp, mo, which, ic, Ecut, surv=None, mult=None):
        """Arrivals from the species' own events in injection bin ic with E0 <= Ecut (exact cut)."""
        A, Z = C.SPECIES[sp]
        out = np.zeros(AN.NB)
        if ic >= nQ or ic < 0:
            return out
        for k in P:
            if k[0] != sp:
                continue
            d = P[k]
            if which == "h":
                sel = (d["iqh"] == ic) & (d["E0h"] <= Ecut) & (d["ibh"] >= 0)
                w = AN.Q(d["E0h"][sel], A, Z, mo) * d["fh"][mo][sel]
                if mult is not None: w = w * mult[k][0][sel]
                out += np.bincount(d["ibh"][sel], weights=w, minlength=AN.NB)
            else:
                sel = (d["iqg"] == ic) & (d["E0g"] <= Ecut) & (d["ibg"] >= 0)
                w = AN.Q(d["E0g"][sel], A, Z, mo) * d["fg"][mo][sel] * surv[k][sel]
                if mult is not None: w = w * mult[k][1][sel]
                out += np.bincount(d["ibg"][sel], weights=w, minlength=AN.NB)
        return out

    def surv_maps(la):
        return ({k: em.survival(la, d["fi"], d["fj"], False) for k, d in P.items()},
                {k: em.survival(la, d["fi"], d["fj"], True) for k, d in P.items()})

    def take(Cm, ic):
        return Cm[ic - 1] if ic > 0 else np.zeros(AN.NB)

    def neff_hi(sp, mo):
        """Effective MC sample size of the LI arrivals in the reference bin and above 10^19.7 eV."""
        A, Z = C.SPECIES[sp]
        out = {}
        for lab, lo, hi in (("neff_ref", 19.6, 19.7), ("neff_gt19.7", 19.7, 21.5), ("neff_gt20.0", 20.0, 21.5)):
            w = np.concatenate([(AN.Q(P[k]["E0h"], A, Z, mo) * P[k]["fh"][mo])[(P[k]["lh"] >= lo) & (P[k]["lh"] < hi)]
                                for k in P if k[0] == sp])
            out[lab] = AN.neff(w)
        return out

    def scan_all(models, escales, variants_, mult=None, collect=None):
        """Returns LI histograms and appends result rows via collect(...)."""
        CH = {(sp, mo): x_cum(sp, mo, "h", mult=mult) for sp in species for mo in models}
        MH = {m_ev: p_mat(m_ev, "h", mult=mult) for m_ev in ms}
        sa, sr = surv_maps(None)
        LIh, LIg = {}, {}
        for sp in species:
            for mo in models:
                LIh[(sp, mo)] = CH[(sp, mo)][-1]
                LIg[(sp, mo)] = x_cum(sp, mo, "g", sa, mult)[-1]
        if collect is not None:
            collect("LI", None, None, None, LIh, LIg, None)
        for la in grid:
            sa, sr = surv_maps(la)
            CG = {(sp, mo, rg): x_cum(sp, mo, "g", (sr if rg else sa), mult) for sp in species for mo in models
                  for rg in (False, True)}
            MG = {(m_ev, rg): p_mat(m_ev, "g", (sr if rg else sa), mult) for m_ev in ms for rg in (False, True)}
            K = {(m_ev, rg): AN.source_photon_kernel(em, la, m_ev, rg) for m_ev in ms for rg in (False, True)}
            for v in variants_:
                for sp in species:
                    A, Z = C.SPECIES[sp]
                    Emax = P[next(k for k in P if k[0] == sp)]["meta"]["Emax_eV"]
                    for mo in models:
                        m_ev = C.SOURCES[mo]["m"]
                        qN, hp, thr = injection(v, la, A, Z, mo, Emax)
                        ic = cut_index(A, thr)
                        # p-run matrices hold sum f per bin; weight per event = qN(E0) f  -> use density qN
                        Ec = A * thr
                        hh = take(CH[(sp, mo)], ic) + partial(sp, mo, "h", ic, Ec, mult=mult) + qN @ MH[m_ev]
                        hg = (take(CG[(sp, mo, False)], ic) + partial(sp, mo, "g", ic, Ec, sa, mult)
                              + qN @ MG[(m_ev, False)] + hp @ K[(m_ev, False)])
                        hr = (take(CG[(sp, mo, True)], ic) + partial(sp, mo, "g", ic, Ec, sr, mult)
                              + qN @ MG[(m_ev, True)] + hp @ K[(m_ev, True)])
                        collect(v, la, sp, mo, hh, hg, hr)
            print(f"[analyse] log_a={la:+.1f}  {time.time() - t0:.0f} s", flush=True)
        return LIh, LIg

    cts = {v: AN.CoolTable(C.CHANNEL_VARIANTS[v]) for v in variants}
    INJ = None
    if a.cool != "ystar":                             # cascade cooling (10 Dec 2026): same normalisation as liv_injection
        import importlib.util
        _sp = importlib.util.spec_from_file_location("exp17", os.path.join(os.path.dirname(os.path.abspath(__file__)), "17_export_from_matrices.py"))
        E17 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(E17)
        if a.cool == "full3":                       # Sachs elastic + inelastic + pion (vc_cool3), p/n tables mixed by Z/A
            import vc_cool3
            vc_cool3.INEL, vc_cool3.PION = "on", a.pion; E17.VC = vc_cool3
        elif a.cool == "full":
            import vc_cool2
            vc_cool2.KERNEL, vc_cool2.PION = a.kernel, a.pion; E17.VC = vc_cool2
        elif a.kernel != "nominal":
            _g = E17.VC.VR.GD2; E17.VC.VR.GD2 = (lambda t: 1.0) if a.kernel == "pointlike" else (lambda t, _g=_g: _g(t) ** 2)
        INJ = E17.RateInjector("ystar_dp" if a.cool == "ystar_dp" else "rate", full3=(a.cool == "full3"))
        print(f"[analyse] cooling = {a.cool}/{a.kernel}/pion={a.pion}", flush=True)

    def injection(v, la, A, Z, mo, Emax):
        if INJ is None:
            return AN.liv_injection(cts[v], la, A, Z, mo, Emax)
        if v != "all":
            raise ValueError("cascade cooling is defined for the 'all' channel set only")
        hq, hp = INJ.inject(la, A, Z, [mo], Emax)
        return hq[0], hp[0], INJ.thr0 * 10 ** (-0.5 * la)
    rows, rows_li, LI, DUMP = [], [], {}, {}
    LIref = {}

    def collect_main(v, la, sp, mo, hh, hg, hr):
        if v == "LI":
            for (sp_, mo_), h0 in hh.items():
                LI[(sp_, mo_)] = h0
                LIref[(sp_, mo_)] = AN.bin_counts(h0, [C.REF_BIN])[0]
                for fp in C.FP_VALUES:
                    pm = AN.photon_metrics(h0, hg[(sp_, mo_)], fp, 1.0, aug, lim)
                    rows_li.append(dict(species=sp_, model=mo_, fp=fp, **pm, **neff_hi(sp_, mo_)))
            return
        if a.dump_hist and mo == "main":
            DUMP[f"{v}|{sp}|{la:+.1f}|h"] = hh; DUMP[f"{v}|{sp}|{la:+.1f}|g"] = hg
        ref_frac = AN.bin_counts(hh, [C.REF_BIN])[0] / max(LIref[(sp, mo)], 1e-300)
        for fp in C.FP_VALUES:
            for s in escales:
                ts, nexc = AN.spectrum_ts(hh, LI[(sp, mo)], fp, s, aug)
                pm = AN.photon_metrics(hh, hg, fp, s, aug, lim)
                pr = AN.photon_metrics(hh, hr, fp, s, aug, lim)
                rows.append(dict(variant=v, species=sp, model=mo, log_a=la, fp=fp, escale=round(s, 4),
                                 TS=ts, Nexc=nexc, ref_bin_vs_LI=ref_frac,
                                 li_ref=AN.bin_counts(LI[(sp, mo)], [C.REF_BIN], s)[0],
                                 Rgam=max(pm[f"R2_{e}EeV"] for e in (10, 20, 40)),
                                 Rgam_regen=max(pr[f"R2_{e}EeV"] for e in (10, 20, 40)),
                                 Rfrac=max(pm[f"Rfrac_{e}EeV"] for e in (10, 20, 40)),
                                 **{k: val for k, val in pm.items() if k.startswith(("Fgam", "R2_", "frac_"))}))

    scan_all(models, escales, variants, collect=collect_main)
    if a.dump_hist:
        for (sp_, mo_), h0 in LI.items():
            if mo_ == "main":
                DUMP[f"LI|{sp_}|h"] = h0
        np.savez(a.dump_hist, **DUMP)
    pd.DataFrame(rows_li).to_csv(os.path.join(a.out, "li_reference.csv"), index=False)
    scan = pd.DataFrame(rows)
    scan.to_csv(os.path.join(a.out, "scan.csv"), index=False)

    # ---------------- bounds
    # first_crossing: lowest grid a where the criterion is violated (log-linear interpolation);
    # persistent: lowest grid a above which every grid point is excluded (the quoted bound).
    # 'combined' = spec OR gam OR no model flux left in the reference bin (photon normalisation undefined:
    # the species cannot supply the 10^19.65 eV bin at this energy scale).
    crit = {"spec": ("TS", C.TS_THRESHOLD), "gam": ("Rgam", 1.0), "gam_regen": ("Rgam_regen", 1.0),
            "frac": ("Rfrac", 1.0)}
    brows = []
    for (v, sp, mo, fp, s), g in scan.groupby(["variant", "species", "model", "fp", "escale"]):
        g = g.sort_values("log_a")
        la = g["log_a"].values
        # viable: the Lorentz-invariant model itself puts flux in the reference bin (otherwise neither the
        # normalisation nor the 'empty reference bin' exclusion is defined; such models are flagged, not bounded)
        viable = bool((g["li_ref"].values > 0).all())
        if not viable:
            for cname in list(crit) + ["combined"]:
                brows.append(dict(variant=v, species=sp, model=mo, fp=fp, escale=s, criterion=cname,
                                  log_a_bound=np.nan, excluded_above=False, persistent=np.nan, viable=False))
            continue
        for cname, (col, thr) in crit.items():
            x, persists = AN.crossing(la, g[col].values, thr)
            dfd = np.isfinite(g[col].values)
            brows.append(dict(variant=v, species=sp, model=mo, fp=fp, escale=s, criterion=cname,
                              log_a_bound=x, excluded_above=persists,
                              persistent=AN.persistent(la, dfd & (g[col].values >= thr), dfd if cname != "spec" else None),
                              viable=True))
        undefined = ~np.isfinite(g["Rgam"].values)
        comb = (g["TS"].values >= C.TS_THRESHOLD) | (np.isfinite(g["Rgam"].values) & (g["Rgam"].values > 1)) | undefined
        brows.append(dict(variant=v, species=sp, model=mo, fp=fp, escale=s, criterion="combined",
                          log_a_bound=np.nan, excluded_above=True, persistent=AN.persistent(la, comb),
                          ref_bin_empty_from=(float(la[undefined].min()) if undefined.any() else np.nan), viable=True))
    bounds = pd.DataFrame(brows)
    bounds.to_csv(os.path.join(a.out, "bounds.csv"), index=False)

    # ---------------- bootstrap (main model, s = 1): Poisson(1) event multipliers
    boot = []
    for b in range(a.boot):
        mult = {k: (rng.poisson(1.0, size=len(P[k]["lh"])).astype(float),
                    rng.poisson(1.0, size=len(P[k]["E0g"])).astype(float)) for k in P}
        res, LIb = {}, {}

        def collect_b(v, la, sp, mo, hh, hg, hr):
            if v == "LI":
                LIb.update(hh)
                return
            for fp in C.FP_VALUES:
                ts, _ = AN.spectrum_ts(hh, LIb[(sp, mo)], fp, 1.0, aug)
                pm = AN.photon_metrics(hh, hg, fp, 1.0, aug, lim)
                res.setdefault((v, sp, fp), []).append((la, ts, max(pm[f"R2_{e}EeV"] for e in (10, 20, 40))))
        scan_all(["main"], (1.0,), variants, mult=mult, collect=collect_b)
        for (v, sp, fp), lst in res.items():
            arr = np.array(lst)
            boot.append(dict(rep=b, variant=v, species=sp, fp=fp,
                             spec=AN.crossing(arr[:, 0], arr[:, 1], C.TS_THRESHOLD)[0],
                             gam=AN.crossing(arr[:, 0], arr[:, 2], 1.0)[0]))
        print(f"[analyse] bootstrap {b + 1}/{a.boot}", flush=True)
    if boot:
        pd.DataFrame(boot).to_csv(os.path.join(a.out, "bootstrap.csv"), index=False)

    if a.no_report:
        print(f"[analyse] done {time.time() - t0:.0f} s")
        return
    import report
    report.write(a.out, scan, bounds, pd.DataFrame(rows_li), pd.DataFrame(boot) if boot else None, runs, LI, em)
    print(f"[analyse] done {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
