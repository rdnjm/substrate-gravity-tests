"""Spectrum viability of each source model without LIV, against the Auger spectrum (PRD 102 062005 Table VI, Ncorr).

    python 07_viability.py --li li_spectra.npz --out viability.csv [--nmc 20000]

Fixed before looking at the outcome (5 Dec 2026):
  fp = 1 (the species is all of the flux in the 10^19.65 eV reference bin): the model's LI spectrum, normalised to the
     reference bin, is compared with Ncorr in every bin with centre >= lo + 0.05, for lo = 19.5 (primary), 19.0 and
     18.7 (sensitivity). Statistic: Poisson deviance D = sum 2[mu - N + N ln(N/mu)]. p-value by Monte Carlo: Poisson
     draws around mu, renormalised to the drawn reference-bin count as in the data. Not viable if p < 0.003.
  fp = 0.1 (the species is 10 % of the reference bin; the rest of the flux is unspecified): one-sided. Not viable if
     the species alone exceeds the 95 % Poisson upper limit of Ncorr in any bin with centre >= 18.75.
Energy-scale factors s = 1/1.14, 1, 1.14 shift the model energies as in 05_analyse.py.
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from scipy.stats import chi2
import kit_config as C
import analysis as AN

P_CUT = 0.003
LOS = (19.5, 19.0, 18.7)
OVERSHOOT_LO = 18.7


def deviance(mu, N):
    mu = np.maximum(mu, 1e-12)
    t = np.where(N > 0, N * np.log(np.maximum(N, 1e-300) / mu), 0.0)
    return 2.0 * np.sum(mu - N + t, axis=-1)


def check_fp1(r, N, iref, sel, rng, nmc):
    """r: model counts per bin / reference-bin counts; N: data; sel: bins in the fit range."""
    mu = N[iref] * r
    D = deviance(mu[sel], N[sel])
    Nst = rng.poisson(np.broadcast_to(mu, (nmc, len(mu))))
    nref = np.maximum(Nst[:, iref], 1)                       # renormalise to the drawn reference count
    mus = nref[:, None] * r[None, :]
    Ds = deviance(mus[:, sel], Nst[:, sel])
    return float(D), float((np.sum(Ds >= D) + 1) / (nmc + 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--li", default="li_spectra.npz")
    ap.add_argument("--out", default="viability.csv")
    ap.add_argument("--nmc", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    L = np.load(a.li)
    aug = AN.auger_spectrum()
    cen, N = np.asarray(aug["log10E"], float), np.asarray(aug["Ncorr"], float)
    iref = int(np.argmin(np.abs(cen - C.REF_BIN)))
    ul95 = 0.5 * chi2.ppf(0.95, 2 * (N + 1))
    rng = np.random.default_rng(a.seed)
    rows = []
    for key in L.files:
        if "|" not in key:
            continue
        sp, mo = key.split("|")
        h = L[key]
        for s in C.ESCALE:
            b = AN.bin_counts(h, cen, s)
            if b[iref] <= 0:
                for fp in C.FP_VALUES:
                    rows.append(dict(species=sp, model=mo, fp=fp, escale=round(s, 4), ref_empty=True, viable_spec=False))
                continue
            r = b / b[iref]
            row1 = dict(species=sp, model=mo, fp=1.0, escale=round(s, 4), ref_empty=False)
            for lo in LOS:
                sel = (cen >= lo + 0.05 - 1e-9) & (np.arange(len(cen)) != iref)
                D, p = check_fp1(r, N, iref, sel, rng, a.nmc)
                row1[f"D_{lo}"], row1[f"p_{lo}"], row1[f"nbins_{lo}"] = D, p, int(sel.sum())
            row1["viable_spec"] = row1[f"p_{LOS[0]}"] >= P_CUT
            rows.append(row1)
            mu01 = 0.1 * N[iref] * r
            selo = cen >= OVERSHOOT_LO + 0.05 - 1e-9
            over = mu01[selo] > ul95[selo]
            rows.append(dict(species=sp, model=mo, fp=0.1, escale=round(s, 4), ref_empty=False,
                             overshoot=bool(over.any()),
                             overshoot_bins=",".join(f"{c:.2f}" for c in cen[selo][over]),
                             max_mu_over_ul=float(np.max(mu01[selo] / ul95[selo])),
                             viable_spec=not bool(over.any())))
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    print("wrote", a.out, len(df), "rows;", int((~df.viable_spec).sum()), "not viable")


if __name__ == "__main__":
    main()
