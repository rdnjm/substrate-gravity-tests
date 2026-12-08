"""Post-processing of the LI CRPropa runs: LIV at injection, reweighting, photons, criteria.

Weights. A run injects N primaries, E0 flat in ln E on [Emin, Emax] and sources uniform in light-travel
distance on [Lmin, Lmax]. For a source model Q(E0) = (E0/1 EeV)^-g exp(-E0/(Z 10^lecut)) and evolution
(1+z)^m, an event gets
    w = Q(E0) / q_inj(E0) * (1+z_s)^m * (Lmax - Lmin) / N,    q_inj = 1 / (E0 ln(Emax/Emin)),
so that sum(w) over all primaries approximates int dL (1+z)^m int dE0 Q(E0) (time-uniform sources,
as in the spectrum() integrand of uhecr_longrange_bounds.py). Ranges are added.

LIV (grain 10^log_a l_P, channel flags). A nucleus (A, Z) injected with E0/A above the lowest open
nucleon threshold is split into A nucleons of energy E0/A (per-nucleon superposition), each cooled
instantly (liv_physics.cool_nucleon). Primaries below that are propagated as in the LI run. The cooled
nucleons are propagated with the proton run, reweighted to the nucleon injection spectrum q_N(E'); the
photons emitted at the source are propagated with the optical-depth tables.
"""
import glob, json, os
import numpy as np
import kit_config as C
import liv_physics as L
import cosmo

LE_LO, LE_HI, DLE = 18.0, 21.5, 0.01                   # arrival histogram (log10 eV)
EDGES = np.round(np.arange(LE_LO, LE_HI + 1e-9, DLE), 4)
NB = len(EDGES) - 1
QN_DLE = 0.002                                          # nucleon-injection histogram
QN_EDGES = np.arange(17.0, 24.5 + 1e-9, QN_DLE)
PH_DLE = 0.01                                           # source-photon histogram
PH_EDGES = np.round(np.arange(16.0, 26.0 + 1e-9, PH_DLE), 4)


# ----------------------------------------------------------------- I/O
def read_crp(path):
    names = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#\t") or (line.startswith("#") and "\tID" in line):
                names = line.lstrip("#").split()
                break
    if names is None:
        raise ValueError(f"no CRPropa column header in {path}")
    try:
        import pandas as pd
        df = pd.read_csv(path, sep=r"\s+", comment="#", header=None, engine="c")
        data = df.to_numpy(float) if len(df) else np.zeros((0, len(names)))
    except ImportError:
        data = np.loadtxt(path, comments="#", ndmin=2)
    except Exception:                                   # empty file
        data = np.zeros((0, len(names)))
    if data.shape[0] and data.shape[1] != len(names):
        raise ValueError(f"{path}: {data.shape[1]} columns but header {names}")
    return {n: (data[:, i] if data.shape[0] else np.zeros(0)) for i, n in enumerate(names)}


def load_runs(outdir):
    """Concatenate chunks per (species, range). Energies -> eV, distances Mpc."""
    runs = {}
    for mf in sorted(glob.glob(os.path.join(outdir, "*_meta.json"))):
        m = json.load(open(mf))
        key = (m["species"], m["range"])
        pre = mf[:-len("_meta.json")]
        h, g = read_crp(pre + "_hadrons.txt"), read_crp(pre + "_photons.txt")
        r = runs.setdefault(key, dict(meta=dict(m, N=0, chunks=0), h=[], g=[]))
        for k in ("Emin_eV", "Emax_eV", "Lmin_Mpc", "Lmax_Mpc"):
            if abs(r["meta"][k] - m[k]) > 1e-6 * abs(m[k]):
                raise ValueError(f"inconsistent {k} between chunks of {key}")
        r["meta"]["N"] += m["N"]
        r["meta"]["chunks"] += 1
        r["h"].append(h)
        r["g"].append(g)
    for key, r in runs.items():
        def cat(lst, col):
            return np.concatenate([d[col] for d in lst]) if lst else np.zeros(0)
        r["h"] = dict(E=cat(r["h"], "E") * 1e18, E0=cat(r["h"], "E0") * 1e18, X0=cat(r["h"], "X0"),
                      ID=cat(r["h"], "ID"))
        r["g"] = dict(E=cat(r["g"], "E") * 1e18, z=cat(r["g"], "z"), E0=cat(r["g"], "E0") * 1e18,
                      X0=cat(r["g"], "X0"))
    return runs


# ----------------------------------------------------------------- data
HERE = os.path.dirname(os.path.abspath(__file__))


from functools import lru_cache


@lru_cache(maxsize=None)
def _read_csv(name):
    import io
    with open(os.path.join(HERE, "data", name)) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return np.genfromtxt(io.StringIO("".join(lines)), delimiter=",", names=True)


def auger_spectrum():
    return _read_csv("auger_spectrum_prd102_062005_tableVI.csv")


def photon_limits():
    return _read_csv("auger_sd_photon_limits_2209.05926.csv")


@lru_cache(maxsize=None)
def auger_integral_flux(E0):
    """Integral CR flux above E0 [km^-2 sr^-1 yr^-1] from Table VI: J log-log interpolated between bin
    centres (extrapolated over the outer half bins), integrated up to 10^20.2 eV (last non-empty bin).
    Checks: 0.2726 above 10 EeV vs 0.2724 from the plain bin sum; consistent with the Table IV intensity
    above 8 EeV (~0.42). NOTE: the photon paper's flux limits divided by these values give 0.77/0.48/1.65 %,
    about half its quoted fraction limits 1.6/1.2/3.2 %. The paper normalises to the CR flux of its ref. [52];
    the cause of the factor ~2 was not established (that reference was not checked).
    Hence 'frac' (paper fractions x this flux) is the more lenient photon criterion; 'gam' (absolute flux
    limits) does not use this function and is the primary one."""
    a = auger_spectrum()
    m = a["J"] > 0
    lc, lJ = a["log10E"][m], np.log10(a["J"][m])
    le = np.linspace(max(np.log10(E0), lc[0] - 0.05), lc[-1] + 0.05, 4001)
    lj = np.interp(le, lc, lJ, left=np.nan, right=np.nan)
    sl0 = (lJ[1] - lJ[0]) / (lc[1] - lc[0]); sl1 = (lJ[-1] - lJ[-2]) / (lc[-1] - lc[-2])
    lj = np.where(le < lc[0], lJ[0] + sl0 * (le - lc[0]), lj)
    lj = np.where(le > lc[-1], lJ[-1] + sl1 * (le - lc[-1]), lj)
    E = 10 ** le
    return float(np.trapezoid(10 ** lj * E * np.log(10), le))


# ----------------------------------------------------------------- source models
def Q(E0, A, Z, model):
    """Injection spectrum. Rigidity cutoff at Z 10^lecut eV: exponential (default), sharp if s['hard'], or the
    broken exponential of the Auger combined fit (arXiv:1612.07155 Eq. 2.2) if s['cut'] == 'bexp':
    E^-g for E <= Ec, E^-g exp(1 - E/Ec) above."""
    s = C.SOURCES[model]
    Ec = Z * 10 ** s["lecut"]
    if s.get("hard", False):
        return np.where(E0 <= Ec, (E0 / 1e18) ** (-s["gamma_g"]), 0.0)
    if s.get("cut", "exp") == "bexp":
        return (E0 / 1e18) ** (-s["gamma_g"]) * np.where(E0 <= Ec, 1.0, np.exp(np.minimum(0.0, 1.0 - E0 / Ec)))
    return (E0 / 1e18) ** (-s["gamma_g"]) * np.exp(-E0 / Ec)


def mass_number(ID):
    """Mass number from the CRPropa nucleus ID 10LZZZAAAI (|ID| // 10 % 1000); 1 for anything else that is not
    a nucleus code (e.g. PDG 2212/2112 nucleons)."""
    ID = np.abs(np.asarray(ID, dtype=np.int64))
    A = (ID // 10) % 1000
    return np.where(ID >= 1000000000, np.maximum(A, 1), 1)


def run_factor(E0, X0, meta, model):
    """w / Q: inverse injection density x evolution x range length / N."""
    zs = cosmo.z_of_dc(X0)
    lnr = np.log(meta["Emax_eV"] / meta["Emin_eV"])
    return E0 * lnr * (1 + zs) ** C.SOURCES[model]["m"] * (meta["Lmax_Mpc"] - meta["Lmin_Mpc"]) / meta["N"]


# ----------------------------------------------------------------- cooling tables (log_a = 0 frame)
class CoolTable:
    """E_f(e) and emitted photons for nucleon energy e on a log grid at log_a = 0; for other log_a all
    energies scale by 10^(-log_a/2)."""

    def __init__(self, flags, lo=18.8, hi=27.0, d=0.001):
        self.flags = dict(L.DEFAULT_FLAGS, **flags)
        self.lg = np.round(np.arange(lo, hi + 1e-9, d), 6)
        self.d = d
        self.thr0 = L.min_open_threshold(0.0, self.flags)
        Ef = np.empty(len(self.lg))
        pk, pe, pw = [], [], []
        for k, lg in enumerate(self.lg):
            e, ph, _ = L.cool_nucleon(10 ** lg, 0.0, self.flags)
            Ef[k] = e
            for x, w in ph:
                pk.append(k); pe.append(np.log10(x)); pw.append(w)
        self.lEf = np.log10(Ef)
        self.pk, self.ple, self.pw = np.array(pk, int), np.array(pe), np.array(pw)


def liv_injection(ct, log_a, A, Z, model, Emax):
    """Nucleon injection density q_N on QN_EDGES (per eV) and source-photon counts on PH_EDGES, both
    normalised like int dE0 Q(E0) (multiply by the distance integral separately)."""
    s = -0.5 * log_a
    thr = ct.thr0 * 10 ** s
    le = ct.lg + s                                     # log10 nucleon energy
    e = 10 ** le
    de = e * np.log(10) * ct.d
    sel = (e > thr) & (A * e <= Emax)
    nN = np.where(sel, A * Q(A * e, A, Z, model) * A * de, 0.0)     # nucleons per bin
    hq, _ = np.histogram(ct.lEf + s, bins=QN_EDGES, weights=nN)
    qN = hq / np.diff(10 ** QN_EDGES)
    if ct.pk.size:
        hp, _ = np.histogram(ct.ple + s, bins=PH_EDGES, weights=nN[ct.pk] * ct.pw)
    else:
        hp = np.zeros(len(PH_EDGES) - 1)
    return qN, hp, thr


# ----------------------------------------------------------------- photon attenuation
class EMTables:
    def __init__(self, path):
        d = np.load(path)
        self.la = np.concatenate([[np.nan], d["log_a"]])
        self.le, self.z = d["logE_obs"], d["z"]
        self.tau, self.tau_r = d["tau"], d["tau_regen"]

    def row(self, log_a):
        if log_a is None:
            return 0
        i = np.where(np.isclose(self.la[1:], log_a, atol=1e-6))[0]
        if i.size == 0:
            raise KeyError(f"log_a = {log_a} not in em_tables")
        return i[0] + 1

    def locate(self, logEo, z):
        fi = np.interp(logEo, self.le, np.arange(len(self.le)))
        fj = np.interp(z, self.z, np.arange(len(self.z)))
        return fi, fj

    def survival(self, log_a, fi, fj, regen=False):
        T = (self.tau_r if regen else self.tau)[self.row(log_a)]
        i0 = np.clip(np.floor(fi).astype(int), 0, T.shape[0] - 2)
        j0 = np.clip(np.floor(fj).astype(int), 0, T.shape[1] - 2)
        wi, wj = fi - i0, fj - j0
        t = ((1 - wi) * (1 - wj) * T[i0, j0] + wi * (1 - wj) * T[i0 + 1, j0]
             + (1 - wi) * wj * T[i0, j0 + 1] + wi * wj * T[i0 + 1, j0 + 1])
        return np.exp(-t)


def source_photon_kernel(em, log_a, m, regen=False, nL=400):
    """K[i_src, i_obs]: arrivals in EDGES bins per source photon in PH_EDGES bin i_src, integrated over
    time-uniform sources on [L(1 Mpc), L(z_max)] with evolution (1+z)^m."""
    Lmin, Lmax = cosmo.lt_of_dc(C.RANGES["near"][0]), cosmo.lt_of_z(C.Z_MAX)
    Ln = np.geomspace(Lmin, Lmax, nL)
    wL = np.gradient(Ln)
    zn = cosmo.z_of_lt(Ln)
    lc = 0.5 * (PH_EDGES[1:] + PH_EDGES[:-1])
    K = np.zeros((len(lc), NB))
    for zz, w in zip(zn, wL):
        lo = lc - np.log10(1 + zz)
        fi, fj = em.locate(lo, np.full_like(lo, zz))
        P = em.survival(log_a, fi, fj, regen) * w * (1 + zz) ** m
        ib = np.floor((lo - LE_LO) / DLE).astype(int)
        ok = (ib >= 0) & (ib < NB)
        np.add.at(K, (np.where(ok)[0], ib[ok]), P[ok])
    return K


# ----------------------------------------------------------------- criteria
def fine_hist(logE, w):
    return np.histogram(logE, bins=EDGES, weights=w)[0]


def bin_counts(h, centres, s=1.0, width=0.1):
    """Counts in bins [c-0.05, c+0.05] of reconstructed energy, model energies scaled by s."""
    cum = np.concatenate([[0.0], np.cumsum(h)])
    sh = np.log10(s)
    def C_at(x):
        return np.interp(x - sh, EDGES, cum)
    return np.array([C_at(c + width / 2) - C_at(c - width / 2) for c in centres])


def integral_above(h, E0, s=1.0):
    cum_from_top = np.concatenate([np.cumsum(h[::-1])[::-1], [0.0]])
    return float(np.interp(np.log10(E0) - np.log10(s), EDGES, cum_from_top))


def spectrum_ts(h, h0, fp, s, aug):
    lik = np.array(C.LIK_BINS)
    Nobs = np.array([aug["Ncorr"][np.isclose(aug["log10E"], c)][0] for c in lik])
    Nref = aug["Ncorr"][np.isclose(aug["log10E"], C.REF_BIN)][0]
    b, b0 = bin_counts(h, lik, s), bin_counts(h0, lik, s)
    r = b / max(bin_counts(h, [C.REF_BIN], s)[0], 1e-300)
    r0 = b0 / max(bin_counts(h0, [C.REF_BIN], s)[0], 1e-300)
    mu = np.maximum(Nobs + fp * Nref * (r - r0), 1e-9)
    ts = np.where(Nobs > 0, 2 * (mu - Nobs - Nobs * np.log(mu / np.maximum(Nobs, 1e-300))), 2 * mu)
    return float(ts.sum()), float((fp * Nref * (r - r0)).sum())


def photon_metrics(hh, hg, fp, s, aug, lim):
    """Normalise the species' all-particle flux in the reference bin to fp x Auger; return integral photon
    flux above each limit energy, its ratio to the alpha = 1, 2, 3 limits and the photon fraction."""
    ref = aug[np.isclose(aug["log10E"], C.REF_BIN)][0]
    F_ref = ref["J"] * (10 ** (C.REF_BIN + 0.05) - 10 ** (C.REF_BIN - 0.05))
    nref = bin_counts(hh, [C.REF_BIN], s)[0]
    K = fp * F_ref / nref if nref > 0 else np.nan
    out = {}
    for row in lim:
        E0 = row["E0_EeV"] * 1e18
        Fg = K * integral_above(hg, E0, s)
        tag = f"{int(row['E0_EeV'])}EeV"
        out[f"Fgam_{tag}"] = Fg
        for al in (1, 2, 3):
            out[f"R{al}_{tag}"] = Fg / (row[f"alpha{al}"] * 1e-3)
        out[f"frac_{tag}"] = Fg / auger_integral_flux(E0)
        out[f"Rfrac_{tag}"] = out[f"frac_{tag}"] / (row["fraction_alpha2_percent"] / 100)
    return out


def neff(w):
    w = np.asarray(w)
    return float(w.sum() ** 2 / max((w ** 2).sum(), 1e-300)) if w.size else 0.0


def crossing(la, val, thr):
    """Smallest log_a with val >= thr (log-linear interpolation); -inf if at grid start; nan if never.
    NaN values (criterion undefined, e.g. no model flux left in the reference bin) are skipped; `persists`
    is True if every defined value above the crossing also exceeds thr."""
    val = np.asarray(val, float)
    above = np.where(val >= thr)[0]
    if above.size == 0:
        return np.nan, False
    i = above[0]
    tail = val[i:][np.isfinite(val[i:])]
    persists = bool(np.all(tail >= thr))
    if i == 0:
        return -np.inf, persists
    v0, v1 = val[i - 1], val[i]
    if v0 > 0 and v1 > 0:
        x = np.interp(np.log(thr), [np.log(v0), np.log(v1)], [la[i - 1], la[i]])
    else:
        x = np.interp(thr, [v0, v1], [la[i - 1], la[i]])
    return float(x), persists


def persistent(la, excluded, defined=None):
    """Smallest grid log_a above which every defined grid point is excluded (nan if the top point is
    allowed). This is the bound quoted as 'a <~ 10^x l_P': no allowed window remains above it."""
    la = np.asarray(la, float); ex = np.asarray(excluded, bool)
    de = np.ones_like(ex) if defined is None else np.asarray(defined, bool)
    b = np.nan
    for i in range(len(la) - 1, -1, -1):
        if de[i] and not ex[i]:
            break
        if de[i] and ex[i]:
            b = la[i]
    return b
