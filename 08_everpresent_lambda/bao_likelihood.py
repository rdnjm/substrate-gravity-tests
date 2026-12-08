"""DESI DR2 BAO likelihood (13 points, full covariance), amplitude c/(H_* r_d) profiled analytically."""
import os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
C_KMS = 299792.458
_rows = [l.split() for l in open(os.path.join(HERE, "desi_gaussian_bao_ALL_GCcomb_mean.txt")) if not l.startswith("#")]
Z = np.array([float(r[0]) for r in _rows]); D = np.array([float(r[1]) for r in _rows]); KIND = [r[2] for r in _rows]
CINV = np.linalg.inv(np.loadtxt(os.path.join(HERE, "desi_gaussian_bao_ALL_GCcomb_cov.txt")))

def templates(a_grid, H2):
    """Dimensionless D/(c/H_*) at the data redshifts. a_grid ascending to 1; H2 (len(a_grid), R). NaN if H2<=0."""
    H = np.sqrt(np.where(H2 > 0, H2, np.nan))
    g = 1.0 / (a_grid[:, None] ** 2 * H)                       # d chi / d a
    seg = 0.5 * (g[1:] + g[:-1]) * np.diff(a_grid)[:, None]
    chi = np.vstack([np.cumsum(seg[::-1], axis=0)[::-1], np.zeros((1, H.shape[1]))])   # int_a^1
    a_z = 1 / (1 + Z)
    out = np.empty((len(Z), H.shape[1]))
    for k, (z, kind) in enumerate(zip(Z, KIND)):
        i = np.searchsorted(a_grid, a_z[k]) - 1; w = (a_z[k] - a_grid[i]) / (a_grid[i + 1] - a_grid[i])
        DM = (1 - w) * chi[i] + w * chi[i + 1]; Hz = (1 - w) * H[i] + w * H[i + 1]; DH = 1 / Hz
        out[k] = DM if kind == "DM_over_rs" else DH if kind == "DH_over_rs" else (z * DM ** 2 * DH) ** (1 / 3)
    return out

def chi2_profiled(T):
    """T: (13, R) templates. Returns chi2_min (R,), amplitude B (R,) with model = B T."""
    tCt = np.einsum("ir,ij,jr->r", T, CINV, T); tCd = T.T @ CINV @ D
    Bh = tCd / tCt
    return D @ CINV @ D - tCd ** 2 / tCt, Bh

def hrd(Bh, H2_today, h_star_free=True):
    """h r_d in Mpc, with h the physical H0/100 = h_* sqrt(H2(a=1))."""
    return (C_KMS / 100.0) * np.sqrt(H2_today) / Bh

def lcdm_chi2(Om, omr_h2=4.18e-5, h_for_rad=0.68):
    a = np.linspace(0.28, 1, 7201); Or = omr_h2 / h_for_rad ** 2
    H2 = (Om * a ** -3 + Or * a ** -4 + 1 - Om - Or)[:, None]
    c2, B = chi2_profiled(templates(a, H2)); return c2[0], hrd(B, H2[-1])[0]
