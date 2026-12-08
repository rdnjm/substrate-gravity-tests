"""
Thermal-emission decoherence of C70 in the Hackermueller et al. Talbot-Lau interferometer
(Nature 427, 711 (2004), arXiv:quant-ph/0402146), Eqs. (1) and (2) of that paper:

  R_omega(omega, T) = omega^2/(pi^2 c^2) sigma_abs(omega) exp[-hbar omega/kT - (k_B/2 C_V)(hbar omega/kT)^2],  C_V = 202 k_B
  ln V/V0 = - int_0^{2L/v} dt int dlambda R_lambda(lambda, T) [1 - sinc(2 pi d/lambda * (1 - |v t - L|/L))]
  d = 991 nm, L = L_T = 38 cm, v = 190 m/s (transit 4 ms).

sigma_abs(lambda) is NOT the paper's tabulated S0->S1 cross-section (not available here). Two ASSUMED shapes bracket it:
  'c70'  : approximate C70 solution spectrum (molar absorptivity, M^-1 cm^-1, log-interpolated), zero beyond 830 nm
           (paper: no radiative transitions below ~1.5 eV);
  'flat' : constant from 300 to 830 nm.
Each is scaled so that a molecule held at 2500 K emits 3 photons with 380-750 nm in 4 ms, the paper's own statement.
Constant temperature is assumed during the flight; valid below ~2000 K where emission (and hence cooling) is negligible.
"""
import numpy as np

HBAR, C, KB = 1.054571817e-34, 2.99792458e8, 1.380649e-23
CV = 202.0                      # heat capacity in k_B (paper)
D, L, V = 991e-9, 0.38, 190.0   # grating period, grating separation (= Talbot length), velocity (paper)
LAM = np.linspace(200e-9, 900e-9, 1401)

_EPS_NM = np.array([200, 236, 300, 331, 360, 380, 420, 470, 500, 550, 600, 650, 700, 760, 830])
_EPS = np.array([1.5e5, 1.2e5, 4.0e4, 5.5e4, 4.5e4, 4.0e4, 1.8e4, 1.6e4, 1.0e4, 5.0e3, 2.5e3, 1.0e3, 4.0e2, 1.0e2, 1.0e1])


def _trapz(y, x, axis=-1):
    return np.trapezoid(y, x, axis=axis) if hasattr(np, "trapezoid") else np.trapz(y, x, axis=axis)


def sigma_abs(lam, shape="c70"):
    """absorption cross-section in m^2 (before calibration)."""
    nm = lam * 1e9
    if shape == "flat":
        s = np.where((nm >= 300) & (nm <= 830), 1.0e4, 0.0)
    else:
        s = np.exp(np.interp(nm, _EPS_NM, np.log(_EPS)))
        s = np.where(nm <= 830, s, 0.0)
    return 3.82e-21 * s * 1e-4          # epsilon (M^-1 cm^-1) -> cm^2 -> m^2


def r_lambda(lam, T, shape="c70", scale=1.0):
    """spectral photon emission rate per unit wavelength (1/s/m), paper Eq. (1) with R_lambda = R_omega |d omega/d lambda|."""
    w = 2 * np.pi * C / lam
    x = HBAR * w / (KB * T)
    r_w = w ** 2 / (np.pi ** 2 * C ** 2) * scale * sigma_abs(lam, shape) * np.exp(-x - x ** 2 / (2 * CV))
    return r_w * 2 * np.pi * C / lam ** 2


def _photons(T, shape, scale, lo=380e-9, hi=750e-9, tau=2 * L / V):
    m = (LAM >= lo) & (LAM <= hi)
    return _trapz(r_lambda(LAM[m], T, shape, scale), LAM[m]) * tau


def calibration(shape="c70"):
    """scale factor so that 3 visible photons are emitted in 4 ms at 2500 K (paper's statement)."""
    return 3.0 / _photons(2500.0, shape, 1.0)


def ln_visibility(T, shape="c70", nt=400):
    """ln(V/V0) from thermal emission at constant internal temperature T (paper Eq. (2))."""
    s = calibration(shape)
    t = np.linspace(0, 2 * L / V, nt)
    sep = D * (1 - np.abs(V * t - L) / L)                          # effective path separation along the flight
    R = r_lambda(LAM, T, shape, s)
    arg = 2 * np.pi * sep[:, None] / LAM[None, :]
    one_minus_sinc = 1 - np.sinc(arg / np.pi)                     # numpy sinc(x) = sin(pi x)/(pi x)
    inner = _trapz(R[None, :] * one_minus_sinc, LAM, axis=1)
    return -_trapz(inner, t)


if __name__ == "__main__":
    for shape in ("c70", "flat"):
        print(shape, "calibration scale", f"{calibration(shape):.3g}",
              {T: f"{ln_visibility(T, shape):.2e}" for T in (900, 1200, 1500, 1700, 1900, 2200, 2580, 2900)})
