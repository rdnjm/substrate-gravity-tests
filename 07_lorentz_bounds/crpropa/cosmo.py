"""Flat LCDM with CRPropa's default parameters (src/Cosmology.cpp: H0 = 67.3 km/s/Mpc, Omega_M = 0.315),
so that distances and redshifts here match those written by CRPropa."""
import numpy as np

H0_KMS_MPC, OMEGA_M = 67.3, 0.315
C_KMS = 299792.458
MPC_M = 3.0856775814913673e22
DH_MPC = C_KMS / H0_KMS_MPC

_Z = np.concatenate([[0.0], np.logspace(-6, 2, 20001)])
_E = np.sqrt(OMEGA_M * (1 + _Z) ** 3 + 1 - OMEGA_M)
_DC = np.concatenate([[0.0], np.cumsum(0.5 * (1 / _E[1:] + 1 / _E[:-1]) * np.diff(_Z))]) * DH_MPC
_f = 1 / ((1 + _Z) * _E)
_DT = np.concatenate([[0.0], np.cumsum(0.5 * (_f[1:] + _f[:-1]) * np.diff(_Z))]) * DH_MPC


def hubble_ratio(z):
    return np.sqrt(OMEGA_M * (1 + np.asarray(z)) ** 3 + 1 - OMEGA_M)


def z_of_dc(dc_mpc):
    return np.interp(dc_mpc, _DC, _Z)


def dc_of_z(z):
    return np.interp(z, _Z, _DC)


def lt_of_z(z):
    return np.interp(z, _Z, _DT)


def z_of_lt(lt_mpc):
    return np.interp(lt_mpc, _DT, _Z)


def lt_of_dc(dc_mpc):
    return lt_of_z(z_of_dc(dc_mpc))


def dl_dz_m(z):
    """Proper path length per unit redshift for a photon, c dt/dz [m]."""
    return DH_MPC * MPC_M / ((1 + np.asarray(z)) * hubble_ratio(z))
