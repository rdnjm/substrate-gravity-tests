"""Run configuration for the CRPropa LIV kit (edit here; every script imports this file)."""
import numpy as np

# ---------------------------------------------------------------- injected species (A, Z)
SPECIES = {"p": (1, 1), "He": (4, 2), "N": (14, 7), "Si": (28, 14), "Fe": (56, 26)}

# ---------------------------------------------------------------- CRPropa runs (Lorentz invariant)
# Sources uniform in light-travel distance between comoving distances Dmin and Dmax (SourceUniform1D);
# two ranges so that nearby sources, which dominate at the highest energies, get enough statistics.
Z_MAX = 3.0                                   # as in uhecr_longrange_bounds.py
RANGES = {"near": (1.0, 300.0), "far": (300.0, None)}   # Mpc comoving; None -> D_c(Z_MAX)
E_MIN_EV = 1e18                               # injection minimum = MinimumEnergy
LOG_EMAX_PER_Z = 22.3                         # injection maximum E_max = Z * 10^22.3 eV (flat in log E)
N_DEFAULT = {"near": 200_000, "far": 200_000}  # per species; 01_benchmark.py suggests values
BACKGROUNDS_HADRONIC = ["CMB", "IRB_Gilmore12"]
URB_FIELD = "URB_Protheroe96"                 # for photon attenuation (alternative: URB_Nitu21)

# ---------------------------------------------------------------- LIV scan and channels
LOG_A_GRID = np.round(np.arange(-6.5, 3.0001, 0.1), 1)   # log10(a / l_P); below -6.3 no proton
#   injected up to Z x 10^22.3 eV is above the lowest threshold, so the grid covers the full LIV range
CHANNELS = dict(pion=True, gamma=True, ee=True, egamma=True, ee_branch=0.0, pi0_share=1.0 / 3.0)
# Channel variants evaluated by 05_analyse.py; 'handoff' reproduces the pion-only model of crpropa_handoff.md
CHANNEL_VARIANTS = {
    "all": dict(pion=True, gamma=True, ee=True, egamma=True, ee_branch=0.0),
    "all_ee_half": dict(pion=True, gamma=True, ee=True, egamma=True, ee_branch=0.5),
    "handoff": dict(pion=True, gamma=False, ee=False, egamma=False, ee_branch=0.0),
}

# ---------------------------------------------------------------- EM tables
EM_LOGE_OBS = np.round(np.arange(18.0, 22.0001, 0.02), 2)
EM_Z = np.concatenate([[0.0], np.logspace(-5, np.log10(Z_MAX), 200)])

# ---------------------------------------------------------------- source models (uhecr_longrange_bounds.py SOURCES)
# Injection Q(E0) ~ E0^-gamma_g exp(-E0 / (Z 10^lecut)) (rigidity cutoff; for protons the repo's energy cutoff),
# source evolution (1+z)^m.
SOURCES = {"main": dict(gamma_g=2.4, lecut=21.5, m=0.0), "g2.1": dict(gamma_g=2.1, lecut=21.5, m=0.0),
           "g2.7": dict(gamma_g=2.7, lecut=21.5, m=0.0), "m3": dict(gamma_g=2.4, lecut=21.5, m=3.0),
           "cut21": dict(gamma_g=2.4, lecut=21.0, m=0.0), "cut20.5": dict(gamma_g=2.4, lecut=20.5, m=0.0)}

# ---------------------------------------------------------------- comparison
FP_VALUES = (1.0, 0.1)          # fraction of the 10^19.65 Auger bin carried by the injected species
ESCALE = (1 / 1.14, 1.0, 1.14)  # Auger energy-scale systematic (14 %)
TS_THRESHOLD = 3.84             # -2 Delta lnL for exclusion (95 %, one parameter)
REF_BIN = 19.65
LIK_BINS = (19.75, 19.85, 19.95, 20.05, 20.15, 20.25, 20.35)
