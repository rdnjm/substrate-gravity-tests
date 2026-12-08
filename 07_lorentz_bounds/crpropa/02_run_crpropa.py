"""Step 3 (WSL, env crp): one Lorentz-invariant 1D CRPropa job.

    python 02_run_crpropa.py --species Fe --range near --n 20000 --seed 11 --tag c00

Why Lorentz invariant: in this LIV model every threshold depends only on the particle energy, and
propagation only lowers energies, so vacuum emission can happen only at injection (or for nucleons
split off a nucleus at injection). 05_analyse.py applies it there and reweights these LI runs.
Neglected: the LIV shift of the photopion and Bethe-Heitler thresholds during propagation (a few per cent
just below the emission threshold; see README_RUN.md).

Outputs (out/): <species>_<range>_<tag>_hadrons.txt  (arrivals at x = 0)
                <species>_<range>_<tag>_photons.txt  (photons recorded at creation, not propagated)
                <species>_<range>_<tag>_meta.json
"""
import argparse, json, os, platform, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import crpropa as crp
import kit_config as C
import cosmo


def field(name):
    return getattr(crp, name)()


def build(species, rng, n, seed, tag, outdir):
    A, Z = C.SPECIES[species]
    dmin, dmax = C.RANGES[rng]
    if dmax is None:
        dmax = float(cosmo.dc_of_z(C.Z_MAX))
    emin, emax = C.E_MIN_EV, Z * 10 ** C.LOG_EMAX_PER_Z
    pre = os.path.join(outdir, f"{species}_{rng}_{tag}")

    try:
        crp.Random.seedThreads(seed)
    except AttributeError:
        crp.Random_seedThreads(seed)

    sim = crp.ModuleList()
    # photon observer FIRST: a new secondary photon is recorded at its creation point, before any step
    obs_g = crp.Observer()
    obs_g.add(crp.ObserverDetectAll())
    obs_g.add(crp.ObserverNucleusVeto())
    obs_g.add(crp.ObserverNeutrinoVeto())
    obs_g.add(crp.ObserverElectronVeto())
    out_g = crp.TextOutput(pre + "_photons.txt", crp.Output.Event1D)
    for col in (crp.Output.RedshiftColumn, crp.Output.CurrentPositionColumn, crp.Output.SourcePositionColumn):
        out_g.enable(col)
    obs_g.onDetection(out_g)
    sim.add(obs_g)

    sim.add(crp.SimplePropagation(1 * crp.kpc, 10 * crp.Mpc))
    sim.add(crp.Redshift())
    for name in C.BACKGROUNDS_HADRONIC:
        f = field(name)
        sim.add(crp.PhotoPionProduction(f, True, False, False, False, 0.1))   # photons on
        sim.add(crp.ElectronPairProduction(f, False))
        sim.add(crp.PhotoDisintegration(f, False))
    sim.add(crp.NuclearDecay(False, False, False))
    sim.add(crp.MinimumEnergy(C.E_MIN_EV * crp.eV))

    obs_h = crp.Observer()
    obs_h.add(crp.Observer1D())
    obs_h.add(crp.ObserverPhotonVeto())
    obs_h.add(crp.ObserverNeutrinoVeto())
    obs_h.add(crp.ObserverElectronVeto())
    out_h = crp.TextOutput(pre + "_hadrons.txt", crp.Output.Event1D)
    out_h.enable(crp.Output.SourcePositionColumn)
    obs_h.onDetection(out_h)
    sim.add(obs_h)

    src = crp.Source()
    src.add(crp.SourceUniform1D(dmin * crp.Mpc, dmax * crp.Mpc))
    src.add(crp.SourceRedshift1D())
    src.add(crp.SourceParticleType(crp.nucleusId(A, Z)))
    src.add(crp.SourcePowerLawSpectrum(emin * crp.eV, emax * crp.eV, -1))   # flat in log E
    src.add(crp.SourceDirection(crp.Vector3d(-1, 0, 0)))

    meta = dict(species=species, A=A, Z=Z, range=rng, Dmin_Mpc=dmin, Dmax_Mpc=dmax,
                Lmin_Mpc=float(cosmo.lt_of_dc(dmin)), Lmax_Mpc=float(cosmo.lt_of_dc(dmax)),
                Emin_eV=emin, Emax_eV=emax, inj_index=-1, N=n, seed=seed, tag=tag,
                backgrounds=C.BACKGROUNDS_HADRONIC, host=platform.node(),
                crpropa=str(getattr(crp, "__version__", getattr(crp, "g_GIT_DESC", "unknown"))),
                omp_threads=os.environ.get("OMP_NUM_THREADS", "default"))
    return sim, src, out_h, out_g, meta, pre


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True, choices=list(C.SPECIES))
    ap.add_argument("--range", required=True, choices=list(C.RANGES))
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--tag", default="c00")
    ap.add_argument("--outdir", default="out")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    sim, src, out_h, out_g, meta, pre = build(a.species, a.range, a.n, a.seed, a.tag, a.outdir)
    t0 = time.time()
    meta["start"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    sim.setShowProgress(False)
    sim.run(src, a.n, True)
    out_h.close()
    out_g.close()
    meta["wall_s"] = round(time.time() - t0, 1)
    meta["end"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    with open(pre + "_meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    with open("logs/run_log.jsonl", "a") as fh:
        fh.write(json.dumps(meta) + "\n")
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
