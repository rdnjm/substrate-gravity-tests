"""Lorentz-invariant arrival spectra of every source model (for the spectrum-viability check).

    python 06_li_spectra.py --runs out --out li_spectra.npz [--sources-json cutoff_sources.json]

For each species and source model: the arrival histogram of all hadrons on analysis.EDGES (0.01 dex in
log10 E/eV, 10^18 - 10^21.5 eV), weighted exactly as in 05_analyse.py (w = Q(E0) x run_factor), without LIV.
Keys 'species|model'; 'edges' holds the bin edges. Normalisation is arbitrary (per model); the check uses shapes.
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import kit_config as C
import analysis as AN


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="out")
    ap.add_argument("--out", default="li_spectra.npz")
    ap.add_argument("--sources-json", default=None)
    a = ap.parse_args()
    if a.sources_json:
        C.SOURCES.update(json.load(open(a.sources_json)))
    runs = AN.load_runs(a.runs)
    out = {"edges": AN.EDGES, "models": np.array(list(C.SOURCES))}
    for (sp, rg), r in runs.items():
        A, Z = C.SPECIES[sp]
        h, m = r["h"], r["meta"]
        lh = np.log10(h["E"])
        cache = {}
        for mo, s in C.SOURCES.items():
            if s["m"] not in cache:
                cache[s["m"]] = AN.run_factor(h["E0"], h["X0"], m, mo)
            w = AN.Q(h["E0"], A, Z, mo) * cache[s["m"]]
            key = f"{sp}|{mo}"
            out[key] = out.get(key, 0.0) + AN.fine_hist(lh, w)
        print(f"[li_spectra] {sp} {rg} done", flush=True)
    np.savez_compressed(a.out, **out)
    print("wrote", a.out, len(out) - 2, "spectra")


if __name__ == "__main__":
    main()
