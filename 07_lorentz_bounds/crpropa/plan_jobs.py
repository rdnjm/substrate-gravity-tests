"""Turn benchmark timings into a job list for the production run.

    python plan_jobs.py --bench-dir out_bench --hours 8 --cores 14 > jobs.txt

Each line of jobs.txt is one single-threaded CRPropa job; run_all.sh executes them with xargs -P.
The primaries per (species, range) are split into chunks of about equal wall time so that the
cores stay busy; N per (species, range) is scaled to fill `hours` on `cores`, between --nmin and --nmax.
"""
import argparse, glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kit_config as C

ap = argparse.ArgumentParser()
ap.add_argument("--bench-dir", default="out_bench")
ap.add_argument("--hours", type=float, default=8.0)
ap.add_argument("--cores", type=int, default=14)
ap.add_argument("--nmin", type=int, default=20000)
ap.add_argument("--nmax", type=int, default=2000000)
ap.add_argument("--chunk-minutes", type=float, default=30.0)
a = ap.parse_args()

rate = {}
for f in glob.glob(os.path.join(a.bench_dir, "*_meta.json")):
    m = json.load(open(f))
    rate[(m["species"], m["range"])] = m["wall_s"] / m["N"]          # s per primary
missing = [(s, r) for s in C.SPECIES for r in C.RANGES if (s, r) not in rate]
if missing:
    sys.exit(f"benchmark missing for {missing}")
budget = a.hours * 3600 * a.cores
# equal share of the budget per (species, range); 'near' gets 2x because it dominates above 10^19.7 eV
share = {k: (2.0 if k[1] == "near" else 1.0) for k in rate}
norm = sum(share.values())
seed = 1000
total = 0.0
summary = []
for (s, r), spp in sorted(rate.items()):
    n = int(budget * share[(s, r)] / norm / spp)
    n = max(a.nmin, min(a.nmax, n))
    t = n * spp
    nchunk = max(1, int(round(t / (a.chunk_minutes * 60))))
    per = n // nchunk
    for c in range(nchunk):
        seed += 1
        print(f"python 02_run_crpropa.py --species {s} --range {r} --n {per} --seed {seed} --tag c{c:03d}")
    total += per * nchunk * spp
    summary.append(f"{s:3s} {r:4s} N={per * nchunk:>9d} chunks={nchunk:>3d} est={per * nchunk * spp / 3600:.2f} core-h")
sys.stderr.write("\n".join(summary) + f"\nTOTAL est {total / 3600:.1f} core-h -> {total / 3600 / a.cores:.1f} h on {a.cores} cores\n")
