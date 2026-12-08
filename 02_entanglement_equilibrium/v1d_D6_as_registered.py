"""D6 decision rule of prereg_entanglement_equilibrium.md applied as registered (added 3 Dec 2026, review finding F4).

entanglement_equilibrium_v1d.py codes "does not grow when N is doubled" with an unregistered tolerance
(|m800| > 1.5 |m400| + 1e-4), under which the check cannot fail at l >= 16. This companion imports the unchanged
v1d functions (ed_check, run), recomputes the mismatch (S' - K'_geo)/K'_geo at full printed precision for
N = 400 and N = 800 at the two l values the script doubles (l = 32, 96), both bump placements, and applies the rule
as written: D6 fails if |mismatch(N=800)| > |mismatch(N=400)| for any of these points. The script's own tolerant
version is printed alongside. Same EPS (1e-4, central differences) as v1d. Writes v1d_D6_as_registered.txt.
Run from this folder (it imports entanglement_equilibrium_v1 and _v1d from here).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from entanglement_equilibrium_v1d import ed_check, run

if __name__ == "__main__":
    E_ed, S_ed, out = ed_check()
    sign = min(out, key=lambda s: abs(out[s][0] - E_ed) + abs(out[s][1] - S_ed))
    lines = [f"fermion sector sign {sign:+d} (matches ED)", "where    l    N   S'                 Kgeo'              mismatch"]
    res = {}
    for where in ("inside", "outside"):
        for l in (32, 96):
            for N in (400, 800):
                Sd, Kgd = run(N, l, where, sign); res[where, l, N] = (Sd - Kgd) / Kgd
                lines.append(f"{where:7s} {l:3d} {N:4d}  {Sd:+.10e}  {Kgd:+.10e}  {res[where, l, N]:+.4e}")
                print(lines[-1], flush=True)
    lines.append("")
    grow_reg = []; grow_tol = []
    for where in ("inside", "outside"):
        for l in (32, 96):
            a4, a8 = abs(res[where, l, 400]), abs(res[where, l, 800])
            g = a8 > a4; grow_reg.append(g); grow_tol.append(a8 > 1.5 * a4 + 1e-4)
            lines.append(f"{where:7s} l={l:3d}: |m800|/|m400| = {a8/a4:8.3f}   grows (as registered): {g}   "
                         f"(script tolerance 1.5x+1e-4: {grow_tol[-1]}; 1.5x alone: {a8 > 1.5*a4})")
    worst_ok = all(abs(v) < 0.01 for v in res.values())
    lines.append(f"\nD6 as registered: mismatch < 1 % at these points: {worst_ok}; grows when N is doubled: {any(grow_reg)}"
                 f" -> {'PASS' if worst_ok and not any(grow_reg) else 'FAIL (as worded)'}")
    lines.append(f"D6 with the script's unregistered tolerance: grows = {any(grow_tol)}")
    open(os.path.join(os.environ.get('RESULTS_DIR', HERE), "v1d_D6_as_registered.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[-7:]))
