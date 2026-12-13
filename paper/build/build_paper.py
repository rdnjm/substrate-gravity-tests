"""Assemble the revised draft from the v12 draft plus new section files; fill %%KEY%% placeholders from numbers.json."""
import json, os, re, sys

W = os.path.dirname(os.path.abspath(__file__))
SRC, OUT = sys.argv[1], sys.argv[2]
N = json.load(open(os.path.join(W, "numbers.json"), encoding="utf-8"))
tex = open(SRC, encoding="utf-8").read()
rd = lambda f: open(os.path.join(W, f), encoding="utf-8").read()


def rep(old, new, count=1):
    global tex
    assert tex.count(old) >= 1, f"not found: {old[:80]}"
    tex = tex.replace(old, new, count)


def rep_between(start, end, new, keep_end=True):
    global tex
    i = tex.index(start); j = tex.index(end, i)
    tex = tex[:i] + new + (tex[j:] if keep_end else tex[j + len(end):])


# ---------------- abstract
rep_between("\\begin{abstract}", "\\end{abstract}", "\\begin{abstract}\n" + rd("abstract.tex").strip() + "\n")

# ---------------- introduction: list of changes
rep("\\item I include all vacuum-emission channels that the universal coefficient opens. These include the photon-producing ones, which open first.",
    "\\item I include all vacuum-emission channels that the universal coefficient opens. These include the photon-producing ones, which open first, and inelastic photon emission, $N\\to X\\gamma$, which dominates above twice the threshold energy. I compute their emission spectra and follow the resulting emission cascade.")

rep("\\item I separate results by the assumptions they need, from a model-independent threshold floor to a full mixed-composition fit.",
    "\\item I treat the direction dependence of the cubic-lattice dispersion and the choice of preferred frame explicitly (Sec.~\\ref{sec:orient}).\n\\item I separate results by the assumptions they need, from a model-independent threshold floor to a full mixed-composition fit.")
rep("I make three changes:", "I make four changes:")

# ---------------- dispersion: assumptions, orientation and preferred frame (review round 3)
rep("I return to this in Sec.~\\ref{sec:pair}.\n", "I return to this in Secs.~\\ref{sec:orient} and~\\ref{sec:pair}.\n\n" + rd("sec_orientation.tex").strip() + "\n\n")

# ---------------- pair production: cross section is a prescription (review round 3)
rep("For the cross section I take the Breit--Wheeler form evaluated at $s-\\Delta$, as in Ref.~\\cite{GalaverniSigl2008}, with $\\Delta$ the exact shift. The resulting transparency allows source photons to arrive from cosmological distances.",
    rd("sec_pair_xsec.tex").strip())

# ---------------- thresholds subsection: last paragraph -> pointer, then new emission subsection before pair production
rep_between("Above threshold, emission is fast on astrophysical scales~\\cite{GM2004}.", "\\subsection{Photon pair production}",
            "Nuclei are treated in the superposition picture: each nucleon carries $E/A$, so a nucleus emits above $A$ times the nucleon threshold. Coherent emission by the nucleus as a whole is not modelled. I keep the emitted photons, the $\\pi^0$ decay photons and the photons emitted by electrons for the photon analysis.\n\n"
            + rd("sec_emission.tex").strip() + "\n\n")

# ---------------- floor: sharpness paragraph
rep_between("The floor assumes that the threshold is sharp,", "\\section{Propagation and comparison with data}",
            "The floor assumes that the threshold is sharp, i.e.\\ that a particle above threshold sheds its excess energy before reaching us. The rates of Sec.~\\ref{sec:emission} support this: for $\\log_{10}(a/\\lP)\\ge-1.5$ a nucleon more than $10^{-4}$ above threshold loses its excess within 5\\,km. The floor is therefore sharp to better than $10^{-4}$ in energy.\n\n")

# ---------------- simulation: replacement components
rep("\\item their cooled nucleons, which are propagated with the proton runs;",
    "\\item their cooled nucleons, from the cascade tables of Sec.~\\ref{sec:emission}, which are propagated with the proton runs;")
rep("\\item the emitted photons.\n\\end{itemize}", "\\item the emitted photons, including those from $\\pi^0$ decay.\n\\end{itemize}")

# ---------------- single-species: pure-proton numbers and emission-model note
rep_between("15 of the 63 scanned pure-proton models pass.", "\\begin{figure}[t]\n\\centering\n\\includegraphics[width=\\textwidth]{paper_fig2_pair_cutoff.png}",
            rd("sec_single_update.tex").strip() + "\n\n")

# ---------------- mixed fit: results + checks
rep_between("\\subsection{Results}", "\\begin{figure}[t]\n\\centering\n\\includegraphics[width=\\textwidth]{paper_fig3_mixed_fit.png}", rd("sec_mixed_results.tex").strip() + "\n\n")
rep_between("\\subsection{Checks}", "\\section{Discussion}", rd("sec_checks.tex").strip() + "\n\n")

# ---------------- figure captions
rep_between("\\caption{Mixed-composition fit.", "\\label{fig:mixed}", rd("cap_fig3.tex").strip() + "\n")
rep_between("\\caption{Bounds on $\\log_{10}(a/\\lP)$, ordered by the assumptions they need.", "\\label{fig:summary}", rd("cap_fig1.tex").strip() + "\n")

# ---------------- emission figure after Table cool
rep("\\emph{Where emission happens.}",
    "\\begin{figure}[t]\n\\centering\n\\includegraphics[width=\\textwidth]{paper_fig5_emission.png}\n" + rd("cap_fig5.tex").strip() + "\n\\label{fig:emission}\n\\end{figure}\n\n\\emph{Where emission happens.}")

# ---------------- discussion + conclusions
rep_between("The results in Fig.~\\ref{fig:summary} are ordered by assumption rather than by strength:", "\\paragraph{Comparison with the Auger Lorentz-violation analysis.}", rd("sec_disc_list.tex").strip() + "\n\n\n")
rep_between("The main limitations are the following.", "\\section{Conclusions}", rd("sec_limitations.tex").strip() + "\n\n")
rep_between("\\section{Conclusions}", "\\section*{Acknowledgments}", rd("sec_conclusions.tex").strip() + "\n\n")

# ---------------- code availability
rep("The pseudo-data calibration uses \\texttt{12\\_toys.py} (CPU) and \\texttt{14\\_gpu\\_fit.py} (GPU), with \\texttt{13\\_toys\\_analyse.py} for the summary statistics.",
    "The emission rates and cooling tables are in \\texttt{vc\\_cool.py}, \\texttt{vc\\_cool2.py}, \\texttt{vc\\_cool3.py}, \\texttt{vc\\_inel.py} and \\texttt{vc\\_pion\\_pair.py}; the Christy--Bosted tables were generated with the authors' code \\texttt{F1F209.f}. The pseudo-data calibration uses \\texttt{12\\_toys.py} (CPU) and \\texttt{14\\_gpu\\_fit.py} (GPU), with \\texttt{13\\_toys\\_analyse.py} for the summary statistics.")

# ---------------- bibliography
rep("\\end{thebibliography}", rd("bib_new.tex").strip() + "\n\\end{thebibliography}")

# ---------------- fill numbers
missing = sorted(set(re.findall(r"%%([A-Z0-9_]+)%%", tex)) - set(N))
assert not missing, f"missing numbers: {missing}"
for k, v in N.items():
    tex = tex.replace(f"%%{k}%%", str(v))
open(OUT, "w", encoding="utf-8").write(tex)
print("wrote", OUT, len(tex))
