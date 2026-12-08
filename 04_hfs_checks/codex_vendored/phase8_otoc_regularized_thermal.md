# Phase 8 Regularized Thermal OTOC

Status: `regularized_otoc_integrable_control_warning`.

This artifact tests the regularized thermal OTOC form:

```text
F_reg(t) = Tr[y W(t) y V y W(t) y V]
y = rho_beta^(1/4)
rho_beta = exp(-beta H) / Z
```

The comparison curve used for fitting is:

```text
C_reg_shifted(t) = 2(1 - Re F_reg(t)) - C_reg(0)
```

This is still a finite small-`N` exact-diagonalization diagnostic.  It is not a
large-`N` Lyapunov exponent calculation and not a real-universe signature.

## Pre-Commitment

Before running, the committed expectations were:

```text
chain ~= ring < ladder < denser graphs
chaotic local c = lambda_L beta / (2 pi) stays below one
integrable controls give c < 0.05 or no certified exponential window
identity controls give zero/no certified growth
```

The goal was to test whether regularization removes the low-temperature
false-positive windows seen in the bare squared-commutator scan.

## Parameters

```text
topologies: chain, ring, ladder
N: 6, 8
betas: 0.5, 1.0, 2.0
chaotic seeds per point: 3
fit rule: first monotone-growth segment before 0.30 C_sat
```

The full originally planned sweep was too expensive for dense exact
diagonalization, so this artifact is the tightened certification test.

## Results

Regularization changes the topology pattern at `N=8, beta=0.5`:

```text
chain:  0.6131214623653806
ring:   0.5689783528929007
ladder: 0.5382269419971684
```

This does **not** match the pre-committed ordering `chain ~= ring < ladder`.
The earlier bare-OTOC pattern:

```text
chain < ladder < ring
```

does not survive regularization.  The topology signal is therefore not yet a
stable signature.

The main control result is more important:

```text
regularized_integrable_chain_N6 beta=1.0:
  mean bound ratio = 1.2898335809224337
  status = apparent_bound_violation_requires_diagnostics

regularized_integrable_chain_N6 beta=2.0:
  mean bound ratio = 1.6405211656400613
  status = apparent_bound_violation_requires_diagnostics
```

The identity control is clean:

```text
identity_control_N6:
  no certified growth window at all beta values
```

The non-Hermitian invalid control is also detected:

```text
hermiticity_error = 126.40654824351738
```

## Interpretation

Regularization alone does not certify the finite-size MSS comparison.

The decisive failure is not that chaotic local systems sometimes sit near or
above the bound.  The decisive failure is that integrable controls still
produce apparent exponential windows under the same fit rule.  That means the
current fitting method is still mistaking finite-size transient growth for a
chaos exponent.

Current Phase 8 status:

```text
bare OTOC: warning artifact
regularized OTOC: warning artifact
topology-aware c-pattern: not stable across OTOC definition
physical signature: still open
```

## Next Target

The next target should not be another small dense exact-diagonalization sweep.
The blocker is the chaos certificate.

Concrete next options:

```text
1. Add a chaos-certification layer:
   compare OTOC slope against level-spacing statistics, spectral form factor,
   and integrable/free controls before any MSS ratio is admitted.

2. Move to larger-N sparse/Krylov time evolution:
   avoid full diagonalization, estimate regularized OTOCs at N >= 10-14, and
   check whether integrable false positives disappear.

3. Use a model with known large-N chaos diagnostics:
   SYK-like all-to-all control as a positive MSS-calibration target, then
   compare the local substrate against that calibrated method.
```

Run:

```powershell
python .\codex\phase8_otoc_regularized_thermal.py
```

Generated plot:

```text
codex/phase8_otoc_regularized_thermal.svg
```
