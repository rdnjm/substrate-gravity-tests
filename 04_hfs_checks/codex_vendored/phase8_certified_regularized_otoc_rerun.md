# Phase 8 Certified Regularized OTOC Rerun

Status: `certified_regularized_otoc_sparse_extractable_rows`.

This artifact reruns the regularized OTOC only after applying the calibrated
chaos pre-gate.  It is not a physical-signature artifact.

Rules:

```text
1. If the Hamiltonian fails the chaos certificate, report lambda_L = not_extractable.
2. If the Hamiltonian is certified but has no valid fit window, report no_certified_fit_window.
3. For sector-certified rows, compute OTOC inside the certified sector using
   symmetry-adapted operators.
```

## Pre-Commitment

Before running:

```text
symmetry-broken mixed-field rows should certify most reliably
uniform symmetric rows may require sector projection
null hypothesis: no stable topology-dependent c-pattern survives
```

## Result

Extractable ratios:

```text
chain_symmetry_broken:
  lambda_L = 3.779855733447011
  c = lambda_L beta / (2 pi) = 0.3007913620761667
  R^2 = 0.9885810078955113

ladder_symmetry_broken:
  lambda_L = 5.382308683924902
  c = lambda_L beta / (2 pi) = 0.4283105161465409
  R^2 = 0.9782151457689904
```

Explicitly rejected rows:

```text
ring_uniform_sector:
  not_extractable
  reason = gate_failed_r_outside_conservative_goe_band

ladder_uniform_sector:
  not_extractable
  reason = gate_failed_r_outside_conservative_goe_band

chain_xx_integrable_control:
  not_extractable
  reason = no_usable_sector_spacing
```

Certified but no valid fit window:

```text
chain_uniform_sector:
  certified = true
  status = no_certified_fit_window

ring_symmetry_broken:
  certified = true
  status = no_certified_fit_window
```

## Interpretation

The artifact succeeds as a gated rerun:

```text
uncertified systems no longer receive fitted slopes
integrable control no longer produces fake lambda_L
sector projection and symmetry-adapted operators are enforced
```

But it does not recover a stable topology signature.

Only two rows produce ratios:

```text
chain_symmetry_broken < ladder_symmetry_broken
0.3007913621 < 0.4283105161
```

That is suggestive but too sparse.  Ring has no certified fit window, and
uniform ladder/ring fail the chaos gate.  Therefore the correct status is:

```text
post-certification OTOC fitting works
topology-dependence remains unproved
physical signature remains open
```

## Next Target

The next useful target is a small ensemble rerun:

```text
phase8_certified_otoc_disorder_ensemble.py
```

It should run several symmetry-broken disorder seeds for each topology and
report:

```text
certification rate
fit-window rate
mean c and variance among certified+fit rows
```

Only then can the program test whether the chain-vs-ladder difference is stable
or just seed-level noise.

Run:

```powershell
python .\codex\phase8_certified_regularized_otoc_rerun.py
```

Generated plot:

```text
codex/phase8_certified_regularized_otoc_rerun.svg
```
