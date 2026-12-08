# Vendored codex modules

Unchanged copies of the ten modules from the Hologram-First-Substrate `codex` workspace that `hfs_probe_size.py`
imports, directly or through each other, with their paired `.md` notes (the codex rule pairs every `.py` with a
`.md`). They were copied on 7 Nov 2026 from the read-only codex folder; the original has no version control, so
the SHA-256 checksums below are the version record. They depend only on numpy and the standard library.

Two behaviours to know about. `phase10_n14_feasibility_probe.py` uses `ctypes` only for a Windows memory counter.
Several modules write `.cache.jsonl`/`.svg` files next to themselves when their own `main()` runs; importing
them, as `hfs_probe_size.py` does, writes nothing.

| file | sha256 |
|---|---|
| `phase10_n14_feasibility_probe.py` | `e454426675d29b55279318fb619003b75405a854d5184a7c96443dd40e22087f` |
| `phase10_n14_feasibility_probe.md` | `31ac3f0740b9d76fafeae28fe7583d0f28d6e32aede5ec469f6d246fdf495bda` |
| `phase10_topk_pauli_truncation.py` | `106e0afb73000adf6dbab1b9f9cf3869c8ff36960a5c1450da780e84efbc2bdd` |
| `phase10_topk_pauli_truncation.md` | `f046fe55171b95d81477b836fc85570aa66613ba05cf76f9f5cea27920831b9b` |
| `phase12_cluster_boundary_mixed_ladder_ensemble.py` | `96dd5a022876fbcac22b0dc6537cedd3611ab55da0d64756614b9f14c7a4c5d4` |
| `phase12_cluster_boundary_mixed_ladder_ensemble.md` | `c439b37f69c15d257d6bfbda1e85069ec4a1bbdc8955b9809586a5ab6a252076` |
| `phase8_certified_regularized_otoc_rerun.py` | `58efafa5608c20ddd575f6ee0740ac71aa9e31dfd3bbc33ed4c41c93a47a5087` |
| `phase8_certified_regularized_otoc_rerun.md` | `3180f6d0c3da2c50516b5081403f0daf8a15fe80e0f76381794bae08b2f40f3e` |
| `phase8_krylov_candidate_robustness.py` | `49c84393094c18dfb09c8ceaa413c6e034b9c729941634ce2a77e6dc0fb82b1e` |
| `phase8_krylov_candidate_robustness.md` | `63fb8d3a94ea12f76fff9eb65a48f57f3d0e766e438158c525a2316a5030952f` |
| `phase8_krylov_complexity_topology_observable.py` | `257f53711241a037b9630cbf1de2b5dace8266ab1977ebace3df8784756ea846` |
| `phase8_krylov_complexity_topology_observable.md` | `d257aa93410bb36b39ea0aa3fd4c6d1b4c9bfdff16e2fb86ed8b663522f070e0` |
| `phase8_otoc_regularized_thermal.py` | `b5ddf337bd9e796646568c3de54f9dd730f588a485ed7ccaddc83c344bb9aede` |
| `phase8_otoc_regularized_thermal.md` | `d31422c14d62cc2f9acba16839eff4c6aef93c1680ee5e62fcc27fbb29e517a7` |
| `phase9_krylov_scaling_and_graph_family_expansion.py` | `d04bf21b599226fc3b3319cb33fb44a73837fbf2dadd28689b8d220158c55486` |
| `phase9_krylov_scaling_and_graph_family_expansion.md` | `ebe364f78405a20f939138304590819cd9fec8126f3db3fac11fd7c932a63843` |
| `phase9_matrix_free_liouvillian_lanczos.py` | `b3834b686c190de21b527cef43b3a38f02110851acaf1ed8cab42afddd4b78e3` |
| `phase9_matrix_free_liouvillian_lanczos.md` | `0ace879671ef94ac12852071540b7be5152880da2b6cf47ecfdfb54545d7e4a7` |
| `phase9_window_robust_alpha_extraction.py` | `359100ba935adf7854364baf4d69e649e02637bff7eeeece1b5d7d772f43d368` |
| `phase9_window_robust_alpha_extraction.md` | `4d8e8372625faf6eb7336970a1c4e4e708a0490f00ef3cba54f7998709e01a1b` |
