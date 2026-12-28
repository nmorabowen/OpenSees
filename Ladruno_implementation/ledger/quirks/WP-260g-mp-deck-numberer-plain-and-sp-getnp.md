---
wp: WP-260g
title: "An OpenSeesMP deck with numberer Plain solves a different system; under OpenSeesSP getNP still reports every rank"
date: 2026-12-16
pr: "#1345"
---
### OpenSeesMP + `system Mumps` converges to a wrong answer (or OpenSeesSP to a mechanism) on a deck that splits elements by `getPID`

- **Bites:** hand-written parallel decks. (1) OpenSeesMP with `numberer Plain`: each rank numbers its own DOFs, so the distributed MUMPS matrix mixes unrelated equations. The analysis *converges* and returns garbage — on the WP-260g cantilever, 2 ranks, relative error 0.999 against serial UmfPack, no warning. (2) The same deck under OpenSeesSP: only rank 0 runs the script, but `getNP` exists there and returns the full rank count, so a `e % np == pid` element split builds half the model on rank 0 (a mechanism; the SP solve still "succeeds", with absurd displacements).
- **Workaround:** under OpenSeesMP use `numberer ParallelPlain` / `ParallelRCM` / `LadrunoParallelPlain`; under OpenSeesSP build the whole model on rank 0 and let OpenSeesSP partition it (the WP-260g deck switches with `WP260G_SP=1`). Check a new parallel deck once against a serial solve before trusting it.
- Learned 2026-12-16 (WP-260g test deck, `tests/wp260g_mumps_mixed/cantilever.tcl`).
