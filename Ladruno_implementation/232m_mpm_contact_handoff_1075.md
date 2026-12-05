# Handoff — WP-232m (program #1075, phase 7), 2026-12-04

Draft text for a comment on #1075; the orchestrator posts it. The details are in PR #1220's body
(`Ladruno_implementation/232m_mpm_contact_pr1220_body.md`).

**State.** Draft PR #1220, branch `wp/232m-mpm-contact`. The engine, spec, oracle and gate tests
are on the branch, with Amendments 1 (K5′) and 2 (K4″) implemented. The post-amendment 5-target
build is the orchestrator's to launch. The ledger implementations fragment is `in-review`.

**What landed.**
- **The feature:** `mpm contact` rows switch mode F to a multi-velocity grid, with one field per contact body and a common field for the rest.
- **The correction:** Coulomb, in impulse form on the reduced mass. It runs only at a pair node that approaches and whose particle extents meet (K5′). The normal comes from the larger mass gradient, with `fix`-held components dropped first (K4′, K4″).
- **Refusals:** K6 and K6a refuse a step loudly. Mode A, route S and a row on a body with no particle are refused at `mpm analyze`.
- **Threads:** 1/2/4/8 threads give the same bits.
- **No rows:** the step is the existing one, bit for bit.

**Spec.** `tests/mpm_contact_interface.md` was frozen at `9534c9769`. Amendment 1 is at
`44f6b5933` and Amendment 2 at `60b8a0ef7`.

**Gates.** Most rows were measured on `32b1d5cd3`, before the amendments. Every row re-runs on the
new build for the warrant.
- **Pass:** C0 (56/56), C2, C3 separation and interpenetration, C6, C7, C8, C9′.
- **C3 restitution: miss.** It is a strict xfail under review: single-field discs rebound (e 0.944 / 0.929 at R/8, R/16), above contact's (0.918 / 0.897, pre-K5′).
- **C4:** the extent prototype gives slide ratio 1.0012 and stick 3.57e-4 m; the engine run is pending.
- **C5:** P_ratio 0.938, under diagnosis. Extent prototype at a/8: a/a_H 1.185, p0/p0_H 0.777.
- **C10:** wired; the three mutants are building.
- **C1** (T10 digests) **and C11** (`regress.py`): at the warrant run.

**Open items.**
1. C5 P_ratio 0.938: diagnosis, then the a/16 esmeralda run (`--runslow`, `LADRUNO_C5_A16=1`).
2. C3 restitution xfail: the owner's ruling on the gate's premise. Re-measure after K5′.
3. C10 mutant scores. The floors are provisional at one kill; ratchet them after the first measurement.
4. #1221, the follow-up.
5. The warrant run on one build, then C11, the ready-flip critic and `/code-review high`.

**Learned (now in the ledger).** Esmeralda's compute nodes, `node9` among them, lack the login
node's `libpython3.10`, `libgfortran` and apt MKL. A login-node `OpenSeesPy.so` fails to import in
an sbatch job until its dependencies are shipped with `LD_LIBRARY_PATH` and `LD_PRELOAD`
(quirk `WP-232m-esmeralda-compute-nodes-lack-login-node-libs`; esmeralda guide §10).

**Resume here.** Wait for the post-amendment build. Then:
1. Re-run C0 (refilled), C2, C3, C4, C6, C7, C8 and C9′.
2. Re-measure C3 restitution.
3. Score the three C10 mutants.
4. Run C5 a/16 on esmeralda with `--exclude=node1,node2,node12,node13`.
