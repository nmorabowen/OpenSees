# Handoff — WP-232m (program #1075, phase 7), 2026-12-04

Draft text for a comment on #1075; the orchestrator posts it. The details are in PR #1220's body
(`Ladruno_implementation/232m_mpm_contact_pr1220_body.md`).

**State.** Draft PR #1220, branch `wp/232m-mpm-contact`. The engine, spec, oracle and gate tests
are on the branch, with Amendments 1 (K5′) and 2 (K4″) implemented. The post-amendment 5-target
build is `2b845a566`. The ledger implementations fragment is `in-review`.

**What landed.**
- **The feature:** `mpm contact` rows switch mode F to a multi-velocity grid, with one field per contact body and a common field for the rest.
- **The correction:** Coulomb, in impulse form on the reduced mass. It runs only at a pair node that approaches and whose particle extents meet (K5′). The normal comes from the larger mass gradient, with `fix`-held components dropped first (K4′, K4″).
- **Refusals:** K6 and K6a refuse a step loudly. Mode A, route S and a row on a body with no particle are refused at `mpm analyze`.
- **Threads:** 1/2/4/8 threads give the same bits.
- **No rows:** the step is the existing one, bit for bit.

**Spec.** `tests/mpm_contact_interface.md` was frozen at `9534c9769`. Amendment 1 is at
`44f6b5933` and Amendment 2 at `60b8a0ef7`.

**Gates.** All on engine `2b845a566`.
- **Zone-A run 47454314333:** green. 5635 passed, 0 failed, 27 xfailed. The contact tests: 80 passed, 4 skipped (esmeralda), 2 xfailed.
- **Pass:** C0, C2, C3 separation and interpenetration, C4, C6, C7, C8, C9′.
- **C10** (esmeralda job 12516, C0 baseline 56/56): pass. NOAPPROACH 16/56 = 0.286, NORMALFLIP 28/56 = 0.500, NOFRICTION 24/56 = 0.429. Floors ratcheted to 0.28 / 0.49 / 0.42.
- **C5** (esmeralda job 12500):
  - a/8: P 0.992, a 1.030, p0 0.957;
  - a/16: a 0.989, p0 1.000, and convergence holds;
  - the a/16 equilibrium (P 0.938) is open.
- **Open:** C3 restitution, C5 equilibrium.
- **At the warrant run:** C1's T10 digests, and C11.

**Open items.**
1. C5 a/16 equilibrium: P 0.938 against its 0.02 band (esmeralda job 12500).
2. C3 restitution (strict xfail on `2b845a566`): needs the owner's ruling on the gate's premise.
3. #1221, the follow-up.
4. The warrant run on one build, then C11, the ready-flip critic and `/code-review high`.

**Learned (now in the ledger).** Esmeralda's compute nodes, `node9` among them, lack the login
node's `libpython3.10`, `libgfortran` and apt MKL. A login-node `OpenSeesPy.so` fails to import in
an sbatch job until its dependencies are shipped with `LD_LIBRARY_PATH` and `LD_PRELOAD`
(quirk `WP-232m-esmeralda-compute-nodes-lack-login-node-libs`; esmeralda guide §10).

**Resume here.**
1. The warrant run on one build: C1's T10 digests and C11's `regress.py`.
2. The ready-flip critic and `/code-review high`.
3. The C3 and C5-equilibrium rulings.
