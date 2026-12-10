# WP-232m — MPM multi-body frictional contact (multi-velocity grid, mode F)

Program #1075, phase 7 (ADR 232 §9; §3 S7). Branch `wp/232m-mpm-contact`, base `ladruno` @
`0e34e092a`. Draft text for the PR body; the orchestrator posts it.

## Scope

- `mpm contact <A> <B> -mu <μ>` / `mpm contact -clear`: frictional rows between bodies.
- With at least one row, `Engine::advance` dispatches to the multi-velocity step
  (`SRC/domain/pattern/ladrunoMPM/LadrunoMPMContact.h`). With none, the existing serial and
  threaded steps run unchanged, bit for bit.
- Mode F (explicit) only. 2D plane strain and 3D. Bases `linear`, `gimp`, `bspline2`, `bspline3`.
- `mpm debug contact [rows | nodes | grid | record on|off]`: 16 tallies, the pair-node dump
  (`13 + 9·nd` per record) and the field-node dump (`3 + 5·nd`).
- The contact spec is `tests/mpm_contact_interface.md`. It was frozen at `9534c9769`, then
  amended twice: Amendment 1 at `44f6b5933` and Amendment 2 at `60b8a0ef7`.
- 232m-V's numpy oracle implements that spec, and never reads the C++.

## Decisions (brief K1–K10, as amended)

| | Decision |
|---|---|
| K1 | Mode F only. Mode A refuses a row at its first `mpm analyze`: implicit contact is phase 8's seam. Route S refuses a row. |
| K2 | Opt-in. With no row, the existing path runs bit for bit. A body named in a row gets its own field; every other body shares the common field. |
| K3 | Per-field P2G, folds and grid update. At a pair node, the Coulomb correction is applied in impulse form on the reduced mass. It conserves momentum and is symmetric under a label swap. |
| K3′ | Local damping acts on each field's net force after contact. |
| K3a | The conditions (`fix`, `wall`, `gridvel`) are applied again after the correction, in both projections. |
| K4′ | The normal is the larger mass gradient, out of A into B. An exact tie uses the normalized difference; a zero vector takes no correction and is counted. |
| K4″ (Am. 2) | The components a `fix` holds at the node are zeroed in both gradients before the normal is formed. |
| K5′ (Am. 1) | A node is corrected only if it approaches (strict) **and** the particle extents meet: `d = s_B − s_A ≤ 0` at `t_n`. The second projection reuses that gap verdict. |
| K6 / K6a | A node with three or more active fields, or two active fields with no row between them, is refused. The message names the node, the bodies and the step; nothing changes. |
| K7 | One gather over the node-to-entry transpose, filtered by field. Pair lists, tallies and dumps are serial, so 1, 2, 4 and 8 threads give the same bits. |
| K8 | Every field runs the same image folds, mass cutoff and conditions. |
| K9 | Tallies: Jn, Jt, and W = ½ m_r (v_rn² + red (2t − red)) (Q4). W is reported, not gated. |
| K10 | No Contract 2 change. No restart with contact (Q5): mode F refuses a save, and mode A refuses a row. `MPM_PACK_VERSION` stays 5. |

**Round-1 rulings** (`a5eaf5834`):
- Q1: `bspline3` is admitted.
- Q2: K6a.
- Q3: K3a.
- Q4: the W formula above.
- Q5: C9 is replaced by C9′.
- Q6: the mass-gradient convention.
- K4′ and K3′ as listed in the table.
- C4's set-up was fixed.
- C5 was redesigned before any engine number.

**Amendment 1 (K5′, extent gap test).**
- **Why:** pair nodes engaged 0.6–1.5 h before the surfaces met in C5, and 2.3–3.0 h early along C3's 45° line.
- **Formula:** l_p = Σ|n_a|·lp_pa; d = min over B of (x·n − l_p) minus max over A of (x·n + l_p).
- **Images:** ghost entries are reflected about the face.
- **Tally:** a 16th value, `nGapOpen`.
- **Dump:** `d` is the last column of the pair record.

**Amendment 2 (K4″).**
- **Why:** on a `fix xmin x` symmetry plane, the K4′ normal was almost horizontal and `v_rn ≈ 0`, so the plane's nodes were never corrected. The bodies overlapped there by 0.14 h.

## Gates (pre-registered; bands never widened)

All results are on engine `2b845a566` (Amendments 1 and 2 in), unless a row says otherwise.
- **Zone-A run 47454314333:** green. 5635 passed, 0 failed, 27 xfailed. The contact tests: 80 passed, 4 skipped (C5 and the FE reference run on esmeralda), 2 xfailed (C3).
- **Esmeralda job 12500**, same build (`ladrunoBuild` verified): ran C5.

| Row | Gate | Result |
|---|---|---|
| C0 | Oracle match, rel 1e-12: the 2×2 patch and two blocks closing on a 6×6 grid, μ 0 and 0.3 | Pass. 232m-V refilled the oracle for K5′ and K4″ |
| C1 | Off is bit-identical: the MPM suite, T10 digests, 1/2/4/8 threads | MPM suite green in Zone-A 47454314333. T10 digests at the warrant run |
| C2 | Two-disc impact, μ 0: momentum rel 1e-13 every step; label swap rel 1e-13 | Pass |
| C3 | Separation; interpenetration ≤ 0.5 h; restitution at R/8 and R/16 above single-field | Separation and interpenetration pass. Restitution **open** |
| C4 | Frictional slide on a deformable slab: μ 0.3 within 0.03 of 0.97678 m; μ 0.7 slide ≤ 0.01 m | Pass |
| C5 | Hertz: a and p0 within 0.10 at a/16, converging from a/8; equilibrium within 0.02 of P | a/8: P 0.992, a 1.030, p0 0.957. a/16: a 0.989, p0 1.000, and convergence holds. a/16 equilibrium (P 0.938) **open**. Bonded control, reported: a 1.41, p0 1.56 |
| C6 | 3D cube on a free block, μ 0.3: momentum rel 1e-13, interpenetration ≤ 0.5 h, threads | Pass |
| C7 | 1/2/4/8 threads bit-identical: C2, C4, C6, shuffled particles, `bspline3` C2 | Pass |
| C8 | Refusals: mode A, route S, unknown body, self-pair, μ < 0, K6, both K6a cases | Pass. "Body has no particle" cannot be reached from the command set; it stays as a guard |
| C9′ | The mode-A restart tests unchanged; a row is refused at mode A's first `mpm analyze` | Pass |
| C10 | Three mutants turn C0 red; MPM ZERO/SCALE not lowered | Pass (esmeralda job 12516, mutants built from `2b845a566`, C0 baseline 56/56): NOAPPROACH 16/56 = 0.286, NORMALFLIP 28/56 = 0.500, NOFRICTION 24/56 = 0.429; survivors are C0's oracle-only self-checks. Floors ratcheted to 0.28 / 0.49 / 0.42. ZERO/SCALE suites untouched |
| C11 | `regress.py` against the WP-253 baseline; contact overhead per particle-step | At the warrant run |
| R | K5 distance, W against KE, FE Hertz reference | Measured before K5′, on `32b1d5cd3`: K5 3.03 h at R/4; W_cum/KE0 0.31 / 0.55 / 0.94 at R/4, R/8, R/16. FE reference in `c94085ddc` |

## Open items

- **C5:** the a/16 equilibrium (P 0.938) misses its 0.02 band; a and p0 pass and converge.
- **C3 restitution:** still a strict xfail on `2b845a566`. The gate's premise is under review: single-field discs rebound rather than stick.
- **#1221:** the follow-up.
- **Esmeralda quirk:** compute nodes lack the login node's libraries. Ledger quirk `WP-232m-esmeralda-compute-nodes-lack-login-node-libs`, guide §10.

## Files

- **Engine:**
  - `SRC/domain/pattern/ladrunoMPM/LadrunoMPMContact.h` (new);
  - `LadrunoMPMCore.h`, `LadrunoMPMPattern.cpp`, `OPS_LadrunoMPM.cpp`, `LadrunoMPMImplicit.cpp`, `LadrunoMPMTwoPhase.cpp`, `CMakeLists.txt` in the same directory;
  - `SRC/Ladruno_mutation.h`.
- **Vanilla rows:** `CMakeLists.txt`, `SRC/interpreter/OpenSeesOutputCommands.cpp`, `SRC/tcl/commands.cpp`, plus the banner regeneration in `tclMain.cpp` and `PythonModule.cpp`.
- **Tests:**
  - `tests/mpm_contact_interface.md`;
  - `tests/test_ladruno_mpm_contact_engine.py`, `tests/test_ladruno_mpm_contact_gates.py` (232m-C);
  - the oracle, C0, C4, C5 and FE-reference files (232m-V).
- **Tooling:** `Ladruno_scripts/mutation_gate.py`.
- **Docs and ledger:**
  - `Ladruno_implementation/232_ladruno_mpm_guide.md`;
  - the ledger fragments (implementations `in-review`, vanilla, quirk);
  - `Ladruno_internal/02_esmeralda_linux_build_guide.md` §10.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
