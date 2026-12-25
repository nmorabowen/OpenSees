# WP-232n — verification plan for the FE–MPM seam (232n-V, Rounds 1 and 2)

Status: Round 1 **proposed** by 232n-V, 2026-12-16, on `wp/232n-mpm-fe-seam` @ `76236b922`; Round 2
(this revision, on the frozen interface @ `b70b9f9b1`) adds the oracle, the R5 measurement and the
decks, and folds in the freeze rulings (§0). No seam number has run: the seam C++ is not built.
The gate table N0–N13 and its bands are the brief's (`.claude/skills/ladruno-mpm/references/wp-briefs.md`,
"## 232n"), quoted, never widened; this plan only fixes the parameters the brief leaves open, and
says why for each. 232n-V never reads the seam's C++; the oracle (N0) is written from
`tests/mpm_seam_interface.md` alone, and the FE decks use only stock or fork elements through
their documented commands.

## 0a. Round 3: what the review found missing, and what was added (2026-12-23)

No band changed. No seam number has run: the seam build does not exist yet, so everything below
marked "checked" was checked without it.

| Found missing | Added |
|---|---|
| N7 and N8 decks | `n7_2d`, `n7_3d`, `n8_seam` in `tests/mpm_seam_decks.py`; N8's reference leg is the WP-244 case itself, re-run on the same build |
| Evaluators for N4 and N6 | `n4_eval`, `n6_clause1`, `n6_clause2`; also `n7_eval`, `n8_eval`, `n3_pulse_eval`, `same_after` (N10), and `n13_eval` now takes the maximum **over ties** (it took the sum, where opposite forces cancel) |
| N0 in 3D, on a 6-DOF node, N0 (ii), and from a carried state | `test_n0_oracle_cases` (the oracle's 22 cases), `test_n0_coupled_steps_against_the_oracle`, `test_n0_seamcheck_with_carried_state`, `test_n0_3d_beam_with_carried_state` |
| A multi-step run with a cell crossing | the oracle's `CROSSING` layout: a tied node at (3.06, 0.8) is pushed across x = 3 and pulled back over six steps, held by a truss, so the tie force depends on the slip it carried |
| The Round-3 refusals and the raw weight sum | `test_n9_al_in_implicit`, `test_n9_raw_weight_sum*`, `test_mpm_reset_warns_about_displaced_fe_nodes` |
| Which test each mutant must turn red | `tests/mpm_seam_mutants.py` (`MUTANTS`): registered reds, and tests that must stay green on the same build |

**One command per gate** is at the top of `tests/mpm_seam_decks.py`; `gate <N>` runs the decks,
prints the table and exits 0 / 1 / 2 for pass / miss / incomplete. The same gates run from
`tests/test_ladruno_mpm_seam_gates.py` under `LADRUNO_MPM_GATES=1`.

**N8 as registered now** (owner's Q7, interface §12 item 10): s = 0.05, 0.10 and 0.15 m; this
overrides the points, the 200 steps and the t = 210 of the N8 section below. Stage 2 runs 77 steps
of 0.002 m. A point the reference does not reach is reported as "no reference", never as a pass.

**What was checked without the seam build** (commit 1cd5d1276 of `ladruno`, no seam):

- The oracle: 307/307 self-tests. Each of six broken carry rules (g0 never or one step late
  re-captured, slip lost, support stale, λ before s, λ reset at a crossing) moves the state by more
  than 1e-3 in `CROSSING`, against a band of 1e-12.
- The oracle's soil against the engine's over five steps with cell crossings: x, F, V to 9e-16
  and σ to 6e-14.
- The soil side of N7 (stress ≤ 1e-14 E over 25 steps, every basis), N4-G (ΣR_y against the soil
  weight: −2.7e-14 at step 10) and the small N13 (control step: 2e-13).
- N4's reference has converged: B/64 to B/128 moves the settlement by 0.17 %. The same footing tied
  by `LadrunoEmbeddedNode` to an FE soil at the three rungs gives 4.5 / 2.2 / 0.95 %, so the 5 % band
  and the trend are reachable by a sound tie. N5a: FE at h = 0.25 is within 0.3 % (u) and 0.6 % (M)
  of FE at 0.0625, so risk R6 is closed.
- The DisplacementControl ladder of N8, on an FE stand-in to s = 0.06 m.

**One band that double precision cannot resolve everywhere.** In N0 (ii) with `-k auto`, K is about
1e6, so s and g (2e-5 to 5e-5) are differences of displacements of 0.1 to 0.2: round-off alone is 1e-12
to 2.3e-12 of them. The band stays 1e-12 for every field; for s, g, t and λ `state_check` also admits
4 eps max|u| (times K for t and λ), which decides only there. In `CROSSING` (K = 1e4) that floor lies
below the band. (Accepted and measured: §0b.)

**N6, clause 1, where Σ_FE is round-off (R10).** Such a step is listed and not judged only if the
residual is round-off of the individual tie forces too. A missing side is far above that and is a
miss.

## 0b. Amendment after the first build: two round-off floors (2026-12-23)

No band changed. Every number here was measured on the Windows build of `6ed69182f` (Pardiso; N8
with UmfPack).

**N2's solver tolerance is 1e-10 (absolute); the registered 1e-14 lies below round-off.** With 1e-14 no
step is accepted: the residual stops at 4.2e-11 (`linear`, matching) and 3.1e-11 (`bspline2`, offset).
The seam is not the cause. The soil alone, with no FE and no tie, stops at 1.8e-11 to 2.6e-11 in both
bases and both kinematics. Its particles are strained by about 1e-8, and F = 1 + 1e-8 is stored to
2.2e-16, so a stress carries M·2.2e-16 = 3e-11 kPa of round-off (M = 1.35e5 kPa, the constrained
modulus). The new tolerance decides nothing else: the four gated runs give the same errors, to three
digits, with 3e-11, 1e-10, 1e-9 and 1e-8, and 1e-10 is 2e-7 of a nodal load p·h. UmfPack on one thread
and Pardiso on twelve give them too.

| N2 run, max \|σ_yy + p\| / p after step | 1 | 2 | 3 | 4 (gate) | Band | |
|---|---|---|---|---|---|---|
| `linear`, matching | 1.8e-8 | 2.7e-8 | 3.3e-8 | **3.3e-8** | 1e-6 | pass |
| `linear`, offset | 1.8e-8 | 2.7e-8 | 3.3e-8 | **3.3e-8** | 1e-6 | pass |
| `bspline2`, matching | 2.7e-4 | 1.1e-7 | 7.8e-8 | **7.8e-8** | 1e-6 | pass |
| `bspline2`, offset | 3.7e-4 | 7.4e-7 | 5.7e-8 | **5.7e-8** | 1e-6 | pass |
| `linear`, non-nested (reported, R2) | 0.135 | 0.135 | 0.135 | 0.135 | none | |
| `linear`, matching, penalty (reported, R1) | 1.8e-8 | 2.7e-8 | 3.3e-8 | 3.3e-8 | none | |

Two statements of the N2 section do not hold. The error cannot fall below 1e-12: its floor is
3e-11 / p = 3e-8. And the penalty row is not a miss. Under `linear`, `-k auto` gives the end ties half the
K of the others (5.4e7 against 1.08e8), as they carry half the force, so the penalty gap is uniform and
strains nothing. R1 needs one K for every tie: with `-k 1.08e8` penalty misses (1.8e-4 at every step)
and `al` brings it to 5.7e-8. So the two `linear` rows do not test the carry of λ in N2; the two
`bspline2` rows do (matching under penalty: 2.7e-4 at every step).

**No other deck asks for less than its own floor.** Each was run with a tolerance it cannot meet, at its
first two steps and its last one, and the norm at which it stalls was read (the largest over the second
half of the iterations). N2 stays the tightest: forced through 25 iterations its norm wanders up to
1.2e-10, but the first iterate is at 1.3e-11 to 3.0e-11 (5.9e-11 in the non-nested run), so every step is
accepted at once.

| Decks | Test and tolerance | Stalls at | Tolerance / stall |
|---|---|---|---|
| N2, six runs | `NormUnbalance` 1e-10 | 1.2e-10; first iterate 5.9e-11 | 0.8; 1.7 |
| N13, small copy | `NormUnbalance` 3.9e-10 | 9.8e-11 | 4 |
| N0 (ii), `carry` | `NormDispIncr` 1e-14 | 1.2e-15 | 8 |
| N5b′ / N5c′ seam, h = 1 and 0.5 | `NormUnbalance` 1e-8 | 6.3e-10 | 16 |
| N4-Q, three rungs; N4-T | `NormUnbalance` 1e-8 | 4.2e-10 | 24 |
| N5a FE, five rungs | `NormUnbalance` 1e-8 | 4.2e-10 | 24 |
| N13, born after | `NormUnbalance` 2.4e-8 | 1.0e-9 | 24 |
| N7, six runs | `NormUnbalance` 1e-6 | 3.5e-8 | 29 |
| N5a seam, three rungs | `NormUnbalance` 1e-8 | 3.3e-10 | 31 |
| N0 (i-b), `carry_3d` | `NormDispIncr` 1e-13 | 2.0e-15 | 50 |
| N4 FE, four rungs | `NormUnbalance` 1e-6 | 2.1e-9 | 470 |
| N5b′ / N5c′ FE, h = 1, 0.5 (free head also 1/3) | `NormUnbalance` 1e-8 | 1.0e-11 | 990 |
| N8 r2, stage 1, steps 1 and 2 | `NormUnbalance` 1e-6 | 4.4e-10 | 2 300 |
| N4-G, three rungs | `NormUnbalance` 1.6e-6 | 6.9e-10 | 2 300 |
| N3, frequency; pulse under `bspline2`, and the first step at h = 0.25 of the others | `NormDispIncr` 1e-14 | 1.9e-19 | 5e4 |

Not measured: N5b′ / N5c′ seam at h = 1/3, N5c′ FE at h = 1/3, N8's stage 2 and r3.

**N0 (ii) with `-k auto`: the round-off floor is accepted, and this much of it is used.** The floor is
4 eps·max|u| for s and g, and K times that for t and λ. Of all fields of all steps, one needs it: g at step
2 of `BAR`, under both enforcements. The table gives each field at its worst step, relative to its size.

| `BAR`, K = 9.375e5, both enforcements | Error | Relative | 1e-12 of the field | Floor | Floor used |
|---|---|---|---|---|---|
| g, step 2 (the one that needs it) | 2.8e-17 m | 1.56e-12 | 1.8e-17 m | 2.0e-16 m | 14 % |
| g, other steps | 2.8e-17 m | 5.2e-13 | 5.3e-17 m | 4.0e-16 m | 7 % |
| s | 1.4e-17 m | 7.8e-13 | 1.8e-17 m | 2.0e-16 m | 7 % |
| t | 1.3e-11 kN | 3.9e-13 | 3.3e-11 kN | 1.3e-10 kN | 10 % |
| λ (`al`) | 1.3e-11 kN | 3.9e-13 | 3.3e-11 kN | 1.3e-10 kN | 10 % |

In every other N0 case 1e-12 decides alone. `state_check` now admits the floor only for a `-k auto` layout
(before, it offered it to `CROSSING` too, where it was never needed: the worst field there is at
1.2e-13). The 3D carried-state check had 1e-10 for the gap and 1e-9 for the load balance; both are 1e-12
now, and the build gives 2.9e-15 and 2.8e-16.

**A run that stops is a miss with the engine's reason**, in every gate, on the reference side too, whatever
it recorded before it stopped. Before, N2 ended in an IndexError, and N2 and N3's pulse could judge the
state of another step as if it were the last one. Two rows keep their own rule: N8 is judged at its
points (one the reference did not reach is not judged), and N6's first clause on the steps that ran
(none: "incomplete"). A record is run again when its deck has changed, not only when the build has.

**The automatic suite now holds a must-kill test for each N11 mutant** (`must_kill` in
`Ladruno_scripts/mutation_gate.py`): N7's, N6's, N0's and N13's. (Built and scored: §0d.)

## 0c. Amendment: N10's finite elements and its one solver thread (2026-12-23)

No band changed: N10 stays bit for bit. What changed is what its decks are made of and how they run.
Measured on the Windows build of `8dc594444`.

**N10's finite elements are `SSPquad`, not the stock `quad`.** With the stock quad the first row missed:
the run saved at step 30 differs from the uninterrupted one in all 30 steps that follow, by round-off (the
settlement by rel 2.0e-13; Pardiso and UmfPack, one thread). With `SSPquad` 0 of 60 steps differ. The seam is
not the cause. The stock quad keeps its Gauss points in one array for the whole process; the model command
writes them with 17 digits and the constructor that a restore uses with 15, so after a restore every quad
computes its strains one ulp away (#1268, quirk WP-285). A mesh of 3 × 3 quads with no MPM in the model
shows it alone:

| Saved and restored at step 5 of 10, no MPM | Pardiso | UmfPack |
|---|---|---|
| stock `quad` | differs from step 6 on, rel 6.0e-16 | differs from step 6 on, rel 6.7e-16 |
| `SSPquad` | bit for bit | bit for bit |

`test_n10_the_finite_elements_alone` runs this mesh in the automatic suite. Its `quad` case is a strict
expected failure that names #1268: when the stock code is fixed, the test fails and says so, and N10 can go
back to the stock quad. It excuses round-off only. N4-T is the only variant of N4 that changes; the N4 rows
themselves (Q, G) and their FE reference keep the stock quad.

**N10 runs on one solver thread.** With more, two uninterrupted runs need not agree, and then a restart
has nothing to be compared with. N4-T at h = 0.25, 60 steps, `SSPquad`:

| Steps that differ | Two uninterrupted runs | Saved at step 30 |
|---|---|---|
| Pardiso, 1 thread | 0 of 60 | 0 of 30 |
| Pardiso, 3 threads (two tries) | 57 and 58 of 60, the settlement by rel 2e-13 | 30 of 30 |
| UmfPack, 1 thread and 3 threads | 0 of 60 | 0 of 30 |

MKL reads its thread count when it starts, so the gate runs each deck in a process of its own. The small
copies in the automatic suite stay in the test's process: 60 repeats each on 1, 3 and 12 threads gave one
result per solver.

| N10 row | Result | |
|---|---|---|
| N4-T, h = 0.5, saved at step 30 of 60 | Pardiso and UmfPack, 1 thread: 0 steps differ, the end state (x, v, F, σ of 1 280 particles, the reactions) is the same | **pass** |
| N8 r2, saved at step 45 of 87 | run with WP-318 (§0e): both runs stop at step 77, steps 46 to 77 do not differ | **miss** |

The second row needs WP-318: with this branch's mode-A tangent the N8 footing stalls at step 16, before the
save. Both of its runs use `SSPquad` as well (`n8_seam_r2_SSPquad`), so neither can be the N8 gate's own
record. `gate N10` leaves this row out and ends "incomplete" (exit 2); `gate N10 --r 2` runs it.

**The decks take a solver the build has.** Pardiso where the build knows it, else UmfPack;
`LADRUNO_SEAM_SYSTEM` decides when set. The hosted Linux build has no Pardiso. Every record names its solver.

## 0d. N11 measured: the four mutants (2026-12-23)

Each mutant was built on Windows from the seam's sources of `8dc594444` and scored with
`Ladruno_scripts/mutation_gate.py` on `tests/test_ladruno_mpm_seam.py` against the sound build (101 tests
pass there). **All four are killed as registered** (`tests/mpm_seam_mutants.py`, exit 0), and Pardiso and
UmfPack kill the same tests.

| Mutant | Killed | Floor | The registered row, in numbers |
|---|---|---|---|
| `SEAMNOG0` | 20 of 101 = 0.198 | 0.19 | N7: the block is pulled back until its tied nodes leave the particles (0.65, 0.91 and 0.66 h), and the step is refused at step 7, 9 and 18 of 25 |
| `SEAMONESIDE` | 51 of 101 = 0.505 | 0.50 | N6: clause 1 reads 1.0 against 1e-10, clause 2 misses 0.744 % of the weight against 1e-6 |
| `SEAMRAWS` | 15 of 101 = 0.149 | 0.14 | N0: every case with a dropped node, 12 of 12, on its weights (0.125 in §8 B, band 1e-15) |
| `SEAMBORNREF` | 3 of 101 = 0.030 | 0.02 | N13: the first tie force is 1.2 % of the soil weight against 1e-10 |

Two things the mutants showed, and what was added for them:

- **N6 fell for another reason than the one registered.** The mutant drops the grid rows of the force but
  not of the tangent, so Newton does not converge and N4-G stops at its first step, before either clause has
  a number. The test now runs N4-G a second time with ten iterations a step and no convergence test. There
  the run ends and both clauses turn red with the numbers above. On the sound build the clauses read
  3.7e-16 and 8.6e-16 in that form.
- **Only one test could see `SEAMBORNREF`,** because only one deck births a row late.
  `test_n0_row_born_on_a_displaced_node` is the second: `seamCheck` on a tie declared after its node has
  moved must report s = λ = 0 exactly, g0 = the displacement, and P by hand to 1e-12.

**What survives, and why.** 45 tests survive all four mutants:

| Tests | Why no seam mutant can reach them |
|---|---|
| 36 of N9: refusals and warnings | the step or the command is refused, or the message is what is checked |
| N1 (2), the solver choice, the mesh without MPM | no tie in the model |
| `-k auto`, the ties record, `mpm reset`'s warning, the node that hangs free | a tie at rest or without force; the tests read K, the layout or the message |
| N10 with a carried state, penalty | it compares the binary with itself |

The rest survive one mutant and are killed by another. `SEAMNOG0` needs a second step (N0 (i) starts from
rest, where g0 is zero anyway) and a motion that strains something: in N2 on a matching mesh the FE block
goes back to u = 0 as a rigid body and the stress stays right, and N6's force balance holds wherever the
block sits.
`SEAMONESIDE` needs a force: N7 and N13 have none by design. `SEAMRAWS` needs a dropped node: with a full
support the weights already sum to one. `SEAMBORNREF` needs a late birth. None of these is a gap: each of
the four defects has at least two tests that see it in different ways.

The scores are shares of the whole file, so a new refusal test lowers all four. The floors must then be
met by tests that see the seam, not by lowering them; `must_kill` holds whatever the file grows to. The
family's ZERO and SCALE scores (§3) were not run again: the seam file is not in their suite.

## 0e. Amendment: N8 and N10's second row, run with WP-318 (2026-12-23)

**Both miss.** No band, point, deck or thread rule was changed after the numbers were seen.

| Gate | Result | |
|---|---|---|
| **N8**, r2 | 11.71 % at s = 0.15 m, against a band of 10 %; the other two points are inside it | **miss** |
| **N10, second row** (N8's deck in `SSPquad`, one solver thread, saved at step 45 of 87) | both runs stop at step 77 (s = 0.134 m) on the ladder's floor | **miss** |

The build is a local merge of this branch (`f73f02636`) with WP-318 (#1454, `c83de0131`), whose default matrix is
`mpm tangent full`. It also carries #1457, a DruckerPrager fix that acts only with H ≠ 0; H = 0 in this deck. Windows,
UmfPack. **This branch alone cannot run N8:** it stops at step 16 of 87. On the merged build the same deck with
`mpm tangent reduced` stops there too, and its 16 steps and end state equal those from before WP-318 bit for bit.
So WP-318's matrix is what lets the run finish.

**N8.** Both legs reach s = 0.154 m: the seam run in 87 steps with 332 failed attempts, the `gridvel` reference with
138.

| s (m) | q seam (kPa) | q `gridvel` (kPa) | Error | Band 10 % |
|---|---|---|---|---|
| 0.05 | 116.17 | 121.03 | 4.02 % | pass |
| 0.10 | 103.55 | 104.61 | 1.01 % | pass |
| 0.15 | 102.53 | 116.13 | **11.71 %** | **miss** |

*Threads.* Both legs ran on 3 solver threads. That is a fact of this run, not a registration: the plan asks for the
same build and BLAS configuration on both legs and names no count. The count matters. On one thread the same seam deck
stops at step 80 (s = 0.140 m), has no value at 0.15 m, and misses there for that reason.

**Where the miss comes from: the reference jumps, the seam run does not.** At s = h/2 = 0.125 m the `gridvel` footing
takes in the next row of soil nodes. The brief states this difference in model form ("Stated limit"), R7 expects it,
and WP-244 measured the same jump on this case (104.6 to 117.0 kPa). The registration avoids s = 0.125 m for it, but
the point 0.15 m lies after it.

| s (m) | 0.124 | 0.126 |
|---|---|---|
| `gridvel`, the reference | 104.78 | **114.72** |
| `gridvel`, box at 0 (diagnostic) | 104.78 | 104.72 |
| seam | 105.77 | 105.99 |

*Diagnostic only, not the gate:* the reference with its footing box at 0 instead of −h/2 takes in no row at 0.125 m. It
has the same bits as the reference up to s = 0.124 m and no jump after it. The seam run is within 4.02 % of it from
0.05 m to the end, and 0.50 % from it at 0.15 m (103.05 kPa).

**N10, second row.** The two runs stop at the same step with the same message, and steps 46 to 77 agree bit for bit.
That is not a pass: a run that stops is a miss (§0b), and steps 78 to 87 do not exist to be compared. On 3 threads
the deck finishes with either element, but this row is registered on one thread (§0c). The footing sits on a stagnating
ladder, and where such a run gives up depends on round-off in the solver library (#1107, found on this footing at r3).

**Open, for the owner, until 2026-12-25.** Either the point 0.15 m stays against this reference and N8 is a recorded miss, or another
reference or another point is registered. Two facts for that choice:

- A new registration would come after these numbers were seen. The points were moved once before, and that was before
  any N8 number.
- The box at 0 is the one WP-244 replaced (#1112), because with it the footing loses the soil as s nears h. At r2 its
  largest one-step fall of q came at s = 0.81 h; the point 0.15 m is 0.6 h.

**Decided (owner, 2026-12-25).** The point 0.15 m stays as registered, against this reference, and N8 is a recorded miss.
No other reference and no other point is registered. N10's second row was not part of this decision. It stays a miss, and open.

## 0. Round 2: the rulings, what the frozen interface settles, and what was measured

### 0.1 The freeze rulings (interface §12) and where this plan follows them

| Ruling | Effect on this plan |
|---|---|
| 1. The carried slip s, both enforcements | Risk R8 is retired by design: a penalty tie keeps K·s across steps. N4's hold steps stay in the deck as the check that it does (the settlement change over 5 holds ≈ 0). |
| 2. AL λ carried, never reset at a support change | N2 runs AL with 3 holds as planned (R1). The oracle's case D/E and N0 (ii)'s AL leg check the carry. |
| 3. `ELE_TAG_LadrunoMPMSeamTie` = 33029, files in `SRC/element/ladrunoMPMSeamTie/` | Nothing to do here. (Interface §2.1 still says `ladrunoMPMPoint/`; the ruling wins.) |
| 4. Additions: `-remove`; tie rows only under `renormalize`; user SPs/MPs/loads on grid nodes refused; fully fixed FE nodes exempt from N-K4; DisplacementControl without cutting | N13 uses `-remove` (§N13). No deck sets `mpm emptyNodes`. N13's fixed pile base node is in no row (exempt). |
| 5. s and λ not co-rotated | N7's 3D deck has rigid translation only, no spin, so the limit is not exercised by a gate. Noted, not tested. |
| 6. NeDo's reads folded in (tag order, zero-slot fill, side-effect-free `-k auto`) | N12 (reported) adds PARDISO iparm[13], iparm[6] and MUMPS's counts on one seam deck: N5b′ r1 is the natural one. |
| 7. N0 on each basis's natural support, each with one node dropped | §2 below: 2×2 / 2×2×2 for `linear` and `gimp` (a point), 3×3 / 3×3×3 for `bspline2`, plus `bspline3` 4×4×4 for nr = 198. |
| 8. N6's per-step identity on unfolded seam nodes; folded count recorded | Folded seam nodes in these decks: N2 `bspline2` (the interface corners at x = 0 and 4, within reach of the `xmin` / `xmax` roller faces); N3's `bspline2` pulse leg (the seam nodes at y = 0 and 2h sit on the `ymin` / `ymax` faces). Every other deck is `linear` or `gimp` and folds nothing. The harness records the count per deck. |
| 9. N2 nested h/6 mesh, AL | As planned (`n2_seam … mesh offset`). The non-nested 2h/3 run is kept as a reported row. |
| 10. N8's points held for the owner | Superseded: the owner re-registered them (§0a). |

### 0.2 What the frozen interface settles of S1–S13

| Q | Settled by | Answer, as this plan uses it |
|---|---|---|
| S1 | §1.1, §1.2, ruling 4 | `-free` is a row of its own; a row is deleted by `mpm seam <name> -remove` between `mpm analyze` calls, so N13 removes `pile0` and adds `pile`. `-free` on a node outside the particles is accepted (tally index 3 counts it, index 4 counts the ones that mattered). |
| S2 | §2.1, §2.2, ruling 3 | One element per FE node, tag 33029; nodes [c, a_1 … a_M] in tensor order; ID = every DOF of c, then ndm per kept grid node; nr = ndf_c + ndm·M. |
| S3 | §2.3 | Weights at x = X + u_n (committed); zero weights dropped; kept = mode-A cutoff on the nodal mass (image mass on a `fix` face); renormalised N = S/Σ_kept. B-spline folding applies to seam supports in the engine (N2 checks it); the oracle covers unfolded supports only. |
| S4 | §2.4–§2.8, rulings 1–2 | t = K(s + g) + λ with g the step increment of slip; s carried in both enforcements; AL: λ ← λ + K s at commit, never reset at a support change; P = Bᵀt, OpenSees sign. |
| S5 | §2.9, §6.2 | `-k auto`: α × the max assembled particle K0 diagonal over the kept support nodes and tied components, read once at birth, frozen. Per tie: `mpm debug seam ties`. |
| S6 | §6.1, §6.3 | `mpm debug seam` (19 doubles) and `mpm debug seamCheck <scale>` (the N0 hook). |
| S7 | §4.2, ruling 4 | Under DisplacementControl the Domain time is the solved λ; no step cutting. N8 only; held. |
| S8 | §4.1 | "Inside the particles": the FE node's cell holds particle **centres** whose mass exceeds c_m·max m_p. By that rule no deck here needs a `-free` row except N13: every untied FE node of N2–N5 lies in an empty cell row or outside the grid. |
| S9 | §2.3 item 1, §4.3 (b) | A seam node outside the closed grid box refuses the step; on the outer face it is admitted. An untied FE node outside the grid is not "inside" and is admitted. |
| S10 | §3 step 5, §7 "Base" | FE committed disp/vel/accel persist through every step, so `setNodeVel … -commit` is honoured in transient mode A; FE nodal mass has its graph slots (WP-305). Rayleigh on FE elements is not addressed; N3 uses none. |
| S11 | §9 (N6 row) | Reactions ← `reactions` + `nodeReaction` on grid tags from `mpm info gridNodeTags` and on FE nodes. |
| S12 | §3 | Seam supports and g0 captured after the particle supports and before P2G; a failed attempt re-runs 1–12 from the unchanged state. |
| S13 | §5 | Pack 8 carries rows and, per tie, K, s, λ, t_conv, g_conv. |

### 0.3 Round-2 deliverables

| File | What | Status |
|---|---|---|
| `tests/mpm_seam_reference.py` | N0 oracle: weights, gap, s, force, tangent, commit (penalty and AL), `-k auto`; `n0_cases()` (i)/(i-b); `bar_newton()` (ii); `expected_from_seamcheck(record, ndm, scale, dofs)` for the harness; `--selftest` | **249/249 checks pass**, every §8 worked example A–G to rel 1e-12 |
| `tests/mpm_seam_r5_softness.py` | R5: particle (ppc 2) against 2×2×2 Gauss on N5b′'s geometry | run, §0.4 |
| `tests/mpm_seam_decks.py` | every deck of §1 except N8 (seam decks and FE references), a Python runner, a Tcl emitter, the gate evaluators; `list` prints the run-time estimates | written; only the small FE references smoke-run (§0.5) |

### 0.4 R5, measured: the particle soil is 1–2 % softer, not 25 %

At its first step from rest, `linear` ppc-2 MPM is the trilinear hex integrated at the cells'
quarter points (ξ = ±½, weight h³/8), where `stdBrick` uses ±1/√3. One element's pure-bending
energy is 25 % lower under the quarter-point rule (checked in the script), which is where Round 1's
"up to 25 % softer" came from. The pile does not see that number, however: the soil around a
laterally loaded pile deforms mostly in low-order modes that both rules integrate nearly alike, so
the global softness is an order of magnitude smaller. `tests/mpm_seam_r5_softness.py` solves N5b′ /
N5c′'s geometry (same lattice, BCs, ties, K and Timoshenko pile; only the soil quadrature differs):

| head | h | u_head Gauss (m) | u_head particle (m) | Δu | M Gauss | M particle | ΔM |
|---|---|---|---|---|---|---|---|
| free (N5b′, M = max) | D | 6.7243e-4 | 6.8567e-4 | **+1.97 %** | 59.44 | 60.27 | +1.38 % |
| free | D/2 | 9.5320e-4 | 9.6443e-4 | +1.18 % | 66.35 | 66.61 | +0.39 % |
| free | D/3 | 1.1228e-3 | 1.1334e-3 | +0.94 % | 69.05 | 69.16 | +0.16 % |
| fixed (N5c′, M = head) | D | 3.8362e-4 | 3.8820e-4 | +1.19 % | 130.73 | 131.76 | +0.79 % |
| fixed | D/2 | 4.8910e-4 | 4.9271e-4 | +0.74 % | 150.23 | 150.86 | +0.42 % |
| fixed | D/3 | 5.4881e-4 | 5.5209e-4 | +0.60 % | 159.18 | 159.68 | +0.31 % |

**Finding.** The quadrature softness alone takes at most 2.0 percentage points of N5b′'s 10 %
head-displacement band (one fifth of it, at h = D) and at most 1.4 points of the 15 % moment
band; N5c′'s share is smaller still (1.2 and 0.8 points). It shrinks with h. It is not a
material share of either band by itself, but it is one-sided (the MPM side is always softer), so
an N5b′ miss at r1 that is positive and near the band edge has this much of its explanation
already. No re-band is proposed.

Cross-check of the measurement itself: the script's Gauss model at h = D reproduces OpenSees's
own `stdBrick` + `LadrunoEmbeddedNode` + `ElasticTimoshenkoBeam` deck (`n5b_fe`, build
`f37e2ff19`): u_head 6.7243e-4 (free) and 3.8362e-4 (fixed), M_max 59.44, to all printed digits.

### 0.5 What was run in Round 2 (nothing heavy)

- The oracle's self-test, and `bar_newton` (N0 (ii): 4–5 Newton iterations per step, residual
  ≤ 1e-10 absolute on forces of 100).
- R5 at all three rungs (numpy + SciPy sparse; r3 is 88 k DOF, ~10 min and ~3.5 GB per rule).
- Smoke runs of the light FE references through `dist\bin\OpenSees.exe` (build `f37e2ff19`, the
  main checkout's, not this branch's): `n5b_fe` r1 free/fixed, `n5a_fe` h = 1 and 0.25, `n4_fe`
  h = B/16 (settlement 2.513 mm), `n3_fe_freq` (period 6.400664 against the closed-form lumped
  Newmark period 6.400664, rel 3e-10, so `n3_discrete_period` is right). No seam deck ran.

### 0.6 Where the interface was ambiguous for the oracle (questions, and the orchestrator's answers)

Answered 2026-12-16: **Q-O1** the harness supplies the tied mask, ndm and scale; the record stays
as specified. **Q-O2** a mid-analysis birth with a pushed tangent is covered by N13 and the
critic, not N0. **Q-O3** settled by `tests/mpm_bspline_interface.md` amendment 3: "the active-node
cutoff tests its mass × 2^k (k = the `fix` faces through it)"; away from every `fix` face k = 0,
so the image mass is m_a, as the oracle reads it. (The seam interface names only
`imageCutoffMass`; tying it to that B-spline rule rests on its §2.3 citing the same mode-A mass
map, so it is an inference, not a quote.) **Q-O4** three converged load steps, as read.
**Q-O5** the N0 (ii) deck uses `-dofs 1`.

The questions as asked:

- **Q-O1.** The `seamCheck` record (§6.3) carries neither the tied components (`-dofs`) nor ndm
  nor the scale. The oracle takes all three from the harness (`expected_from_seamcheck(record,
  ndm, scale, dofs)`). Should the record carry the tied mask, so a `-dofs` row is checked from the
  record alone?
- **Q-O2.** §2.9 pushes c₀ by the committed rotation and uses the committed V_p. Every oracle birth
  is from rest (R = I, V = V₀), so that branch is not covered. Is a mid-analysis birth with
  `-k auto` (N13 uses a numeric K) meant to be inside N0, or is it left to N13 and the code review?
- **Q-O3.** §2.3 item 4's `imageCutoffMass(m_a)` is read as m_a away from any `fix` face (N0's
  stated scope). Confirm that it is the identity there.
- **Q-O4 (R11, not ruled in §12).** N0 (ii) "three Newton steps" is read as three load steps, each
  converged, compared state by state at rel 1e-12; the per-iterate comparison would need the
  oracle to reproduce D1.6's non-consistent tangent (it uses a finite-difference element tangent,
  which changes the iterates, not the converged state). Rule on the reading.
- **Q-O5.** N0 (ii)'s truss node is SP-fixed in y and tied in y (default `-dofs`): a tie on an
  SP-fixed FE DOF. Nothing in §1.3 refuses it and the oracle admits it. Confirm it is admitted (or
  the deck switches to `-dofs 1`).

Conventions used below:
- Units: kN, m, s, kPa, t/m³; plane strain thickness 1.
- `ppc n` is particles per cell **per axis** (`tests/mpm_interface.md` §5, "`ppc = n` particles per cell per axis"),
  so ppc 2 is 4 particles per cell in 2D and 8 in 3D.
- "Box" is the nmb box, `system Pardiso`; "esmeralda" is `sbatch --exclude=node1,node2,node12,node13`
  with `system UmfPack` (`LADRUNO_MPM_BENCH_SOLVER_A`). Every row names `numberer RCM`.
- Quasi-static rows use `mpm mode quasiStatic` with the user's `LoadControl` (the driver sets Δλ = Δt);
  FE loads are user `Plain` patterns on FE nodes, read on the driver's Δλ = Δt (N-K5).
- Every seam run reads `mpm debug seam` after every step, so N6's first clause is checked on every
  run below, not only on N6's own decks.

## 1. Per-gate parameters

### N2 — patch, 2D plane strain

The brief fixes: "lower half MPM (`linear`, then `bspline2` interior), upper half FE quads, tied at the
interface, uniform pressure p on top, rollers on the sides, quasi-static: σ_yy in every particle and
every FE Gauss point within rel 1e-6 of p. Run twice: FE nodes on grid nodes, and FE nodes offset by
h/3 (non-matching)."

- **Geometry.** Soil x ∈ [0, 4], y ∈ [−2, 0]; FE block x ∈ [0, 4], y ∈ [0, 2]. h = 0.5 (8 × 4 cells
  of soil). The grid is origin (0, −2), cells 8 × 6: two empty cell rows above the interface. I read
  "bspline2 interior" as "the seam lies in the B-spline grid's interior, not on a grid face", so no
  image ghost sits at the seam. The same grid serves `linear`.
- **Materials.** Soil `elastic` E_s = 1.0e5, ν_s = 0.3, ρ = 2.0 (masses feed the cutoff only; no
  gravity). FE `quad … 1.0 PlaneStrain` on `ElasticIsotropic` E_f = 3.0e5, ν_f = 0.2. The two sides
  differ on purpose: same stress, different strains, so a wrong tie shows.
- **Load.** p = 1.0e-3 kPa as consistent nodal forces on the FE top row, `timeSeries Constant`.
  Why so small: with ε ≈ p/M ≈ 1e-8, the particles move u/h ≈ 4e-8, so MPM's own large-deformation
  patch error, which is O(u/h) once the step-start weights move (risk R3), stays below the band.
- **Rollers.** `mpm fix xmin x`, `mpm fix xmax x`, `mpm fix ymin xy`; the FE side nodes `fix … 1 0`.
- **Meshes, the two runs per basis.**
  - *Matching:* FE quads h × h, every interface FE node on a grid node.
  - *Offset:* FE quads h/6 wide × h/2 tall. The interface FE nodes then sit at offsets 0, h/6,
    h/3, h/2, 2h/3 and 5h/6 from the grid nodes, so the offset-h/3 nodes are present. The mesh is
    **nested** on purpose: it contains every grid node (the kinks of the linear hat) and every cell
    centre (the knots of the node-centred quadratic B-spline). Only then does the one-pass
    node-to-grid tie pass a patch test; risk R2 gives the reason and the reported non-nested run.
- **Tie.** `mpm seam iface -nodes <interface FE nodes> -enforce al` (default `-k auto -alpha 1e3`).
  Penalty alone cannot reach 1e-6 (risk R1). The other FE nodes are named in a `-free` row if
  N-K4 counts them as inside the particles (spec question S8).
- **Staging.** 1 load step + 3 hold steps, dt = 1. Each Uzawa update shrinks the gap by about
  E/K ≈ 1e-3, so the error falls from ~5e-4 to below 1e-12 by the last hold step. (Its floor is
  3e-8: §0b.)
- **Analysis.** `constraints Plain`, `test NormUnbalance 1e-14 25` (absolute, ~1e-10 p·h), Newton.
  **Amended 2026-12-23: the tolerance is 1e-10 (§0b).**
  Particles 128. Runs: 2 bases × 2 meshes = 4, under 10 s each, box.
- **Reference.** The closed form: σ_yy = −p in every particle and FE Gauss point.
- **Measured.** σ_yy from `mpm particleData sig` (every particle) and from `eleResponse <quad>
  stresses` (4 Gauss points × every FE quad), at the last step; the gate is
  max |σ_yy + p| / p ≤ 1e-6. Reported: the same after the load step alone, and σ_xx against
  ν/(1−ν)·σ_yy on each side.
- **Reported, not gated:** the non-nested offset run (FE spacing 2h/3, `linear`) and the matching
  run under default penalty (`-enforce penalty`), the two expected misses of R1 and R2. (Under
  `-k auto` the penalty run does not miss: §0b.)

### N3 — bar dynamics

The brief fixes: "1D bar, half FE, half MPM, Newmark average acceleration, small Δt: first frequency
within 1 % of the closed form (232f's band). A pulse crossing the seam: reflected energy ≤ 5 % of
incident at h = L/64, and decreasing from L/16 to L/64."

- **Geometry, both legs.** L = 16, MPM on x ∈ [0, 8], FE on x ∈ [8, 16]. The strip is 2 cells high
  (y ∈ [0, 2h]) because a B-spline grid needs at least 2 cells per axis (232i amendment); the
  same height is used for every basis. Grid x ∈ [0, 16 + 2h], so every FE node is inside it
  (spec question S9). E = 100, ν = 0, ρ = 1 on both halves, so c = 10 and the composite bar is
  uniform: the closed form holds exactly.
- **FE half.** `quad … PlaneStrain` with ρ = 1 (FourNodeQuad lumps its mass, matching MPM's lumped
  mass), element size h; every FE node `fix … 0 1` (rollers); the far end x = 16 free. The MPM
  side: `mpm fix xmin x`, `mpm fix ymin y`, `mpm fix ymax y`.
- **Tie.** The two FE nodes at x = 8 in one row, default `-k auto -alpha 1e3 -enforce penalty`;
  the other FE nodes in a `-free` row if N-K4 needs it.
- **Integrator.** `integrator Newmark 0.5 0.25`, `test NormDispIncr 1e-14 30`, Newton.
- **Frequency leg (gate: 1 %).** `gimp`, ppc 2, h = L/32 = 0.5 (64 particles). The first-mode initial
  velocity v = v₀ sin(πx/2L) on particles (`mpm particleVelocity`) and on FE nodes (`setNodeVel …
  -commit`; spec question S10). v₀ = 0.1 h ω₁, so no particle leaves its cell. Δt = T/1000 = 0.0064
  with T = 4L/c = 6.4; 2500 steps (≈ 2.5 periods). Measured: the period from linearly interpolated
  zero crossings of the FE tip node's u_x, averaged over two full periods. Reference:
  T = 4L/c = 6.4, plus a numpy lumped-mass Newmark bar of the same discretisation for the
  discrete gap (as 232f's `bar_discrete`). Runtime under a minute, box.
- **Pulse leg (gate: ≤ 5 % at L/64, decreasing).** Rungs h = L/16, L/32, L/64 (1, 0.5, 0.25). The basis
  is **`bspline2`** for the gate, and `linear` / `gimp` are reported. Why: under `linear` and `gimp`
  at small amplitude, the MPM half is exactly the lumped linear FE bar, so the coupled system is
  a uniform bar with a penalty spring at the seam. Its reflection is ~(ωZ/2K)² ≈ 1e-8, and the
  "decreasing" trend would then be round-off (risk R4).
  - *Initial state:* a right-going Hann pulse of width w = L/4 on x ∈ [3L/16, 7L/16] = [3, 7]:
    u₀ = A·½(1 − cos 2π(x − 3)/w), ε₀ = u₀′, peak strain 1e-4. The particle initial stress is
    σ₀ = E ε₀ (per-particle initial stress, the cases grammar's `particle … s`), and
    v₀ = −c ε₀. The FE half starts at rest.
  - *Δt* = 0.1 h/c, so the step count is 3.125 L/h (200 steps at L/64).
  - *Measured at t_m = 5L/(16c) = 0.5,* when the pulse's tail has just crossed the seam. Reflected
    energy is the left-going characteristic energy in the window x ∈ [L/4, L/2], the only
    region a seam reflection can occupy by t_m: E_ref = Σ_p m_p (v_p + c ε_p)²/4, with
    ε_p = σ_xx,p/E. The initial discrete pulse's own spurious left-going part has reflected off
    x = 0 into [0, L/8] by then, outside the window, and the incident pulse's dispersive tail is
    right-going, so the split excludes it. The incident energy is
    E_inc = Σ_p m_p (v_p − c ε_p)²/4 at t = 0.
  - The gate: E_ref/E_inc ≤ 0.05 at L/64, and the three ratios strictly decrease.
    Reported: the transmitted energy in the FE half and the balance E_ref + E_trans against
    E_inc. Runtime seconds, box.

### N4 — rigid footing, plane strain

The brief fixes: "FE quad footing (E_f = 1e3 E_s), width B, rough tie, on an elastic MPM layer 4B deep
and 10B wide, uniform load: settlement within 5 % of a fine pure-FE model of the same geometry (soil
and footing in FE, h/4) at the finest of B/h = 4, 8, 16; the error does not increase across them.
Reported: the 3D circular footing against Boussinesq's rigid punch, s = P(1 − ν²)/(2aE), as context."

- **Geometry.** B = 2; a half model with the symmetry plane at x = 0 (10B wide = 20 m becomes
  x ∈ [0, 10]); layer y ∈ [−8, 0] (4B). The footing is FE quads on x ∈ [0, 1], y ∈ [0, 0.5], with
  the mesh equal to the grid's h, so the base nodes lie on grid nodes at s = 0. The grid is origin
  (0, −8), cells (10/h) × (8/h + 2): two empty rows above the surface.
- **Materials.** Soil E_s = 1.0e5, ν_s = 0.3, ρ = 2.0 (masses only). Footing E_f = 1.0e8 (= 1e3 E_s),
  ν_f = 0.2, weightless.
- **Basis.** `gimp`, ppc 2: the basis of every footing case (232f / 232j L4 / WP-244), so N4 is the
  elastic precursor of N8 on the same basis.
- **BCs.** `mpm fix xmin x`, `xmax x`, `ymin xy`; FE nodes at x = 0 `fix … 1 0`.
- **Tie.** `mpm seam footing -nodes <base nodes>`, defaults (penalty, `-k auto -alpha 1e3`). The
  default path is tested here, because the 5 % band is far above the penalty error, about
  E/K ≈ 1e-3. The other footing nodes go in a `-free` row if needed.
- **Load.** q = 100 kPa uniform on the footing top (consistent nodal forces). `timeSeries Path`
  0 → 1 over t ∈ [0, 5], then constant. 5 load steps + 5 hold steps, dt = 1. Settlement
  s ≈ q B (1 − ν²)/E_s ≈ 2 mm, so the strain is ~1e-3 and the finite-strain MPM against the
  small-strain FE differ by ~0.1 %.
- **Rungs.** B/h = 4, 8, 16 → h = 0.5, 0.25, 0.125; particles 1 280, 5 120, 20 480.
- **Analysis.** `constraints Plain`, `test NormUnbalance 1e-8 25`, Newton.
- **Measured.** The settlement is −u_y of the FE footing node at (0, 0), at the end of the load
  (step 5). The gate is |s − s_FE|/s_FE ≤ 0.05 at B/h = 16, and the error is non-increasing
  over 4 → 8 → 16. Reported: the change over the 5 hold steps, which should be ≈ 0 (it isolates
  risk R8, a penalty tie force that is not carried between steps).
- **Reference (FE deck, §5).** Soil and footing both quads, the same half domain, BCs and load.
  The footing shares its base nodes with the soil, which is the bonded (rough) limit. The mesh
  is h_FE = B/64 (h/4 of the finest rung), linear static, one step. I also run h_FE = B/16, B/32
  and B/128 before any MPM number, to show the reference has converged: the B/64-to-B/128 change
  must be well below 5 %, or the row is reported as ill-posed.
- **Runtime.** MPM r3 about 2–4 min; FE B/64 (82k quads) under a minute. Box.
- **Variants** used by other rows, with the same geometry:
  - **N4-G** (N6): ρ_s = 2.0, ρ_f = 2.4, g = 9.81, no q. Particle gravity through the case's
    `gravity` with `series linear 5`; FE weight as lumped nodal loads in a `Plain` pattern on a
    `Path` series equal to the host series. 5 ramp + 5 hold steps,
    `test NormUnbalance 1e-9·W 30`.
  - **N4-T** (N10 restart, N12 rows): `Newmark 0.5 0.25`, Δt = 0.005, q ramped over 0.1 s then
    held, 60 steps; the database is saved at step 30.
    **Amended 2026-12-23: the footing is `SSPquad`, one solver thread (§0c).**
- **3D context (reported).** A quarter model, a = 1 (B = 2a), layer 8 deep, 10 × 10 in plan,
  `gimp`, h = a/2 (51 200 particles). The footing is a disc of `stdBrick`, 0.5 thick, E_f = 1e3
  E_s, meshed by a concentric square-to-disc map. It is non-matching on purpose, so it is the
  first 3D test of generic seam weights. P = q π a²/4 on the quarter. Reported:
  s / [P(1 − ν²)/(2aE_s)], which should sit below 1, because the layer is finite (4B deep, rigid
  base). Esmeralda, about 15–30 min.

### N5a — embedded wall, plane strain

The brief fixes: "An elastic beam (per unit width) embedded along a vertical line in elastic MPM soil,
horizontal load H at a free head: head displacement within 5 % and maximum moment within 10 % of the
pure-FE reference (the same beam tied by `LadrunoEmbeddedNode` into an FE quad soil, fine mesh), at the
finest of three resolutions."

- **Geometry.** Wall on x = 0, head at the surface y = 0, toe at y = −8 (L_w = 8). The soil box is
  x ∈ [−16, 16], y ∈ [−16, 0] (2 L_w each side and below), full model. The grid has origin
  (−16, −16) and 2 empty rows above. The wall lies on a grid **node line**, the same at every rung
  and in the FE reference.
- **Wall.** `ElasticTimoshenkoBeam` 2D (ndf 3), E_w = 3.0e7, ν_w = 0.2 (G = 1.25e7), t = 0.5 per unit
  width: A = 0.5, I = t³/12 = 1.0417e-2, A_v = 5A/6. The rectangle's shear coefficient is 5/6, where
  N-K10's 0.9 is for the circular pile. Beam nodes at every grid row (spacing h).
- **Soil.** E_s = 5.0e4, ν_s = 0.3, weightless (ρ = 2.0 for masses). `mpm fix xmin x`, `xmax x`,
  `ymin xy`.
- **Basis.** `linear`, ppc 2. With the wall on a node line, each wall node then carries one weight
  of 1, which is the reference's tie. `bspline2` would smear the line over three columns, a
  model-form gap of order h/L inside a 5 % band.
- **Tie.** `mpm seam wall -nodes <wall nodes> -k <K>` with K = 1e3·E_s·h. The **same numeric K**
  is used in the FE reference, so the two sides differ by nothing in the penalty.
- **Load.** H = 100 kN/m in +x at the head, `timeSeries Linear`, 1 step, dt = 1.
  `test NormUnbalance 1e-8 25`.
- **Rungs.** h = L_w/8, L_w/16, L_w/32 = 1, 0.5, 0.25; particles 2 048, 8 192, 32 768. Runtime
  under 3 min in all, box.
- **Measured.** Head u_x (`nodeDisp`). The maximum moment is max |M| over the beam element ends
  (`eleResponse … localForce`, the moment components). Both are at the finest rung; the other
  rungs are reported.
- **Reference (FE deck, §5).** The same wall and box. The soil is `quad … PlaneStrain` at
  h_FE = L_w/128 = 0.0625 (131 072 quads), the beam meshed at h_FE, and each beam node tied by
  `element LadrunoEmbeddedNode <t> <beamNode> -host <quad> -shape <4 weights> -k <K>`.
  K = 1e3·E_s·h_FE, so its penalty error matches the MPM run's relative error. Before any MPM
  number, the same deck runs at h_FE = 1, 0.5, 0.25, 0.125 and 0.0625. If FE at 0.25 is not
  within 5 % / 10 % of FE at 0.0625, the gate cannot be reached by a sound discretisation at
  that rung, and I report it as ill-posed (risk R6), the 232j L3 admission rule's logic.
- Reported alongside: the numpy quadrature-gap diagnostic of risk R5 at all three rungs.

### N5b′ / N5c′ — laterally loaded pile, 3D, beam nodes, matched resolution

The brief fixes: "A 3D elastic `ElasticTimoshenkoBeam` pile (6-DOF nodes; translations tied, rotations
free, the head's twist restrained) on a vertical line in elastic MPM soil, `linear` basis, free head,
lateral head load. The reference at each rung is pure FE at the **same h**: the same pile tied by
`LadrunoEmbeddedNode` into `stdBrick` soil whose mesh is the MPM grid (aligned), so both sides use the
same trilinear tie weights. At **each** of three rungs (h = D, D/2, D/3, pile on a cell-centre line),
head displacement within 10 % and maximum moment within 15 %." N5c′: "the head rotations fixed: head
displacement within 10 % and head moment within 15 % at each rung."

- **Pile and soil: PB-R2's materials, a smaller box.** D = 1.0, L_p = 5 (R2's P5); E_p = 3.0e7,
  ν_p = 0.2 (G = 1.25e7). A = π/4, I_y = I_z = π/64, J = π/32, A_vy = A_vz = 0.9 A (N-K10). Soil
  E_s = 5.0e4, ν_s = 0.3, weightless (ρ = 2.0). H = 100 kN in +x at the head (z = 0).
  - *Why these values.* D = 1 puts the three rungs at h = 1, ½, ⅓, the mesh sizes of the Habitat
    FE pile study (`Plan/phase8/models/n5_pile_fe/`, whose runtimes then carry over). PB-R2's
    materials keep the two campaigns comparable.
  - *Why the box is smaller than PB-R2's.* The SPEC box (20 × 20 × 15) at h = ⅓ is ~1.3 × 10⁶
    particles. N5b′ compares at matched resolution, so it needs no SPEC box.
- **Box.** Half-width W = n_x h/2 with n_x = 2·round(5/h) + 1 (odd, so x = y = 0 is a cell-centre line):
  W = 5.5, 5.25, 5.1667. Depth Z = 10 = 2 L_p. Grid origin (−W, −W, −Z), cells (n_x, n_x, Z/h + 1):
  one empty layer above z = 0, so the head is not on a grid face (spec question S9).
  Particles (ppc 2): 9 680, 70 560, 230 640.
- **Pile nodes.** At every grid z-plane from 0 to −L_p, so the tie weights are ¼ on the four nodes of
  that plane, identical to the FE deck's `-shape 0.25 ×4`.
  `geomTransf Linear 1 1 0 0`. Free head (N5b′): `fix <head> 0 0 0 0 0 1`. Fixed head (N5c′):
  `fix <head> 0 0 0 1 1 1`.
- **BCs.** `mpm fix xmin x`, `xmax x`, `ymin y`, `ymax y`, `zmin xyz`. The FE deck fixes the same
  node sets.
- **Tie.** `mpm seam pile -nodes <pile nodes> -k <K>`, K = 1e3·E_s·h, the same numeric K as the FE
  deck's `LadrunoEmbeddedNode -k`.
- **Analysis.** Quasi-static, 1 step, dt = 1, `timeSeries Linear`, `test NormUnbalance 1e-8 25`,
  Newton, `constraints Plain`.
- **Measured.** Head u_x (`nodeDisp <head> 1`). Maximum moment: max over pile elements and both ends
  of max(|M_y|, |M_z|) from `localForce` (the study's extraction). Head moment (N5c′): element 0,
  end i. Each is compared to the FE deck at the same rung.
- **Reference (FE deck, §5).** The Habitat `pile_fe.tcl`, re-written as a test deck (it is not edited):
  `ElasticTimoshenkoBeam` in place of `elasticBeamColumn`, D = 1, this box, the soil `stdBrick`
  on exactly the MPM grid's node lattice restricted to z ≤ 0, and the ties of the line variant
  (`ring 0`).
- **Runtime.**
  - FE: r1 and r2 on the box in seconds; r3 (28 830 bricks) under 2 min.
  - MPM r1: about 1 min, box.
  - MPM r2: about 10 min, which is borderline, so esmeralda.
  - MPM r3: 230 k particle elements, ~95 k DOF, an estimated 3–6 GB and 15–40 min with UmfPack,
    esmeralda.
  - N5c′ doubles the MPM runs.
- Reported alongside: the numpy quadrature-gap diagnostic (R5) at r1 and r2, and N12's rebuild
  share on N5b′ r2.

### N6 — equilibrium

The brief fixes: "Every step, Σ tie force on the FE side + Σ on the grid side = 0 to rel 1e-10. N4 under
gravity, quasi-static end state: the support reactions balance the FE and particle weight to rel 1e-6."

- **First clause.** It is checked on every step of every seam run above (N2–N5c′, N7, N8, N13) from
  `mpm debug seam`, as |Σ_FE + Σ_grid| / |Σ_FE| ≤ 1e-10 per row. Where |Σ_FE| is at round-off
  relative to the individual tie forces (N7, where every force is ≈ 0), the step is listed as
  degenerate with both sums printed (risk R10); the band is not changed.
- **Second clause.** On N4-G (§N4) at r1, r2 and r3. W = Σ_p m_p g (from `mpm particleData m`) +
  Σ FE nodal weight loads. The reactions are Σ R_y over the grid nodes of the `ymin` face (spec
  question S11) plus every FE SP reaction (`reactions`, `nodeReaction`). The gate is
  |Σ R_y − W|/W ≤ 1e-6 at the last hold step. This clause does not read the seam's own debug
  output, so SEAMONESIDE (§3) cannot hide from it.

### N7 — cell crossing

The brief fixes: "A combined elastic FE + MPM model translated rigidly by prescribed motion through
several cells: every stress stays below 1e-8 E, and every gap below 1e-10 h, while FE nodes change
cells."

- **2D deck.** The N2 geometry, matching mesh, at h = 0.5, in a grid of 18 × 16 cells with
  origin (−1.5, −3.5): room for the 3.25 h × 1.7 h travel plus `bspline3`'s 2h support. The whole model is driven by one `mpm gridvel move box <grid lo> <grid hi>
  v 0.065 0.034 start 0`, which covers every real and ghost node, both components, at
  Δ = (0.13 h, 0.068 h) per step, quasi-static, dt = 1. 25 steps carry it 3.25 h in x and 1.7 h in y;
  the step is chosen so that no FE node starts a step exactly on a grid line. The FE
  nodes have no SP, so they follow through the ties alone. `constraints Transformation`, because a
  gridvel is a non-homogeneous host SP (232f amendment). Bases: `linear`, `gimp`, `bspline2` and
  `bspline3`, every shipped basis (the stencil changes most here).
- **3D deck.** A soil block 3h × 3h × 2h (h = 0.5) with a vertical `ElasticTimoshenkoBeam` (6-DOF
  nodes) inside it on a cell-centre line, tied at every node, the top node `fix … 0 0 0 0 0 1`
  (the twist mode, N-K10). The same gridvel drive in 3D, Δ = (0.13, 0.068, 0.041) h per step,
  `linear` and `bspline2`. This is the only gate that re-points a 6-DOF seam node.
- **Materials.** Soil E = 1.0e5, ν = 0.3; FE E = 3.0e5, ν = 0.2; beam as N5b′ scaled to D = 0.2.
- **Measured, per step.**
  - Stress: max |σ| over particles and FE Gauss points (`stresses`; the beam's `localForce`
    divided by its section).
  - Gap, two ways: the seam's own max|g| from `mpm debug seam`, and an **independent** gap,
    max over FE nodes of |u_FE(t) − d(t)| with d(t) the prescribed translation. The second
    cannot be fooled by the seam's own report.
  - The gate: stress < 1e-8 E_s and both gaps < 1e-10 h at every step; the harness also checks
    that every FE seam node changed its support at least twice.
- **Runtime.** Seconds each, box.

### N8 — large deformation

The brief fixes: "The WP-244 rough footing deck (DruckerPrager, `track y`), the `gridvel` footing replaced
by a stiff FE footing driven by `DisplacementControl` on an FE node: footing load within 10 % of the
`gridvel` run at s/B = 0.05, 0.1 and 0.2, at r2. Reported: r3." **The points are now s = 0.05, 0.10 and
0.15 m (§0a); where this section says otherwise, §0a holds.** Result: a miss at 0.15 m (§0e).

- **The deck.** "The WP-244 rough footing deck" is `footing_mildcone_r2_al` in
  `tests/mpm_antilocking_cases.txt`, with WP-244's −h/2 lead already in it (`gridvel footing box
  -0.25 -0.125 1.0 1.0e9 v 0.0 -0.002 start 10.0 track y`). Everything else is kept from that
  deck: `gimp`, ppc 2, h = 0.25, the half model of 12 × 6, the DP material line, the surcharge
  `pforce`, the stage-1 `series linear 10`, `antiLocking fbar` and the K6 ladder.
- **The footing.** FE quads on x ∈ [0, 1] (B/2), y ∈ [0, 0.5], with the mesh equal to h, so the base
  nodes lie on grid nodes at s = 0. E_f = 1e3 × E_soil = 4.5e7 (E_soil = 9KG/(3K + G) = 4.5e4),
  ν_f = 0.2, weightless. FE nodes at x = 0 `fix … 1 0` (symmetry).
- **Tie.** `mpm seam footing -nodes <base nodes>`, defaults; the other footing nodes in a `-free` row.
  The footing is present and tied from t = 0, riding the uniform surcharge stage. The variant
  with the row born at t = 10 (N-K9's path) is reported.
- **Staging.**
  - Stage 1: t ∈ [0, 10], `LoadControl`, 10 steps.
  - Stage 2: `integrator DisplacementControl <top node at x = 0> 2 -0.002`, 200 steps
    (s = 0.4 m), on the same ladder.
  - The reference pattern is a uniform 1 kPa on the footing top, on a `Path` series that is 0
    until t = 10 and then linear, so q = λ − 10 if the Domain time follows the DisplacementControl
    λ (spec question S7). The same q is read independently as −Σ_FE tie force (y) / (B/2).
- **Reference.** The gridvel run of the same deck, re-run on the **same build and BLAS
  configuration** as the seam run, extended to t = 210 (s = 0.4 m). That record is tied to its
  build (`Ladruno_implementation/244_mpm_footing_track.md`: the stop "depends on the MKL the
  module links"). Its q is `mpm condForce footing` / (B/2).
- **Measured.** q at s = 0.1, 0.2, 0.4 m (s/B = 0.05, 0.1, 0.2), linearly interpolated in s on both
  runs. The gate is |q_seam − q_gridvel|/q_gridvel ≤ 0.10 at each.
- **Runtime.** The 232j/WP-244 L4 r2 extension took 849 s for 136 steps on the box
  (`tests/data/mpm/wp244/f3_l4_r2_ext_lead0.5.json`, `wall_s`). Seam run plus reference re-run at
  200 steps is ~40 min, so esmeralda with UmfPack, both legs. r3 is reported, also on
  esmeralda, at 1–3 h.
- See risk R7 before reading any N8 number.

### N13 — born after a stage

The brief fixes: "Gravity K0 stage on elastic MPM soil with a 3D pile present and untied (marked `-free`),
then the seam row added: the tie forces at its first step are below 1e-10 of the soil weight, and the
K0 stress state is unchanged to rel 1e-10. The same model with the row present from the start is
reported (the R3F squeeze), not gated."

- **Geometry.** N5b′ r1 (h = D = 1, `linear`, ppc 2, box W = 5.5, Z = 10). The pile runs the **full depth**
  (z = 0 to −10), and its bottom node is fixed in all 6 DOF on the base, so the untied pile is
  supported (an unsupported untied pile is singular).
- **Stage 1.** Soil ρ = 2.0, g = 9.81 (`gravity`, `series linear 5`). The pile is loaded at the head
  by P = −500 kN axial (a `Plain` pattern on the same ramp), so it **has displaced** (≈ PL/EA ≈ 2e-4 m)
  when the row is born. A pile held at zero displacement would leave SEAMBORNREF invisible (§3).
  All pile nodes are in `mpm seam pile0 -nodes … -free`.
- **Ramp and hold.** 5 ramp steps, then hold steps until the max particle-stress change over one
  hold step is ≤ 1e-12 relative (at most 30). Mode A re-projects every step, and a hold step's
  step-start residual is O(Δu/h), so the holds converge geometrically, not in one.
  `test NormUnbalance 1e-12·W 40`.
- **Birth.** `mpm seam pile -nodes <pile nodes> -k <1e3·E_s·h>` (the `-free` row removed, or the
  nodes moved, per the spec, S1), then **one** step with no load change.
- **Measured.**
  - (a) the tie forces at that step, max over ties of |t| from `mpm debug seam` and the per-tie
    query (S5), against 1e-10 × W_soil, with W_soil = Σ_p m_p g;
  - (b) max_p ‖σ_p,after − σ_p,before‖ / max_p ‖σ_p,before‖ ≤ 1e-10.
- **Control.** The same one step with no row added, to show the hold has converged; if the control
  itself moves σ by more than 1e-10, the gate is ill-posed (risk R9), reported as such.
- **Reported.** The row present from t = 0, which shows the R3F squeeze as the extra pile-axis
  shear and moment after stage 1.
- **Runtime.** 9.7 k particles, ~40 steps, ~5 min, box.

## 2. N0 — the oracle (`tests/mpm_seam_reference.py`)

**Round 2, as built** (this replaces the Round-1 proposal below where they differ):

- **(i) / (i-b), `n0_cases()`.** Grid origin 0, h = 1; one `mpm particle` at every non-emptied
  cell centre (V₀ = h^ndm, ρ = 1, l_p = h/2, ElasticIsotropic E = 1000, ν = 0.25); one FE node, no
  load, no SP; `mpm seam s -nodes <it> [-dofs …] -k 1e6 | auto`; then `mpm debug seamCheck 1e-3`
  before any step (birth at rest: g0 = 0, s = λ = 0). Each case lists its inputs and the expected
  lattice ids, raw S, N, K, P and Kmat.
  - 2D, FE node at (2.37, 2.39) in a 4 × 4 grid: `linear`, `gimp` (a point) and `bspline2`, each
    full and with node (3, 3) dropped (its four cells emptied; raw weight 0.144 / 0.150, so
    `SEAMRAWS` moves P and K by more than 10 %); `linear` also under `-k auto`.
  - 3D, FE node at (2.37, 2.39, 2.22) in a 4 × 4 × 4 grid: the same three bases, full and with
    node (2, 2, 2) dropped (its eight cells emptied; raw weight 0.30 / 0.26); `linear` with the
    drop under `-k auto` (K = 8.75e5; the full 3D layout would resolve to exactly 1e6, the numeric
    cases' K, and prove nothing).
  - (i-b): a 2D beam node (ndf 3) under `linear`, under `bspline2` with the drop, and under
    `linear -dofs 2`; a 3D beam node (ndf 6) under `linear`, `gimp` with the drop, `bspline2`,
    and `bspline3` in a 6 × 6 × 6 grid at (3.37, 3.39, 3.22): M = 64, nr = 198, §7's maximum.
  - Each support is the basis's natural one (ruling 7), and each `*_drop` case drops exactly one
    support node (asserted).
- **(ii), `bar_newton()`.** Changed from Round 1, which had the tie weights wrong (½ on (4, 0) and
  (4, 2) is not what a node at (4, 1) gets with h = 1). Grid origin (0, 0), h = 1, cells (5, 2),
  `linear`; body box [0, 4] × [0, 2], ppc 2 (32 particles), E = 1000, ν = 0, ρ = 1; `mpm fix xmin
  x`, `ymin y`, `ymax y`. FE: 5 nodes at x = 4 … 8, y = 1, each `fix … 0 1`; 4 `truss` A = 2 on
  `uniaxialMaterial Elastic 1000`. `pattern Plain` on `timeSeries Path -time {0 1 2 3} -values
  {0 1 1.5 3}`, `load 5 -33.333… 0`. `mpm seam bar -nodes 1 -dofs 1` (x only, so no tie lands on the SP-fixed y component:
  the answer to Q-O5; default `-k auto`, penalty; and
  `-enforce al`). `integrator LoadControl 1`, `mpm analyze 1 1.0` three times. The tie is born on
  node (4, 1) alone (M = 1, x on the node), and from step 2 on the node sits in cell 3 with M = 2,
  so the support changes and g0's re-capture matters. K resolves to 9.375e5. The unequal load
  increments matter under AL: with a linear series the Uzawa kick λ + K s equals the next load
  increment exactly, g = 0 from step 2, and a wrong λ carry could hide. Compared after each step at
  rel 1e-12: particle x, F, σ, V; FE displacements; the tie's support, g, t, s, λ.
- **The harness hook `seam_check(case)`** (the name and contract `tests/test_ladruno_mpm_seam.py`
  calls): from the case's deck (basis, grid, `-ppc 1` boxes, FE node, ndf, K, tied, scale) it
  computes its own ids, N (M × ndm, node-major), P and Kmat; only g0, s and λ, the tie's carried
  state, are read from the engine's record. A thin adapter over the functions below.
- **The record hook.** `expected_from_seamcheck(record, ndm, scale, dofs=None)` parses the flat
  §6.3 record, recomputes P and Kmat from its own N, g0, K, s, λ, and returns the relative errors
  and whether every untied / rotational row and column is exactly 0.0.
- **Self-test.** `python3.12 tests/mpm_seam_reference.py --selftest`: §8 A (both `linear` and
  `gimp`), B, C (with ndf 6 and `-dofs 2`), D (AL and penalty, commit), E (the crossing, the Uzawa
  kick and SEAMNOG0's +1000), F (`-k auto` 1.6e6 and 1.2e6), G (B-spline products, the drop); for
  every N0 case the partition of unity, exact zero rows, square nr, the record round trip, dP/du =
  K by central differences, SEAMRAWS's visibility; nr = 198; and the bar's equilibrium (tie force
  = applied load, grid side = −FE side) under both enforcements. 249 checks, all pass (229 + the `seam_check` adapter on the harness's five §8 decks).

**Round 1's proposal** (kept for the record):

The brief fixes: "(i) the tie's force and tangent for one FE node in a 3×3 support under `linear`, `gimp`
(as a point) and `bspline2`, with one support node dropped and the weights renormalised; (i-b) the same
tie on a 2D beam node (ndf 3) and a 3D beam node (ndf 6): the matrix is square over all node DOFs, and
the rotational rows and columns are exactly zero; (ii) three Newton steps of a 1D bar, half FE
(trusses), half MPM, tied at one node. The C++ matches each to rel 1e-12."

**Module layout.** numpy only; it reads nothing under `SRC/`.
- `basis1d(kind, r, h, lp=0)` and `weights(kind, x, origin, h, ndm)` for `linear`, `gimp`, `bspline2`
  and `bspline3`, written from the published formulas (`tests/mpm_interface.md` §4,
  `tests/mpm_bspline_interface.md` §1). They are self-checked against the frozen `shape1d` /
  `shape` values in `tests/mpm_cases.txt` and `tests/mpm_bspline_cases.txt`. An FE node takes
  l_p = 0 (N-K2).
- `p2g_mass(particles, kind)`, `kept(m_a, cutoff=5e-2, face_factor)` and `renormalise(S, kept)`
  (S′ = S/ΣS over kept, the 232f rule), with the B-spline face rule (m_a × 2^k on `fix` faces,
  232i) if the spec says it applies to seam supports.
- `SeamTie(ndm, ndf_fe, S, K, enforce, lam)`. It holds the B operator [I | −S₁I … −S_MI] on the
  translations, `force(du_fe, du_grid)`, `tangent()`, and `layout()`, the full-ndf ID with zero
  rows and columns for the rotations.
- `particle_element_modeA(...)`: the mode-A particle force and tangent of
  `tests/mpm_implicit_interface.md` D1.5–D1.7. It reuses `tests/hypo_incremental_reference.py`
  (the 232b oracle's Hughes–Winget increment), not C++.
- `truss(...)`: `Truss` and `CorotTruss`, standard formulas.
- `bar_newton(...)`: the coupled driver for (ii); `cases()`, which fills the expects in
  `tests/mpm_seam_cases.txt`.
- `tests/test_mpm_seam_reference.py` holds the oracle's self-tests:
  - partition of unity;
  - a central-difference check of the tangent;
  - zero rotational rows;
  - the stencil sizes, nr = ndf + ndm·M up to 6 + 3·64 = 198 (`bspline3`, 3D).

**Cases and their inputs.**
- **(i)** 2D, h = 1, the FE node at (1.37, 1.61). A hand-placed explicit particle set (the cases
  grammar's `particle` lines) gives masses such that the support node (2, 2) falls below
  5e-2·max m_p while its raw weight at the FE node is ≥ 0.1, so the renormalisation changes the
  answer (SEAMRAWS needs this, §3).
  - Bases `linear`, `gimp` (as a point, so the expected weights equal `linear`'s, which checks
    N-K2) and `bspline2` (3 × 3).
  - Inputs: K = 1.0e6 numeric, `penalty`, then `al` with a given λ. Trial increments Δu_FE and
    Δu_a are written in the case, from a fixed seed.
  - Expected: the force vector and the tangent over the element's full ID, in the spec's node
    order.
- **(i-b)** The case (i) layout with a 2D beam node (ndf 3), `bspline2`. Then a 3D beam node
  (ndf 6) at (1.37, 1.61, 1.22) under `linear` (2 × 2 × 2) and `bspline3` (4 × 4 × 4, nr = 198:
  the stencil NeDo asked about). Expected: the same as (i), and exactly 0.0 in every rotational
  row and column.
- **(ii)** A 2D strip, 2 cells high (h = 1), ν = 0, rollers.
  - MPM on x ∈ [0, 4] (`linear`, ppc 2, E = 1.0e3), fixed at x = 0. FE `CorotTruss` from x = 4 to
    x = 8 at mid-height y = 1 (4 elements, A = 2, E = 1.0e3), its nodes `fix … 0 1`. The truss's
    first node is tied at (4, 1), weights ½ on (4, 0) and (4, 2).
  - Compressive end load P on the truss tip, 3 quasi-static steps to a total strain of −5 %: the
    tied node moves ~0.067 h per step into the last MPM cell, so its weights change each step.
  - The geometric terms make Newton take several iterations.
  - **My reading of "three Newton steps":** three load steps, each converged
    (`NormDispIncr 1e-14`), the state compared after each step at rel 1e-12: particle x, σ, F,
    FE displacements and tie forces. This exercises g0's re-capture, the step-start weights and
    the AL λ carry, and it does not depend on the tangent.
  - The per-iterate comparison (`test FixedNumIter 1, 2, 3` on step 1) is reported. It matches at
    1e-12 only if the oracle reproduces D1.6's non-consistent tangent exactly (risk R11).

**What I need from `tests/mpm_seam_interface.md`.**
- **S1** — the `mpm seam` grammar: how `-free` is written and counted; whether a row can be removed
  or a node moved from a `-free` row to a tied row (N13); whether `-free` on a node that is not
  inside the particles is an error.
- **S2** — the tie element's class tag, its tags or how to address one, the node order and the
  ID order (all DOFs per node).
- **S3** — the weights:
  - the position used (committed x_FE + u_FE,n);
  - the cell convention for a point on a cell face or node;
  - which support nodes are in the stencil (zero-weight ones included or not), and nr;
  - whether the B-spline `fix`-face images and the 2^k face factor apply to seam supports.
- **S4** — the exact force and tangent:
  - g = Δu_FE − Σ S_a Δu_a on the first ndm DOFs;
  - **whether the penalty force carries the previous step's tie force** (t = t_n + K g) or is
    reset to K g (risk R8);
  - under AL, the λ update (at commit or per iteration) and the reset rule — what counts as "the
    support changes", and whether λ is transferred to the new weights instead;
  - the sign convention.
- **S5** — the `-k auto` definition: α times the max of which diagonal (the support nodes'
  assembled particle stiffness, element-local?), and when it is evaluated (each step, or at
  birth). Also a per-tie query: weights, kept nodes, g, t, and K.
- **S6** — a debug hook that evaluates one tie's force and tangent at a prescribed trial state
  (for (i) and (i-b)), and the `mpm debug seam` output (fields, order, precision).
- **S7** — DisplacementControl on an FE node: what Domain time the host series and the user's
  `Plain` patterns see, and how cutting interacts with it (N8).
- **S8** — N-K4's "a cell with particle mass above the cutoff": by particle centres, or by the
  cell's nodal masses?
- **S9** — the status of an FE node outside the grid, and of a seam node on the grid's outer face.
- **S10** — whether FE initial velocities (`setNodeVel … -commit`) and FE nodal mass are honoured
  in transient mode A (N3), and the Rayleigh rule on FE elements.
- **S11** — how to read the reactions of grid nodes on `mpm fix` faces (N6), for example via
  `reactions` + `nodeReaction` on `mpm info gridNodeTags`, or a new `mpm` query.
- **S12** — the step order: when weights and g0 are captured relative to P2G and the FE commit,
  and what a cut (retried) step re-captures.
- **S13** — the restart-pack contents for seam rows (N10 uses my N4-T and N8 decks).

## 3. N11 — the mutant plan

The brief fixes the four mutants and their targets. Each mutant is built by the orchestrator in the
MPM family of `Ladruno_mutation.h`; `Ladruno_scripts/mutation_gate.py` runs the seam tests under
each. The registered red row is listed first. The other seam rows run too and their
collateral reds are reported, not gated.

| Mutant | Registered red | Why it must turn red, in this plan's decks |
|---|---|---|
| `SEAMNOG0` (the gap is not re-captured at step start) | N7 | At every step after the first, g carries the FE node's accumulated displacement u_FE,n (the grid restarts at zero), so the ties pull the FE block back toward its start. The independent gap max\|u_FE − d(t)\| then grows ~Δ per step, ≫ 1e-10 h, whatever the seam reports about itself. Collateral: N2, N4 hold steps, N13. |
| `SEAMONESIDE` (the grid-side tie force dropped) | N6 | The first clause is red if `mpm debug seam` sums the assembled grid-side rows (S6). The second clause is red **independently of the debug output**: the footing weight in N4-G never reaches the soil, so Σ R_y misses W by W_FE/W ≈ 0.7 % ≫ 1e-6. |
| `SEAMRAWS` (no renormalisation over the kept nodes) | N0 | In case (i) the dropped node's raw weight at the FE node is ≥ 0.1, so Σ S_kept ≤ 0.9: the force and tangent differ from the oracle by ≥ 10 %. Collateral: N7 under `gimp` and `bspline2`, where free-surface supports drop nodes. |
| `SEAMBORNREF` (a row born mid-analysis measures its first gap from the undeformed position) | N13 | The pile has displaced ≈ 2e-4 m at birth (head load P), so the first tie force is ≈ K·u_FE ≈ 5e7 × 2e-4 = 1e4 kN, against the band 1e-10 × W_soil ≈ 2e-6 kN. |

The MPM family's ZERO and SCALE scores are rerun with the seam tests in the suite. They must stay
at or above their recorded values.

## 4. Risks (each a report; no gate is changed)

- **R1 — N2 under penalty cannot reach 1e-6 (high).**
  - The end interface nodes carry half the tie force of the interior ones, so a penalty gap of
    t/K is non-uniform. That gives a stress error of about E/(2K) ≈ 5e-4 at the default α = 1e3.
  - I chose `-enforce al` with 3 hold steps. This works only if λ is carried across steps (S4).
  - If it is not, the fallback is a numeric `-k` with E/K ≤ 1e-9, which costs ~9 digits of
    condition number (PARDISO `-refine 2`).
- **R2 — N2's offset run is ill-posed for a non-nested mesh (high).**
  - A tie of FE nodes to the grid's interpolation is a one-pass node-to-surface coupling, and it
    fails the constant-stress patch test unless the FE nodes' trapezoid weights integrate every
    support function exactly (Taylor & Papadopoulos 1991).
  - Example: under `linear` with FE spacing 2h/3, alternate grid nodes receive 8/9 and 10/9 of
    the consistent force, a ~10 % error, not 1e-6.
  - It passes only for a mesh nested on the grid's kinks: grid nodes for `linear`, plus cell
    centres for `bspline2`. I chose spacing h/6 (it contains the h/3 offsets) and report the
    non-nested run.
  - The orchestrator should rule whether my nested reading is the registered "offset by h/3".
- **R3 — N2 and N13 depend on tiny strain (medium).** Once the step-start weights move with the
  material, MPM's own uniform-stress patch is exact only to O(u/h). So N2 needs p/E ≈ 1e-8, and
  N13 needs converged holds.
- **R4 — N3's "decreasing" criterion is round-off under `linear` / `gimp` (medium).** That is why the
  pulse gate is on `bspline2`. Even there, the kept set at the bar's end depends on a node whose
  mass is near the cutoff (B-spline tail mass ≈ 0.06 m_p against 0.05 m_p). It is self-similar
  across the rungs, so the trend should hold, but it is sensitive.
- **R5 — quadrature gap in N5b′ / N5c′ (high), also N5a at coarse rungs (low).**
  - At its first step from the undeformed state, the MPM with `linear`, ppc 2 is exactly an FE
    hex with an 8-point quarter-point rule (V = h³/8, particles at the ¼ and ¾ points).
  - That rule integrates ξ² as 1/4 where Gauss gives the exact 1/3, so a cell's bending-type
    modes are up to 25 % softer than `stdBrick`'s.
  - At h = D, with the steep near-pile field, this alone may eat most of the 10 % band.
  - In Round 2, before any seam number, a numpy diagnostic (`tests/mpm_seam_quadrature_gap.py`)
    solves the r1 / r2 models with both rules and reports the predicted gap.
  - **Measured in Round 2 (§0.4): the risk was overstated.** The 25 % is one element's bending
    energy; on N5b′'s pile the particle soil is softer by +2.0 % (u) / +1.4 % (M) at h = D and less
    at finer h. Low, not high.
- **R6 — N5a's fine reference (medium).** A tied line ending in the soil has an end singularity, so
  the FE head displacement may converge slowly. The FE ladder (h_FE = 1 … 0.0625) is run first,
  and the gate is reported ill-posed if FE itself at h = 0.25 misses FE at 0.0625 by more than
  the band.
- **R7 — N8 at s/B = 0.2 is unreachable on the reference side (high).**
  - The registered reference, the gridvel run, has never reached s = 0.4 m at r2. WP-244's F3
    extension stopped at s ≈ 0.25 m on both builds: t = 136 on Windows
    (`tests/data/mpm/wp244/f3_l4_r2_ext_lead0.5.json`, `stopped`: 136) and t = 134 on esmeralda
    (`esm_l4_r2_ext_lead0.5.json`). The cause is non-associated DP Newton stagnation (#1107).
  - The gridvel footing prescribes whole node rows (a deep, sticky footing, the column at x = B/2
    included). The FE footing is tied at its base only. After the first row joins
    (s = h/2 = 0.125 m, s/B = 0.0625), the two differ in model form, so s/B = 0.1 may also sit
    near the band.
  - The record depends on BLAS, so both legs must run on one build.
- **R8 — a penalty tie force that is not carried between steps (retired by ruling 1: the tie
  carries s; N4's holds still show it).** If g0's re-capture
  zeroes the penalty force at each step start, every step re-opens a gap F/K: the FE side creeps
  by ~n·F/K over n steps. Under AL, a λ reset at each support change gives a force jump at every
  cell crossing (N8). At α = 1e3 this is ~1e-4 per step in N4 and negligible in N8, but it is
  unbounded in long holds. N4's hold steps are designed to show it.
- **R9 — N13's control (low).** The gate needs the stage-1 holds to reach ≤ 1e-10 stress
  stationarity. The control step measures whether they do.
- **R10 — N6's relative measure is ill-defined where Σ_FE ≈ 0 (low).** This is N7, where every
  force is ≈ 0. Such steps are listed as degenerate, with both sums printed; the band is
  unchanged.
- **R11 — N0 (ii)'s per-iterate reading (medium).** Matching Newton iterates at 1e-12 requires the
  oracle to reproduce D1.6's deliberately non-consistent tangent, including the plane-strain
  push, bit for bit. I gate on converged per-step states and report the iterates. The
  orchestrator should rule.

## 5. FE reference decks and files

**Round 2, as built.** Every deck is a function in `tests/mpm_seam_decks.py` (`list` prints them
with their estimates; `run <deck> …` executes one through `opensees` and writes a JSON record;
`tcl <deck> …` prints it for OpenSees.exe). The orchestrator runs them, one at a time:

| Deck | Gate | Rungs | Estimate |
|---|---|---|---|
| `n2_seam` | N2 | `linear` / `bspline2` × matching / offset (AL); non-nested and penalty reported | < 10 s each, box |
| `n3_freq_seam`, `n3_fe_freq` | N3 | `gimp`, h = 0.5, 3000 steps (3 periods: the Round-1 2500 steps gave only two downward crossings) | < 1 min / seconds, box |
| `n3_pulse_seam` | N3 | h = 1, 0.5, 0.25 × `bspline2` (gate), `linear`, `gimp` | seconds each, box |
| `n4_seam` | N4 (Q), N6 (G), N10 (T) | h = 0.5, 0.25, 0.125 | 10 s / 40 s / 2–4 min, box |
| `n10_fe` | N10 (the finite elements alone, §0c) | `quad`, `SSPquad` | < 1 s, box |
| `n4_fe` | N4 | h_FE = B/16, B/32, B/64, B/128 | 2 s / 5 s / 30 s / 2–4 min (~6 GB), box |
| `n5a_seam`, `n5a_fe` | N5a | h = 1, 0.5, 0.25; FE ladder 1 … 0.0625 | ≤ 2 min, box |
| `n5b_seam` (`--head free|fixed`) | N5b′, N5c′ | h = 1 (box, ~1 min), 0.5 (~10 min), 1/3 (15–40 min, 3–6 GB) | r2, r3 esmeralda |
| `n5b_fe` | N5b′, N5c′ | h = 1, 0.5, 1/3 | seconds to < 2 min, box |
| `n13_seam` (`--born after|control|start`) | N13 | h = 1 | ~5 min, box |

The FE wall reference (`n5a_fe`) ties each wall node to its coincident soil node through
`LadrunoEmbeddedNode <t> <c> 4 <quad nodes> -shape 0 0 0 1 -k K` (the explicit-host form), which
is the Round-1 "-host <quad> -shape" tie without the parser's host lookup. The Round-1 file names
`tests/mpm_seam_fe_reference.py`, `tests/mpm_seam_quadrature_gap.py`, `tests/test_mpm_seam_reference.py`
and `tests/mpm_seam_cases.txt` were folded into the three files of §0.3.

**Round 1's table** (kept for the record):

| File | What |
|---|---|
| `tests/mpm_seam_reference.py` | N0 oracle (§2) and the closed forms: N2 p, N3 T = 4L/c with the numpy discrete bar, N4's Boussinesq s = P(1 − ν²)/(2aE) |
| `tests/test_mpm_seam_reference.py` | the oracle's self-tests (numpy only) |
| `tests/mpm_seam_cases.txt` | every case above in the `mpm_implicit_cases.txt` grammar plus seam keys, expects filled from the oracle and the FE records |
| `tests/mpm_seam_fe_reference.py` | the pure-FE decks, opensees module: `n4_footing_fe(h_fe)` (quads, shared base nodes, the B/16…B/128 ladder); `n5a_wall_fe(h_fe)` (quads + 2D `ElasticTimoshenkoBeam`, `LadrunoEmbeddedNode -host -shape -k`, the 1…0.0625 ladder); `n5b_pile_fe(h, head)` (`stdBrick` on the MPM lattice + 3D `ElasticTimoshenkoBeam`, `-shape` ¼ × 4, the same numeric K) |
| `tests/mpm_seam_quadrature_gap.py` | the R5 diagnostic: numpy FE with quarter-point vs Gauss hex / quad rules on the N5a and N5b′ r1 / r2 models (reported) |
| `tests/data/mpm/seam/fe_*.json` | the FE records, each carrying `ladrunoBuild()` |

The Habitat study `gitAPE\ladruno_mpm\Plan\phase8\models\n5_pile_fe\` is read, not edited. Its line
results (u_head growing ~1.0e-3 m per unit of −ln h, free head) motivate the matched-resolution form
of N5b′, which the brief already registers.

## 6. Runtime summary

| Row | Largest run | Where |
|---|---|---|
| N0 | numpy; C++ unit cases in seconds | box |
| N2, N3, N7 | ≤ 300 particles; ≤ 2 500 steps | box, < 2 min each |
| N4 (+ N4-G, N4-T) | 20 480 particles, 10–60 steps | box, 2–4 min each |
| N4 3D context | 51 200 particles | esmeralda |
| N5a | 32 768 particles, 1 step; FE 131 k quads | box |
| N5b′ / N5c′ r1 | 9 680 particles | box |
| N5b′ / N5c′ r2, r3 | 70 560 / 230 640 particles | esmeralda |
| N8 r2 (seam + gridvel re-run), r3 | 4 608 / 18 432 particles, 210 steps on the DP ladder | esmeralda |
| N13 | 9 680 particles, ~40 steps | box |
