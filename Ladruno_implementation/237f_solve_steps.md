---
title: "WP-237f — from the exported program to the result: the solve steps of the limit-analysis engine"
project: Ladruno
status: "draft, written for WP-237f part 2 (program issue #1118)"
owner: nmora
wp: "WP-237f"
related:
  - "[[237_ladruno_limit_analysis_adr]] (§4, §5)"
  - "[[237f_limit_files]] (the problem and program files)"
  - "237f_limit_results, the page of the results file (#1794)"
  - "tests/limit_interface.md (the P0 contract: §15.3 result, §15.4 program, §17 certificate, §19.2.1 declared apex face, §19.6 and §19.7 amendments 6 and 7)"
tags: [limit-analysis, conic-solver, clarabel, wp-237f]
updated: 2027-01-02
---

# The solve steps of the limit-analysis engine

Part 1 of the engine writes the conic program of contract §15.4. This page says how to go from that program to a result of contract §15.3, for
`lower.p1d-vertex.v0`, `upper.p2d-jump-bernstein.v0` and the control `upper.p2c-vertex.v0`. It is written in words and equations, for an author who
may not read the Python reference, the checker or the prototypes (independence rule, issue #1118). Contract sections are cited with §; a number
without § is a section of this page.

## 1. Scope and what is required

**Nothing here is normative for truth.** The checker judges the stored field, whatever produced it. An inexact solve gives a looser value or a
refusal, not a false bound. Until the checker has answered, every value on this page is an estimate. "Certified" is a word for its verdict only.

Each step carries one of three labels:

- **Required.** Without it the record is invalid, or its number is not the number of its field.
- **Recommended.** The route we measured. Another route is allowed.
- **Optional.** It may be left out.

**Not yet run** marks a sentence that goes beyond anything we have solved. Section 10 collects them.

| Step | Section | Applies when | Label | What it prevents |
|---|---|---|---|---|
| Status mapping, no number without `solved` or `almost_solved` | 3.4 | always | required | a number after a time limit |
| Lower: dead loads out | 4.2 | the test (4) passes | recommended | a value up to 5e-4 too low; an extra solve |
| Lower: one unit of stress, of load and of each row | 4.3 | always | recommended, in practice needed in mm | no value at all in mm; a result that depends on the units |
| Lower: settings by mesh size and accuracy | 4.4 | always | recommended | no value above about 2,000 tetrahedra, or a miss of 1e-6 |
| Lower: interior field, with a value that is not zero | 4.6 | the exact test there | recommended | `no_interior_field`, `interior_field_invalid` |
| Upper: classes of the conditions, face `Z` | 5 | some `alpha_e > 0` | recommended | `interior_field_invalid`; a main solve without an interior |
| Upper: clearance program in unknowns that are all velocities | 5.4 | with section 5 | recommended, in practice needed in mm | classes that depend on the units |
| Upper: eliminate the fixed velocities | 6.2 | always | recommended | wall rows met only nearly, and an expensive repair |
| Upper: one factor per cone | 6.4 | always | recommended | a stall; a result that depends on the units |
| Upper: projection of the field | 5.2, 6.6 | always | recommended, in practice needed | `projection_move_too_large` |
| Upper: opening solve | 6.7 | a condition of class open is broken | recommended | `no_admissible_correction`, `flow_violation_too_large` |
| Upper: interior field | 5.8 | a condition is still broken | recommended | `no_admissible_correction` |
| Upper: `W1 > 0` in the stored field | 6.8 | `ray`, `fixed_components` | required | a number from a field that bounds nothing |
| Upper: `V = d` in the stored field | 6.8 | `support` | required | a bound on another quantity |
| Value from the stored field | 7.1 | always | required | `value_mismatch`, `result_objective` |

**Evidence.** Six sources stand behind the numbers:

- *Large runs*: footings with one friction angle, one plate and ray queries, up to 25,169 tetrahedra, solved with MKL PARDISO unless `faer` is named.
- *Small runs*: made for this page with Clarabel 0.11.1 and its built-in linear solvers, 6 to 768 tetrahedra, every field judged by checker 0.3.2.
- *Joined runs*: small runs of the clearance program, the classes, the reduced main solve, the opening solve and the blend together (5.3 to 5.7 and
  6.2 to 6.7), 108 to 518 tetrahedra. The first attempt sufficed each time, so the retry, the further attempts, the interior field of 5.8, the tests
  of 6.8 and the record of 7.3 were not exercised there. For `support` only the clearance program had `d / d_unit`, and `V = d` was not written back.
- *Blind runs*: two reviewers programmed sections 4 and 8.2 from an earlier state of this page, with the contract and without the reference. They ran
  them with `faer` on the coarsest contract meshes and on problems derived from them, 6 to 768 tetrahedra.
- *Repeats*: the blind programs with the corrections that the reviews led to, on a part of the same problems (8.4). Checker 0.3.2 judged the results
  of the joined runs, the blind runs and the repeats too.
- *Target runs*: both bounds on the two one-eighth pieces of the target footing, adaptive meshes of 4,463 tetrahedra (fixed walls) and 4,823
  (rollers), 20 degrees, with `faer` and with the corrections of this version. Checker 0.3.3 judged them (8.4).

So the main gap is known: **on the built-in solvers, the jump Upper of sections 5 and 6 and the Lower are not yet run above 4,823 tetrahedra, and the
control Upper not above 768.** In the target runs every first attempt sufficed, so the retry, the further attempts, the interior field of 5.8 and its
tests are still known from small meshes only.

## 2. Notation

Only what the contract lacks is defined here. `E`, `N`, `F`, `n_f`, `(e, i)`, `(F, B)`, `B_ei`, `Q`, `one`, `T1`, `T2`, `d_ei`, `theta`, `c_FB`,
`tau`, `k_J`, `c~`, `mu`, `L_ref`, `S_ref`, `v_ref`, `D_scale` and the forms of a query have their meaning of the contract. `ell` is `length_scale`,
`A_f` the area of footing `f`, `h_e` the longest edge of element `e`.

**Strength data are read per element.** `k_e`, `alpha_e` and `b0_e` come through `element_region`; `tau`, `k_J` and the strength of a jump from the
region of `e-`. Never read them from region 0 and never take a maximum over the regions. A region without elements does not count.

| Symbol | Meaning |
|---|---|
| `x` | the variables of §15.4. Lower: `[lambda, sigma]`, without `lambda` for `support` |
| `A_Z`, `b_Z` | the first `n_zero` rows of §15.4: `A_Z x = b_Z`. Entries `a_ij`, `b_i` |
| `g(sigma)` | `sqrt(J2) + alpha I1 - k`, the yield function; negative is inside |
| `x0 = [lambda0, sigma0]` | the dead-load field of 4.2 |
| `wt_i` | the factor that makes equality row `i` of a Lower read as a stress, 4.2 |
| `s_unit`, `l_unit`, `f_unit`, `o_unit` | the units of 4.3 |
| `acc` | the relative accuracy that the caller asks for; an option of the engine, default 1e-4 |
| `E_small` | 1500, the size below which a repeated solve costs little |
| `q = (v, V)` | the velocities and footing motions of an Upper, the first part of its `x`: `30 E + 6 n_f` or `3 N + 6 n_f` entries |
| condition `j` | a flow vertex `(e, i)`, or a jump coefficient `(F, B)` in the jump formulation, in the order of §15.4 |
| `(h_j, z_j)` | head and tail of the cone of condition `j`: `(r, z)` of a flow vertex, `(rho, (y1, y2))` of a jump |
| `R_j q - C_j (h_j, z_j) = 0` | the rows of condition `j` in row blocks 1 and 2 of §15.4, 6 for a flow vertex and 3 for a jump. `C_j` is `[ sqrt2 alpha_e one , Q^T ]` or `diag(tau_F, 1, 1)` |
| `m_j` | the share of condition `j` in the dissipation: `V_e / 4`, or `A_F / 6` |
| `arg_j` | the size of the argument: `\|d_ei\|_F` with the shear halved as in §17.4, or `\|c_FB\|` |
| `M q = g_M` | the projection rows of 5.2 |
| `move` | the size of a correction, 5.2 |
| `clr_j`, `cap_j` | the clearance of condition `j` and its upper limit, 5.4 |
| `d_unit` | `max_f max( \|d_u\|_inf, ell \|d_w\|_inf )` of a `support` direction |
| `T`, `y` | the elimination `q = T y` of 6.2 |
| `tau_s` | the unknown that multiplies the direction of a `support` query, 6.1 |
| `Norm(y)` | what the query sets to 1: `W1(T y)`, or `tau_s` for `support` |
| `str_j`, `p_j = m_j str_j` | the strength and the power unit of condition `j`, 6.4 |
| `lack_j` | by how much power the flow rule is broken at `j`, 6.6 |
| `U_s`, `c_u` | the value that the solver reports for the main solve, 6.4, and the size against which differences of an Upper are read, 6.6 |

**`support` queries of an Upper.** Replace `d` by `d / d_unit` before anything of sections 5 and 6, and multiply the final velocities, footing motions
and value by `d_unit`. The problem is positively homogeneous in `d`, so this is exact. *Why:* with `d` of size 1e-6 the plain program stopped at
absolute errors that are large for such a field, and the checker refused it (small run).

## 3. Solver settings and statuses

### 3.1 The solver

The baseline is Clarabel 0.11.1 with a built-in linear solver, `direct_solve_method` = `faer` or `qdldl`. The adapter
uses MKL PARDISO when the computer has it (owner, 2027-01-02; settings below). Without it, start with `faer` on every mesh. On 3,495
tetrahedra the clearance step (5.5, retries included) took 4,023 s on single-threaded `qdldl`, while the main solve, a program of the same size, took
352 s on `faer` with several threads. Settings are given by Clarabel's own names, and **a setting that is not named keeps its default**. Set `verbose`
to false.

Clarabel solves: minimise `(1/2) x^T P x + c^T x` subject to `A x + s = b`, `s` in a product of cones. That is the form of §15.4 with Clarabel's `P`
zero (not the set `P` of 5.8). The cones are one zero cone of dimension `n_zero`, then the second-order cones one by one. Rows that this page adds as
inequalities are nonnegative-cone rows after them. Only the proximal term of 5.4 needs a `P` that is not zero.

Keep dependent rows. §15.4 allows them, Clarabel accepts them, and dropping them alone cured none of the failures below. Keep `equilibrate_enable` at
its default: switched off, one of two Upper meshes needed 61 iterations instead of 27.

*MKL PARDISO* (`direct_solve_method` = `mkl`) is allowed and never required. In 0.11.1 set `max_threads = 0` and give the thread count through
`MKL_NUM_THREADS`; a positive `max_threads` returns non-finite numbers. For Uppers with friction switch off its 2x2 pivots: entry 20 of
`pardiso_iparm` = 0 and entry 9 = 8, counted from 0, and -2147483648 ("leave the default") in the other 62. Threaded PARDISO is not deterministic, so
there one identical repeat can help. With a built-in solver it does not. Our prototypes also have an interior-point solver of their own; it is outside
this page.

### 3.2 Three sets of settings

| Setting | `default` | `eps` | `patient` |
|---|---|---|---|
| `static_regularization_constant` | 1e-8 | **5e-8** | **5e-8** |
| `iterative_refinement_max_iter` | 10 | 10 | **60** |
| `iterative_refinement_stop_ratio` | 5 | 5 | **1.2** |
| `tol_gap_abs`, `tol_gap_rel` | 1e-8 | **1e-5** | 1e-8 |
| `tol_feas` | 1e-8 | **1e-6** | 1e-8 |
| `reduced_tol_gap_abs`, `reduced_tol_gap_rel` | 5e-5 | **1e-3** | 5e-5 |
| `reduced_tol_feas` | 1e-4 | 1e-4 | 1e-4 |
| `max_iter` | 200 | 200 | 200 |
| used for | small Lowers | Lowers | everything of an Upper |

The `reduced_` limits decide when Clarabel still calls its last iterate `AlmostSolved`: after a breakdown, and also when `max_iter` or `time_limit`
ends the solve. It reports `MaxIterations` and `MaxTime` only when the iterate misses these limits too. 3.4 says what the engine makes of that.

### 3.3 Why the default fails on large meshes

In every iteration Clarabel factorises one symmetric indefinite matrix. The free variables have nothing of their own on its diagonal, and neither have
the equality rows. Clarabel adds `+delta` and `-delta` there, with `delta = static_regularization_constant`.

Some equality rows follow from others, in the Lower about 0.2 to 0.9 % of them. After elimination the pivot of such a row is only the `-delta` that
was added, while the elimination leaves a rounding of about `u / delta`, `u = 1.1e-16`. At `delta = 1e-8` both are 1e-8, so rounding decides the sign
of the pivot and with it whether the factor is any good. At 5e-8 the pivot is about 23 times the rounding. *Evidence:* on four Lower matrices a change
of the last digit spoiled 2 to 12 of 20 factorisations at 1e-8 and none from 1.5e-8 to 1e-7. At 1e-6 one matrix was solved too inaccurately in all 20.

The larger `delta` needs a companion, and a different one for each bound:

- **Lower: a looser stop.** With `delta = 5e-8` and the default stop, a footing of 518 tetrahedra reached a gap of 1e-11, went on iterating to the
  time limit, and ended with a residual of 4e-3. Each change alone still fails or stalls on some meshes; `eps` makes both.
- **Upper: patient refinement.** The factor now belongs to a slightly different matrix, and iterative refinement takes the difference out. It
  converges slowly, and by default Clarabel stops refining as soon as one step gains less than a factor 5. On 4,235 tetrahedra the scaled Upper took
  78 iterations without the patient refinement and 24 with it (6.5).

### 3.4 Statuses (required)

| Clarabel | `solver_status` | Field, value |
|---|---|---|
| `Solved` | `solved` | stored |
| `AlmostSolved`, with fewer iterations than `max_iter` and a `solve_time` below `time_limit` | `almost_solved` | stored |
| `AlmostSolved` at a limit: `solve_time >= time_limit`, or `iterations = max_iter` | `time_limit`, or `iteration_limit` | none |
| `PrimalInfeasible` | `primal_infeasible` | none |
| `DualInfeasible` | `dual_infeasible` | none |
| `AlmostPrimalInfeasible`, `AlmostDualInfeasible` | `numerical_error` | none: an almost-proof is not recorded as infeasibility |
| `MaxIterations` | `iteration_limit` | none |
| `MaxTime` | `time_limit` | none |
| `NumericalError`, `InsufficientProgress` | `numerical_error` | none |
| `CallbackTerminated`, `Unsolved`, any other name, or a non-finite entry in the solution | `numerical_error` | none |
| no solve was made: the linear solver is missing, or no time is left | `not_run` | none |

Clarabel returns an iterate also after `MaxTime` and `MaxIterations`. It is not stored, and no number is shown for it, not even as an estimate.

Clarabel does not say that a limit ended the run, so compare its time and its iteration count with the limits. §15.3 says that a time limit gives no
number, and we read the iteration limit in the same way. *Evidence:* with `eps` and `max_iter` = 20 a Lower of 768 tetrahedra ended `AlmostSolved`
after exactly 20 iterations, and with 16 `MaxIterations`. An Upper of 48 tetrahedra with a limit of 0.9 s ended `AlmostSolved` after 1.02 s: the time
is read only between iterations, so a run can pass its limit by one of them. This concerns the main solve. A helper that ends `AlmostSolved` may be
used whatever stopped it, because its own tests decide.

*What infeasibility says.* It is a result (§17.9) about **this mesh**, and it proves nothing until checked.

| | Lower | Upper |
|---|---|---|
| `primal_infeasible` | no stress field of this mesh carries the fixed loads, at any `lambda`. A finer mesh may | no admissible velocity of this mesh does positive work on the reference load; for `support`, none has the prescribed motion |
| `dual_infeasible` | `lambda` can grow without limit: the load only confines the soil | the fixed loads drive a mechanism that does no work on the reference load (for `support`, one with the footings at rest), so no `lambda` is carried |

A body that the fixed loads alone would move, but that a positive `lambda` holds, has a finite Upper. It is not this case.

**The status that is recorded** is that of the main solve whose field is stored. If no attempt gave a field, it is the status of the last attempt,
except that a confirmed infeasibility or a time limit is kept. The dead-load, clearance, retry, interior and opening solves are helpers: when one of
them fails or runs out of time, the result goes out without what it would have given.

### 3.5 After an attempt

4.4 and 6.5 list the attempts of a main solve. An attempt changes solver settings, or the form of the same problem, never the problem. What follows an
attempt is the same for both bounds:

| Outcome | Do |
|---|---|
| `solved` or `almost_solved`, and the engine's tests pass (4.5, 6.8) | stop |
| `solved` or `almost_solved`, a test fails | keep the field, next attempt. Two exceptions above 5,000 tetrahedra, because another attempt costs hours: a main solve that ended `solved` stops here (in the large runs this held for both bounds), and so does an Upper that fails only the second test of 6.8 |
| `numerical_error`, `iteration_limit` | next attempt |
| `primal_infeasible`, `dual_infeasible` | confirm once: a Lower with the other set of settings, an Upper with the program of §15.4 as it stands and `patient`. If both agree, stop and record it; if not, go on |
| `time_limit` | stop. The limit belongs to the whole run: every solve gets the time that is left. So read the clock before every solve, whatever the last status says |
| out of memory, `not_run` | stop. No setting changes the size of the factor |

The confirmation is a precaution. Both solves agreed wherever we tried it (four Lowers, one Upper control).

When all attempts fail, the remedy is another mesh and not another setting.

**Memory.** With `faer`, a clearance solve (5.4) at 19,040 tetrahedra held 2.95e9 factor entries and the process peaked at 31.5 GB. At 34,000 it asked
for 69.8 GB, and **the failed allocation ended the whole process**, with a main solve of 5,907 s whose result was lost. *Recommended:* write what is
already solved to disk before a helper starts, and refuse a solve whose expected factor does not fit a memory budget.

## 4. Lower

### 4.1 The plain solve

Minimise `c^T x` with the rows and cones of §15.4, `4 E` cones of dimension 6 in the order of `(e, i)`. This applies to every Lower. The steps below
change how well it works, not what it solves.

### 4.2 Taking the dead loads out (recommended)

**The idea.** For any vector `x0` put `x = x0 + x'`. The program for `x'` is

```text
minimise  c^T x'      subject to   A x' + s = b - A x0,     s in the same cones                 (1)
```

which is exactly the same problem. The dead loads leave it when `x0` meets every equality row, `A_Z x0 = b_Z`. Written out, `sigma0` is then in
equilibrium with `b0 + lambda0 b1`, carries `t0 + lambda0 t1`, and has the resultants `F0 + lambda0 F1` on the unrestrained components of a ray form.
The equality right side becomes zero, and the cone right side of `(e, i)`

```text
before   ( sqrt2 k ,  0 )           after   ( sqrt2 ( k - alpha one^T sigma0 ) ,  Q sigma0 )     (2)
```

So the strength `k` is replaced by what is left of it at the dead-load state. `sigma0` need not be inside the yield surface for this.

**The candidate.** Look for a pressure that is linear in each element, `sigma0 = press(x) one`, so that `Q sigma0 = 0`:

1. Join two elements when they share an interior facet and have the same region. Call the connected groups `n = 1 .. n_c`.
2. In a group of region `r` equilibrium leaves one free constant, with `x_m` the mean of the node coordinates:

   ```text
   press(x) = a_n - ( b0_r + lambda0 b1_r ) . ( x - x_m )                                        (3)
   ```

3. The unknowns are `a_1 .. a_(n_c)` and, for the ray forms, `lambda0 f_unit` (4.3), so that all are stresses. They enter linearly. Insert (3) in
   `A_Z x = b_Z` and divide each row by its largest stress coefficient, `wt_i = 1 / max_j |a_ij|` over the stress columns, so that each row reads as a
   stress.
4. Solve this small least-squares problem. Cut singular values below 1e-10 of the largest and take the minimum-norm solution: the rows need not fix
   the level of the pressure. Then solve once more for the right side that is left, and add the correction. Without this second solve two layers left
   4.2e-12 and a strip in mm 1.5e-12, both above the limit of (4); with it 1.5e-13 and 4.0e-13.

For level ground, a weight `gamma` along `-z`, a surcharge `q0` around one footing and a reference load that is a central unit pressure, this gives
`press = gamma z - q0` and `lambda0 = q0`.

**The test.** The candidate is a guess. What counts is every equality row:

```text
res_i  = wt_i | b_i - sum_j a_ij x0_j |          size_i = wt_i ( sum_j |a_ij| |x0_j| + |b_i| )
accept when   max_i  res_i / max( size_i , 1e-3 max_i size_i )   <=  1e-12                       (4)
```

| Result of (4) | Do |
|---|---|
| all sizes are zero | there are no dead loads and nothing to take out |
| passed | solve (1) with the equality right side set to exactly `0.0`, and the five lower entries of each cone as well |
| between 1e-12 and 1e-8 | the mesh may have few digits. Keep the remainder `b_Z - A_Z x0` on the right side; (1) is then still exact. Run once (two layers, before step 4 had its second solve), and certified |
| larger | keep the program as it is. Only the gain below is lost |

No separate test for level ground, one region or one footing is needed, because (4) covers them. It refuses, correctly, a vertical cut or a free face
that the pressure would load, a slope, a non-uniform surcharge, different weights side by side, and footings that need different `lambda0`.
*Evidence:* five of the seven coarsest contract problems with dead loads fit, and a strip with two horizontal layers. Residuals were at most 2.3e-13
when it fits and 1.0 when it does not.

**What it is worth** (repeats with the scaling of 4.3, one attempt each, all certified; the best known values are 5.482882 and 63.07531):

| Problem | Settings | Dead loads in | Dead loads out |
|---|---|---|---|
| strip, `k = 0`, surcharge 1, 768 tetrahedra | `default` | 5.482826 | 5.482879 |
| the same | `eps` | 5.479979 | 5.482863 |
| footing with weight and surcharge, 518 | `default` | 63.07528 | 63.07487 |
| the same | `eps` | 63.07018 | 63.07527 |

The gain is clear with `eps`, which large meshes use first. With `default` it is small and can have either sign. Without the scaling of 4.3 the
footing with `default` and the dead loads out gave no value (`NumericalError`).

**Adding it back.** `x = x0 + x'`, entry by entry. Everything after this (tests, resultant, value) uses the sum.

### 4.3 Units and row factors (recommended, in practice needed in mm)

Clarabel's gap test is relative only above an objective of 1 and absolute below it, so the unit of stress matters. With the stresses of a small
problem multiplied by 1e-6, `eps` returned a certified value 0.4 % low, and with `default` the checker refused the field. With the units below,
factors of 1e-6, 1 and 1e6 gave the same digits.

```text
s_unit = max over (e,i) of ( k - alpha one^T sigma0 )                                              dead loads out, and positive
s_unit = max( max k ,  max |t0| ,  L_ref max |b0| ,  max_f |F0_f| / A_f ,  max_f |M0_f| / (A_f L_ref) )     otherwise
f_unit = max( max |t1| ,  L_ref max |b1| ,  max_f |F1_f| / A_f ,  max_f |M1_f| / (A_f L_ref) )     ray forms; positive in every valid query
l_unit = s_unit / f_unit
o_unit = sum_f A_f ( |d_u| + L_ref |d_w| )                                                         support
```

`F_f` and `M_f` are the force and moment parts. The norms are those of §17.7: the largest component for `t0` and `t1`, Euclidean for `b0`, `b1`,
forces and moments. The first line also holds when a remainder is kept (4.2). For `fixed_components`, `F0` holds the fixed values and `F1` is
`direction`; for `support` leave the terms of `F0` and `M0` out. Leave out footing terms without a footing. If `s_unit` is zero, there is neither
strength nor dead load: skip the scaling. No run had a moment large enough for the terms of `M0_f` and `M1_f` to decide (not yet run).

**The units.** Solve for `sigma' = sigma / s_unit` and `lambda' = lambda / l_unit`: divide the right side by `s_unit`, multiply the column of `lambda`
by `l_unit / s_unit`, and minimise `-lambda'`. For `support` divide `c` by `o_unit`; the value is then `s_unit o_unit` times the scaled one.

**The rows.** Then divide every equality row, right side included, by its largest stress coefficient: multiply row `i <= n_zero` by the `wt_i` of 4.2.
Leave the cone rows alone. This changes no solution, and it removes the unit of length: the rows of equilibrium go with 1/length, those of a footing
force with length^2 and those of a moment with length^3. *Evidence:* stated in mm and GPa, a strip of 192 tetrahedra and a footing of 243 ended
`InsufficientProgress` in all five attempts of 4.4 without the row factors. With them, these two and footings of 323 and 518 tetrahedra were certified
at the first attempt, with iteration counts within 2 of those in m where we compared (strip and 518). Use the same rows in the clearance program of
4.6.

All this is the solver's own copy. The exported program stays unscaled, and the tests of 4.5 use the unscaled rows.

### 4.4 Attempts (recommended)

```text
default first, then eps        when  E <= E_small   or   acc < 1e-4
eps first, never default       otherwise
```

| # | Settings | When |
|---|---|---|
| 1 | `default` | only under the rule above |
| 2 | `eps` | always |
| 3 | `eps` with `static_regularization_constant` 1e-7 | after 2 |
| 4 | `eps` with the other built-in linear solver | after 3 |
| 5 | `eps` with both reduced gaps 2e-2 | last. The value may lie 2 % below the optimum, so for this attempt the limit on `gap_rel` in 4.5 is 2e-2 |

*Why not `eps` alone.* On 20 certified values with a closed form it missed 1e-6 on 4, by up to 2.1e-6, and `default` (with a reduced gap of 1e-3) was
within 7e-9 on all. The contract asks for 1e-6 in its exact cases. The engine cannot recognise such a case, but it knows `E` and `acc`, and the exact
cases have at most 48 tetrahedra.

*Why not `default` on large meshes.* Between 16,000 and 26,000 tetrahedra `eps` was certified at the first attempt on 35 of 36 meshes and the default
regularisation on 18. The one miss is refused whatever solves it. The certified values of `eps` lay at most 8.4e-5 below the best known.

*Evidence on the built-in solvers.* Without the scaling of 4.3, `eps` with `faer` was certified on 50 of 50 small contract problems and solved one
mesh of 2,125 tetrahedra; `default`, with a reduced gap of 1e-3, was certified on 48 of 50, the other two being footings of about 950. The list as
written needed only its first attempt on the 24 meshes of 8.4.

Attempts 3 to 5 are not yet run as rescues after `eps`. Attempt 3 solved four meshes of 2,125 to 19,885 tetrahedra (PARDISO), but `eps` solves those
too. With the default regularisation, `faer` together with reduced gaps of 2e-2 rescued one mesh of 19,885 tetrahedra after PARDISO had failed, at a
gap of 0.28 %; the two changes were not tried apart. No change between the two built-in solvers has rescued a Lower yet.

### 4.5 The engine's own tests (recommended)

Clarabel's status refers to the scaled program. Another formulation reported `Solved` with an equilibrium error of about 1e-5 on two large meshes, and
the checker refused all six values there, although it certified that formulation elsewhere. So compute two numbers from the scaled program that was
solved, with its `c`, `A`, solution `x'`, dual `z` and objectives as Clarabel returns them, and two on the original program and the full field:

```text
gap_rel  =  | primal - dual objective | l_unit / |lambda|                              support: s_unit o_unit / |value|  in place of  l_unit / |lambda|
gap_est  =  gap_rel  +  sum_j | c + A^T z |_j |x'_j| l_unit / |lambda|                 support: the same
r_eq     =  omega of §17.1 at this field:   max_i  | sum_j a_ij x_j - b_i |  /  ( sum_j |a_ij| d_j + |b_i| )      equality rows
r_cone   =  max over (e,i) of  g(sigma_ei) / S_ref
```

| Number | Typical | Accept | Why |
|---|---|---|---|
| `gap_rel` | `default`: 1e-10 to 1e-8 when `Solved`, up to 4e-5 when `AlmostSolved`, as on 9 of 13 meshes of 192 to 768 tetrahedra. `eps`: 4e-7 to 1e-5 | 1e-3 | whether the solver closed its own gap |
| `gap_est` | 1e-9 to 6e-5 with the dead loads out or absent | never a reason to refuse; compared with `acc` | an estimate of how far the value may lie below the optimum of this mesh |
| `r_eq` | 1e-14 | 1e-8 | the checker moves the field onto the rows by at most 1e-6, and the move can be many times `r_eq` |
| `r_cone` | -1e-7 to 1e-8 | 1e-7 | the checker refuses above 1e-6 |

*Why two gaps.* The dual objective bounds the optimum only as far as `c + A^T z = 0` holds. For every feasible `x*` of the scaled program,
`c^T x* >= dual objective - sum_j |c + A^T z|_j |x*_j|`; `gap_est` puts `x'` in the place of `x*`. Clarabel accepts a small `c + A^T z`, and the
stresses that multiply it can be large. On the strip of 4.2 with the dead loads in and `eps`, `gap_rel` was 3.6e-7 while the value was 5.3e-4 too low,
and `gap_est` was 2.4e-3.

- A field that passes but has `gap_est > acc`: for `E <= E_small` keep it, make the next attempt of 4.4, and store the higher of the two values. On a
  larger mesh store it as it is, because no later attempt has tighter tolerances. Where the accuracy is missed the value stands all the same; say so
  in `settings`.
- If no attempt passes, store the field with the smallest `r_eq` among those that have one. Only the checker can refuse it.

### 4.6 The interior field (recommended)

**When.** A solution lies on the yield surface to within its tolerance, and the checker asks for a small clearance (§17.3 step 4, §19.6.3). Where it
is missing, the checker mixes in a strictly admissible field. It builds that field itself, as zero stress, only when zero stress is admissible. So:

```text
supply interior_sigma and interior_value   unless   b0 = 0 in every region,  t0 = 0,  F0 = 0  and  k > 0 in every region
```

Test for exact zeros on the problem as it was read. `F0` holds the fixed values for `fixed_components`, and does not exist for `support`. The answer
is known before any solve.

*Optional shortcut.* If the solution has `g <= -6e-6 S_ref` at every vertex, no repair can be triggered and no field is needed. The checker repairs
above `-2e-6 S_ref` at most, and before that its projection may move every stress component by 1e-6 `S_ref`, which adds up to 3.5e-6 to `g / S_ref`.
Solutions are rarely that far inside.

**What it must be.** It meets the same equality rows with its own multiplier `interior_value` (for `support`, its own `d^T R`), clears yield at every
vertex by the amount of §17.3 step 4, and its value is **not exactly zero**: §19.6.1 item 2 puts the value of an interior field in the range 1e-30 to
1e30. Weight without surcharge gives `lambda0 = 0`, and the checker answered such a field with `interior_field_invalid`.

**Its two forms.** Let `sigma0` be a field that meets the rows, with its own multiplier `lambda0`. Store

```text
|lambda0| >  1e-3 |lambda| :    interior_sigma = sigma0 ,                  interior_value = lambda0
|lambda0| <= 1e-3 |lambda| :    interior_sigma = ( sigma0 + sigma ) / 2 ,  interior_value = ( lambda0 + lambda ) / 2         (5)
```

For `support` use the two values `d^T R`. The equalities are linear and yield is convex, so the second form keeps at least half the clearance of
`sigma0`, less half of what the solution violates. If one form gives exactly zero, use the other.

**Is it clear of yield?** The checker tests the interior field at **every** vertex, also where the solution itself is far inside. Let `g_int` be the
largest `g` of the field that (5) gives.

| `g_int` | The field is |
|---|---|
| at most `-1e-5 S_ref` | **sure**. This covers the most that §17.3 step 4 can ask, 8e-6 |
| between `-1e-5` and `-1e-6 S_ref` | **weak**. It passes only where the checker's `move_bound` is small |
| above `-1e-6 S_ref` | **refused** in any case. Do not store it |

A test against 0 is not enough: soil with `k = 0` and weight has `g(sigma0) = 0` at a free surface, rounding made it -1e-16, and the stored field
ended as `interior_field_invalid`.

**What does it cost?** The repair costs about `mu (lambda - interior_value)`. Estimate, with `4e-7 S_ref` as an allowance for the checker's margin:

```text
mu_est = max over the vertices with g > -4e-7 S_ref  of   ( g + 4e-7 S_ref ) / ( g - g_int at that vertex )
```

It estimates the checker's repair, and it is no bound on it. On small meshes it was 20 to 230 times the repair. On the two pieces of 8.4 it was
1.9e-5 against repairs of 1.6e-5 and 2.1e-5, so once slightly too low. Above 1e-3 the checker refuses the repair, and the limit of 1e-4 below leaves a
factor of 10 for such a miss.

**First choice, the dead-load field.** It applies when (4) passed. Keep it when it is sure and `mu_est <= 1e-4`. Otherwise make the second choice as
well. Of the sure fields store the one with the smaller `mu_est (lambda - interior_value)`, and without a sure one the weak one. *Evidence:* certified
on all meshes where this field was sure, with repairs of at most 7e-6 on 12 to 768 tetrahedra and of 2.1e-5 on 4,823. No sure field had `mu_est` above
1e-4, so the choice between two fields is not yet run.

**Second choice, the clearance program of the Lower.** It applies when a field is needed and the first choice does not give one. It finds the field
with the largest uniform clearance `clr`:

```text
maximise    clr
subject to  A_Z x = b_Z
            ( sqrt2 ( k - clr - alpha one^T sigma_ei ) ,  Q sigma_ei ) in SOC6          every (e, i)
            clr <= cap_L
cap_L  =  max( max k ,  max |t0| ,  L_ref max |b0| ,  max_f |F0_f| / A_f ,  max_f |M0_f| / (A_f L_ref) )         support: without the F0 terms
```

- In the form of §15.4: one more column with `+sqrt2` in the first row of every cone and 1 in one last nonnegative row with right side `cap_L`;
  objective `-1` on `clr` and 0 elsewhere. `lambda` is free.
- Without the cap the program is unbounded where walls confine frictional soil. `cap_L = 0` means neither strength nor dead load: the
  program has no scale and is not solved.
- Use the shift of 4.2, the unit `s_unit` and the row factors of 4.3 if the main solve used them. Start with the settings that solved the main
  program, then follow 4.4. `almost_solved` is as good as `solved` here.
- The field must pass `r_eq` (4.5). Then apply (5) to it, with this field and its own value in the place of `sigma0` and `lambda0`, and the table
  above. Do not test its value for exactly zero only. It is often zero up to solver noise: a value of 2e-37 was refused (`interior_field_invalid`),
  and the mean with the solution was certified.
- If no field passes, look at the optimum. When `clr <= 0`, to the accuracy of the solver, every field of this mesh that meets the rows has `g >= 0`
  at some vertex. The checker accepts a final field only with a clearance at every vertex (§17.3 step 6), so **no Lower of this mesh can be
  certified**. Store the result without an interior field; it ends as `no_interior_field`. That is a property of the problem and not of the solve, and
  the user should be told. Example: soil with `k = 0` and `alpha <= 1/sqrt(12)` beside an unloaded free face. A small `k`, or a small surcharge on
  that face, removes it, but that is another problem.

*Evidence:* on the two contract problems where (4) fails it gave fields, and both results were certified, as was a strip with two weights side by
side. With the shift and the unit it was certified on 12, 192 and 518 tetrahedra.

## 5. Upper: clearance and apex face

Skip this section, except 5.2, when `alpha_e = 0` in every element: no condition is then an inequality, and nothing can need a clearance (6.9).

### 5.1 The inequality conditions

Flow vertices with `alpha_e > 0`, then jump coefficients with `tau_F > 0` (jump formulation only), in the order and with the keys `(kind, index)` of
§19.2.1 item 1. Everywhere else the condition is an equality, `theta_ei = 0` or `n . c_FB = 0`, and its cone carries the dissipation of a von Mises
region.

Each inequality has two constants: the head factor, which turns a clearance of `c~` into a shift of the head, and the natural size per unit velocity.

| | `c~_j <= -clr_j` is the same as | `hf_j` | `nat_j` |
|---|---|---|---|
| flow `(e, i)` | `(r - hf_j clr_j, z)` in `SOC6` | `1 / (3 sqrt2 alpha_e)` | `1 / h_e` |
| jump `(F, B)` | `(rho - hf_j clr_j, y1, y2)` in `SOC3` | `1 / tau_F` | 1 |

### 5.2 Projection onto the rows

**The rows `M q = g_M`** are those of §17.4 step 2 with §19.2.1 item 4, in this order:

1. the `fixed`, `symmetry`, `footing` and restrained rows of §15.4 and, for `support`, `V = d`. **Not the work row.**
2. `theta_ei = one^T B_ei v = 0` at the four vertices of every element with `alpha_e = 0`;
3. `n . c_FB = 0` at the six coefficients of every facet with `tau_F = 0` (jump formulation);
4. for the face `Z`, in its order: the six rows `B_ei v = 0` of a flow entry, the three rows `(n, T1, T2) . c_FB = 0` of a jump entry.

Only `V = d` has a right side that is not zero. Rows may be dependent.

**The projection** replaces `q` by `q + dq` with the smallest `dq` that meets the rows:

```text
minimise  sum_j ( dq_j / d_j )^2    subject to  M ( q + dq ) = g_M              move = max_j |dq_j| / d_j
d_j = v_ref  for velocities and footing translations,         max( v_ref / ell , max |w| )  for footing rotations      (the scales of §17.1)
```

*Method.* Divide each row by its largest `|m_ij| d_j`, and solve for `dq_j / d_j` with LSQR or CGLS started from zero. Started from zero they give the
minimum-norm solution, dependent rows included; a factorisation of `M M^T` breaks on them. Stop when `omega` of §17.1, over the rows `M`, is at most
1e-14 at the corrected field, or after 10,000 iterations, which counts as a failure and is treated like a move above the limit below. For LSQR's own
tolerances `atol = btol = 1e-12` is enough: values from 1e-8 to 1e-15 gave the same certified value, in at most 263 iterations (small runs, up to 323
tetrahedra). Then set every unknown that a homogeneous row with one entry fixes to exactly `0.0`.

*In the reduced unknowns.* After the elimination of 6.2 block 1 holds for every `y`. Project in `y` then, so that the walls stay exact: the rows are
blocks 2 to 4 times `T`, without those that `T` empties (entries below 1e-10 of the original row), and the scale of `y_l` is `v_ref` over the length
of column `l` of `T`. Any positive scales give a valid correction. Measure `move` on `q`. Instead of an iteration one may factorise
`[ I G^T ; G -1e-9 I ]`, with `G` the scaled rows, and repeat the solve on the remaining residual until it no longer halves, at most 8 times. That is
what the joined runs did; 1e-16 was left.

*The field of a clearance program* (5.4, 5.8) is a `q` and has no `y`. Project it with the first method, on all the rows of `M`. For `support` do so
with `d / d_unit`, before the multiplication by `d_unit`. The blind runs did that: at most 123 iterations and a move of 4e-11.

*Why.* The solver meets its rows to its tolerance and leaves the `Z` conditions near the apex, not on it. At 20 degrees with 3,421 and 7,946
tetrahedra the checker's projection then moved the field by 1.1e-6 and 2.5e-6, over its limit of 1e-6.

**How far it may move.** Apply the projection to a candidate when `move <= 1e-4`, and to an interior field when `move <= 1e-3`. A candidate that moves
more is no longer the solver's. Then:

1. Project again without the rows of `Z`. If that move is within the limit, the face does not fit this field: go on without `Z` and without an
   interior field (not yet run).
2. Otherwise store the solver's field as it is, and write the move in the record. The result will stay an estimate. A move of 3.0e-4 ended
   `projection_move_too_large`.

### 5.3 Which conditions are row-forced (recommended)

A vertex between two fixed facets has `d_ei = 0` whatever the field does. Such a condition is **row-forced**: `arg_j = 0` at every field that meets
the rows of 5.2 without `Z`. It cannot open, the checker leaves it out of its repair, and a `Z` row for it would only be a dependent row that the
checker must prove (§19.2.1 item 5). There are two ways to find them.

**From the elimination** (6.2), exact: `j` is row-forced when every entry of `R_j T` is at most 1e-12 of the largest entry of `R_j`. Use it when
`alpha_e > 0` in every element. Blocks 2 and 3 are then empty, so the test is the definition. In a mixed body it can miss a condition that the walls
hold only together with the isochoric rows. Such a condition then ends in class apex, which is sound but adds dependent rows to `Z`. For `support` the
column of `tau_s` belongs to `T`, so a jump that the prescribed motion itself opens is not mistaken for zero.

**By a random probe**, for mixed bodies, or when there is no elimination:

1. Draw `q` with independent standard normal entries, from a generator with a fixed seed. Subtract its projection onto the homogeneous rows,
   `M dq = M q`, with an LSQR tolerance of 1e-16 and at most 20 iterations per unknown.
2. Divide every `arg_j` by the largest one of its kind, and the largest by no less than `v_ref / L_ref` for flow and `v_ref` for jumps (no run needed
   this floor).
3. Repeat with a second draw. `j` is row-forced when the ratio is at most 1e-10 in both.
4. For `support`, also test one particular solution of `M q = g_M`, the minimum-norm one. The draws see only homogeneous rows: on a plate beside a
   fixed wall they named 30 conditions, and 6 of them had an argument that is constant and not zero.

*Evidence.* The two ways gave the same set on all nine problems of the joined runs (0 to 230 conditions). Two were `support` queries, and three used
one mixed body of 108 tetrahedra. The blind runs agreed on a second mixed body, 276 tetrahedra with 76 row-forced conditions, as a ray and as a
`support` query. So the case where the first way can miss a condition rests on two bodies. On the footing with fixed walls, 30 degrees and 323
tetrahedra, the row-forced arguments were at most 3.6e-16 and all others at least 2.3e-3.

### 5.4 The clearance program (recommended)

One conic program answers three questions: which conditions can open, which are held at their apex, and which field opens the others. It holds neither
the objective nor the work row. Loads and `k` appear nowhere in it, so several ray queries with the same mesh, `alpha`, walls and restrained
components may share it (not yet run).

*Variables:* all of `x`, and one `clr_j` for every inequality condition that is not row-forced and not in a face `Z` already declared (5.8).

```text
minimise    - sum_j wgt_j clr_j / nat_j  +  (prox / 2) |x|^2
subject to  every equality row of §15.4 except the work row
            the cones of §15.4, the head of condition j reduced by hf_j clr_j
            -box <= v <= box                                                 every velocity entry
            -box <= u_f <= box,   -box / ell <= w_f <= box / ell             every footing; not for support, where V is prescribed
            low_j <= clr_j <= cap_j
```

In the form of §15.4 the cone rows get the entry `+hf_j` in the column of `clr_j`, in the head row, with right side 0. Cones without a clearance stay
as they are.

**Solve it in unknowns that are all velocities.** Multiply the six rows of every flow condition by `h_e`, and take `h_e r`, `h_e z`, `h_e clr_j` and
`ell w_f` as the unknowns. This is exact. Every clearance then has `nat_j = 1` and `cap_j = 1e-3`, and divided by `h_e` that of a flow condition is
the `clr_j` of the other sections. *Why:* in the unknowns of §15.4 a strain rate has the size `1 / h_e`, so the solver's absolute tolerances and the
proximal term of 5.5 would depend on the unit of length and on the grading of the mesh. *Evidence:* the footing of 323 tetrahedra, stated in mm. In
the unknowns of §15.4 attempt 1 gave no field, attempt 2 did, all four lines of its retry ended `InsufficientProgress`, and 9 conditions that can open
were left in class ray. In these unknowns attempt 1 was `Solved` after the 26 iterations that it takes in m, with the same classes. The large runs
used the unknowns of §15.4, in m.

| Constant | First solve | Why |
|---|---|---|
| `box` | 1; for `support` (with `d / d_unit`) 100 | only a unit for homogeneous rows. For `support` the soil may move faster than the plate: 3.2 times on a pressed cube, where a box of 1 made this program `PrimalInfeasible` although the main Upper has a solution. With two soils the box of 1 can stop a ray form as well; the retry of 5.6 then uses 100 |
| `cap_j` | `1e-3 nat_j` | a small cap can be reached by all conditions together. Without one a few grow and the others stay at zero |
| `wgt_j` | 1 | |
| `low_j` | 0 | |
| `prox` | 0 | 5.5 |

If attempt 1 of a `support` program ends `PrimalInfeasible` with 100, repeat attempt 1 with 1e4 once, before attempt 2: the proximal term does not
change what is feasible (not yet run).

*Why a clearance that stays at zero means "cannot open".* The conditions are convex and positively homogeneous. Adding a small multiple of a field
that opens `j` lowers no clearance and raises `clr_j`. So for the ray forms, at an optimum that the box does not stop, every condition that can open
sits at its cap. When the box stops it, and always for `support`, the set of fields is convex but not a cone. Only a mixture is then possible, and it
lowers the other clearances by its share. A condition that can open may then stay at zero when the caps cannot all be reached together. The mean of
one opening field per condition still opens them all, because the conditions are convex, and this is why the second solve of 5.6 can find them. A
condition that is stuck by mistake costs a looser bound or a refusal, never truth.

That all caps are reached at once is measured and not proved. It held on the footings of one soil where the plain solve ended `Solved`, up to 19,040
tetrahedra (10 degrees, rollers). Where the plain solve stalled (30 degrees, fixed walls, 3,495 tetrahedra) 325 conditions stayed in between, and two
small problems in 5.6 left some although the solve ended `Solved`. The retry of 5.6 is for them.

### 5.5 Solving it

**Attempt 1, plain.** `prox = 0`, `patient`, `max_iter = 50`, one try. Keep the field when it is `Solved`, and also when it is `AlmostSolved` with
every `clr_j > 0.99 cap_j`: a cap that is reached is a property of the field and needs no proof of optimality (run once, certified). Anything else
goes to attempt 2.

**Attempt 2, with a proximal term.** `prox = 1e-3` on the unknowns of 5.4 other than the clearances, all of them velocities. Take the next line only
after a status that maps to `numerical_error`; lines 2 to 4 are changes to `default`:

1. `patient`;
2. `dynamic_regularization_enable = false`;
3. `static_regularization_constant = 1e-7`, `max_iter = 400`;
4. both reduced gaps 1e-3, `reduced_tol_feas = 1e-6`.

Accept `solved` and `almost_solved`. Any other end means that there are no classes: see 6.10.

*Why plain first.* The term makes the program easy (32 iterations where the plain one crawled for 91 and stopped), but it can hold a condition at zero
that could open, so a retry is needed. At 7,946 tetrahedra the step took 2,071 s plain and 4,486 s with the term. Plain solves that converge took 12
to 44 iterations. *Why `patient`.* On the 323 tetrahedra above, attempt 1 ended `AlmostSolved` with Clarabel's defaults and two more solves followed;
with `patient` it ended `Solved`, with the same 305 conditions at the apex. On the two pieces of 8.4 it ended `Solved` after 28 and 15 iterations. The
large runs used the defaults, so `patient` is not yet run here above 4,823 tetrahedra.

### 5.6 The classes

Let `rel_j` be `arg_j` at the field, over the largest argument of its kind at that field. No floor is needed when some condition of that kind is at
its cap, and the threshold was calibrated that way. If none is, the largest argument may be noise: then divide by no less than `v_ref / L_ref` for
flow or `v_ref` for jumps (not yet run).

**Retry, one pass.** A second solve is needed

- after attempt 1, when some condition has `1e-6 cap_j <= clr_j <= 0.99 cap_j`, or has `clr_j < 1e-6 cap_j` and `rel_j > 1e-4`;
- after attempt 2, when any condition is below `0.99 cap_j`.

In both cases it retries **every** condition below `0.99 cap_j`, so that `clr_j` and `rel_j` of a condition always come from the same field. It is the
same program with

- `box = 100` also for the ray forms. A condition may stay low only because the velocities reached the box of 1;
- `wgt_j = 1` for the conditions below `0.99 cap_j` after attempt 1 and `1e3` after attempt 2, and 0 for those at their cap;
- `low_j = clr_j / 2` for the conditions at their cap and 0 for the others;
- the same `cap_j` and `prox`, the default `max_iter`, and the lines of attempt 2.

If it ends `solved` or `almost_solved`, its field replaces the first one, and the retried conditions take their new `clr_j`. Otherwise keep the first
field.

*Evidence.* With a weight of 1 after attempt 2, 9 conditions stayed undecided at 323 tetrahedra; with 1e3 none. On a confined block of 48 tetrahedra
(`alpha = 0.285`, more than real soil has) a retry of the undecided conditions alone left 10 others with their old clearance of 0 and a new argument.
They looked like class ray, and every one can open; the retry of all below the cap opened them. On 276 tetrahedra with a soil of 10 degrees over one
of 25 degrees the velocities reached the box of 1, and two conditions that can open ended at 3.6e-7 and 0.79 of their cap. A retry with a box of 1
left the smallest clearance at 2.1e-6 of its cap, just above the limit. With a box of 100 all reached their cap, with the same 167 conditions at the
apex.

**The five classes**, at the last accepted field:

| Class | Test | In the main solve (6.3) | In `Z` |
|---|---|---|---|
| **equality** | `alpha_e = 0` or `tau_F = 0` | rows and cone kept | never; the format refuses it |
| **row-forced** | 5.3 | rows and cone dropped | no |
| **apex** | `clr_j < 1e-6 cap_j` and `rel_j <= 1e-4` | rows kept as `R_j q = 0`, cone dropped | yes |
| **ray** | `clr_j < 1e-6 cap_j` and `rel_j > 1e-4` | kept, not lifted in 6.7 | no: `Z` can only say that the argument is zero |
| **open** | all others | kept; only these are lifted in 6.7 | no |

Two confusions cost something. An apex condition taken as row-forced frees a velocity that the cones hold. An equality condition taken as row-forced
loses the dissipation of a von Mises region.

**A condition of class ray is undecided**: it was not raised, and it is not at its apex. If it cannot be raised at all, no interior field clears it,
and a candidate that breaks it stays an estimate. If only the proximal term held it back, the rounds of 5.8 can still raise it, so it keeps its
clearance there. Report how many there are. None was left in the runs of this route; in an earlier run with 30 degrees, fixed walls and 3,495
tetrahedra 6 were left after the retry.

*Evidence for the limits.* On the 323 tetrahedra 3,973 clearances were above 0.99 of their cap and 305 below 1e-7 of it, none between. The 305
arguments were at most 2.4e-9, and the smallest of an open condition 2.5e-3. An earlier limit of 1e-6 instead of 1e-4 left three apex conditions at
3.7e-6 and 6.1e-6 out of `Z` on meshes of 2,208 tetrahedra, and the checker refused both interior fields.

### 5.7 The face `Z` (recommended)

`Z` is the class apex, written as `apex_zero` by §19.2.1 item 1. If the class is empty, write no array: an empty one is refused. `Z` belongs to
`result_sha256`, so it is final before the hash. The dual `apex_zero_dual` is never needed.

*Why it exists.* At 30 degrees with fixed walls, 305 conditions are forced to the apex by the cones together with the rows. No field clears them, so
without `Z` the checker ends with `interior_field_invalid`. A wrong `Z` costs bound quality or the certificate, never truth (§19.2.1 item 10).
Coarsest footing meshes: 305, 121 and 8 conditions with fixed walls at 30, 20 and 10 degrees; 28, 0 and 0 with rollers.

### 5.8 Interior field of an Upper (recommended, only when needed)

**Is it needed?** On the final field, compute `c~_j` and the scales of §17.4 step 3, with the floors of amendment 6. Let `P` be the conditions outside
`Z` with `c~_j > 0.5e-12 D_scale` of their kind, half the checker's margin, so that a rounding difference hides none.

- `P` empty: **store no interior field.** The checker repairs nothing. This is the usual end after an opening solve (6.7).
- some `c~_j > 1e-6 D_scale`: no interior field helps (`flow_violation_too_large`). The attempt failed (3.5).
- otherwise a field is needed. Without one the result ends as `no_admissible_correction`.

**First choice, the clearance field** of 5.6. Project it onto the same rows, `Z` included (5.2). Then give it the size of the candidate:

- *Every entry of `g_M` is exactly 0* (`ray`, `fixed_components`): multiply it by `max |v| / max |v_int|`, unless one of them is 0. The rows and
  conditions are homogeneous, so nothing else changes, and `mu` shrinks in proportion: on a small pad from 8e-3, which is refused, to 8e-5.
- *`support`:* multiply it by `d_unit`, so that both fields have `V = d`. Then shorten it, `q_int := q + s ( q_int - q )` with
  `s = min( 1 , max |v| / max |v_int| )`. A convex combination keeps `V = d` and every other row. `mu` grows by `1 / s`, and the field that the repair
  gives stays the same.

Then run the checker's test in advance:

```text
each kind with a condition in P has D_scale_int > 0
c~_int <=  1e-12 D_scale_int     at every condition outside Z
c~_int <= -1e-6  D_scale_int     at every condition of P
mu = max over P of  c~ / ( c~ - c~_int )
```

`D_scale_int` is the scale of the interior field, with its floors. Let `rise` be the value (7.1) of `(1 - mu) q + mu q_int` minus that of the
candidate, `U`. Accept the field when the three tests hold, the blend has `W1 > 0` (not for `support`), and

```text
mu <= 1e-4 ,       rise < 5e-4 c_u ,       |rise| <= ( 0.5e-6 + 50 mu ) |U|                  c_u of 6.6, times d_unit for support
```

The last limit is half of what §17.7 allows for a repaired value. Above it the checker answers `repair_too_large`, however small `mu` is. If only this
last test fails, shorten the field once more with `s = 50 mu |U| / |rise|`, or multiply it by this `s` for a ray form: `mu` grows by `1 / s` and the
rise stays. *Evidence:* the clearance field of a `support` query on 276 tetrahedra was 73 times faster than the candidate. Unshortened it had `mu`
8e-9 and a relative rise of 3e-6, and the result was refused. Shortened in either way it was certified, with the same value.

Do not ask instead for one clearance relative to the largest strain rate of the mesh: the caps are local, `1 / h_e`, so such a bar refuses every
graded mesh.

*Evidence.* On twelve small problems solved without an opening solve the results were certified, nine with this field and three with `P` empty. The
engine's `mu` agreed with the checker's to eight digits. At 30 degrees with fixed walls the repair raised the value from 103.39242 to 103.40569.
*Limit:* on two adaptive meshes at 20 degrees (2,076 and 3,939 tetrahedra) a reused field that had passed a weaker test was refused. The test above
was not run on them, so the second choice stays.

**Second choice, rounds on the face.** Solve 5.4 again, in the same unknowns, with the rows `(h_j, z_j) = 0` for every entry of `Z`, without their
clearances, and with `prox = 0`: on the face the plain program converges, and the term would leave the clearances small (`mu` 1.6e-3 with it against
2.7e-5 at 7,987 tetrahedra). Use the box that the last accepted clearance solve had.

There are at most 4 rounds. At the start every clearance is *to be raised*, with `cap_j = 1e-3 nat_j` and `low_j = 0`.

1. Solve with `wgt_j = 1` for the clearances still to be raised and 0 for the others, the settings lines of attempt 2 and the default `max_iter`. If
   it does not end `solved` or `almost_solved`, stop with the field of the last good round.
2. Keep this field. A clearance counts as raised when `clr_j >= 0.5 cap_j`.
3. For the next round hold each clearance that is raised, now or earlier, at `low_j = 0.5 clr_j`. The others get `low_j = 0` and a tenth of their
   `cap_j`.
4. Stop when none is left to raise, or when a round after the first raised none.

Two rounds were needed in a blind run with two soils, where the clearance field from a box of 1 had been refused with `mu` 0.077; the result was
certified. With the retry of 5.6 the clearance field itself was accepted there, with `mu` 1.1e-5.

Project, scale and test this field like the first. Store, of the fields that pass, the one with the smaller blended value. If none passes, store the
one with the smaller `mu`. Without any field the result goes out without one.

## 6. Upper: the main solve

Both Uppers take the same route. The control has no jump block: its nodes are global, and its conditions are the `4 E` flow vertices.

### 6.1 One form for all queries

| Query | `Norm(y) = 1` is | Solved |
|---|---|---|
| `ray` | `W1 = 1` | minimise `D - W0` |
| `fixed_components` | `W1 = 1`, with `F0` = the fixed values and `F1` = `direction` (§7) | the same. Fixed values are loads, so the wall rows stay homogeneous |
| `support` | `tau_s = 1`, with `V = tau_s d` and the new unknown `tau_s` | the same, `W0` without its `F0` term |

Written with `tau_s`, a `support` query has homogeneous rows like the others. Every field with `tau_s > 0` can be divided by it, and all later steps
apply word for word.

### 6.2 Eliminate the velocities that walls and footings fix (recommended)

**Result.** A matrix `T` with independent columns, such that `q = T y` runs over exactly the `q` that meet row blocks 2 to 5 of §15.4 (control) or 3
to 6 (jump), without the work row. For `support`, `V = tau_s d` takes the place of `V = d`, and `tau_s` is one of the `y`. These rows then leave the
program.

**Applies** always. Every such row holds the velocity of one node only, plus `V`. So the work is a loop over nodes with matrices of three columns. A
node is a pair `(e, a)` in the jump formulation and a mesh node in the control.

1. **Collect** for every node its rows, as pairs `(a_v, a_V)` meaning `a_v . v + a_V . V = 0`. A node may have rows from several walls, from a wall
   and a footing, or from two footings. Rows without a velocity, the restrained components, go into a list `H` of rows on `V`.
2. **Unit of rotation.** With `arm_f` the largest absolute component of the arms of footing `f`, or 1 if all are 0, use `arm_f w_f` as the unknown in
   place of `w_f`. The rank decisions then do not depend on the unit of length.
3. **Nodes without a footing row.** Without rows there are three unknowns. Otherwise take the singular values of the matrix of the `a_v`; one counts
   as zero when it is at most 1e-10 of the largest. Let `K` be a basis of the null space. Make it an echelon basis, so that a wall along an axis
   leaves plain components and `T` stays sparse: choose as many independent rows of `K` as it has columns (QR of `K^T` with column pivoting), multiply
   `K` from the right by the inverse of that square block, scale its columns to length 1, and set entries below 1e-13 to 0. Then `v = K y`. Rank 3 is
   a fixed node, `v = 0`.
4. **Nodes with a footing row.** The first footing that holds the node gives `v = u_f + w_f x arm = M_a V`, with the arm as it stands in the rows of
   §15.4. Insert this into **every other** row of the node, from a wall or from a second footing. Each becomes a row `(a_v^T M_a + a_V) . V = 0` for
   `H`; drop those whose entries are all below 1e-13. So a plate that touches a symmetry plane, a wall or another plate needs no special case.
5. **The footings.** Ray forms: `V` is free if `H` is empty, and otherwise `V = K_V y_V` with the null space of `H` by the rule of step 3. `support`:
   `V = tau_s d`. Test `d` first: if `|H_i . d| > 1e-12 max |d|` for some row, in the units of step 2, the walls forbid the prescribed motion. Record
   `primal_infeasible` without a solve.
6. **Assemble and check.** In the units of step 2, the largest entry of `row . T` is at most 1e-12 of the largest coefficient of the row, for every
   eliminated row. (An arm in mm would otherwise make the check 1000 times looser.) Keep this check in release builds. If it fails, two planes meet at
   a tiny angle: repeat the node with the next larger rank. Fewer free velocities are always admissible and can only raise the value (not yet run).
7. **Is there a mechanism?** If all entries of `Norm` in `y` are at most 1e-12 of its largest coefficient in `q`, both in the units of step 2, no
   admissible field does work on the reference load. Record `primal_infeasible` without a solve. In the jump formulation the conflict may sit in the
   cones instead; then the solver reports it.

*Evidence.* On the footing with fixed walls and 4,125 tetrahedra, the scaling of 6.4 alone ended in `InsufficientProgress` after 137 iterations. With
6.2 and 6.3 added, all main solves of the large runs up to 9,059 tetrahedra gave a usable field.

### 6.3 Take out the cones that cannot open (recommended)

**Applies** when some `alpha_e > 0`. An interior-point method needs a point strictly inside every cone, and the classes row-forced, apex and ray have
none. The first two are taken out: treat each class as the table of 5.6 says, with `(h_j, z_j) = 0` where the cone is dropped. The rows of a
row-forced condition may go because the rows that stay imply them. A condition of class ray that really cannot open has to stay, so a main program
that holds one has no interior and may end `almost_solved` or worse.

This needs the classes, so the clearance program runs **before** the main solve. It can, because it reads only the program.

### 6.4 One factor per cone, and the program (recommended)

Element volumes on the large runs differed by 2e6, more than Clarabel's own equilibration takes out.

**The power unit** of condition `j` is `p_j = m_j str_j`, with

```text
str_j = max( k + 3 alpha prs_j ,  0.1 max over all conditions of ( k + 3 alpha prs_j ) )          k, alpha of e, or of e- for a jump
prs_j = P0 + bm . x_j - min over the mesh nodes of bm . x                                          a rough mean pressure at x_j
bm    = mean of b0_e over the mesh, weighted by volume
P0    = max( 0, - min over all traction facets and their vertices of t0 . n )                      0 without traction facets
```

`x_j` is the vertex, or the position of facet node `B` for a jump. With a mean stress `-prs` the yield condition reads `sqrt(J2) <= k + 3 alpha prs`,
so `p_j` times a head is about the power that the condition dissipates, and the multiplier of its row, over `p_j`, is a stress over the local
strength. Both are of order 1 where the soil works. Any positive `p_j` is exact, because a scale changes no solution. So layers, slopes and sideways
body forces only make it a poorer scale. Loads of `b1`, `t1`, `F0` and `F1` are left out, because their size is not known yet. If even the largest is
0, there is neither strength nor dead load: take 1. The floor of 0.1 is for `k = 0` or small `k` without a surcharge. Floors from 1e-3 to 1 gave the
same value there, but with 1e-3 the opening field cost 18 times more.

**The change of variables.**

- `(h'_j, z'_j) = p_j (h_j, z_j)`: **one factor for the whole cone**, because a factor per component would change the cone. Multiply the rows of
  condition `j` by `p_j` too; `C_j` then stays as it is.
- `y'_l = col_l y_l`, with `col_l` the largest absolute entry of column `l` in the kept rows `p_j R_j T`, and at least 1e-12 of the largest `col`.
  Below, `T' = T diag(1 / col)`.
- `nrm` = the largest absolute entry of `Norm` in `y'`. Divide the normaliser row by `nrm` **and keep its right side 1**. All variables then come out
  multiplied by `nrm`.

**The program:**

```text
minimise    sum_j cost_j h'_j  -  W0( T' y' )            cost_j = sqrt2 k / str_j  (flow) ,   k_J / str_j  (jump)
subject to  p_j R_j T' y'  -  C_j (h'_j, z'_j)  =  0     open, ray, equality
            p_j R_j T' y'                       =  0     apex
            Norm( y' ) / nrm                    =  1
            (h'_j, z'_j) in SOC6 or SOC3                 open, ray, equality

back:       q = T' y' / nrm ,        U_s = objective / nrm
```

*Why the right side is 1.* `1 / nrm` would be the same program up to a factor, but some of Clarabel's tolerances are absolute. One footing stated in
mm and GPa gave, with `1 / nrm`, a certified value 45 times too high after 121 iterations; with 1 it took 15 iterations and gave the right value. In m
and kPa, m and Pa, and mm and GPa the form above gave the same iteration count.

The dead loads may stay in the objective. Moving them into the strengths changed nothing.

### 6.5 Attempts (recommended)

| # | Attempt |
|---|---|
| 1 | the program of 6.4, `patient` |
| 2 | the same with the other built-in linear solver |
| 3 | the same with `static_regularization_constant` 1e-7 |
| 4 | the program of §15.4 as it stands, `patient`, finished by 6.10 |

3.5 says what follows each outcome. As a ladder this list is not yet run. In the blind runs attempts 2, 3 and 4 were each started on their own on 276
tetrahedra, and certified.

*Evidence for the regularisation* (PARDISO, 2,104 tetrahedra, fixed walls, refinement at its defaults): the plain program with 1e-8 gave no value.
Scaled, 1e-8 ended `AlmostSolved` with a residual of 3.7e-7, 5e-8 `Solved` after 26 iterations with 4.1e-9, and 5e-7 `AlmostSolved` with 4.1e-8.

*Evidence for the patient refinement:* at 4,235 tetrahedra with rollers the scaled program with 5e-8 took 78 iterations and stopped at a residual of
6e-8 without it, and 24 iterations and 5.3e-9 with it.

*Evidence for attempt 3:* at 4,125 tetrahedra, scaled but without 6.2 and 6.3, `patient` ended `InsufficientProgress`, while 2e-7 and 5e-7 ended
`AlmostSolved`. 1e-7 itself was not tried for an Upper of that size.

### 6.6 From the solution to a field (recommended)

1. **Velocities.** `q = T' y' / nrm`. Ignore the solver's heads and tails: they satisfy their cones by construction and hide every violation.
2. **Equalities.** Project `q` in the reduced unknowns (5.2): `theta = 0` and `n . c_FB = 0` of the class equality, and the apex rows. This comes
   before step 3, because it moves velocities of neighbouring conditions.
3. **Cone variables from velocities**, with `d = B_ei v` and `c = c_FB`, and with the `alpha` of each element and the `tau` of each facet:

   ```text
   flow   theta = d_1 + d_2 + d_3
          z = ( (d_1 - d_2)/sqrt2,  (2 d_3 - d_1 - d_2)/sqrt6,  d_4/sqrt2,  d_5/sqrt2,  d_6/sqrt2 )
          r = theta / (3 sqrt2 alpha_e)   for alpha_e > 0 ,      |z|   for alpha_e = 0
   jump   (y1, y2) = ( T1 . c, T2 . c )
          rho = n . c / tau_F             for tau_F > 0 ,        |(y1, y2)|   for tau_F = 0
   ```

4. **Lack.** For every condition of class open

   ```text
   lack_j = p_j ( |z_j| - h_j )        positive: the flow rule is broken by that much power          worst = the largest lack_j
   ```

   The large runs had 4e-10 to 1.1e-7.
5. **The size of the value.** With `D` the dissipation (7.1) of this field,

   ```text
   c_u = max( |U_s| ,  D / Norm(q) )
   ```

   An Upper is the difference of a dissipation and the work of the fixed loads. Where the fixed loads nearly use up the capacity the value is close to
   0, and a difference relative to `|U_s|` says nothing. So 5.8, 6.7 and 6.8 read differences against `c_u`.

If `worst <= 0`, or if the class open is empty, go to 6.8.

`r` divides by `alpha`, so a small `alpha` magnifies errors of `theta`. Below 10 degrees (`alpha = 0.0576`) one footing was run, at 2 degrees
(`alpha = 0.0116`) on 276 tetrahedra, and certified.

### 6.7 Open every condition a little (recommended)

**Applies** when `worst > 0`.

**Why.** Left alone, the worst violation reached 1.3e-6 and 2.7e-6 of `D_scale` on two meshes of about 8,400 tetrahedra, over the checker's limit.
Where it passed, the checker's repair cost 5 to 10 on a value of about 105, because it takes whatever interior field it is given. A margin inside the
main solve made that solve harder. So a second solve finds the **cheapest** field that opens everything, and a tiny multiple of it is added.

**The opening program** has the variables, rows, factors and units of 6.4, and `patient`, with three changes: no normaliser row; the heads of class
open lifted by one unit of power; a credit for work on the reference load.

```text
minimise    sum_j cost_j h'_j  -  W0( T' y' )  -  credit Norm( y' )
subject to  the rows of 6.4 without the normaliser row
            ( h'_j - 1 ,  z'_j ) in its cone        open             right side -1 in the head row of the cone
            ( h'_j ,      z'_j ) in its cone        ray, equality
```

Lifting a row-forced or apex condition would make it infeasible. Lifting an equality condition costs dissipation and gains nothing.

**The credit.** Added to a field of value `U_s`, the opening field costs `D - W0 - U_s Norm`. So the credit should be near `U_s`, but not at it: there
the collapse mechanism is free and the set of solutions is unbounded (`InsufficientProgress` in a small run). Too low is unbounded as well, once the
credit falls below the smallest load factor that the body carries.

| # | `credit` | Extra row | When |
|---|---|---|---|
| 1 | `U_s - 0.1 c_u` | none | always |
| 2 | `U_s - c_u` | `Norm(y') / nrm >= 0` | after attempt 1 ends without `solved` or `almost_solved` |

Without fixed loads `c_u` is `|U_s|`, and the two credits are `0.9 U_s` and 0. With `|U_s|` in the place of `c_u` both would lie at `U_s` when the
value is close to 0. *Evidence:* on 276 tetrahedra, with a fixed load on the footing that left 1e-5 of its capacity, both attempts with `|U_s|` ended
`InsufficientProgress`, in each of three main attempts. With `c_u` attempt 1 was `Solved` after 16 iterations.

In attempt 2 the row removes all fields with negative `Norm`, so any credit below `U_s` is bounded. *Evidence:* a footing that carries only load
factors from about 1,000 to 1,025 was `DualInfeasible` with attempt 1 and certified with attempt 2. Do not combine the row with the credit of attempt
1: that ended in `NumericalError` on a control mesh of 768 tetrahedra.

**Blend.** Take the velocities of the opening solve through 6.6 (without `nrm`) and call them `q_o`. Let `least` be minus the largest `lack_j` of
`q_o` over class open. It should be 1. If it is not positive, the attempt failed.

```text
blend = 1.01 worst / least ,            q := q + blend q_o                                          (6)
```

`lack_j` is convex and positively homogeneous in `q`, hence subadditive. So after (6) `lack_j <= worst - 1.01 worst < 0` at every open condition, and
the checker has nothing to repair there. The other rows are linear and stay as good as they were. Recompute `lack_j` and require that none is
positive.

**If both attempts fail**, keep `q` and go to 5.8 for an interior field. That happened once in the large runs (510 tetrahedra), and the checker's
repair then cost 0.02.

*What it costs.* One more solve of the size of the main one. The value rose by at most 0.092 on 102.3 at 9,059 tetrahedra, and by 0.117 on 16.8 at
24,378. On the 323 tetrahedra of 5.6 it rose by 1.1e-4, against 1.3e-2 for the checker's repair with the clearance field.

### 6.8 Normalisation, and the tests on the field

**After (6) the normaliser is no longer 1.** It is `Norm(q) + blend Norm(q_o)`; the joined runs were off by 3e-9 to 7e-8, and a provoked bad case by
50 %. The value is still right **when it is the ratio** `(D - W0) / W1`, because all conditions are homogeneous and the bound needs only `W1 > 0`.
`D - W0` alone, and the solver's objective, are then not the value.

1. Compute `W1` from the final velocities, and read `tau_s` from the final `y`, after all projections and the blend.
2. If the normaliser fell below 0.5, drop the blend and use attempt 2 of 6.7 (not yet needed).
3. **Ray forms (required):** `W1 > 0`. If that is false, NaN included, the field bounds nothing: this attempt gives no value, and its status is
   `numerical_error`. Dividing `q` by `W1` is optional and changes no verdict.
4. **`support` (required):** divide `q` by `tau_s > 0`, multiply by `d_unit`, and then write `V = d` from the query's own numbers and `v = M_a d` at
   the nodes of the footings. The checker measures the plate against `d` (§17.1, §19.6.2).

**The engine's tests** (recommended). `U_1` is the value (7.1) of the field before (6), `U` that of the final field, both with `d / d_unit` for
`support`, as `U_s` and `c_u` are:

| Test | Accept | If not |
|---|---|---|
| `\|U_s - U_1\| / c_u` | 1e-3 | the optimum was not reached, whatever the status says: the heads were above what the velocities need. Two von Mises solves ended `AlmostSolved` with 3.8 and 3.9 %, and their values were 6 % too high. Good solves agree within 1e-6 |
| `(U - U_1) / c_u` | 1e-3 | the main solve was too rough for a cheap opening. The limit is a strict choice: the run at 24,378 tetrahedra rose by 0.7 % and was certified all the same. Above 5,000 tetrahedra report the number and stop (3.5) |
| `P` of 5.8 | empty, or an interior field passes | the result would be refused |

A field that fails a test stays a candidate, and the attempt counts as failed (3.5). Of several candidates store the one with the lowest value among
those that pass the last test. If none does, store the one with the smallest violation.

*A check of the implementation.* With `C_o` the optimum of the opening program, `U - U_1 <= blend ( C_o - (U_1 - credit) Norm(q_o) ) / Norm(q)`, with
equality when every `alpha_e > 0`. The two sides agreed to the digits printed in all friction-only small runs.

### 6.9 No friction at all

When `alpha_e = 0` in every element, all conditions are in the class equality. Every cone has an interior, because the heads are free to grow, and
nothing can need opening. Skip 5.3 to 5.8, 6.3 and 6.7. Keep 6.2, 6.4 with `str_j = k`, 6.5, and steps 1 to 3 and 5 of 6.6. The projection is what
matters then. *Evidence* (one eighth of a footing, PARDISO, plain program against this route): 6.0518 against 5.7075 at 4,360 tetrahedra with rollers,
6.1831 against 5.8382 at 1,908 with fixed walls. Most meshes above 1,000 tetrahedra end `AlmostSolved`; the first test of 6.8 says whether that is
harmless.

The control with fixed walls and `alpha_e = 0` usually has no mechanism (§10), so `primal_infeasible` is the right answer there.

A body with von Mises and frictional regions is **not** this case. It runs all sections.

### 6.10 Without the reduced program

This branch serves attempt 4 of 6.5, and an engine without the elimination.

1. Solve the program of §15.4 with `patient`, and `V = d / d_unit` for `support`. Take the velocities.
2. Project onto all rows of 5.2, `Z` included if there are classes.
3. Go on with 6.8, from its step 3, and 5.8. Here `tau_s` is 1, because `V = d / d_unit` is a row, `U_s` is the objective of the solver, and `c_u`
   follows from step 5 of 6.6. In step 4 the velocity of a footing node is `v = u_f + w_f x arm`, with `V = d` and the arm of the `footing` rows of
   §15.4; the elimination is not needed for it. There is no opening solve, so an interior field is usually needed (5.8).

*Without classes* (5.5 failed): no `Z`, and no interior field unless the rounds of 5.8 give one. The result can be certified only if nothing needs a
repair. The reduced program may still be used then, with the row-forced conditions of 5.3 dropped and all other cones kept. On the 323 tetrahedra that
gave the same value to 2e-8, but the opening program was `PrimalInfeasible`, as it must be with apex conditions in class open. Skip 6.7.

*Optional, for `E <= E_small`:* take this branch first and compute the classes only if `P` is not empty. At 10 degrees with rollers and 6,382
tetrahedra the plain solve needed no helper and was certified with the same value to ten digits in 183 s instead of 925 s. We do not recommend it
above `E_small`, because the plain solve fails more often there.

## 7. The result

### 7.1 Value and objective (required)

Both come from the **stored** field, after every addition, projection and blend. Never take the solver's objective: it is scaled, lacks the constant
of the dead loads, and belongs to another field.

| | `value` | `objective` |
|---|---|---|
| Lower, ray forms | `lambda`, one double | `-value`, exactly (`result_objective`) |
| Lower, `support` | `sum d_fc R_fc` from the stored `resultant` | `-value`, exactly |
| Upper, ray forms | `(D - W0) / W1` | `c^T x` at the stored velocities with the cone variables of 6.6 step 3, which is `D - W0` |
| Upper, `support` | `D - W0`, without the `F0` term | the same number |

```text
D  = sum_e sum_i (V_e / 4) pi_ei  +  sum_F sum_B (A_F / 6) pi_FB                       §17.4 step 1, no test of the domain
pi_ei = k theta / (3 alpha)       alpha > 0 ,      sqrt2 k |e|   alpha = 0
pi_FB = k (n . c_FB) / (3 alpha)  alpha > 0 ,      k |c_t|       alpha = 0             k, alpha of e-
```

- **Conditions of `Z` use the same plain formulas.** §19.2.1 item 8 charges them `max(0, pi)`, but amendment 6 replaced that in the certified value,
  and §17.4 step 1 compares the stored value with the plain ones. On a field that lies on `Z` the two agree to rounding. So compute both values, and
  take a difference above `1e-9 |U|` as a sign that the field is not on its declared face. Do not divide by `D`: it is exactly 0 when every `k` is 0.
  On a field that was not projected the version with `max` ended `value_mismatch`.
- Evaluate `d_ei` from velocity differences and add long sums pairwise. The checker compares to 1e-6.
- The value is the multiplier of the query as stated, dead loads included. For the footing of 4.2 it is the total pressure, not the part above the
  surcharge.
- A negative value is valid. For a Lower it says that the fixed loads alone are not shown to be safe (§7). A value of exactly 0, or outside 1e-30 to
  1e30 in magnitude, can only end as an estimate (§19.6.1); so can an Upper with `v_ref` outside that range or with `W1` below 1e-12 of `W_scale`
  (§17.4 step 5). Store it unchanged, and tell the user.
- An Upper that is small against its dissipation may end as an estimate too. The checker measures what the field leaves open against `|U|` (§19.6.2).
  On 276 tetrahedra it refused values of 1e-3 and 1e-5 of `c_u` with `equality_ill_conditioned`; the first was just over the limit, with a
  `rho_defect` of 1.3e-6. No setting cures that. Where the fixed load on the footing and the reference load have the same direction, state their sum
  as `lambda`.

### 7.2 Fields (required)

| Bound | Arrays |
|---|---|
| Lower | `sigma`; `resultant`; `interior_sigma` with `interior_value`, both or neither |
| Upper | the velocity array of the formulation; `footing_velocity`; its interior pair, both or neither; `apex_zero` if `Z` is not empty |

Names, shapes and types are those of §15.3 and §19.2.1. `resultant` is the integral of the **stored** stress by §6, all six components of every
footing, restrained ones included. Do not copy `F0 + lambda F1`: it has no reactions and differs by the solver's residual. `equilibrium_multiplier`,
`strain_rate`, `dissipation` and `apex_zero_dual` are optional, nothing here needs them, and the checker does not trust them.

Without a value, `value` and `objective` are `null`, and no array and no `Z` is stored. `arrays` keeps its name, `<stem>.<query>.<formulation-id>.result.npz`,
and the file of that name holds no array: with `null` the checker cannot name its outcome, and without the file it cannot load the record. An
empty file of that name must not take the place of one with arrays. **If an earlier result of the same query and formulation has a value, a solve
without one stores nothing and only reports its status** (owner, 2027-01-02). The page of the results file, 237f_limit_results §6, has the rule.

### 7.3 The record

`producer` is the name and version of the engine, never those of the reference, the checker or a fixture. The name is `ladruno-limit-engine`, and the
version is never empty. `solver` is `{name, version, settings}` with
`"clarabel"` and the version that the library reports. `wall_time_s` is the time of the main solve. The contract leaves the content of `settings`
open. *Recommended:*

| Key | Content |
|---|---|
| `direct_solve_method` | as requested |
| `linear_solver`, `linear_solver_threads` | as Clarabel reports them after the solve. The default, `auto`, may pick either built-in solver |
| `time_limit`, `max_iter` and the six tolerances of 3.2 | the values used. `null` for no time limit, because infinity is no JSON number |
| `overrides` | every setting that differs from Clarabel's default |
| `status_raw`, `iterations` | of the main solve |
| `form` | the program that was solved: that of §15.4, or the one of section 4 or 6 |
| `steps` | one entry per helper and per earlier attempt: purpose, raw status, iterations, wall time, overrides |
| `units` | `s_unit` and `l_unit` or `o_unit`, and that the rows were divided; `nrm` and `d_unit` for an Upper |
| `tests` | Lower: the residual of (4), `gap_rel`, `gap_est`, `r_eq`, `r_cone`, `acc`. Upper: the numbers of 6.8, `c_u`, `worst`, `least`, `blend` |
| `classes` | Upper: the count of each class, the seed if a probe ran, each `box`, the largest `rel_j` in `Z` and the smallest outside |
| `interior` | its source and form; Lower: largest `g_int`, `mu_est`; Upper: `mu`, `rise`, the size of `P`, its `move`; why a field was refused |

*Order of writing:* final field, `Z`, interior field, `value` and `objective`, document, hash (§15.1, negative zero as zero), files.

## 8. The whole sequence

### 8.1 `lower.p1d-vertex.v0`

1. Decide whether an interior field is needed (4.6).
2. Fit the dead-load candidate and test it (4.2). *Passed:* shift the right side. *Failed:* keep the program.
3. Choose the units, and scale the solver's copy: stresses, load, equality rows (4.3).
4. Choose the first attempt from `E` and `acc`, and solve (4.4).
   - *Infeasible:* confirm once. Confirmed: go to 9 without a field.
   - *No field:* next attempt. Time or memory gone, or no attempt left: go to 9 with the best earlier field, or without one.
5. Undo the units, add `x0` back, run the tests (4.5). *A test fails:* keep the field, go to 4 with the next attempt, unless 3.5 says stop.
6. *`gap_est > acc` and `E <= E_small`:* one more attempt, and keep the higher value.
7. If needed, get the interior field (4.6): the dead-load field in one of the forms (5); if it does not apply, is not sure or costs too much, the
   clearance program of the Lower, also in one of the forms (5); if nothing better than a refused field comes out, none.
8. Compute `resultant`, `value`, `objective` (7.1, 7.2).
9. Write the record with the status of 3.4, unless it has no value and an earlier one has (7.2).

### 8.2 `upper.p2d-jump-bernstein.v0`

1. `support`: replace `d` by `d / d_unit`.
2. Build `T` (6.2). *The walls forbid `d`, or `Norm` vanishes:* `primal_infeasible`, go to 12.
3. *Every `alpha_e = 0`:* all conditions are in the class equality, go to 5.
4. Find the row-forced conditions (5.3), solve the clearance program in velocities (5.4, 5.5), retry once with the larger box where that is needed,
   set the classes and `Z` (5.6, 5.7). *Not solved, or too large for the memory:* no classes; drop only the row-forced conditions and skip 7.
5. Build and solve the main program (6.3 to 6.5).
   - *Infeasible:* confirm once with the program of §15.4. Confirmed: go to 12 without a field.
   - *No field:* next attempt. Attempt 4 continues with 6.10 in place of 6 and 7. Time or memory gone, or no attempt left: go to 12 with the best
     earlier field, or without one.
6. Velocities, projection, cone variables, `lack_j`, `c_u` (6.6). *The move is above its limit:* 5.2.
7. *Some `lack_j > 0` in class open:* opening solve, attempt 1, then 2, and blend (6.7). *Both fail:* keep the field.
8. Normaliser: `W1 > 0`, or divide by `tau_s`, multiply by `d_unit` and write `V = d` (6.8).
9. Set `P` (5.8). *Empty:* no interior field. *Above 1e-6:* the attempt failed. *Otherwise:* the clearance field, brought to the size of the
   candidate; if refused, the rounds on the face; if refused, the better of the two or none.
10. Tests of 6.8. *One fails:* keep the candidate, go to 5 with the next attempt, unless 3.5 says stop.
11. Compute `value` and `objective` from the stored field (7.1).
12. Write the record with the status of 3.4, unless it has no value and an earlier one has (7.2).

### 8.3 `upper.p2c-vertex.v0`, the control

1. Steps 1 to 4 of 8.2, with mesh nodes in place of `(e, a)` and flow conditions only. `Z` then has entries of kind 0 only.
2. Steps 5 to 7 of 8.2, without jump rows, `rho`, `y1`, `y2` and `SOC3` cones.
   - *`primal_infeasible`:* an expected end with fixed walls and `alpha_e = 0`. Confirm it once like any other.
3. Steps 8 to 12 of 8.2, without the sum over `F` in the value.

### 8.4 What was run of these sequences

Everything here ran with `faer`, on small meshes except for the target runs, and the checker judged every result.

**Joined runs**, by the author of this page: the steps named in section 1, in the order of 8.2, attempt 1 throughout. The footing with fixed walls at
30 degrees (323 tetrahedra, 305 conditions in `Z`) and at 20 degrees (518), and on 108 tetrahedra a frictional block and the same block with a von
Mises layer, each as a ray and as a `support` query. Sequence 8.3: the two blocks as rays. The clearance program ended `Solved` in one solve every
time. All eight results were certified without an interior field and without a repair. The fixed footing without friction (243 tetrahedra) ended
`PrimalInfeasible` in the control, and its confirmation agreed.

**Blind runs, Upper**, by a reviewer who had this page and not the reference: the whole of 8.2, before the corrections of this version.

- The footings of the coarsest contract meshes at 0, 10, 20 and 30 degrees with both kinds of wall (243 to 323 tetrahedra), four strips (192 and 768),
  two cubes and a footing of 518 with weight and surcharge. All 15 were certified at attempt 1, without an interior field and without a repair.
- On 276 tetrahedra: three `support` queries, four pairs of frictional soils, a von Mises layer under friction as a ray and as a `support` query,
  friction of 2 degrees, and lengths in mm. All were certified.
- On 276 and 323 tetrahedra, each started on its own: attempt 2 of 5.5 with its retry, attempts 2 to 4 of 6.5, attempt 2 of 6.7. All were certified.
- The plain route of 6.10 on twelve of the 15 and on five of the derived problems. With friction in three dimensions it always needed an interior
  field. The checker refused two `support` results, which led to the last test of 5.8.

**Blind runs, Lower**, by a second reviewer: the whole of 8.1, before the corrections of this version.

- The 24 Lowers of the coarsest contract meshes and of the footing of 518, 6 to 768 tetrahedra. All were certified at attempt 1.
- `support` queries, one with a rotation and one on 518 tetrahedra; `fixed_components`; two layers; two weights side by side; other units of stress.
  All were certified.
- A column that cannot stand and a confined von Mises block: `primal_infeasible` and `dual_infeasible`, and the confirmations agreed.
- Three problems in mm and GPa: no value in any of the five attempts, which led to the row factors of 4.3.

**Repeats**, by the editor of this version, with its corrections:

- Lower: 17 of the 24 above and two layers; and five problems of 192 to 518 tetrahedra in mm and GPa, one of them a `support` query. All were
  certified at attempt 1. Soil with `k = 0` and weight alone ended as `no_interior_field`, as 4.6 says.
- Upper, the whole of 8.2: a cube, the footings of 276 tetrahedra at 10 degrees and of 323 at 30 degrees, the second in mm, and a footing of 276 on
  two soils, which needed the retry with its box of 100. All were certified at attempt 1. So were the `support` query of 276 and the two soils by the
  plain route, each with the clearance field as interior field. With a fixed load that left 1e-3 or 1e-5 of the capacity the route gave a value, and
  the checker refused it (7.1).
- Upper, the clearance step alone: attempt 2 with its retry on 323 tetrahedra gave the same 305 conditions in class apex as attempt 1. The confined
  block of 5.6 was run in the third reviewer's program (section 10).

**Target runs**, with the programs of the repeats: the two pieces of section 1, whose soil has weight and a friction angle of 20 degrees. All were
certified at attempt 1. The times are wall times, on 20 cores for the Uppers and 16 for the Lowers.

| Piece | Lower | iterations, time | Upper | iterations of clearance, main, opening | their time | peak memory of the Upper |
|---|---|---|---|---|---|---|
| fixed walls, 4,463 | 88.0377 | 17, 80 s | 105.1473 | 28, 22, 30 | 264, 204, 217 s | 3.9 GB |
| rollers, 4,823 | 88.6627 | 17, 101 s | 105.1774 | 15, 23, 24 | 132, 236, 181 s | 4.3 GB |

- Upper: no retry, no condition in class ray, 19 and 36 in class apex, no interior field and no repair. The blend raised the value by 6e-4.
- Lower: the dead loads were removed exactly (`passed`), and the resulting field served as interior field. Its `mu_est` was 1.9e-5 on both, and the
  checker's repair 1.6e-5 and 2.1e-5. The clearance program of 4.6, run as well although it was not needed, took 20 iterations (89 and 111 s), and its
  field was certified too.
- The programs without the corrections of this version were certified as well: the same values for the Uppers, and for the Lowers within 1e-4.

The values of the control are much higher than those of the jump formulation, 50.2 against 25.2 on one footing of 108 tetrahedra. That is the
formulation and not the solve.

## 9. Constants

What a wrong value costs: **time**, a **refusal** by the checker (an estimate instead of a certificate), or a **looser** bound. No constant here can
make a bound false. "Choice" means that nobody has calibrated the number.

| Constant | Value | Where | Evidence | A wrong value costs |
|---|---|---|---|---|
| `static_regularization_constant` | 5e-8 | 3.2 | 1e-8 fails on half the Lowers near 20,000; 1e-6 is too inaccurate | time, no value |
| `iterative_refinement_max_iter`, `_stop_ratio` | 60, 1.2 | 3.2, Upper | with the defaults the Upper stalled above 4,000 | time, no value |
| `tol_gap_*`, `tol_feas` of `eps` | 1e-5, 1e-6 | 3.2, Lower | tighter: iterates until it loses the solution | no value; looser by up to 8.4e-5 |
| reduced gaps of `eps` | 1e-3 | 3.2 | keeps a usable field after a breakdown | looser |
| size limit for a further attempt | 5,000 | 3.5 | used in the large runs for `solved` results of both bounds; its use for the rise of the blend is a choice | time |
| singular value cut, dead-load fit | 1e-10 | 4.2 | choice | the candidate fails (4) |
| row test (4), its floor | 1e-12, 1e-3 | 4.2 | 2.3e-13 against 1.0 | refusal, or the gain of 4.2 |
| remainder kept up to | 1e-8 | 4.2 | choice; run once, at 4.2e-12 | the gain of 4.2 |
| row factors `wt_i` | formula | 4.2, 4.3 | without them no value in mm and GPa | time, no value |
| `E_small` | 1500 | 4.4, 6.10 | up to 1,053 `default` gave a value on 48 of 50 problems, and `eps` takes over where it does not; 2,125 failed; choice between | time |
| `acc`, default and switch | 1e-4 | 4.4 | `eps` loses at most 8.4e-5 | looser |
| regularisation of attempt 3 | 1e-7 | 4.4, 6.5 | solved four Lower meshes that `eps` solves too; one Upper of 276 | time |
| reduced gaps of attempt 5 | 2e-2 | 4.4 | rescued one mesh, together with a change to `faer`, at a gap of 0.28 % | looser by up to 2 % |
| limit on `gap_rel`; `gap_est` against | 1e-3; `acc` | 4.5 | choice | time, or looser |
| limits on `r_eq`, `r_cone` | 1e-8, 1e-7 | 4.5 | choice below the checker's 1e-6 | time, or refusal |
| shortcut without interior field | -6e-6 `S_ref` | 4.6 | 2e-6 from §17.3 step 4 with `move_bound <= 1e-6`, and at most 3.5e-6 that a projection move of 1e-6 can add to `g / S_ref` | refusal |
| interior field sure; refused | -1e-5, -1e-6 `S_ref` | 4.6 | §17.3 step 4: 8e-6 at most, 1e-6 at least | refusal |
| switch to the averaged field | 1e-3 `\|lambda\|` | 4.6 | a value of 0 is refused; the number is a choice | refusal, or looser by `mu` |
| allowance and limits of `mu_est` | 4e-7 `S_ref`; 1e-4, 1e-3 | 4.6 | 1e-3 is the checker's; the rest choice; 0.9 to 230 times the repair | time, looser |
| `cap_L` | formula | 4.6 | unbounded without it | no interior field: refusal |
| stop of the projection | 1e-14; LSQR 1e-12; 10,000 iterations | 5.2 | 1e-8 to 1e-15 gave the same value | refusal (`projection_move_too_large`) |
| largest move, candidate | 1e-4 | 5.2 | moves were at most 2.5e-6; choice | refusal; above it the field is another one |
| largest move, interior field | 1e-3 | 5.2 | choice | refusal, or a second solve |
| dropped rows; factorisation shift; sweeps | 1e-10; 1e-9; 8 | 5.2 | 1e-16 was left | refusal |
| row-forced, from `T` | 1e-12 | 5.3 | at most 2e-16 against 0.5 | dependent rows in `Z`: refusal |
| row-forced, probe: ratio, draws, LSQR | 1e-10; 2; 1e-16, 20 per unknown | 5.3 | 3.6e-16 against 2.3e-3 | the same |
| `box` | 1, in the retry 100; `support` 100, then 1e4 | 5.4, 5.6 | 1 is infeasible on a pressed cube, and held back two conditions of a footing on two soils | no classes: refusal; a wrong class |
| `cap_j` | 1e-3 `nat_j` | 5.4 | all caps reached where the plain solve converged, up to 19,040 | conditions wrongly stuck: looser or refusal |
| `max_iter` of the plain clearance solve | 50 | 5.5 | converging solves took 12 to 44 | time |
| `prox` | 1e-3 | 5.5 | 1 held back 8,873 conditions, 1e-6 crawled, both in the unknowns of §15.4; in those of 5.4 1e-3 gave the same classes as attempt 1 on 323 | time; a field with small clearances |
| settings lines 2 to 4 | as listed | 5.5 | each cleared some numerical error | time |
| at cap; stuck | 0.99; 1e-6 `cap_j` | 5.6 | none between 1e-7 and 0.99 | a retry; a wrong `Z`: looser |
| apex argument `rel_j` | 1e-4 | 5.6 | 6.1e-6 against 2.5e-3 | too small: refusal; too large: looser |
| retry weight; held share | 1 or 1e3; 1/2 | 5.6 | 1 left 9 undecided after `prox` | refusal |
| margin used for `P` | 0.5e-12 `D_scale` | 5.8 | half the checker's; choice | refusal |
| limits on `mu` and on the rise | 1e-4, 5e-4 `c_u` | 5.8 | choice below the checker's 1e-3 | looser, or time |
| rise allowed for a given `mu` | (0.5e-6 + 50 `mu`) `\|U\|` | 5.8 | half of §17.7 | refusal (`repair_too_large`) |
| rounds: number, reached, held, shrink | 4; 0.5; 0.5; 0.1 | 5.8 | producer's choice, `mu` 2.7e-5 at 7,987 | time, refusal |
| rank of wall rows; small entries; row check | 1e-10; 1e-13; 1e-12 | 6.2 | small and large runs; no near-parallel planes tested | refusal, or looser |
| vanishing `Norm` | 1e-12 | 6.2 | small runs | a false `primal_infeasible`, or time |
| floor of `str_j` | 0.1 of the largest | 6.4 | 1e-3 cost 18 times more opening | looser, time |
| floor of `col_l` | 1e-12 of the largest | 6.4 | large runs | time |
| right side of the normaliser | 1 | 6.4 | `1 / nrm` gave 45 times the value in mm and GPa | looser |
| lift of the open heads | 1 | 6.7 | only a unit | nothing |
| `credit` | `U_s - 0.1 c_u`, then `U_s - c_u` with the row | 6.7 | at `U_s` unbounded; 0.999 `U_s` took 28 iterations, 0.9 took 16 to 18 | no opening field: refusal or looser |
| margin of the blend | 1.01 | 6.7 | keeps the sign through rounding | refusal |
| least normaliser | 0.5 | 6.8 | 0.49 in a provoked case; choice | looser |
| `U_s` against `U_1`; rise of the blend | 1e-3 `c_u` each | 6.8 | 1e-6 in good solves, 3.8e-2 in bad ones; the rise was 7e-3 in a certified run of 24,378; choice | time, or looser |
| `max(0, pi)` against the plain value | 1e-9 `\|U\|` | 7.1 | choice | a missed warning |

## 10. What was never run

**Size.**

- The Upper route of sections 5 and 6 on `faer` above 4,823 tetrahedra for the jump formulation and above 768 for the control, and on `qdldl` above 768
  for either. With PARDISO the jump route was run up to 9,059, and then on two
  meshes of about 24,000 that shared one computer. The one with rollers (24,378) was certified after 5.2 hours, clearance and check included; the one
  with fixed walls (23,702) gave no value within 6 hours.
- `eps` on a built-in solver above 4,823 tetrahedra; `eps` above 25,169 on any; `eps` with the dead loads left in on a large mesh.
- Three corrections of this version on any large or adaptive mesh: the retry of all conditions below the cap with a box of 100 (323 at most), a credit
  in which `c_u` differs from `|U_s|` (276), the last test of 5.8 (276). The row factors of 4.3 and the clearance program in velocities ran in the
  target runs, in metres only.
- The test of 5.8 for the reuse of the clearance field on a large or adaptive mesh.
- `default` between 1,053 and 2,125 tetrahedra has no systematic data.

**Problems.** In the large runs everything was one region, one friction angle, one footing with one free component, a ray query, a positive value and
level ground. The following ran only on small meshes, by the author or in the blind runs, each once or a few times, and was certified:

- two friction angles; friction with a von Mises layer, also as a `support` query and in the control (Upper, 108 to 276 tetrahedra); two horizontal
  layers and two weights side by side (Lower, 192);
- `support`, for both bounds, also with a prescribed rotation; `fixed_components`; two footings, also with a common edge, and a load that is a moment
  (Upper only);
- a negative value, `k = 0` with a surcharge and, for an Upper, without one, friction of 2 degrees, other units.

Run only in a third reviewer's own program, on 48 tetrahedra, and never judged by the checker: several footings in a Lower; inclined rollers; uplift;
fixed loads that hold or pull the footing.

Solved on 276 tetrahedra and refused by the checker: fixed loads that nearly use up the capacity of the footing (7.1).

Never run at all: slopes; a non-uniform surcharge in an Upper; more than two regions or two footings; a Lower whose loads are only moments; friction
above 30 degrees in the reduced route; walls that meet at a tiny angle. A footing whose `x_ref` lies 1,500 m away was solved, but the checker answered
`equality_ill_conditioned`; place `x_ref` near the footing.

**Branches.**

- The attempts of 4.4 (3 to 5) and 6.5 (2 to 4) as ladders, where a later one rescues an earlier one. In the blind runs the list of 4.4 was gone
  through to its end only where nothing helped.
- Any condition of class ray in the reduced main solve, and a second main solve that would declare such conditions in `Z`.
- Above 518 tetrahedra: the remainder in 4.2 (once, on 192). The clearance program of the Lower where it is needed, on a large mesh. A
  choice between two interior fields of a Lower, and storing a weak one.
- A floor for `rel_j` or in step 2 of the probe that decides anything; `box` = 1e4; the rounds on the face with a box of 100 for a ray form.
- The status of an `AlmostSolved` at a limit (3.4) inside a whole sequence; the further attempt when `gap_est > acc` (4.5); the limits on the move of
  5.2 once they are exceeded.
- Repeating a node with a larger rank (6.2 step 6), dropping the blend (6.8), storing a field without the `Z` it does not fit (5.2).
- One clearance solve shared by several queries.

**Open questions for the program.**

- How to predict the size of a factor before the solver allocates it, or whether the solver should run in its own process (3.5).
- Whether the contract should say that an interior field of value 0 is refused, and that the value of a result with `Z` uses the plain formulas.
- Whether the last iterate of a run that a limit ended may be stored when Clarabel calls it `AlmostSolved`. 3.4 reads §15.3 strictly and drops it,
  also after hours of work. The checker would judge such a field like any other.

The engine stores the result in `<stem>.ladruno`. This page fixes its content, and 237f_limit_results (#1794) the layout.
