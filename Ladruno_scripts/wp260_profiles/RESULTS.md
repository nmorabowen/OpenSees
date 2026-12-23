# WP-260 Wave 0 (`260-w0`) — FULL BASELINE

- **Build commit (`ladrunoBuild` of the standalone binary == every Python-module record):** `111375db763f7c65329df774c07a4b9ca8da54d1`
- **Platform:** `Linux x86_64`, `32` logical CPUs, Python `3.10.22`
- **Environment (`OMP_*`/`KMP_*`/`MKL_*`/`LADRUNO_*`):** `{}`
- **Affinity arg:** `none` | **Production threads:** `8`
- **Host CPU load gate (`--max-load`):** `<= 10.0%` (fail-closed on `cpu_load_before_pct`, `cpu_load_after_pct`, and `cpu_load_during_ext_pct` when present)
- **Per-run CPU load probes:** before: `min=0.0%, med=0.0%, max=0.1%` | after: `min=0.0%, med=0.0%, max=0.1%` | during_ext: `min=0.0%, med=0.0%, max=0.3%`
- **Step-1 exclusion (Finding 2):** step 1 runs BEFORE `profiler reset/start`, so step-1 symbolic/first-touch/D2 one-off factor costs are excluded from BOTH wall times AND rollup phase shares (and reported separately below).
- **Accounting & rankability gates (Findings 1 & 3, brief §6):** `residual = step_wall - accounted` is NEVER clamped (`sum > 100.5%` fails hard). Any deck with `deep_ovh < 0.95`, mode call-count mismatch, `|residual| > 0.5%`, unresolved remainder `> 5.0%`, or host CPU load `> 10.0%` (or missing) is marked `NO` (not rankable) and excluded from ranking.
- **D2 `Linear -factorOnce` vs `Newton` (smoke deck):** `max|u|=7.191648e-04`, `max|du|=8.673617e-19` (source: stdout of SLURM job 12941, printed by `run_profiles.py --verify-d2-linear` before the table; transcribed, because the harness at 078a80053 did not store it in the manifest)
- **Limits of this table:**
  - `nt_coarse` ran the element loop serially on `d1a_brick_sanisand[L]`, `d1a_brick_sanisand[S]`, `d1b_brick_concrete3d[L]`, `d1b_brick_concrete3d[S]`, `d3c_explicit_sms_cons[S]`, `d4_mpm_modeA[S]`, `d5_mcft_2cld12[S]`: their element types are not on the ADR-192 thread-safe allowlist, so `1tc/ntc` there measures MKL/solver threading only (opting the elements in is `260f`'s scope); it is below 1.00x on `d1a_brick_sanisand[L]` (0.90x), `d1a_brick_sanisand[S]` (0.89x).
  - Already in this binary, so not ranked: `260b`. The shares are what is left after them.
  - Timed on Linux, not Windows: costs that exist only in the Windows toolchain (`260e`: the `vcomp` dual OpenMP pool, CRT heap contention, `/GL /LTCG`) are not visible here.

## 1. Phase-Share Table (`1t_deep`) & 3-Mode Wall Times

| Deck[Size] | DOF~ | Steps | `soe.sym` | `soe.fac` | `soe.tri` | `soe.cgs` | `soe.addA` | `elem_kern` | `mpm.a.prep` | `upd_constr` | `dc.setSz` | `dc.named` | `unbal_o` | `cmt_el` | `cmt_rec` | `residual` | `1t_deep` | `1t_coarse` | `nt_coarse` | `deep_ovh` | `1tc/ntc` | `threaded?` | `max_load` | `rankable?` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| `d1a_brick_sanisand[L]` | 10140 | 10 | 0.0% | 0.0% | 0.1% | 0.0% | 0.0% | 99.0% | 0.0% | 0.6% | 0.0% | 0.0% | 0.0% | 0.2% | 0.0% | +0.00% | 70.099s [69.891..70.357] | 69.852s [69.750..69.973] | 77.837s [77.670..78.311] | 1.00x | 0.90x | no (refused -> serial) | 0.0% | YES |
| `d1a_brick_sanisand[S]` | 1470 | 16 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 99.6% | 0.0% | 0.3% | 0.0% | 0.0% | 0.0% | 0.1% | 0.0% | +0.00% | 19.405s [19.374..19.630] | 19.366s [19.335..19.380] | 21.757s [21.706..22.054] | 1.00x | 0.89x | no (refused -> serial) | 0.0% | YES |
| `d1b_brick_concrete3d[L]` | 10140 | 10 | 0.0% | 6.0% | 3.6% | 0.0% | 0.5% | 67.7% | 0.0% | 21.9% | 0.0% | 0.0% | 0.1% | 0.0% | 0.0% | +0.02% | 25.738s [25.655..25.781] | 25.559s [25.521..25.585] | 23.870s [23.838..23.910] | 1.01x | 1.07x | no (refused -> serial) | 0.1% | YES |
| `d1b_brick_concrete3d[S]` | 1470 | 16 | 0.0% | 2.2% | 0.9% | 0.0% | 0.5% | 68.4% | 0.0% | 27.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | +0.01% | 4.061s [4.058..4.073] | 4.026s [4.026..4.030] | 3.980s [3.974..4.003] | 1.01x | 1.01x | no (refused -> serial) | 0.1% | YES |
| `d2_cpml_wave[L]` | 121275 | 8 | 0.0% | 0.0% | 22.6% | 0.0% | 0.0% | 55.0% | 0.0% | 14.0% | 0.0% | 0.0% | 0.5% | 7.7% | 0.0% | +0.00% | 7.695s [7.671..7.705] | 7.262s [7.257..7.281] | 5.438s [5.436..5.446] | 1.06x | 1.34x | partial (8T) | 0.0% | YES |
| `d2_cpml_wave[S]` | 6084 | 16 | 0.0% | 0.0% | 7.8% | 0.0% | 0.0% | 59.2% | 0.0% | 22.2% | 0.0% | 0.0% | 0.3% | 10.2% | 0.0% | +0.01% | 0.950s [0.949..0.950] | 0.915s [0.914..0.918] | 0.660s [0.659..0.663] | 1.04x | 1.39x | partial (8T) | 0.1% | YES |
| `d3a_explicit_cdl_cpml[L]` | 34914 | 25 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 58.2% | 0.0% | 18.6% | 0.0% | 0.0% | 0.5% | 22.3% | 0.0% | +0.00% | 6.411s [6.410..6.438] | 6.324s [6.311..6.350] | 4.852s [4.843..4.859] | 1.01x | 1.30x | partial (8T) | 0.1% | YES |
| `d3a_explicit_cdl_cpml[S]` | 3630 | 80 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 60.4% | 0.0% | 19.9% | 0.0% | 0.0% | 0.3% | 19.3% | 0.0% | +0.01% | 3.788s [3.787..3.796] | 3.768s [3.755..3.781] | 2.835s [2.827..2.846] | 1.01x | 1.33x | partial (8T) | 0.1% | YES |
| `d3b_explicit_bathe_cpml[L]` | 34914 | 20 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 59.0% | 0.0% | 26.6% | 0.0% | 0.0% | 0.3% | 13.8% | 0.0% | +0.00% | 8.302s [8.260..8.305] | 8.151s [8.132..8.179] | 6.305s [6.303..6.338] | 1.02x | 1.29x | partial (8T) | 0.0% | YES |
| `d3b_explicit_bathe_cpml[S]` | 3630 | 60 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 57.9% | 0.0% | 30.4% | 0.0% | 0.0% | 0.2% | 11.4% | 0.0% | +0.01% | 4.807s [4.788..4.831] | 4.764s [4.735..4.771] | 3.687s [3.682..3.688] | 1.01x | 1.29x | partial (8T) | 0.0% | YES |
| `d3c_explicit_sms_cons[S]` | 2673 | 150 | 0.0% | 0.0% | 12.2% | 0.0% | 0.0% | 81.9% | 0.0% | 4.3% | 0.0% | 0.0% | 0.7% | 0.6% | 0.0% | +0.03% | 0.802s [0.801..0.807] | 0.695s [0.693..0.695] | 0.654s [0.648..0.655] | 1.15x | 1.06x | no (refused -> serial) | 0.1% | YES |
| `d4_mpm_modeA[S]` | 0 | 12 | 6.0% | 15.5% | 2.1% | 0.0% | 13.4% | 31.1% | 6.5% | 0.0% | 4.7% | 12.4% | 1.1% | 0.5% | 0.0% | +0.02% | 0.800s [0.791..0.819] | 0.708s [0.705..0.711] | 0.626s [0.625..0.628] | 1.13x | 1.13x | no (refused -> serial) | 0.3% | YES |
| `d5_mcft_2cld12[S]` | 24 | 24 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 97.6% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 2.4% | 0.0% | +0.00% | 6.461s [6.453..6.476] | 6.453s [6.451..6.455] | 6.479s [6.476..6.484] | 1.00x | 1.00x | no (refused -> serial) | 0.0% | YES |

**`elem_by_type` breakdown:** `d1a_brick_sanisand[L]`: LadrunoBrick(33002)=99.0% ; `d1a_brick_sanisand[S]`: LadrunoBrick(33002)=99.6% ; `d1b_brick_concrete3d[L]`: LadrunoBrick(33002)=67.7% ; `d1b_brick_concrete3d[S]`: LadrunoBrick(33002)=68.4% ; `d2_cpml_wave[L]`: LadrunoCPML(33023)=33.2%, LadrunoBrick(33002)=21.9% ; `d2_cpml_wave[S]`: LadrunoCPML(33023)=46.0%, LadrunoBrick(33002)=13.2% ; `d3a_explicit_cdl_cpml[L]`: LadrunoCPML(33023)=50.7%, LadrunoBrick(33002)=7.6% ; `d3a_explicit_cdl_cpml[S]`: LadrunoCPML(33023)=58.3%, LadrunoBrick(33002)=2.2% ; `d3b_explicit_bathe_cpml[L]`: LadrunoCPML(33023)=51.0%, LadrunoBrick(33002)=8.0% ; `d3b_explicit_bathe_cpml[S]`: LadrunoCPML(33023)=55.7%, LadrunoBrick(33002)=2.2% ; `d3c_explicit_sms_cons[S]`: LadrunoBrick(33002)=81.9% ; `d4_mpm_modeA[S]`: LadrunoMPMPoint(33026)=31.1% ; `d5_mcft_2cld12[S]`: LadrunoForceBeamColumn3d(33025)=97.6%

**Per-deck max host CPU load (threshold <= 10.0%):** `d1a_brick_sanisand[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d1a_brick_sanisand[S]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d1b_brick_concrete3d[L]`: before=0.1%, after=0.0%, during_ext=0.0% ; `d1b_brick_concrete3d[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d2_cpml_wave[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d2_cpml_wave[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d3a_explicit_cdl_cpml[L]`: before=0.0%, after=0.1%, during_ext=0.0% ; `d3a_explicit_cdl_cpml[S]`: before=0.1%, after=0.0%, during_ext=0.0% ; `d3b_explicit_bathe_cpml[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3b_explicit_bathe_cpml[S]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3c_explicit_sms_cons[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d4_mpm_modeA[S]`: before=0.0%, after=0.1%, during_ext=0.3% ; `d5_mcft_2cld12[S]`: before=0.0%, after=0.0%, during_ext=0.0%

**Step-1 one-off costs (excluded from steady-state shares & wall times):** `d1a_brick_sanisand[L]`: 0.2761s ; `d1a_brick_sanisand[S]`: 0.0287s ; `d1b_brick_concrete3d[L]`: 0.8580s ; `d1b_brick_concrete3d[S]`: 0.0969s ; `d2_cpml_wave[L]`: 21.8716s (`soe.symbolic`=0.6387s, `soe.factor`=9.5200s — one-off `Linear -factorOnce`) ; `d2_cpml_wave[S]`: 0.2688s (`soe.symbolic`=0.0243s, `soe.factor`=0.0403s — one-off `Linear -factorOnce`) ; `d3a_explicit_cdl_cpml[L]`: 0.6036s ; `d3a_explicit_cdl_cpml[S]`: 0.1049s ; `d3b_explicit_bathe_cpml[L]`: 0.4771s ; `d3b_explicit_bathe_cpml[S]`: 0.0881s ; `d3c_explicit_sms_cons[S]`: 0.0812s ; `d4_mpm_modeA[S]`: 0.0343s ; `d5_mcft_2cld12[S]`: 0.2564s

## 2. Size Trend (`p` at S vs L)

| Deck | `p_solver` S (`sym+fac+tri+cgs`) | `p_solver` L | `p_elem` S (`elem_kern`) | `p_elem` L |
|---|---:|---:|---:|---:|
| `d1a_brick_sanisand` | 0.0% | 0.1% | 99.6% | 99.0% |
| `d1b_brick_concrete3d` | 3.2% | 9.6% | 68.4% | 67.7% |
| `d2_cpml_wave` | 7.8% | 22.6% | 59.2% | 55.0% |
| `d3a_explicit_cdl_cpml` | 0.0% | 0.0% | 60.4% | 58.2% |
| `d3b_explicit_bathe_cpml` | 0.0% | 0.0% | 57.9% | 59.0% |

## 3. Phase -> Package Map & Coverage Gaps

- **`soe.{symbolic,factor,trisolve,cgs}`** -> `260a` (`soe.factor` on Pardiso via opt-in `iparm`; `soe.addA`/`dc.setSize` on MUMPS only), `260g` (mixed-precision IR, unranked), `260m` (AMG, Wave 3).
- **`soe.addA`** -> `260a` (MUMPS only), `260f` (persistent assembly/fast scatter, unranked).
- **`elem_by_type`** -> `260c1` (`LogStrain` finite-strain, N/A in small-strain D1), `260c2` (`LadrunoConcrete3D` on D1b; `#1154` merged), `260h` (analytic return maps, unranked; `#1153/#1154` merged), `260k` (Wave 3).
- **Explicit `LadrunoCPML` + `commit.elements` + `ExplicitBathe formTangent` + SMS `soe.trisolve`** -> `260b` (merged in #1160 and part of this binary: these shares are what is LEFT after 260b).
- **`upd_constrained` (`TransformationConstraintHandler::enforceSPs`)** -> unbucketed double element update on constrained elements inside `newStep`/`update`. **Handler dependence (Finding 9):** on D1b this share (`d1b_brick_concrete3d[L]`=21.9%, `d1b_brick_concrete3d[S]`=27.9%) comes from `constraints Transformation` (fixed base + `equalDOF` top cap); a production D1b using a different constraint handler would not see it.
- **What `260c2`'s `p` is (Finding 5):** `_p_260c2` is the whole `LadrunoBrick` (`33002`) `elem_by_type` share on D1b, across its tangent, residual and update calls. The Concrete3D material fraction inside it is not instrumented, so `p` is neither a lower nor an upper bound on the material share: it counts the tangent/residual calls a stress-only skip may not change, and it leaves out `upd_constrained` (`enforceSPs` re-runs `LadrunoBrick::update()` on constrained elements), which the skip may also change.
- **`mpm.a.prepare`** -> MPM host work (program `#1075`, tracked cleanly in its own column).
- **`commit.record`** -> recorders (outside WP-260; flagged automatically below if >= 10 %).
- **Coverage gaps >= 10 % (computed from rankable rows):**
  - `d1a_brick_sanisand[L]` uncovered `elem_kernel` ≈ 99.0% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; its threading is `260f`'s (unranked))
  - `d1a_brick_sanisand[S]` uncovered `elem_kernel` ≈ 99.6% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; its threading is `260f`'s (unranked))
  - `d1b_brick_concrete3d[L]` `upd_constrained` = 21.9% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d1b_brick_concrete3d[S]` `upd_constrained` = 27.9% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d2_cpml_wave[L]` `upd_constrained` = 14.0% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d2_cpml_wave[L]` uncovered `elem_kernel` ≈ 55.0% (dominant `LadrunoCPML`; no eligible Wave-1 package covers it)
  - `d2_cpml_wave[L]` `soe.trisolve` = 22.6% (no eligible Wave-1 package targets `soe.trisolve`)
  - `d2_cpml_wave[S]` `upd_constrained` = 22.2% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d2_cpml_wave[S]` uncovered `elem_kernel` ≈ 59.2% (dominant `LadrunoCPML`; no eligible Wave-1 package covers it)
  - `d3a_explicit_cdl_cpml[L]` `upd_constrained` = 18.6% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3a_explicit_cdl_cpml[S]` `upd_constrained` = 19.9% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3b_explicit_bathe_cpml[L]` `upd_constrained` = 26.6% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3b_explicit_bathe_cpml[S]` `upd_constrained` = 30.4% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3c_explicit_sms_cons[S]` uncovered `elem_kernel` ≈ 81.9% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; its threading is `260f`'s (unranked))
  - `d4_mpm_modeA[S]` uncovered `elem_kernel` ≈ 31.1% (dominant `LadrunoMPMPoint`; no eligible Wave-1 package covers it; its threading is `260f`'s (unranked))
  - `d5_mcft_2cld12[S]` uncovered `elem_kernel` ≈ 97.6% (dominant `LadrunoForceBeamColumn3d`; no eligible Wave-1 package covers it; its threading is `260f`'s (unranked))

## 4. Plan §0.5 + Brief §4 Per-Deck Ranking (`p >= 10 %`, `G >= 1.10x`, rule-2 `s`)

| Pkg | Tier | Status / Blocker | Plan Hypothesis | Rule-2 `s` | Source | `d1a_brick_sanisand[L]` | `d1a_brick_sanisand[S]` | `d1b_brick_concrete3d[L]` | `d1b_brick_concrete3d[S]` | `d2_cpml_wave[L]` | `d2_cpml_wave[S]` | `d3a_explicit_cdl_cpml[L]` | `d3a_explicit_cdl_cpml[S]` | `d3b_explicit_bathe_cpml[L]` | `d3b_explicit_bathe_cpml[S]` | `d3c_explicit_sms_cons[S]` | `d4_mpm_modeA[S]` | `d5_mcft_2cld12[S]` | Peak L `p / G` | Gate |
|---|---|---|---|---:|---|---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---:|---:|:---:|
| `260a` | G-BYTE+G-OPT | Unblocked | 1.3-2x PARDISO factor | 1.15x | plan §1 rule-2: 1+(1.3-1)/2 (MUMPS 3-20x N/A on Pardiso) | 0.0% / 1.00x | 0.0% / 1.00x | 6.0% / 1.01x | 2.2% / 1.00x | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 15.5% / 1.02x | 0.0% / 1.00x | 15.5% / **1.02x** (`d4_mpm_modeA[S]`) | BELOW |
| `260b` | G-BYTE/G-EQUIV | Merged (#1160, in baseline) | 1.4-2.2x explicit | — | #1160 merged 2026-11-26 (`f56ba9c55`, an ancestor of the binary): these shares are post-260b; plan §0.5 rule 5 asks for its measured whole-run gain, not a projection | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 72.9% / in baseline | 77.6% / in baseline | 64.8% / in baseline | 67.1% / in baseline | 12.2% / in baseline | 0.0% | 0.0% | — | merged |
| `260c1` | G-BYTE/G-EQUIV | Unblocked | 3-6x finite-strain GP | 2.00x | plan §1 rule-2: 1+(3.0-1)/2 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | BELOW |
| `260c2` | G-BYTE/G-EQUIV | Unblocked | 1.5-4x Concrete3D/HS | 1.25x | plan §1 rule-2: 1+(1.5-1)/2 | 0.0% | 0.0% | 67.7% / 1.16x | 68.4% / 1.16x | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 67.7% / **1.16x** (`d1b_brick_concrete3d[L]`) | PASS |
| `260d` | G-EQUIV/G-OPT | Unblocked | 2-5x adaptive runs | — | changes step count -> whole-run bench required | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not phase-rankable |
| `260e` | G-BYTE | D4 + build bench | to be measured | — | global allocator/OMP -> whole-run bench required | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not phase-rankable |
| `260f` | G-BYTE/G-EQUIV | Unblocked | no number in plan | — | unranked (no number in plan); p = soe.addA + the element share of 33002/33026/33025, serial in this table | 99.1% / unranked | 99.6% / unranked | 68.2% / unranked | 68.9% / unranked | 21.9% / unranked | 13.2% / unranked | 7.6% / unranked | 2.2% / unranked | 8.0% / unranked | 2.2% / unranked | 81.9% / unranked | 44.5% / unranked | 97.6% / unranked | — | unranked |
| `260g` | G-OPT | Unblocked | no number in plan | — | unranked (mixed-precision PARDISO requires bench) | 0.1% / unranked | 0.0% / unranked | 9.6% / unranked | 3.2% / unranked | 22.6% / unranked | 7.8% / unranked | 0.0% | 0.0% | 0.0% | 0.0% | 12.2% / unranked | 17.6% / unranked | 0.0% / unranked | — | unranked |
| `260h` | G-EQUIV/G-OPT | Unblocked | no number in plan | — | unranked (SAS-RK / analytic Concrete3D micro-bench needed) | 93.3% / unranked | 96.2% / unranked | 67.7% / unranked | 68.4% / unranked | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | unranked |
| `260i` | G-OPT | Post-Wave 1 | no number in plan | — | unranked (global IMPL-EX / H5DRM v2) | - | - | - | - | - | - | - | - | - | - | - | - | - | — | unranked |
| `260j` | G-OPT | Post-Wave 1 | no number in plan | — | unranked (contact BVH) | - | - | - | - | - | - | - | - | - | - | - | - | - | — | unranked |
| `260k` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260l` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260m` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260n` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260o` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |

## 5. Proposed Pick

**Immediate unblocked picks (eligible now):**
- **`260c2`** (G-BYTE/G-EQUIV, blocker: Unblocked): peak on `d1b_brick_concrete3d[L]`, `p = 67.7%`, rule-2 `s = 1.25x` -> **`G = 1.16x`**.

**All passing eligible packages (with blockers):**
- **`260c2`** (G-BYTE/G-EQUIV, blocker: Unblocked): peak on `d1b_brick_concrete3d[L]`, `p = 67.7%`, rule-2 `s = 1.25x` -> **`G = 1.16x`**.
