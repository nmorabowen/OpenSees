# WP-260 Wave 0 (`260-w0`) — FULL BASELINE

- **Build commit (`ladrunoBuild` of the standalone binary == every Python-module record):** `ae0ecd65966da41ec84d48d28bf78d4d85948f34`
- **Platform:** `Linux x86_64`, `32` logical CPUs, Python `3.10.22`
- **Environment (`OMP_*`/`KMP_*`/`MKL_*`/`LADRUNO_*`):** `{"LADRUNO_OPENSEES_QUIET": "1"}`
- **Affinity arg:** `none` | **Production threads:** `8`
- **Host CPU load gate (`--max-load`):** `<= 10.0%` (fail-closed on `cpu_load_before_pct`, `cpu_load_after_pct`, and `cpu_load_during_ext_pct` when present)
- **Per-run CPU load probes:** before: `min=0.0%, med=0.0%, max=0.1%` | after: `min=0.0%, med=0.0%, max=0.2%` | during_ext: `min=0.0%, med=0.0%, max=0.3%`
- **Step-1 exclusion (Finding 2):** step 1 runs BEFORE `profiler reset/start`, so step-1 symbolic/first-touch/D2 one-off factor costs are excluded from BOTH wall times AND rollup phase shares (and reported separately below).
- **Accounting & rankability gates (Findings 1 & 3, brief §6):** `residual = step_wall - accounted` is NEVER clamped (`sum > 100.5%` fails hard). Any deck with `deep_ovh < 0.95`, mode call-count mismatch, `|residual| > 0.5%`, unresolved remainder `> 5.0%`, or host CPU load `> 10.0%` (or missing) is marked `NO` (not rankable) and excluded from ranking.
- **D2 `Linear -factorOnce` vs `Newton` (smoke deck):** `max|u|=7.191648e-04`, `max|du|=8.673617e-19` (source: manifest (run_profiles.py --verify-d2-linear))
- **Limits of this table:**
  - `nt_coarse` ran the element loop serially on `d4_mpm_modeA[S]`, `d6b_shell_nldkgq[L]`, `d6b_shell_nldkgq[S]`: their element types are not on the ADR-192 thread-safe allowlist, so `1tc/ntc` there measures MKL/solver threading only (opting the elements in is `260f`'s scope).
  - Outside the 13 D1 pairs, ranked but not required for completeness: `d6a_shell_asdq4[L]`, `d6a_shell_asdq4[S]`, `d6b_shell_nldkgq[L]`, `d6b_shell_nldkgq[S]`. `d6a`/`d6b` are one layered RC-shell wall (IMPL-EX `ASDConcrete3D` + `PlateRebar`), monotonic push past cracking, with `ASDShellQ4` and `ShellNLDKGQ`.
  - Already in this binary, so not ranked: `260a`, `260b`, `260c2`, `260f`, `260f2`, `260q`. The shares are what is left after them.
  - `soe.addA` includes `fastScatter.build`, 260f2's (Contract #4 `LadrunoFastScatter`) per-step scatter-map build: `d4_mpm_modeA[S]` 5.6%.
  - Element loops are handed out in chunks of 4, so a deck with few elements cannot use every thread: `d5_mcft_2cld12[S]` (4 elements: at most 1 thread): threading its element loop cannot speed it up past that.
  - Timed on Linux, not Windows: costs that exist only in the Windows toolchain (`260e`: the `vcomp` dual OpenMP pool, CRT heap contention, `/GL /LTCG`) are not visible here.

## 1. Phase-Share Table (`1t_deep`) & 3-Mode Wall Times

| Deck[Size] | DOF~ | Steps | `soe.sym` | `soe.fac` | `soe.tri` | `soe.cgs` | `soe.addA` | `elem_kern` | `mpm.a.prep` | `upd_constr` | `dc.setSz` | `dc.named` | `unbal_o` | `cmt_el` | `cmt_rec` | `residual` | `1t_deep` | `1t_coarse` | `nt_coarse` | `deep_ovh` | `1tc/ntc` | `threaded?` | `max_load` | `rankable?` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| `d1a_brick_sanisand[L]` | 10140 | 10 | 0.0% | 0.1% | 0.2% | 0.0% | 0.0% | 98.8% | 0.0% | 0.2% | 0.0% | 0.0% | 0.1% | 0.6% | 0.0% | +0.00% | 24.877s [24.860..24.939] | 15.661s [15.647..15.663] | 2.191s [2.190..2.194] | 1.59x | 7.15x | yes (8T) | 0.0% | YES |
| `d1a_brick_sanisand[S]` | 1470 | 16 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 99.6% | 0.0% | 0.1% | 0.0% | 0.0% | 0.0% | 0.2% | 0.0% | +0.00% | 6.687s [6.687..6.696] | 4.061s [4.060..4.076] | 0.554s [0.552..0.561] | 1.65x | 7.34x | yes (8T) | 0.1% | YES |
| `d1b_brick_concrete3d[L]` | 10140 | 10 | 0.0% | 15.6% | 9.3% | 0.0% | 0.3% | 73.7% | 0.0% | 0.7% | 0.0% | 0.0% | 0.2% | 0.1% | 0.0% | +0.05% | 9.917s [9.862..9.931] | 9.786s [9.763..9.788] | 1.855s [1.850..1.866] | 1.01x | 5.28x | yes (8T) | 0.0% | YES |
| `d1b_brick_concrete3d[S]` | 1470 | 16 | 0.0% | 6.9% | 2.9% | 0.0% | 0.2% | 89.5% | 0.0% | 0.3% | 0.0% | 0.0% | 0.1% | 0.0% | 0.0% | +0.03% | 1.330s [1.328..1.334] | 1.289s [1.284..1.295] | 0.279s [0.274..0.285] | 1.03x | 4.62x | yes (8T) | 0.1% | YES |
| `d2_cpml_wave[L]` | 121275 | 8 | 0.0% | 0.0% | 24.0% | 0.0% | 0.0% | 57.9% | 0.0% | 8.6% | 0.0% | 0.0% | 0.7% | 8.5% | 0.0% | +0.00% | 7.214s [7.213..7.253] | 7.125s [7.072..7.143] | 3.241s [3.219..3.256] | 1.01x | 2.20x | yes (8T) | 0.2% | YES |
| `d2_cpml_wave[S]` | 6084 | 16 | 0.0% | 0.0% | 9.1% | 0.0% | 0.0% | 67.7% | 0.0% | 10.5% | 0.0% | 0.0% | 0.5% | 11.7% | 0.0% | +0.01% | 0.817s [0.817..0.822] | 0.802s [0.799..0.809] | 0.346s [0.343..0.350] | 1.02x | 2.32x | yes (8T) | 0.0% | YES |
| `d3a_explicit_cdl_cpml[L]` | 34914 | 25 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 67.7% | 0.0% | 4.9% | 0.0% | 0.0% | 0.8% | 26.2% | 0.0% | +0.00% | 5.636s [5.635..5.644] | 5.541s [5.513..5.541] | 4.006s [4.004..4.010] | 1.02x | 1.38x | partial (8T) | 0.0% | YES |
| `d3a_explicit_cdl_cpml[S]` | 3630 | 80 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 74.4% | 0.0% | 1.5% | 0.0% | 0.0% | 0.3% | 23.7% | 0.0% | +0.01% | 3.106s [3.106..3.107] | 3.086s [3.071..3.109] | 1.969s [1.961..1.979] | 1.01x | 1.57x | partial (8T) | 0.0% | YES |
| `d3b_explicit_bathe_cpml[L]` | 34914 | 20 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 76.8% | 0.0% | 5.4% | 0.0% | 0.0% | 0.5% | 17.0% | 0.0% | +0.00% | 7.006s [6.996..7.042] | 6.831s [6.826..6.858] | 4.697s [4.648..4.715] | 1.03x | 1.45x | partial (8T) | 0.1% | YES |
| `d3b_explicit_bathe_cpml[S]` | 3630 | 60 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 83.7% | 0.0% | 1.5% | 0.0% | 0.0% | 0.2% | 14.5% | 0.0% | +0.01% | 3.791s [3.772..3.792] | 3.750s [3.730..3.763] | 2.156s [2.153..2.161] | 1.01x | 1.74x | partial (8T) | 0.0% | YES |
| `d3c_explicit_sms_cons[S]` | 2673 | 150 | 0.0% | 0.0% | 13.5% | 0.0% | 0.0% | 82.5% | 0.0% | 2.4% | 0.0% | 0.0% | 0.8% | 0.6% | 0.0% | +0.02% | 0.729s [0.728..0.732] | 0.708s [0.706..0.714] | 0.174s [0.147..0.194] | 1.03x | 4.06x | yes (8T) | 0.3% | YES |
| `d4_mpm_modeA[S]` | 0 | 12 | 7.5% | 19.1% | 2.7% | 0.0% | 8.6% | 39.3% | 8.0% | 0.0% | 4.8% | 4.0% | 1.3% | 0.7% | 0.0% | +0.02% | 0.631s [0.630..0.634] | 0.604s [0.603..0.606] | 0.505s [0.500..0.518] | 1.05x | 1.20x | no (refused -> serial) | 0.2% | YES |
| `d5_mcft_2cld12[S]` | 24 | 24 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 97.6% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 2.4% | 0.0% | +0.00% | 6.406s [6.405..6.422] | 6.423s [6.408..6.426] | 6.448s [6.409..6.458] | 1.00x | 1.00x | yes (8T) | 0.1% | YES |
| `d6a_shell_asdq4[L]` | 20184 | 10 | 0.0% | 4.8% | 7.5% | 0.0% | 0.2% | 79.7% | 0.0% | 0.6% | 0.0% | 0.0% | 0.2% | 7.0% | 0.0% | +0.07% | 21.675s [21.458..21.722] | 21.653s [21.309..21.755] | 4.721s [4.682..4.774] | 1.00x | 4.59x | yes (8T) | 0.2% | YES |
| `d6a_shell_asdq4[S]` | 2400 | 6 | 0.0% | 3.4% | 3.2% | 0.0% | 0.2% | 83.3% | 0.0% | 0.3% | 0.0% | 0.0% | 0.2% | 9.2% | 0.0% | +0.11% | 1.106s [1.095..1.123] | 1.106s [1.100..1.111] | 0.216s [0.212..0.220] | 1.00x | 5.13x | yes (8T) | 0.1% | YES |
| `d6b_shell_nldkgq[L]` | 20184 | 10 | 0.0% | 5.6% | 8.4% | 0.0% | 0.3% | 77.2% | 0.0% | 0.4% | 0.0% | 0.0% | 0.2% | 7.8% | 0.0% | +0.07% | 18.491s [18.461..18.499] | 18.288s [18.216..18.392] | 16.593s [16.326..16.603] | 1.01x | 1.10x | no (refused -> serial) | 0.1% | YES |
| `d6b_shell_nldkgq[S]` | 2400 | 6 | 0.0% | 3.7% | 2.8% | 0.0% | 0.2% | 83.2% | 0.0% | 0.2% | 0.0% | 0.0% | 0.2% | 9.6% | 0.0% | +0.09% | 1.034s [1.033..1.036] | 1.024s [1.020..1.032] | 1.009s [1.007..1.010] | 1.01x | 1.01x | no (refused -> serial) | 0.2% | YES |

**`elem_by_type` breakdown:** `d1a_brick_sanisand[L]`: LadrunoBrick(33002)=98.8% ; `d1a_brick_sanisand[S]`: LadrunoBrick(33002)=99.6% ; `d1b_brick_concrete3d[L]`: LadrunoBrick(33002)=73.7% ; `d1b_brick_concrete3d[S]`: LadrunoBrick(33002)=89.5% ; `d2_cpml_wave[L]`: LadrunoCPML(33023)=36.9%, LadrunoBrick(33002)=20.9% ; `d2_cpml_wave[S]`: LadrunoCPML(33023)=53.5%, LadrunoBrick(33002)=14.2% ; `d3a_explicit_cdl_cpml[L]`: LadrunoCPML(33023)=58.3%, LadrunoBrick(33002)=9.4% ; `d3a_explicit_cdl_cpml[S]`: LadrunoCPML(33023)=71.9%, LadrunoBrick(33002)=2.5% ; `d3b_explicit_bathe_cpml[L]`: LadrunoCPML(33023)=66.4%, LadrunoBrick(33002)=10.4% ; `d3b_explicit_bathe_cpml[S]`: LadrunoCPML(33023)=81.1%, LadrunoBrick(33002)=2.6% ; `d3c_explicit_sms_cons[S]`: LadrunoBrick(33002)=82.5% ; `d4_mpm_modeA[S]`: LadrunoMPMPoint(33026)=39.3% ; `d5_mcft_2cld12[S]`: LadrunoForceBeamColumn3d(33025)=97.6% ; `d6a_shell_asdq4[L]`: ASDShellQ4(203)=79.7% ; `d6a_shell_asdq4[S]`: ASDShellQ4(203)=83.3% ; `d6b_shell_nldkgq[L]`: ShellNLDKGQ(157)=77.2% ; `d6b_shell_nldkgq[S]`: ShellNLDKGQ(157)=83.2%

**Per-deck max host CPU load (threshold <= 10.0%):** `d1a_brick_sanisand[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d1a_brick_sanisand[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d1b_brick_concrete3d[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d1b_brick_concrete3d[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d2_cpml_wave[L]`: before=0.1%, after=0.2%, during_ext=0.0% ; `d2_cpml_wave[S]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3a_explicit_cdl_cpml[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3a_explicit_cdl_cpml[S]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3b_explicit_bathe_cpml[L]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d3b_explicit_bathe_cpml[S]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3c_explicit_sms_cons[S]`: before=0.1%, after=0.0%, during_ext=0.3% ; `d4_mpm_modeA[S]`: before=0.0%, after=0.0%, during_ext=0.2% ; `d5_mcft_2cld12[S]`: before=0.0%, after=0.1%, during_ext=0.0% ; `d6a_shell_asdq4[L]`: before=0.0%, after=0.2%, during_ext=0.0% ; `d6a_shell_asdq4[S]`: before=0.0%, after=0.1%, during_ext=0.1% ; `d6b_shell_nldkgq[L]`: before=0.1%, after=0.0%, during_ext=0.0% ; `d6b_shell_nldkgq[S]`: before=0.0%, after=0.0%, during_ext=0.2%

**Step-1 one-off costs (excluded from steady-state shares & wall times):** `d1a_brick_sanisand[L]`: 0.2496s ; `d1a_brick_sanisand[S]`: 0.0265s ; `d1b_brick_concrete3d[L]`: 0.4991s ; `d1b_brick_concrete3d[S]`: 0.0440s ; `d2_cpml_wave[L]`: 21.4223s (`soe.symbolic`=0.6354s, `soe.factor`=9.4734s — one-off `Linear -factorOnce`) ; `d2_cpml_wave[S]`: 0.2474s (`soe.symbolic`=0.0233s, `soe.factor`=0.0396s — one-off `Linear -factorOnce`) ; `d3a_explicit_cdl_cpml[L]`: 0.5699s ; `d3a_explicit_cdl_cpml[S]`: 0.0913s ; `d3b_explicit_bathe_cpml[L]`: 0.4100s ; `d3b_explicit_bathe_cpml[S]`: 0.0739s ; `d3c_explicit_sms_cons[S]`: 0.0915s ; `d4_mpm_modeA[S]`: 0.0320s ; `d5_mcft_2cld12[S]`: 0.2548s ; `d6a_shell_asdq4[L]`: 1.1380s ; `d6a_shell_asdq4[S]`: 0.1110s ; `d6b_shell_nldkgq[L]`: 1.3019s ; `d6b_shell_nldkgq[S]`: 0.1380s

## 2. Size Trend (`p` at S vs L)

| Deck | `p_solver` S (`sym+fac+tri+cgs`) | `p_solver` L | `p_elem` S (`elem_kern`) | `p_elem` L |
|---|---:|---:|---:|---:|
| `d1a_brick_sanisand` | 0.1% | 0.2% | 99.6% | 98.8% |
| `d1b_brick_concrete3d` | 9.7% | 24.8% | 89.5% | 73.7% |
| `d2_cpml_wave` | 9.1% | 24.0% | 67.7% | 57.9% |
| `d3a_explicit_cdl_cpml` | 0.0% | 0.0% | 74.4% | 67.7% |
| `d3b_explicit_bathe_cpml` | 0.0% | 0.0% | 83.7% | 76.8% |
| `d6a_shell_asdq4` | 6.7% | 12.2% | 83.3% | 79.7% |
| `d6b_shell_nldkgq` | 6.4% | 14.0% | 83.2% | 77.2% |

## 3. Phase -> Package Map & Coverage Gaps

- **`soe.{symbolic,factor,trisolve,cgs}`** -> `260a` (`soe.factor` on Pardiso via opt-in `iparm`; `soe.addA`/`dc.setSize` on MUMPS only), `260g` (mixed-precision IR, unranked), `260m` (AMG, Wave 3).
- **`soe.addA`** -> `260a` (MUMPS only), `260f` (persistent assembly/fast scatter, unranked).
- **`elem_by_type`** -> `260c1` (`LogStrain` finite-strain, N/A in small-strain D1), `260c2` (`LadrunoConcrete3D` on D1b; `#1154` merged), `260h` (analytic return maps, unranked; `#1153/#1154` merged), `260k` (Wave 3).
- **Explicit `LadrunoCPML` + `commit.elements` + `ExplicitBathe formTangent` + SMS `soe.trisolve`** -> `260b` (merged in #1160 and part of this binary: these shares are what is LEFT after 260b).
- **`upd_constrained` (`TransformationConstraintHandler::enforceSPs`)** -> unbucketed double element update on constrained elements inside `newStep`/`update`. **Handler dependence (Finding 9):** on D1b this share (`d1b_brick_concrete3d[L]`=0.7%, `d1b_brick_concrete3d[S]`=0.3%) comes from `constraints Transformation` (fixed base + `equalDOF` top cap); a production D1b using a different constraint handler would not see it.
- **What `260c2`'s `p` is (Finding 5):** `_p_260c2` is the whole `LadrunoBrick` (`33002`) `elem_by_type` share on D1b, across its tangent, residual and update calls. The Concrete3D material fraction inside it is not instrumented, so `p` is neither a lower nor an upper bound on the material share: it counts the tangent/residual calls a stress-only skip may not change, and it leaves out `upd_constrained` (`enforceSPs` re-runs `LadrunoBrick::update()` on constrained elements), which the skip may also change.
- **`mpm.a.prepare`** -> MPM host work (program `#1075`, tracked cleanly in its own column).
- **`commit.record`** -> recorders (outside WP-260; flagged automatically below if >= 10 %).
- **Coverage gaps >= 10 % (computed from rankable rows):**
  - `d1a_brick_sanisand[L]` uncovered `elem_kernel` ≈ 98.8% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d1a_brick_sanisand[S]` uncovered `elem_kernel` ≈ 99.6% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d1b_brick_concrete3d[L]` uncovered `elem_kernel` ≈ 73.7% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d1b_brick_concrete3d[S]` uncovered `elem_kernel` ≈ 89.5% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d2_cpml_wave[L]` uncovered `elem_kernel` ≈ 57.9% (dominant `LadrunoCPML`; no eligible Wave-1 package covers it)
  - `d2_cpml_wave[L]` `soe.trisolve` = 24.0% (no eligible Wave-1 package targets `soe.trisolve`)
  - `d2_cpml_wave[S]` `upd_constrained` = 10.5% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d2_cpml_wave[S]` uncovered `elem_kernel` ≈ 67.7% (dominant `LadrunoCPML`; no eligible Wave-1 package covers it)
  - `d3b_explicit_bathe_cpml[L]` uncovered `elem_kernel` ≈ 10.4% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d3c_explicit_sms_cons[S]` uncovered `elem_kernel` ≈ 82.5% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d4_mpm_modeA[S]` uncovered `elem_kernel` ≈ 39.3% (dominant `LadrunoMPMPoint`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d5_mcft_2cld12[S]` uncovered `elem_kernel` ≈ 97.6% (dominant `LadrunoForceBeamColumn3d`; no eligible Wave-1 package covers it; threading cannot help it: 4 elements in chunks of 4 make one chunk)
  - `d6a_shell_asdq4[L]` uncovered `elem_kernel` ≈ 79.7% (dominant `ASDShellQ4`; no eligible Wave-1 package covers it; already threaded since WP-192)
  - `d6a_shell_asdq4[S]` uncovered `elem_kernel` ≈ 83.3% (dominant `ASDShellQ4`; no eligible Wave-1 package covers it; already threaded since WP-192)
  - `d6b_shell_nldkgq[L]` uncovered `elem_kernel` ≈ 77.2% (dominant `ShellNLDKGQ`; no eligible Wave-1 package covers it; not opted in to the threaded element loops)
  - `d6b_shell_nldkgq[S]` uncovered `elem_kernel` ≈ 83.2% (dominant `ShellNLDKGQ`; no eligible Wave-1 package covers it; not opted in to the threaded element loops)

## 4. Plan §0.5 + Brief §4 Per-Deck Ranking (`p >= 10 %`, `G >= 1.10x`, rule-2 `s`)

| Pkg | Tier | Status / Blocker | Plan Hypothesis | Rule-2 `s` | Source | `d1a_brick_sanisand[L]` | `d1a_brick_sanisand[S]` | `d1b_brick_concrete3d[L]` | `d1b_brick_concrete3d[S]` | `d2_cpml_wave[L]` | `d2_cpml_wave[S]` | `d3a_explicit_cdl_cpml[L]` | `d3a_explicit_cdl_cpml[S]` | `d3b_explicit_bathe_cpml[L]` | `d3b_explicit_bathe_cpml[S]` | `d3c_explicit_sms_cons[S]` | `d4_mpm_modeA[S]` | `d5_mcft_2cld12[S]` | `d6a_shell_asdq4[L]` | `d6a_shell_asdq4[S]` | `d6b_shell_nldkgq[L]` | `d6b_shell_nldkgq[S]` | Peak L `p / G` | Gate |
|---|---|---|---|---:|---|---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---:|---:|:---:|
| `260a` | G-BYTE+G-OPT | Merged (in baseline) | 1.3-2x PARDISO factor | — | merged into the timed binary (--in-baseline): its shares are what is left after it | 0.1% / in baseline | 0.0% / in baseline | 15.6% / in baseline | 6.9% / in baseline | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 19.1% / in baseline | 0.0% / in baseline | 4.8% / in baseline | 3.4% / in baseline | 5.6% / in baseline | 3.7% / in baseline | — | merged |
| `260b` | G-BYTE/G-EQUIV | Merged (#1160, in baseline) | 1.4-2.2x explicit | — | #1160 merged 2026-11-26 (`f56ba9c55`, an ancestor of the binary): these shares are post-260b; plan §0.5 rule 5 asks for its measured whole-run gain, not a projection | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 84.5% / in baseline | 95.6% / in baseline | 83.4% / in baseline | 95.6% / in baseline | 13.5% / in baseline | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | merged |
| `260c1` | G-BYTE/G-EQUIV | Unblocked | 3-6x finite-strain GP | 2.00x | plan §1 rule-2: 1+(3.0-1)/2 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | BELOW |
| `260c2` | G-BYTE/G-EQUIV | Merged (in baseline) | 1.5-4x Concrete3D/HS | — | merged into the timed binary (--in-baseline): its shares are what is left after it | 0.0% | 0.0% | 73.7% / in baseline | 89.5% / in baseline | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | merged |
| `260d` | G-EQUIV/G-OPT | Unblocked | 2-5x adaptive runs | — | changes step count -> whole-run bench required | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not phase-rankable |
| `260e` | G-BYTE | D4 + build bench | to be measured | — | global allocator/OMP -> whole-run bench required | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not phase-rankable |
| `260f` | G-BYTE/G-EQUIV | Merged (in baseline) | no number in plan | — | merged into the timed binary (--in-baseline): its shares are what is left after it | 98.8% / in baseline | 99.6% / in baseline | 74.0% / in baseline | 89.7% / in baseline | 20.9% / in baseline | 14.2% / in baseline | 9.4% / in baseline | 2.5% / in baseline | 10.4% / in baseline | 2.6% / in baseline | 82.5% / in baseline | 47.9% / in baseline | 97.6% / in baseline | 0.2% / in baseline | 0.2% / in baseline | 0.3% / in baseline | 0.2% / in baseline | — | merged |
| `260g` | G-OPT | Unblocked | no number in plan | — | unranked (mixed-precision PARDISO requires bench) | 0.2% / unranked | 0.1% / unranked | 24.8% / unranked | 9.7% / unranked | 24.0% / unranked | 9.1% / unranked | 0.0% | 0.0% | 0.0% | 0.0% | 13.5% / unranked | 21.7% / unranked | 0.0% / unranked | 12.2% / unranked | 6.7% / unranked | 14.0% / unranked | 6.4% / unranked | — | unranked |
| `260h` | G-EQUIV/G-OPT | Unblocked | no number in plan | — | unranked (SAS-RK / analytic Concrete3D micro-bench needed) | 87.2% / unranked | 92.9% / unranked | 73.7% / unranked | 89.5% / unranked | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | unranked |
| `260i` | G-OPT | Post-Wave 1 | no number in plan | — | unranked (global IMPL-EX / H5DRM v2) | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | unranked |
| `260j` | G-OPT | Post-Wave 1 | no number in plan | — | unranked (contact BVH) | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | unranked |
| `260k` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260l` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260m` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260n` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260o` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |

## 5. Proposed Pick

- No eligible package cleared both `p >= 10%` and `G >= 1.10x` on rankable decks in this run.
