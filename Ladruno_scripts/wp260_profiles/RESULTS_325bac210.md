# WP-260 Wave 0 (`260-w0`) — FULL BASELINE

- **Build commit (`ladrunoBuild` of the standalone binary == every Python-module record):** `325bac210ea70e5a0b32df42adbd41b8692af502`
- **Platform:** `Linux x86_64`, `32` logical CPUs, Python `3.10.22`
- **Environment (`OMP_*`/`KMP_*`/`MKL_*`/`LADRUNO_*`):** `{"LADRUNO_OPENSEES_QUIET": "1"}`
- **Affinity arg:** `none` | **Production threads:** `8`
- **Host CPU load gate (`--max-load`):** `<= 10.0%` (fail-closed on `cpu_load_before_pct`, `cpu_load_after_pct`, and `cpu_load_during_ext_pct` when present)
- **Per-run CPU load probes:** before: `min=0.0%, med=0.0%, max=0.1%` | after: `min=0.0%, med=0.0%, max=0.0%` | during_ext: `min=0.0%, med=0.0%, max=0.4%`
- **Step-1 exclusion (Finding 2):** step 1 runs BEFORE `profiler reset/start`, so step-1 symbolic/first-touch/D2 one-off factor costs are excluded from BOTH wall times AND rollup phase shares (and reported separately below).
- **Accounting & rankability gates (Findings 1 & 3, brief §6):** `residual = step_wall - accounted` is NEVER clamped (`sum > 100.5%` fails hard). Any deck with `deep_ovh < 0.95`, mode call-count mismatch, `|residual| > 0.5%`, unresolved remainder `> 5.0%`, or host CPU load `> 10.0%` (or missing) is marked `NO` (not rankable) and excluded from ranking.
- **D2 `Linear -factorOnce` vs `Newton` (smoke deck):** `max|u|=7.191648e-04`, `max|du|=8.673617e-19` (source: manifest (run_profiles.py --verify-d2-linear))
- **Limits of this table:**
  - `nt_coarse` ran the element loop serially on `d4_mpm_modeA[S]`: their element types are not on the ADR-192 thread-safe allowlist, so `1tc/ntc` there measures MKL/solver threading only (opting the elements in is `260f`'s scope).
  - Already in this binary, so not ranked: `260b`, `260c2`, `260f`. The shares are what is left after them.
  - `soe.addA` includes `fastScatter.build`, 260f's per-step scatter-map build: `d4_mpm_modeA[S]` 5.2%.
  - Element loops are handed out in chunks of 4, so a deck with few elements cannot use every thread: `d5_mcft_2cld12[S]` (4 elements: at most 1 thread): threading its element loop cannot speed it up past that.
  - Timed on Linux, not Windows: costs that exist only in the Windows toolchain (`260e`: the `vcomp` dual OpenMP pool, CRT heap contention, `/GL /LTCG`) are not visible here.

## 1. Phase-Share Table (`1t_deep`) & 3-Mode Wall Times

| Deck[Size] | DOF~ | Steps | `soe.sym` | `soe.fac` | `soe.tri` | `soe.cgs` | `soe.addA` | `elem_kern` | `mpm.a.prep` | `upd_constr` | `dc.setSz` | `dc.named` | `unbal_o` | `cmt_el` | `cmt_rec` | `residual` | `1t_deep` | `1t_coarse` | `nt_coarse` | `deep_ovh` | `1tc/ntc` | `threaded?` | `max_load` | `rankable?` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| `d1a_brick_sanisand[L]` | 10140 | 10 | 0.0% | 0.1% | 0.2% | 0.0% | 0.0% | 97.8% | 0.0% | 1.1% | 0.0% | 0.0% | 0.1% | 0.6% | 0.0% | +0.00% | 25.219s [25.059..25.299] | 15.935s [15.915..16.002] | 2.473s [2.473..2.489] | 1.58x | 6.44x | yes (8T) | 0.1% | YES |
| `d1a_brick_sanisand[S]` | 1470 | 16 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 99.2% | 0.0% | 0.5% | 0.0% | 0.0% | 0.0% | 0.2% | 0.0% | +0.00% | 6.762s [6.727..6.765] | 4.102s [4.095..4.116] | 0.587s [0.584..0.595] | 1.65x | 6.99x | yes (8T) | 0.1% | YES |
| `d1b_brick_concrete3d[L]` | 10140 | 10 | 0.0% | 11.7% | 6.9% | 0.0% | 0.2% | 54.4% | 0.0% | 26.4% | 0.0% | 0.0% | 0.1% | 0.1% | 0.0% | +0.03% | 13.224s [13.219..13.257] | 13.168s [13.162..13.182] | 5.322s [5.302..5.362] | 1.00x | 2.47x | yes (8T) | 0.0% | YES |
| `d1b_brick_concrete3d[S]` | 1470 | 16 | 0.0% | 4.8% | 2.0% | 0.0% | 0.1% | 60.3% | 0.0% | 32.6% | 0.0% | 0.0% | 0.1% | 0.0% | 0.0% | +0.02% | 1.901s [1.898..1.905] | 1.905s [1.896..1.906] | 0.918s [0.913..0.922] | 1.00x | 2.07x | yes (8T) | 0.4% | YES |
| `d2_cpml_wave[L]` | 121275 | 8 | 0.0% | 0.0% | 22.4% | 0.0% | 0.0% | 54.6% | 0.0% | 14.1% | 0.0% | 0.0% | 0.5% | 8.0% | 0.0% | +0.00% | 7.742s [7.723..7.769] | 7.615s [7.612..7.619] | 3.703s [3.703..3.704] | 1.02x | 2.06x | yes (8T) | 0.1% | YES |
| `d2_cpml_wave[S]` | 6084 | 16 | 0.0% | 0.0% | 8.2% | 0.0% | 0.0% | 58.7% | 0.0% | 22.1% | 0.0% | 0.0% | 0.4% | 10.4% | 0.0% | +0.01% | 0.969s [0.964..0.971] | 0.954s [0.951..0.958] | 0.473s [0.473..0.473] | 1.02x | 2.02x | yes (8T) | 0.1% | YES |
| `d3a_explicit_cdl_cpml[L]` | 34914 | 25 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 58.2% | 0.0% | 18.2% | 0.0% | 0.0% | 0.5% | 22.6% | 0.0% | +0.00% | 6.625s [6.606..6.627] | 6.512s [6.498..6.527] | 5.013s [4.989..5.036] | 1.02x | 1.30x | partial (8T) | 0.0% | YES |
| `d3a_explicit_cdl_cpml[S]` | 3630 | 80 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 60.5% | 0.0% | 19.7% | 0.0% | 0.0% | 0.3% | 19.4% | 0.0% | +0.01% | 3.845s [3.837..3.855] | 3.807s [3.787..3.808] | 2.852s [2.849..2.854] | 1.01x | 1.33x | partial (8T) | 0.1% | YES |
| `d3b_explicit_bathe_cpml[L]` | 34914 | 20 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 59.2% | 0.0% | 26.3% | 0.0% | 0.0% | 0.3% | 14.0% | 0.0% | +0.00% | 8.538s [8.498..8.552] | 8.369s [8.347..8.418] | 6.488s [6.469..6.539] | 1.02x | 1.29x | partial (8T) | 0.0% | YES |
| `d3b_explicit_bathe_cpml[S]` | 3630 | 60 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 58.2% | 0.0% | 30.1% | 0.0% | 0.0% | 0.2% | 11.5% | 0.0% | +0.01% | 4.830s [4.827..4.831] | 4.784s [4.772..4.868] | 3.712s [3.702..3.713] | 1.01x | 1.29x | partial (8T) | 0.0% | YES |
| `d3c_explicit_sms_cons[S]` | 2673 | 150 | 0.0% | 0.0% | 13.2% | 0.0% | 0.0% | 81.0% | 0.0% | 4.3% | 0.0% | 0.0% | 0.7% | 0.6% | 0.0% | +0.01% | 0.743s [0.739..0.743] | 0.717s [0.716..0.719] | 0.191s [0.178..0.204] | 1.04x | 3.76x | yes (8T) | 0.1% | YES |
| `d4_mpm_modeA[S]` | 0 | 12 | 7.6% | 19.2% | 2.7% | 0.0% | 7.9% | 39.5% | 8.1% | 0.0% | 4.9% | 4.0% | 1.4% | 0.7% | 0.0% | +0.02% | 0.635s [0.629..0.639] | 0.595s [0.592..0.605] | 0.503s [0.499..0.518] | 1.07x | 1.18x | no (refused -> serial) | 0.3% | YES |
| `d5_mcft_2cld12[S]` | 24 | 24 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 97.6% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 2.4% | 0.0% | +0.00% | 6.428s [6.414..6.462] | 6.440s [6.415..6.451] | 6.476s [6.464..6.480] | 1.00x | 0.99x | yes (8T) | 0.1% | YES |

**`elem_by_type` breakdown:** `d1a_brick_sanisand[L]`: LadrunoBrick(33002)=97.8% ; `d1a_brick_sanisand[S]`: LadrunoBrick(33002)=99.2% ; `d1b_brick_concrete3d[L]`: LadrunoBrick(33002)=54.4% ; `d1b_brick_concrete3d[S]`: LadrunoBrick(33002)=60.3% ; `d2_cpml_wave[L]`: LadrunoCPML(33023)=35.0%, LadrunoBrick(33002)=19.6% ; `d2_cpml_wave[S]`: LadrunoCPML(33023)=46.9%, LadrunoBrick(33002)=11.8% ; `d3a_explicit_cdl_cpml[L]`: LadrunoCPML(33023)=50.2%, LadrunoBrick(33002)=7.9% ; `d3a_explicit_cdl_cpml[S]`: LadrunoCPML(33023)=58.1%, LadrunoBrick(33002)=2.4% ; `d3b_explicit_bathe_cpml[L]`: LadrunoCPML(33023)=50.6%, LadrunoBrick(33002)=8.6% ; `d3b_explicit_bathe_cpml[S]`: LadrunoCPML(33023)=55.7%, LadrunoBrick(33002)=2.5% ; `d3c_explicit_sms_cons[S]`: LadrunoBrick(33002)=81.0% ; `d4_mpm_modeA[S]`: LadrunoMPMPoint(33026)=39.5% ; `d5_mcft_2cld12[S]`: LadrunoForceBeamColumn3d(33025)=97.6%

**Per-deck max host CPU load (threshold <= 10.0%):** `d1a_brick_sanisand[L]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d1a_brick_sanisand[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d1b_brick_concrete3d[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d1b_brick_concrete3d[S]`: before=0.0%, after=0.0%, during_ext=0.4% ; `d2_cpml_wave[L]`: before=0.1%, after=0.0%, during_ext=0.0% ; `d2_cpml_wave[S]`: before=0.1%, after=0.0%, during_ext=0.1% ; `d3a_explicit_cdl_cpml[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3a_explicit_cdl_cpml[S]`: before=0.1%, after=0.0%, during_ext=0.1% ; `d3b_explicit_bathe_cpml[L]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3b_explicit_bathe_cpml[S]`: before=0.0%, after=0.0%, during_ext=0.0% ; `d3c_explicit_sms_cons[S]`: before=0.0%, after=0.0%, during_ext=0.1% ; `d4_mpm_modeA[S]`: before=0.1%, after=0.0%, during_ext=0.3% ; `d5_mcft_2cld12[S]`: before=0.1%, after=0.0%, during_ext=0.0%

**Step-1 one-off costs (excluded from steady-state shares & wall times):** `d1a_brick_sanisand[L]`: 0.2755s ; `d1a_brick_sanisand[S]`: 0.0269s ; `d1b_brick_concrete3d[L]`: 0.5017s ; `d1b_brick_concrete3d[S]`: 0.0462s ; `d2_cpml_wave[L]`: 21.5547s (`soe.symbolic`=0.6389s, `soe.factor`=9.5048s — one-off `Linear -factorOnce`) ; `d2_cpml_wave[S]`: 0.2569s (`soe.symbolic`=0.0234s, `soe.factor`=0.0396s — one-off `Linear -factorOnce`) ; `d3a_explicit_cdl_cpml[L]`: 0.6293s ; `d3a_explicit_cdl_cpml[S]`: 0.1067s ; `d3b_explicit_bathe_cpml[L]`: 0.4891s ; `d3b_explicit_bathe_cpml[S]`: 0.0908s ; `d3c_explicit_sms_cons[S]`: 0.0911s ; `d4_mpm_modeA[S]`: 0.0308s ; `d5_mcft_2cld12[S]`: 0.2548s

## 2. Size Trend (`p` at S vs L)

| Deck | `p_solver` S (`sym+fac+tri+cgs`) | `p_solver` L | `p_elem` S (`elem_kern`) | `p_elem` L |
|---|---:|---:|---:|---:|
| `d1a_brick_sanisand` | 0.1% | 0.2% | 99.2% | 97.8% |
| `d1b_brick_concrete3d` | 6.8% | 18.6% | 60.3% | 54.4% |
| `d2_cpml_wave` | 8.2% | 22.4% | 58.7% | 54.6% |
| `d3a_explicit_cdl_cpml` | 0.0% | 0.0% | 60.5% | 58.2% |
| `d3b_explicit_bathe_cpml` | 0.0% | 0.0% | 58.2% | 59.2% |

## 3. Phase -> Package Map & Coverage Gaps

- **`soe.{symbolic,factor,trisolve,cgs}`** -> `260a` (`soe.factor` on Pardiso via opt-in `iparm`; `soe.addA`/`dc.setSize` on MUMPS only), `260g` (mixed-precision IR, unranked), `260m` (AMG, Wave 3).
- **`soe.addA`** -> `260a` (MUMPS only), `260f` (persistent assembly/fast scatter, unranked).
- **`elem_by_type`** -> `260c1` (`LogStrain` finite-strain, N/A in small-strain D1), `260c2` (`LadrunoConcrete3D` on D1b; `#1154` merged), `260h` (analytic return maps, unranked; `#1153/#1154` merged), `260k` (Wave 3).
- **Explicit `LadrunoCPML` + `commit.elements` + `ExplicitBathe formTangent` + SMS `soe.trisolve`** -> `260b` (merged in #1160 and part of this binary: these shares are what is LEFT after 260b).
- **`upd_constrained` (`TransformationConstraintHandler::enforceSPs`)** -> unbucketed double element update on constrained elements inside `newStep`/`update`. **Handler dependence (Finding 9):** on D1b this share (`d1b_brick_concrete3d[L]`=26.4%, `d1b_brick_concrete3d[S]`=32.6%) comes from `constraints Transformation` (fixed base + `equalDOF` top cap); a production D1b using a different constraint handler would not see it.
- **What `260c2`'s `p` is (Finding 5):** `_p_260c2` is the whole `LadrunoBrick` (`33002`) `elem_by_type` share on D1b, across its tangent, residual and update calls. The Concrete3D material fraction inside it is not instrumented, so `p` is neither a lower nor an upper bound on the material share: it counts the tangent/residual calls a stress-only skip may not change, and it leaves out `upd_constrained` (`enforceSPs` re-runs `LadrunoBrick::update()` on constrained elements), which the skip may also change.
- **`mpm.a.prepare`** -> MPM host work (program `#1075`, tracked cleanly in its own column).
- **`commit.record`** -> recorders (outside WP-260; flagged automatically below if >= 10 %).
- **Coverage gaps >= 10 % (computed from rankable rows):**
  - `d1a_brick_sanisand[L]` uncovered `elem_kernel` ≈ 97.8% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d1a_brick_sanisand[S]` uncovered `elem_kernel` ≈ 99.2% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d1b_brick_concrete3d[L]` `upd_constrained` = 26.4% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d1b_brick_concrete3d[L]` uncovered `elem_kernel` ≈ 54.4% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d1b_brick_concrete3d[S]` `upd_constrained` = 32.6% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d1b_brick_concrete3d[S]` uncovered `elem_kernel` ≈ 60.3% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d2_cpml_wave[L]` `upd_constrained` = 14.1% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d2_cpml_wave[L]` uncovered `elem_kernel` ≈ 54.6% (dominant `LadrunoCPML`; no eligible Wave-1 package covers it)
  - `d2_cpml_wave[L]` `soe.trisolve` = 22.4% (no eligible Wave-1 package targets `soe.trisolve`)
  - `d2_cpml_wave[S]` `upd_constrained` = 22.1% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d2_cpml_wave[S]` uncovered `elem_kernel` ≈ 58.7% (dominant `LadrunoCPML`; no eligible Wave-1 package covers it)
  - `d3a_explicit_cdl_cpml[L]` `upd_constrained` = 18.2% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3a_explicit_cdl_cpml[S]` `upd_constrained` = 19.7% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3b_explicit_bathe_cpml[L]` `upd_constrained` = 26.3% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3b_explicit_bathe_cpml[S]` `upd_constrained` = 30.1% (`TransformationConstraintHandler::enforceSPs` — no WP-260 package targets it; depends on `constraints Transformation`)
  - `d3c_explicit_sms_cons[S]` uncovered `elem_kernel` ≈ 81.0% (dominant `LadrunoBrick`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d4_mpm_modeA[S]` uncovered `elem_kernel` ≈ 39.5% (dominant `LadrunoMPMPoint`; no eligible Wave-1 package covers it; already threaded by `260f` (at most 8 threads))
  - `d5_mcft_2cld12[S]` uncovered `elem_kernel` ≈ 97.6% (dominant `LadrunoForceBeamColumn3d`; no eligible Wave-1 package covers it; threading cannot help it: 4 elements in chunks of 4 make one chunk)

## 4. Plan §0.5 + Brief §4 Per-Deck Ranking (`p >= 10 %`, `G >= 1.10x`, rule-2 `s`)

| Pkg | Tier | Status / Blocker | Plan Hypothesis | Rule-2 `s` | Source | `d1a_brick_sanisand[L]` | `d1a_brick_sanisand[S]` | `d1b_brick_concrete3d[L]` | `d1b_brick_concrete3d[S]` | `d2_cpml_wave[L]` | `d2_cpml_wave[S]` | `d3a_explicit_cdl_cpml[L]` | `d3a_explicit_cdl_cpml[S]` | `d3b_explicit_bathe_cpml[L]` | `d3b_explicit_bathe_cpml[S]` | `d3c_explicit_sms_cons[S]` | `d4_mpm_modeA[S]` | `d5_mcft_2cld12[S]` | Peak L `p / G` | Gate |
|---|---|---|---|---:|---|---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---:|---:|:---:|
| `260a` | G-BYTE+G-OPT | Unblocked | 1.3-2x PARDISO factor | 1.15x | plan §1 rule-2: 1+(1.3-1)/2 (MUMPS 3-20x N/A on Pardiso) | 0.1% / 1.00x | 0.0% / 1.00x | 11.7% / 1.02x | 4.8% / 1.01x | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 19.2% / 1.03x | 0.0% / 1.00x | 19.2% / **1.03x** (`d4_mpm_modeA[S]`) | BELOW |
| `260b` | G-BYTE/G-EQUIV | Merged (#1160, in baseline) | 1.4-2.2x explicit | — | #1160 merged 2026-11-26 (`f56ba9c55`, an ancestor of the binary): these shares are post-260b; plan §0.5 rule 5 asks for its measured whole-run gain, not a projection | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 72.8% / in baseline | 77.5% / in baseline | 64.5% / in baseline | 67.2% / in baseline | 13.2% / in baseline | 0.0% | 0.0% | — | merged |
| `260c1` | G-BYTE/G-EQUIV | Unblocked | 3-6x finite-strain GP | 2.00x | plan §1 rule-2: 1+(3.0-1)/2 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | BELOW |
| `260c2` | G-BYTE/G-EQUIV | Merged (in baseline) | 1.5-4x Concrete3D/HS | — | merged into the timed binary (--in-baseline): its shares are what is left after it | 0.0% | 0.0% | 54.4% / in baseline | 60.3% / in baseline | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | merged |
| `260d` | G-EQUIV/G-OPT | Unblocked | 2-5x adaptive runs | — | changes step count -> whole-run bench required | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not phase-rankable |
| `260e` | G-BYTE | D4 + build bench | to be measured | — | global allocator/OMP -> whole-run bench required | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not phase-rankable |
| `260f` | G-BYTE/G-EQUIV | Merged (in baseline) | no number in plan | — | merged into the timed binary (--in-baseline): its shares are what is left after it | 97.8% / in baseline | 99.2% / in baseline | 54.6% / in baseline | 60.5% / in baseline | 19.6% / in baseline | 11.8% / in baseline | 7.9% / in baseline | 2.4% / in baseline | 8.6% / in baseline | 2.5% / in baseline | 81.0% / in baseline | 47.4% / in baseline | 97.6% / in baseline | — | merged |
| `260g` | G-OPT | Unblocked | no number in plan | — | unranked (mixed-precision PARDISO requires bench) | 0.2% / unranked | 0.1% / unranked | 18.6% / unranked | 6.8% / unranked | 22.4% / unranked | 8.2% / unranked | 0.0% | 0.0% | 0.0% | 0.0% | 13.2% / unranked | 21.9% / unranked | 0.0% / unranked | — | unranked |
| `260h` | G-EQUIV/G-OPT | Unblocked | no number in plan | — | unranked (SAS-RK / analytic Concrete3D micro-bench needed) | 86.4% / unranked | 92.6% / unranked | 54.4% / unranked | 60.3% / unranked | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | — | unranked |
| `260i` | G-OPT | Post-Wave 1 | no number in plan | — | unranked (global IMPL-EX / H5DRM v2) | - | - | - | - | - | - | - | - | - | - | - | - | - | — | unranked |
| `260j` | G-OPT | Post-Wave 1 | no number in plan | — | unranked (contact BVH) | - | - | - | - | - | - | - | - | - | - | - | - | - | — | unranked |
| `260k` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260l` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260m` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260n` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |
| `260o` | G-OPT | Rule 6 | Wave 3 | — | not eligible for Wave 1 pick | - | - | - | - | - | - | - | - | - | - | - | - | - | — | not eligible (Wave 3) |

## 5. Proposed Pick

- No eligible package cleared both `p >= 10%` and `G >= 1.10x` on rankable decks in this run.
