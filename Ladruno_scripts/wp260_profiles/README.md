# WP-260 Wave 0 (`260-w0`) — Phase-0 Profiler Scripts

Reproducible Phase-0 measurement harness for the WP-260 Solver & Wave Acceleration program (`#1156`).
Zero `SRC/` modifications; scripts follow `.claude/skills/ladruno-solver-accel/references/wp-briefs.md` §1–§6.

## Dependencies
- Python 3.12 matching the ABI of `dist/bin/opensees.pyd` (`py -3.12`)
- `h5py` and `numpy` installed in the Python 3.12 environment (used in the **parent** process only;
  child processes import `opensees` and write HDF5 via C++ so `opensees.pyd` never co-loads a second HDF5 DLL)
- 5-target release build at `dist/bin/` (`ladrunoBuild()` identical between `OpenSees.exe` and `opensees.pyd`)

## Decks (`decks.py`)
All 5 D1 families (`S` and `L` sizes):
- `d1a_brick_sanisand` (`S`, `L`): `LadrunoBrick -formulation bbar` + `LadrunoSANISAND`, `Pardiso` + `KrylovNewton -maxDim 20 -reuseFactor 3 -reuseIter 8`, `Newmark`
- `d1b_brick_concrete3d` (`S`, `L`): `LadrunoBrick -formulation bbar` + `LadrunoConcrete3D`, `Pardiso` + `KrylovNewton -maxDim 20 -reuseFactor 3 -reuseIter 8`, `DisplacementControl`
- `d2_cpml_wave` (`S`, `L >= 1e5 DOF`): `LadrunoBrick -formulation std` + `LadrunoCPML` + `H5DRM`, `Pardiso` + `Linear -factorOnce`, `Newmark`
- `d3a_explicit_cdl_cpml` (`S`, `L`): `CentralDifferenceLadruno`, `LadrunoBrick -formulation uri -lumped` + `LadrunoCPML -lumped`, `Diagonal`
- `d3b_explicit_bathe_cpml` (`S`, `L`): `ExplicitBathe`, `LadrunoBrick -formulation uri -lumped` + `LadrunoCPML -lumped`, `Diagonal`
- `d3c_explicit_sms_cons` (`S`): `CentralDifferenceSMSConsistent`, `Pardiso`, `LadrunoBrick -formulation bbar`
- `d4_mpm_modeA` (`S`): Mode-A implicit MPM (`mpm grid 232`, `mpm mode implicit`), `Pardiso`, `Newmark`
- `d5_mcft_2cld12` (`S`): `LadrunoForceBeamColumn -monolithic` + `LadrunoNDFiber` + `LadrunoMCFTStrip -cyclicDegradation`, `Pardiso`

## Usage

### 1. Smoke test (small decks + `Linear -factorOnce == Newton` equivalence check)
```bat
py -3.12 Ladruno_scripts\wp260_profiles\run_profiles.py --smoke --verify-d2-linear --export-dir %TEMP%\wp260w0_smoke_json
py -3.12 Ladruno_scripts\wp260_profiles\summarize.py --from-json %TEMP%\wp260w0_smoke_json --out-results %TEMP%\wp260w0_smoke_RESULTS.md
```

### 2. Full ranking sweep on Windows (quiet machine; smoke and local checks)
```bat
py -3.12 Ladruno_scripts\wp260_profiles\run_profiles.py --full --export-dir Ladruno_scripts\wp260_profiles\results\<sha9>
py -3.12 Ladruno_scripts\wp260_profiles\summarize.py --from-json Ladruno_scripts\wp260_profiles\results\<sha9> --out-results Ladruno_scripts\wp260_profiles\RESULTS.md
```

### 3. The table of record: one exclusive Linux node (owner decision D8, revised 2026-12-06)

The committed `results/full_111375db7_linux/` snapshot was timed this way
([D8 revised](https://github.com/nmorabowen/OpenSees/issues/1156#issuecomment-7460926211)).
`provenance.json` beside it records the binaries' sha256, the CPU and OS, and the shared libraries
actually loaded.

1. Build at the commit of record on the cluster head node, configured at that commit so `ladrunoBuild`
   matches (see `Ladruno_internal/02_esmeralda_linux_build_guide.md` §8, threaded layer):
   `-DLADRUNO_MKL_PARDISO_LINUX=ON -DLADRUNO_MKL_PARDISO_LINUX_THREADED=ON`, targets `OpenSees` and
   `OpenSeesPy`. Copy `OpenSeesPy.so` to a campaign `bin/opensees.so` by temp name and `mv`.
2. On the node, put any runtime library the node lacks (e.g. `libgfortran.so.5`) and the interpreter's
   own `LIBDIR` first on `LD_LIBRARY_PATH`, with no empty elements; set `TCL_LIBRARY`.
3. One exclusive node (`sbatch -N 1 --exclusive --mem=0`), Python 3.10 with `h5py` + `numpy`:
   ```bash
   python run_profiles.py --full --verify-d2-linear --max-load 10.0        --pyd <campaign>/bin/opensees.so --exe <campaign>/bin/OpenSees        --out $TMPDIR/wp260w0 --export-dir results/full_<sha9>_linux
   python summarize.py --from-json results/full_<sha9>_linux --export-json results/full_<sha9>_linux --max-load 10.0
   ```
   Before the table, check that a D2 smoke run carries `cpu_load_during_ext_pct` on every record.

### 4. Re-ranking after packages have merged (WP-260w1)

Three `summarize.py` options, all off by default, so the committed snapshots still regenerate byte for
byte:

- `--in-baseline 260c2,260f`: these packages are already in the timed binary. Their rows read "merged",
  and the coverage they used to claim (d1b's 33002 brick) counts as uncovered again.
- `--measured gains.json`: a JSON list of `{"pkg", "deck", "size", "G", "source"}`. A measured whole-run
  gain replaces that cell's projection and is what the gate judges.
- `--loop-chunk 4`: the chunk `ladruno_parallelFor` hands out. A deck with `n` elements can use at most
  `ceil(n / chunk)` threads in its element loop, so a 4-element deck reads "threading cannot help it".
  For a binary with WP-260f4 (#1356) pass 1: the chunk now shrinks to `max(1, min(chunk, n / (4 T)))`.

Profile with plain `profiler start` (no `-cpu`): since WP-260w1 a coarse scope reads only the wall
clock, so the table describes the solver and not the profiler (d1a: +346 % → +2.6 % at 1 thread).

## Outputs
- **Raw `.h5` files (local only, never committed):** `%TEMP%\wp260w0_prof\*.h5`
- **Committed reproducible snapshot:** `Ladruno_scripts/wp260_profiles/results/<sha9>/{manifest.json,trees.json,dump_trees.txt}` (post-#1153/#1154 ranking run)
- **Generated ranking report:** `Ladruno_scripts/wp260_profiles/RESULTS.md` (`summarize.py --from-json` rebuilds it cleanly without `.h5` files or a binary build)
- **Re-baseline (WP-260w1, 2026-12-18):** `RESULTS_325bac210.md` from `results/full_325bac210_linux/` (job 17488, same node, binary `325bac210`: 260b + 260c2 + 260f + the cheap coarse profiler). The command is in that folder's `provenance.json`; a test pins the table byte for byte.
- **Re-baseline (WP-260w2, 2026-12-21):** `RESULTS_ae0ecd659.md` from `results/full_ae0ecd659_linux/` (job 19300, same node, binary `ae0ecd659`, plus the layered-shell decks d6a/d6b); also pinned.
- **Since WP-260s the decks d6a/d6b run with `-implexClock step`**, so their step times are not comparable with the tables up to `ae0ecd659`. `WP260_D6_CONCRETE` (environment) adds options to their concrete, for example `-nativePlaneStress`; the options in use are in the JSON (`concrete`).

## Measured outcomes after the table (2026-12-11/12)

`RESULTS.md` is the baseline of record and stays as generated. Two of the packages it ranked were later timed before/after with this harness, on the same node and CPU (3 reps, median, `--max-load 10.0`). The measurements, against the table's gate (`p >= 10 %`, `G >= 1.10x`):

| Package | Table (projected) | Measured | Record |
|---|---|---|---|
| `260c2` | pass, `G = 1.16x` on `d1b[L]` | **1.08x** on `d1b[L]`, 1.10x on `d1b[S]` | [#1233](https://github.com/nmorabowen/OpenSees/pull/1233#issuecomment-7612614008) |
| `260f` | unranked; largest shares: 1.58x `d1b[L]`, 2.16x `d1a[L]`, 2.13x `d5[S]` | 8T: **2.66x** `d1b[L]`, 2.28x `d1a[L]`, **1.00x** `d5[S]` | [#1232](https://github.com/nmorabowen/OpenSees/pull/1232#issuecomment-7612613585) |

What this means for reading the table:

- **Projections are estimates, not gains.** `G = 1/(1-p+p/s)` is built from coarse-profiler shares. It over-predicted `260c2`, which would fail the gate at L, and under-predicted `260f` on d1b. Once a package has a measured before/after, quote the measurement.
- **The element count bounds a threading projection.** `d5` has 4 elements, so threading the element loop cannot help, whatever the element-phase share. The projection did not check the count.
- **The coarse profiler is most of d1a's time.** Same build and deck at 1 thread, profiler on vs off: 69.76 s vs 15.41 s (`d1a[L]`), 19.44 s vs 4.00 s (`d1a[S]`), about 78 %. d1a's rows (its shares, its 0.90x at 8 threads) describe a profiled run more than the solver ([#1242](https://github.com/nmorabowen/OpenSees/issues/1242#issuecomment-7612614401)). Only d1a was timed with the profiler off; the other decks' profiler share is not known.

## Re-baseline on `325bac210` (2026-12-18)

`RESULTS_325bac210.md` is the full table again (all 13 deck/size pairs rankable), timed on the same
node with the cheap profiler, so its shares describe the solver. **No eligible package clears the
gate**: the best is `260a` at 1.02x. What is left, by deck:

- **d1a:** 98 % element kernel (SANISAND SAS-ME), already threaded by 260f (6.4x at 8 threads).
  `260h` (analytic return maps) covers 86 % but is unranked until a micro-bench gives it a `G`.
- **`enforceSPs` (`upd_constrained`):** 26–33 % of d1b, 14–22 % of d2, 18–30 % of d3a/d3b. No WP-260
  package targets it; it is the redundant constrained-element update of #1162.
- **d2:** `soe.trisolve` 22 % at [L] (`260g`, unranked).
- **d5:** 98 % `ForceBeamColumn3d`, still one thread (4 elements in chunks of 4; #1356 changes that).
- **d4:** `fastScatter.build` (260f's per-step scatter-map build) is now counted in `soe.addA`
  (5.2 %); before, it read as a 6.9 % unexplained remainder and made the table partial.

Against the #1158 table (both profiled, so the d1a gain is mostly the cheaper profiler, not the
solver): d1a 4.4x at 1 thread and 31–37x at 8; d1b 1.9–2.1x and 4.3–4.5x; d3c 3.4x at 8 threads;
d2/d3a/d3b 0.95–1.00x at 1 thread (a 0–5 % slowdown not yet explained).

## Re-baseline on `ae0ecd659`, with layered shells (WP-260w2, 2026-12-21)

`RESULTS_ae0ecd659.md` from `results/full_ae0ecd659_linux/` (job 19300, same node as the last two
tables): 17 deck/size pairs, all rankable. The binary holds 260a, 260b, 260c2, 260f, 260f2 and 260q.
**No eligible package clears the gate.** Against `RESULTS_325bac210.md` (both coarse-profiled):

| Deck | 1 thread | 8 threads | `upd_constrained` |
|---|---|---|---|
| d1b [L] / [S] | 1.35x / 1.48x | **2.87x / 3.29x** | 26 / 33 % -> under 1 % |
| d3b [L] / [S] | 1.23x / 1.28x | 1.38x / 1.72x | 26 / 30 % -> 5 / 2 % |
| d3a [L] / [S] | 1.18x / 1.23x | 1.25x / 1.45x | 18 / 20 % -> 5 / 2 % |
| d2 [L] / [S] | 1.07x / 1.19x | 1.14x / 1.37x | 14 / 22 % -> 9 / 11 % |
| d1a, d3c | 1.01-1.02x | 1.06-1.13x | small before and after |
| d4, d5 | 0.99-1.00x | 1.00x | none |

The gains are 260q's, and match its own before/after (`Ladruno_files/testbed/perf/wp260q/`).

**Layered shells (d6a, d6b), first measurement.** One wall, two elements:

| | 1 thread [L] | 8 threads [L] | shell element | element commit | factor + solve |
|---|---|---|---|---|---|
| `ASDShellQ4` | 21.7 s | **4.7 s** (4.6x) | 80 % | 7 % | 12 % |
| `ShellNLDKGQ` | 18.3 s | 16.6 s (1.1x) | 77 % | 8 % | 14 % |

- `ShellNLDKGQ` is 18 % faster on one thread and 3.5x slower on eight: it does not opt in to the
  threaded element loops.
- **These decks carry an avoidable cost.** Under `DisplacementControl` the IMPL-EX concrete reads a
  step ratio that changes at every iteration, so a step takes about 7 iterations where 2-3 can do
  (WP-260r, #1413, opt-in). The shares above are for the current default.

**What is left:**

- **Element kernels** dominate everywhere: SANISAND 99 % of d1a, Concrete3D 74 % of d1b [L], shells
  77-80 % of d6 [L], MCFT 98 % of d5. All but `ShellNLDKGQ`, d4 and d5 already thread, so the next
  gains are in the material laws (`260h`; for shells, the scoping note #1412).
- **The explicit wave decks scale poorly:** 1.4-1.7x at 8 threads. Element commit is 20-32 % of
  their 8-thread step and speeds up only 1.2-1.3x, although `LadrunoCPML` commits on threads (the
  shell's commit gains 5.3x). The cause is not known yet. The table does not flag it, because its
  shares are taken at 1 thread.
- **d2 [L]:** `soe.trisolve` 24 % (`260g`, unranked).
