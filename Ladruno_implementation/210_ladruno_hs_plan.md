# WP-210 — `LadrunoHS` / `LadrunoHSSmall`: Unified Hardening Soil & Small-Strain Overlay Material (`-lodeShape mc|mn`)

**Status: IN PROGRESS.** Recorded 2026-10-24 on the owner's decision after the deep-research survey ([[_hardening_soil_survey_2026-10-24]]). Reserves **`ND_TAG_LadrunoHS = 33029`** in `SRC/classTags.h` (single multi-dimensional `NDMaterial` serving `ThreeDimensional`, `PlaneStrain`, `AxiSymmetric`, `PlaneStress`, and `PlateFiber` via `dim_`).

## Why Standalone `LadrunoHS` (Not `ASDPlasticMaterial3D`)

1. `ASDPlasticMaterial3D<EL, YF, PF>` is a single-surface template with one yield function and one scalar `dLambda`. Because Hardening Soil requires coupled shear-cone + failure-truncation + elliptical-cap + Rankine-tension yielding, `ASD_material_definitions.cpp:433-461` had to split `StiffSoil` into two uncoupled materials (`StiffSoilShear` and `StiffSoilCap`).
2. `StiffSoilShear_YF.h` omits the ultimate Mohr–Coulomb truncation surface at $q = q_f$ (allowing $q$ to climb toward $0.99\,q_f/R_f$), and `StiffSoilCap_YF.h` conflates the Lode parameter $\delta = \frac{3+\sin\phi'}{3-\sin\phi'}$ with the cap aspect ratio $\alpha$.
3. `ASDPlasticMaterial3D` is 3D-only (`"ThreeDimensional"`), relies on 12-evaluation finite-difference gradients, and requires the user to hand-supply calibrated $(\alpha, \beta)$ instead of solving for them automatically from $(E_{\text{oed}}^{\text{ref}}, K_0^{\text{nc}})$.
4. Standalone `LadrunoHS` (backed by OpenSees-free `SRC/material/nD/LadrunoHSKernel.h`) couples all 4 yield surfaces, auto-calibrates $(\alpha, \beta)$ at construction, supports both `-lodeShape mc` (Mohr–Coulomb hexagon, Schanz et al. 1999) and `-lodeShape mn` (Panteghini & Lagioia 2014 strictly convex Matsuoka–Nakai) for rigorous lower/upper bounding comparisons, includes Benz's (2007) `HSsmall` 6D strain-history tensor $\mathbf{H}$ behind `-smallStrain $G0_ref $gamma07` (and convenience alias `nDMaterial LadrunoHSSmall`), and serves all dimensional views (`ThreeDimensional`, `PlaneStrain`, `AxiSymmetric`, `PlaneStress`) from a single class.

## Command Syntax

```tcl
nDMaterial LadrunoHS $tag \
    $E50_ref $Eoed_ref $Eur_ref $m \
    $c $phi_deg $psi_deg \
    <-nu $nu_ur>           ;# default 0.20
    <-pref $p_ref>         ;# default 100.0 (in model stress units)
    <-Rf $Rf>              ;# default 0.90
    <-K0nc $K0nc>          ;# default 1 - sin(phi)
    <-sigmat $sigma_t>     ;# default 0.0 (Rankine tension cutoff; alias -sigma_t)
    <-OCR $ocr>            ;# default 1.0
    <-pop $pop>            ;# default 0.0 (pre-overburden pressure)
    <-ocrPath k0nc|radial|auto> ;# default auto (WP-282 G03): k0nc = PLAXIS sigma_p = max(OCR sigma_v, sigma_v + POP)
                           ;#   on the K0nc line with its shear memory; radial = p_p = max(OCR, 1 + POP/sigma_1) p_eq;
                           ;#   auto = at an isotropic -sig0/-sig03 start the pre-WP-282 p_p = max(OCR p_eq, p_eq + POP),
                           ;#   k0nc at the stage 0 -> 1 flip and everywhere else
    <-vertical 2|3>        ;# WP-282: the vertical axis (y / z, as -sig03's s22 / s33). Without it k0nc takes
                           ;#   sigma_v = sigma_1, WRONG when K0 > 1 (sigma_1 is then horizontal: sigma_p too high);
                           ;#   give it for an overconsolidated -sig03 or stage-0 state with K0 > 1 (z: 3D view only)
    <-sig0 $p0 | -sig03 $s11 $s22 $s33> ;# initial stress, compression positive (shears zero)
    <-stage 0|1>           ;# default 1; 0 = elastic gravity stage (updateMaterialStage)
    <-e0 $e0 -emax $emax>  ;# optional void ratio + dilatancy cutoff
    <-smallStrain $G0_ref $gamma_07> ;# activates Benz (2007) HSsmall overlay
    <-lodeShape mc|mn>     ;# default mc (Schanz 1999); mn = Panteghini-Lagioia (2014) convex Matsuoka-Nakai
    <-stiffStress sigma3|p>;# default sigma3 (PLAXIS HS); p = mean-stress (GHS)
    <-alphaCap $alpha -betaCap $beta> ;# optional override of auto-calibrated cap parameters
    <-rho $rho>            ;# default 0.0
    <-implex>              ;# Oliver et al. (2008) IMPL-EX
    <-cornerSens dual|fd>  ;# default dual (WP-285 G15); fd = central difference (pre-WP-285 default)
                           ;#   corner regimes 4/5 (shear+cap, failure+cap): tangent only, stress identical
```

*(Convenience alias `nDMaterial LadrunoHSSmall $tag $E50_ref $Eoed_ref $Eur_ref $m $c $phi_deg $psi_deg $G0_ref $gamma_07 <optional flags...>` dispatches to the same `LadrunoHS` class).*

### Runtime parameters (`parameter` / `setParameter` / `updateMaterialStage`; WP-282 G19)

Every name acts on the Gauss points it reaches (per object), except the stage, which is tag-wide (registry). A refused value prints a warning per Gauss point and keeps the old value; `parameter` + `updateParameter` and plain `setParameter` still return 0 (#1204), OpenSeesPy `updateMaterialStage` raises. A non-finite value is refused for every id. Each point counts its refusals: the response `updateRefusals` reads [count, last refused id] (G06), so a script can check that an update took.

| Name (aliases), id | Changes | Validation | Acts |
|---|---|---|---|
| `updateMaterialStage` (1), `stage` / `materialState` / `firstStage` (13) | stage 0 (elastic gravity) / 1 (HS) | 0 or 1 only (G22). Same stage: a no-op. 1 -> 0 is **refused once the point has committed a stage-1 step** (G19): stage 0 is the gravity law and the next 0 -> 1 would re-initialise p_p, gamma_p and the small-strain history from the current stress. Allowed before any stage-1 commit (the PDMY habit) and after `reset` / `mpm reset`. The mark rides the database wire and an OpenSeesSP partition transfer (a point saved before any stage-1 commit accepts stage 0 after `restore`); a database written before WP-282 restores a stage-1 point as committed | 0 -> 1 initialises p_p, gamma_p, H (OCR/POP, G03); at once at the point reached, lazily at every other point of the tag |
| `E50`/`E50ref` (2), `Eoed`/`Eoedref` (3), `Eur`/`Eurref` (4), `c`/`cohesion` (5), `phi` (6), `psi` (7), `G0`/`G0ref` (8), `gamma07` (9) | the property; the cap is re-calibrated unless `-alphaCap`/`-betaCap`, with an auto K0nc re-resolved by Jaky at the NEW phi (G06) | the parser's `finalize()` (c >= 0); an invalid set is refused; refused during a strength reduction (below) | next step |
| `m` (23), `nu`/`nu_ur`/`nuur` (24), `Rf`/`rf` (25) | the property, cap re-calibrated | `finalize()`: m in [0, 1], nu in (-0.99, 0.499), Rf in (0, 1), Eur >= 1.001 Ei | next step |
| `K0nc`/`k0nc` (26) | K0nc of the cap calibration and of the stage-0 Poisson ratio | a value <= 0 means auto: Jaky at the current phi (the parser refuses <= 0); K0nc >= 1 or a K0nc path at the shear limit (auto cap) refused | next step. A value > 0 stays fixed when phi changes; auto (also the parser default without `-K0nc`) follows every later `phi` update (G06; before, Jaky at the parse phi stayed). Response `K0nc` reads the resolved value |
| `sigmat`/`sigma_t` (27) | tension cutoff p_cut = max(p_min - a, -sigma_t) | sigma_t >= 0 | next step (lowering it inside the old cutoff moves the stress, as lowering c) |
| `pMinRatio` (28) | p_min = max(1e-6, ratio p_ref) | ratio > 0 | next step |
| `OCR` (10), `pop` (11) | initial-state parameters | OCR >= 1, pop >= 0 (G22) | **only** at the next 0 -> 1 flip or the next `reset` / `revertToStart`; the current p_p and gamma_p are not moved (as PLAXIS, where they enter only the K0 procedure) |
| `rho` (12) | mass density | rho >= 0 | next mass assembly |
| `cornerSens`/`exactTangent` (14) | corner-regime tangent, dual (1) / FD (0); default 1 since WP-285 (the parser default; a restored point keeps its stored value) | 0 or 1 | tangent only (WP-274) |
| `K0y`, `K0z`, `initStress11/22/33/12/23/13` (15-22) | per-point initial stress, stage 0 only | see "Runtime initial stress" below (G04) | at once |
| `Msf`/`SRF`/`strengthReductionFactor` (30) | phi-c strength reduction, PLAXIS SumMsf (G06): see "Strength reduction" below | F > 0 finite; refused after a database restore taken during a reduction | next step, also at a zero strain increment |
| `resetSmallStrain` (29) | PLAXIS "Reset small strain": the HSsmall history H = 0, `is_virgin`, gamma_hist_max = 0 (what the 0 -> 1 flip resets); stress, strain, gamma_p, p_p and void ratio kept | 1 = reset now, 0 = no-op, anything else refused; silent no-op on plain HS and at stage 0 | at once, per point |

- Not runtime-settable, by design: `-lodeShape`, `-stiffStress`, `-implex` (formulation switches), `-e0` (initial state only), `-ocrPath`, `-vertical` (parse-time). Not yet (cheap on the same pattern if wanted): `-pref`, `-emax`, `-alphaCap`/`-betaCap`.
- Scope: `setParameter -val 1 -eleRange 1 $n resetSmallStrain $matTag` (the trailing material tag filters mixed meshes; `nu` is also answered by other materials, e.g. ElasticIsotropic, so give `-ele` lists or the tag). OpenSeesPy needs an element selector and the Gauss-point index as a string (quirk `WP-282-openseespy-setparameter-gauss-point-index-is-a-string`). On a vanilla `quad` / `stdBrick` aim `stage`, not `materialState`, at an element: names containing "material" go to the Gauss-point selector (quirk `WP-282-element-setparameter-material-substring`).
- A property update leaves the last step's tangent, the IMPL-EX correction and the elements' tangent caches until the next step (as for E50, phi ...); elements without `setParameter` forwarding ignore all names until WP-281 (G01).
- Residual edge of the stage rule: an element added after the stage-1 commits with a LOWER tag than the others answers `updateMaterialStage` first (ascending element tag), accepts 1 -> 0 and the tag follows (quirk `WP-282-hs-stage-one-to-zero-wipes-the-hardening`).
- After `resetSmallStrain`, as after the 0 -> 1 flip, the Masing rejoin still measures the total deviatoric strain from the strain origin (Known Differences, "Masing rejoin").

### Strength reduction (`Msf`, phi-c reduction; WP-282 G06)

`Msf` (aliases `SRF`, `strengthReductionFactor`; id 30) is PLAXIS's SumMsf applied to each Gauss point it reaches. At the first accepted `Msf` the point stores phi, c, psi and sigma_t as references; every `Msf F` then sets

$\tan\varphi = \tan\varphi_{ref}/F$, $c = c_{ref}/F$, $\sigma_t = \sigma_{t,ref}/F$, $\psi = \min(\psi_{ref}, \varphi)$,

and `Msf 1` gives the references back exactly. The cap ($\alpha$, $\beta$) and K0nc are frozen at their values when the reduction starts (no recalibration, so no fail-closed at low phi), and the nil-step shortcut is off at that point: the next `analyze` returns a committed stress the reduction made inadmissible even with a zero strain increment (quirk `WP-282-zero-increment-step-keeps-an-inadmissible-initial-stress`, follow-up).

```tcl
# load held, F raised step by step: one update for every HS element, then one step
for {set i 1} {$i <= $nInc} {incr i} {
    set F [expr {1.0 + $i*$dF}]
    setParameter -val $F -eleRange 1 $nEle Msf      ;# add the HS tag to filter a mixed mesh
    if {[analyze 1] != 0} { puts "no equilibrium at Msf = $F"; break }
}
```

- While a reduction is on, `c`, `phi`, `psi`, `sigmat` (reduced through `Msf` only) and `Eoed`, `K0nc` (they only calibrate the frozen cap) are refused and counted in `updateRefusals`; stiffness (`E50`, `Eur`, `G0`, `gamma07`, `m`, `nu`, `Rf`, `pMinRatio`), the stage, OCR / pop / rho, `cornerSens`, the initial-stress writes and `resetSmallStrain` stay allowed and re-finalize with the cap kept. A plain `phi` / `c` update outside the mode is a material redefinition (Jaky K0nc, cap recalibrated, nil-step shortcut kept), not a strength reduction.
- Response `strengthReduction` (alias `srf`): [state (0 off, 1 on, -1 restored mid-reduction), F (1 unless on), phi, c, psi, sigma_t, K0nc].
- A database restore keeps the reduced strengths, the frozen cap and the zero-step return but not F and the references (77-double wire; slot 30 bit 3 only flags the mode): state -1, and `Msf` is refused. Restart the reduction from the unreduced material. The refusal counters are not on the wire either.
- Differences from PLAXIS Safety: the HS shear and cap hardening and the stress-dependent stiffness stay on (PLAXIS runs advanced models as Mohr-Coulomb in a Safety phase), so the collapse path, and with non-associated flow the F at which it is reached, can differ; there is no automatic F control (the loop above is the user's). Only elements that forward `setParameter` are reduced (not bbarQuad, 20NodeBrick, NineNodeMixedQuad or LadrunoSolidShell until WP-281 / G01); check `strengthReduction` on a few elements. IMPL-EX sees the new strength one step late. Quirk `WP-282-hs-strength-reduction-msf`.

### Runtime initial stress, per Gauss point (WP-282 G04)

`setParameter` / `parameter` names (ids 15-22), **stage 0 only**, in the `ThreeDimensional`, `PlaneStrain` and `AxiSymmetric` views (`PlaneStress` / `PlateFiber` refuse them):

| Token | Effect at each Gauss point it reaches |
|---|---|
| `K0y $K0`, `K0z $K0` | the horizontal normal stresses become K0 times the point's own committed vertical stress (y; z in 3D only), the shears are zeroed. `K0 = 0` asks for the PLAXIS overconsolidated K0 (MMM 2015 §2.9): $\sigma_h = K_0^{nc}\sigma_p - \frac{\nu_{ur}}{1-\nu_{ur}}(\sigma_p - \sigma_v)$, $\sigma_p = \max(\text{OCR}\,\sigma_v, \sigma_v + \text{POP})$ from the tag's `-OCR`, `-pop`, `-K0nc`, `-nu`; a negative result is refused |
| `initStress11/22/33/12/23/13 $s` (`initStress31` = `initStress13`) | one component, in the OpenSees sign convention (tension positive, as the `stress` response); a tensile normal component is refused, as for `-sig03`; `23` / `13` need 3D |

- A write sets the committed and trial stress (an uncommitted trial is discarded) and becomes the point's start state: `reset` / `revertToStart` returns to it.
- At `updateMaterialStage 1` a written point is projected onto the admissible set (failure surface $\Theta q \le M_c(p + a)$, tension cutoff $p \ge p_{cut}$), radially in the deviatoric plane at constant Lode angle and constant $p$, before $p_p$ and $\gamma^p$ are seeded; `regime` then reads 2 (failure) or 6 (tension), like a PLAXIS failure point. A `K0y` / `K0z` write hands its vertical axis to the OCR/POP construction (G03), because $\sigma_1$ is horizontal when K0 > 1; component writes (`initStressIJ`) carry no axis, so give the material `-vertical 2|3` for them (a `K0y` / `K0z` write that names another axis than `-vertical` is refused). A stage-1 `revertToStart` projects the same way. `-sig0`/`-sig03` and plain stage-0 gravity are NOT projected (bit-identical to before G04).
- `K0y` / `K0z` read the vertical stress at the time of the write: write $\sigma_v$ first. Both horizontal axes get the same K0; distinct values need component writes. In `PlaneStrain`, `K0y` sets $\sigma_{zz}$ too.
- Give an element selector: in the DL engines `setParameter -val v K0y` without `-ele` / `-eleRange` drops the token silently (quirk `WP-274-setparameter-discarded-refusals`). In OpenSeesPy the Gauss-point index of `material <k>` is a string: `ops.setParameter('-val', -100.0, '-ele', 7, 'material', '1', 'initStress22')` (quirk `WP-282-openseespy-setparameter-gauss-point-index-is-a-string`).
- A refusal prints a warning, once per Gauss point, but plain `setParameter` still returns 0 (#1204).
- Elements that do not forward `setParameter` to their Gauss points ignore the writes silently until WP-281 (G01): `bbarQuad`, `20NodeBrick`, `LadrunoSolidShell`, `NineNodeMixedQuad`.
- After the flip run one nil-load `analyze` step: a projected point changes the internal force, and the next solve re-equilibrates (a nil step itself keeps the projected stress). An element that cached its initial tangent before the writes keeps it (G07).
- Refused at MPM particles (WP-232k D6), by the host and by the mode-A particle element.

```tcl
nDMaterial LadrunoHS 1 35000 35000 105000 0.5 0 35 5 -OCR 2 -stage 0
# ... gravity in stage 0 (analyze), or direct writes: setParameter -val -100 -ele 7 material 1 initStress22
setParameter -val 0 -eleRange 1 $nEle K0y      ;# 0 = the PLAXIS OC K0 from -OCR / -pop; or e.g. -val 0.5
updateMaterialStage -material 1 -stage 1       ;# written points outside the failure surface are projected
analyze 1                                      ;# nil-load step: re-equilibrate
```

## Phased Implementation Plan

| Phase | Content | Gate |
|---|---|---|
| **P0** | Python reference oracle & $(\alpha, \beta)$ calibrator (`tests/ladruno_hs_reference.py` + `tests/test_ladruno_hs_oracle.py`) covering Tier 1 (T1-A..T1-E, exact `TXC` & `TXE` Lode invariants $\hat{\sigma}_3 = \hat{p} - k_3(x)q$ and $q_\sigma = \Theta_\sigma(x)q$, non-auxetic constant-$\nu_{ur}$ `HSsmall`, extended Masing Rule 2 step-splitting) and Tier 2 (T2-A $\pi$-plane bounding `mc` vs. `mn`, T2-B `PlaneStrain` compression, T2-D cap associated normality) | All 18 Tier 1 & Tier 2 oracle gates green in pytest |
| **P1** | OpenSees-free C++17 header-only `SRC/material/nD/LadrunoHSKernel.h` (4-surface return map, auto-calibrated $(\alpha, \beta)$, dual `-lodeShape mc\|mn`, exact $k_3(x)$ and $\Theta_\sigma(x)$ Lode invariants, Benz 2007 `HSsmall` 6D strain-history tensor $\mathbf{H}$ with constant-$\nu_{ur}$ bulk modulus $K_e = K_{ur}^{\text{ref}}(G_e / G_{ur}^{\text{ref}})$, consistent algorithmic tangent $\mathbb{C}^{\text{alg}}$) + standalone C++ check `tests/ladruno_hs_kernel_check.cpp` | Kernel parity vs. Python oracle $\le 10^{-12}$; central FD tangent Gate T2-C across all 7 active-set regimes in both `TXC` and `TXE` $\le 10^{-7}$ (22/22 C++ checks) |
| **P2** | OpenSees wrapper `SRC/material/nD/LadrunoHS.{h,cpp}`, `DimMode` (`3D`, `PlaneStrain`, `AxiSymmetric`, `PlaneStress`, `PlateFiber`), `OPS_LadrunoHS` / `OPS_LadrunoHSSmall`, `sendSelf`/`recvSelf`, WP-99 refusal latch, `-implex`, `updateParameter` (`stage`/`firstStage`/`updateMaterialStage`) | Build all 5 targets via `Ladruno_scripts\build.bat`; material checklist & quirk pattern gates green (12/12 material tests) |
| **P2b** (2026-11-06, round 3) | Independent review fixes: (1) isotropic cap tangent at $q_{tr}=0$ kept its deviatoric block $\partial q/\partial q_{tr}\,\mathbb{I}_{dev}$ (was rank-1, zero shear stiffness); (2) apex tension cutoff returns exactly to $p_{cut}\mathbf{1}$ with $\Delta\gamma^p = 2q_{tr}/(3G_e)$ (was a step-size-dependent $10^{-3}$ deviator leak), residual $10^{-3}\mathbb{C}_e$ kept in the tangent only; (3) PLAXIS mobilised dilatancy ($\psi_m=0$ for $\sin\varphi_m<\tfrac34\sin\varphi$, never contractant), which removes the regime-4 `max(0.05, …)` flow clamp; (4) cap auto-calibration reports every guard it hits (`calib_flags`, parser warning) and fails closed when the $K_0^{nc}$ path is at the shear asymptote; (5) zero-stress stiffness follows the $p_{min}$ floor (was $s=1$); (6) stress-free start without `-sig0` puts the cap at $\sigma_1=\text{POP}$ (was a hidden $\sigma_1=p_{ref}$ preconsolidation); (7) `updateParameter` refuses an invalid set | Oracle 18/18, C++ kernel check incl. new `cap_isotropic` FD gate, material tests on the rebuilt binary |
| **P2c** (2026-11-09, round 4) | Plastic shear strain measure follows PLAXIS (Schanz, Vermeer & Bonnier 1999, Eq. 12): $\gamma^p = \varepsilon_1^p - \varepsilon_2^p - \varepsilon_3^p = 2\varepsilon_1^p - \varepsilon_v^p$. With the radial deviatoric flow, $\Delta\gamma^p = c_\gamma\,\Delta\varepsilon_q^p$, $c_\gamma = 3k_1(x)/(1 - \sin\psi_m/3)$, $k_1 = s_1/q$ (`gamma_factor`, `k1_and_deriv`). The kernel used $\Delta\gamma^p = 2\Delta\varepsilon_q^p$ everywhere: identical in TXC with $\psi_m = 0$, but it hardened the cone twice as fast in TXE (drained TXE $E_{50}$ ~ +20 % vs the numgeo HS-MN oracle with the cap inactive) and dropped the $-\varepsilon_v^p/3$ term when dilating. Applied in regimes 1, 2, 4, the apex return and the K0nc cap calibration; Jacobians and sensitivities carry $\partial c_\gamma/\partial x$ and $\partial c_\gamma/\partial\sin\psi_m$. The PLAXIS $\psi_m$ threshold is ramped (C0, `kPsiRampFrac` = 0.05) because its jump leaves the coupled shear return without a root. Found by the independent validation in `hardening-soil-validation` (numgeo driver TXE, NC and OCR = 3). | Oracle 18/18 + C++ kernel check (FD tangents, parity <= 1e-12) on the new measure; material tests on the rebuilt binary |
| **P2c** (cont., round 4) | Tension cutoff above the apex: with the default $\sigma_t=0$ and $c>0$, $p_{cut}=0$ lies above the cone apex $-c\cot\varphi$, and collapsing to $p_{cut}\mathbf 1$ jumped $q$ from $\approx M_c a$ to 0 at $p_{tr}=p_{cut}$, stalling footing BVPs. `solve_tension_corner` holds $p=p_{cut}$ with $q$ continuous (trial, shear root, failure line or non-hardening cap; shear hardening with the $c_\gamma$ measure above); apex collapse kept only for $\sigma_t\ge c\cot\varphi$. The reported "shear+cap refusals" were the $\lvert\Delta\varepsilon\rvert>5$ guard on already-diverged Newton iterates; the regime-4 tangent is consistent (FD error $\propto h^2$) | Kernel check `tension_corner` (rc 18) + `tension_continuity` (rc 19); oracle T2-C tension row + continuity scan |
| **WP-285 G15** (2026-12-10, issue 1201) | Isotropic cap tangent at a $\gamma^p$-virgin state (committed $\gamma^p \le 10^{-12}$; an exactly isotropic step from an isotropic `-sig0` start, $q_{tr}=0$): any $q>0$ activates shear there, so the one-sided limit is the shear+cap return, not the cap-only $\partial q/\partial q_{tr}$ of P2b. Tangent only (stress, history, regime bit-identical): $1/r_{sc} = 1/r_{cap} + 3G_e c_{hyp,0}\Theta_\sigma/(s\,c_\gamma)$, $c_{hyp,0} = 2/E_i - 2/E_{ur}$, $c_\gamma = 3k_1$, at the kernel's $q=0$ Lode convention $x=+1$ (TXC). The point is not differentiable: the limit depends on the Lode angle of the perturbation, so TXC is exact and every other direction is closer than before but not exact (error along the direction: TXE 39 → 16 %, shear 12 26 → 5.4 % MC, 20 → 0.9 % MN); pure shear cannot be matched by any isotropic tangent (quirk `WP-285-hs-isotropic-tangent-is-a-directional-limit`). HSsmall keeps a separate O(1) kink there ($\partial G_e/\partial\varepsilon$ at $\gamma=0$) | Dual oracle `QTR0VT` (TXC vs dual $\le 10^{-6}$, measured $1.4\times10^{-7}$, was $9.6\times10^{-2}$; one-sided FD2 $4.4\times10^{-10}$) and `QTR0VD` (no direction worse); kernel/oracle parity `QTR0V`; binary twin `test_virgin_isotropic_cap_tangent_is_the_shear_limit` |
| **WP-285 G15 (B)** (2026-12-10) | `-cornerSens` default flipped fd → dual in the PARSER (`HSParams` struct, wire, broker and C++ harnesses stay fd; quirk `WP-285-hs-default-corner-sens-is-dual`). Criterion fixed before the runs, on T5 B and C: no dual stop where fd completes, iterations and cut-backs ≤ 1.05 × fd, loads within 0.5 %. Measured on 85479c9fa: B (f4-assoc-cap-h16) same stop s/B 0.0008625, ratios 1.000 / 1.000, loads 5.8e-10; C (384-el ψ = 0 footing) both complete, 1.000 / 1.000, 3.0e-14. No gain measured; one declared regression of the default on the condensed PlateFiber implicit leg at amplitude 4e-3 (refuses at step 13, the fd pin at 18; quirk `WP-268-hs-corner-fd-sens-straddles-cap-kink`) | `test_default_corner_sens_is_dual`; tangent-gate leg `hs_corner_default` (4.449e-9 → 9.469e-11, tol 1e-9) |
| **P3** | Tier 3 laboratory element & blind external suite (Hostun sand `TXC`/`TXE`, Brinkgreve RD sweep, Karlsruhe fine sand vs. `LadrunoSANISAND`, Bangkok clay `CIUC`, OPTUM G2 `HMC` Erksak & Lund Sand + Example 32, OpenSees `ASDPlasticMaterial3D` `StiffSoilShear` `TXC`/`TXE`) & Tier 4 BVP benchmarks (Strip/Square footing `mc` vs. `mn` bounding, Berlin Sand excavation) | Warrant package + user guide + `banner_features.txt` + Zone-A green (31/31 pytest gates) |

## Known Differences from PLAXIS HS / HSsmall (read before comparing results)

| Item | LadrunoHS | PLAXIS | Effect |
|---|---|---|---|
| Shear plastic potential | radial in $q$ at the trial Lode angle (the hardening measure $\gamma^p$ itself is PLAXIS's since P2c) | Mohr–Coulomb potential with $\psi_m$ | plane-strain dilatancy per unit $\gamma^p$ differs (order 10–15 %) in dilatant sand |
| Cap | circular in the $\pi$-plane ($q$) | uses $\tilde q$ (Lode-dependent) | cap differs away from TXC |
| Mobilised dilatancy threshold | PLAXIS rule, but C0: Rowe is ramped in linearly over $\sin\varphi_m \in [\tfrac34\sin\varphi,\ \tfrac34\sin\varphi + 0.05\sin\varphi]$ (`kPsiRampFrac`, round 4) | jumps from $\psi_m = 0$ to Rowe at $\tfrac34\sin\varphi$ when $\sin\varphi_{cv} < \tfrac34\sin\varphi$ | identical outside the band; inside it LadrunoHS dilates less. The jump left the shear return without a root once $\gamma^p$ depends on $\psi_m$ (dense sand TXC refused at $\varepsilon_a$ = 0.4 %) and stalls Newton for $\psi = \varphi$ |
| Tension cutoff | on MEAN stress ($p\ge-\sigma_t$, $q$ kept on the cone), not principal stresses | Rankine on principal stresses | cutoff fires later; no principal-stress tension cracking |
| HSsmall strain measure | $\gamma = \sqrt{2\,\mathbf e:\mathbf e}$ | $\gamma_s = \tfrac32\varepsilon_q$ | $\gamma = (2/\sqrt3)\gamma_s$: PLAXIS $\gamma_{0.7}$ degrades ~13 % early unless scaled by $2/\sqrt3$ |
| Masing rejoin | total deviatoric-strain norm from the strain origin | Benz (2007) history tensor | offset cyclic loops rejoin the backbone at a different point; after `resetSmallStrain` (WP-282 G19) or the 0 → 1 flip, a reversal and reloading past the post-reset maximum can bring pre-reset strain back into H |
| IMPL-EX | previous-step correction, no $\Delta t$ ratio | n/a | use only with constant step size |
| Safety (phi-c reduction) | `Msf` (WP-282 G06): SumMsf on tan(phi), c, sigma_t, psi = min(psi, phi); HS hardening and stiffness stay on, cap and K0nc frozen; F stepped by the user | Safety phase runs the model as Mohr-Coulomb, F controlled automatically | same reduced failure surface; the path to collapse, and with non-associated flow the F reached, can differ |
| Initial state | `-sig0`/`-sig03`, or stage 0 → 1 (OCR/POP applied at the transition); stress-free start is NC with cap at POP. OCR/POP: one construction for every route (WP-282 G03), PLAXIS's K0nc line by default; `-ocrPath radial` scales p_eq of the given stress instead (FLAC3D-like, no shear memory), and the default at an isotropic `-sig0`/`-sig03` start keeps the pre-WP-282 $p_p = \max(	ext{OCR}\,p_{eq},\ p_{eq} + 	ext{POP})$ bit for bit. `InitialStateAnalysis on/off` supported with `InitialStateAnalysisWrapper` (WP-282); bare: state kept, displacements re-settle. Per-Gauss-point K0 procedure and stress writes in stage 0 (`K0y`/`K0z`/`initStressIJ`, WP-282 G04, above), projected onto the failure surface at the flip. Runtime `OCR` / `pop` updates act at the next 0 → 1 flip or `reset` / `revertToStart`, never on the current p_p (WP-282 G19). Stage 1 → 0 after stage-1 steps is refused (G19) | K0 procedure / gravity loading | without `-sig0`, OCR is ignored until the stage 0 → 1 transition; a `-sig0`/`-sig03` or stage-0 gravity stress outside the failure surface is NOT projected at the flip (only written points are; PLAXIS returns every K0-procedure point) |
| OC vertical stress (K0 > 1) | the K0nc line takes $\sigma_v$ from the axis named by `-vertical 2\|3` or by a `K0y` / `K0z` write; with no axis named it takes $\sigma_v = \sigma_1$ (WP-282). A `-sig03` with the two largest components equal and OCR/POP warns at parse time | $\sigma'_{yy,0}$, the vertical stress of the K0 procedure | with K0 > 1 and no axis named, $\sigma_1$ is horizontal: $\sigma_p = 	ext{OCR}\,\sigma_h$ and $p_p$ too high (+67 % at K0 = 1.67, OCR 4; `-sig03` and stage-0 component writes). `-vertical 3` needs the ThreeDimensional view (a 2D copy is refused) |
