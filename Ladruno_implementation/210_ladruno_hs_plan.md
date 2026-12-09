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
    <-ocrPath k0nc|radial|auto> ;# default auto (WP-282 G03): k0nc = PLAXIS sigma_p = max(OCR sigma_1, sigma_1 + POP)
                           ;#   on the K0nc line with its shear memory; radial = p_p = max(OCR, 1 + POP/sigma_1) p_eq;
                           ;#   auto = radial at an isotropic -sig0/-sig03 start, k0nc everywhere else
    <-e0 $e0 -emax $emax>  ;# optional void ratio + dilatancy cutoff
    <-smallStrain $G0_ref $gamma_07> ;# activates Benz (2007) HSsmall overlay
    <-lodeShape mc|mn>     ;# default mc (Schanz 1999); mn = Panteghini-Lagioia (2014) convex Matsuoka-Nakai
    <-stiffStress sigma3|p>;# default sigma3 (PLAXIS HS); p = mean-stress (GHS)
    <-alphaCap $alpha -betaCap $beta> ;# optional override of auto-calibrated cap parameters
    <-rho $rho>            ;# default 0.0
    <-implex>              ;# Oliver et al. (2008) IMPL-EX
```

*(Convenience alias `nDMaterial LadrunoHSSmall $tag $E50_ref $Eoed_ref $Eur_ref $m $c $phi_deg $psi_deg $G0_ref $gamma_07 <optional flags...>` dispatches to the same `LadrunoHS` class).*

## Phased Implementation Plan

| Phase | Content | Gate |
|---|---|---|
| **P0** | Python reference oracle & $(\alpha, \beta)$ calibrator (`tests/ladruno_hs_reference.py` + `tests/test_ladruno_hs_oracle.py`) covering Tier 1 (T1-A..T1-E, exact `TXC` & `TXE` Lode invariants $\hat{\sigma}_3 = \hat{p} - k_3(x)q$ and $q_\sigma = \Theta_\sigma(x)q$, non-auxetic constant-$\nu_{ur}$ `HSsmall`, extended Masing Rule 2 step-splitting) and Tier 2 (T2-A $\pi$-plane bounding `mc` vs. `mn`, T2-B `PlaneStrain` compression, T2-D cap associated normality) | All 18 Tier 1 & Tier 2 oracle gates green in pytest |
| **P1** | OpenSees-free C++17 header-only `SRC/material/nD/LadrunoHSKernel.h` (4-surface return map, auto-calibrated $(\alpha, \beta)$, dual `-lodeShape mc\|mn`, exact $k_3(x)$ and $\Theta_\sigma(x)$ Lode invariants, Benz 2007 `HSsmall` 6D strain-history tensor $\mathbf{H}$ with constant-$\nu_{ur}$ bulk modulus $K_e = K_{ur}^{\text{ref}}(G_e / G_{ur}^{\text{ref}})$, consistent algorithmic tangent $\mathbb{C}^{\text{alg}}$) + standalone C++ check `tests/ladruno_hs_kernel_check.cpp` | Kernel parity vs. Python oracle $\le 10^{-12}$; central FD tangent Gate T2-C across all 7 active-set regimes in both `TXC` and `TXE` $\le 10^{-7}$ (22/22 C++ checks) |
| **P2** | OpenSees wrapper `SRC/material/nD/LadrunoHS.{h,cpp}`, `DimMode` (`3D`, `PlaneStrain`, `AxiSymmetric`, `PlaneStress`, `PlateFiber`), `OPS_LadrunoHS` / `OPS_LadrunoHSSmall`, `sendSelf`/`recvSelf`, WP-99 refusal latch, `-implex`, `updateParameter` (`stage`/`firstStage`/`updateMaterialStage`) | Build all 5 targets via `Ladruno_scripts\build.bat`; material checklist & quirk pattern gates green (12/12 material tests) |
| **P2b** (2026-11-06, round 3) | Independent review fixes: (1) isotropic cap tangent at $q_{tr}=0$ kept its deviatoric block $\partial q/\partial q_{tr}\,\mathbb{I}_{dev}$ (was rank-1, zero shear stiffness); (2) apex tension cutoff returns exactly to $p_{cut}\mathbf{1}$ with $\Delta\gamma^p = 2q_{tr}/(3G_e)$ (was a step-size-dependent $10^{-3}$ deviator leak), residual $10^{-3}\mathbb{C}_e$ kept in the tangent only; (3) PLAXIS mobilised dilatancy ($\psi_m=0$ for $\sin\varphi_m<\tfrac34\sin\varphi$, never contractant), which removes the regime-4 `max(0.05, …)` flow clamp; (4) cap auto-calibration reports every guard it hits (`calib_flags`, parser warning) and fails closed when the $K_0^{nc}$ path is at the shear asymptote; (5) zero-stress stiffness follows the $p_{min}$ floor (was $s=1$); (6) stress-free start without `-sig0` puts the cap at $\sigma_1=\text{POP}$ (was a hidden $\sigma_1=p_{ref}$ preconsolidation); (7) `updateParameter` refuses an invalid set | Oracle 18/18, C++ kernel check incl. new `cap_isotropic` FD gate, material tests on the rebuilt binary |
| **P2c** (2026-11-09, round 4) | Plastic shear strain measure follows PLAXIS (Schanz, Vermeer & Bonnier 1999, Eq. 12): $\gamma^p = \varepsilon_1^p - \varepsilon_2^p - \varepsilon_3^p = 2\varepsilon_1^p - \varepsilon_v^p$. With the radial deviatoric flow, $\Delta\gamma^p = c_\gamma\,\Delta\varepsilon_q^p$, $c_\gamma = 3k_1(x)/(1 - \sin\psi_m/3)$, $k_1 = s_1/q$ (`gamma_factor`, `k1_and_deriv`). The kernel used $\Delta\gamma^p = 2\Delta\varepsilon_q^p$ everywhere: identical in TXC with $\psi_m = 0$, but it hardened the cone twice as fast in TXE (drained TXE $E_{50}$ ~ +20 % vs the numgeo HS-MN oracle with the cap inactive) and dropped the $-\varepsilon_v^p/3$ term when dilating. Applied in regimes 1, 2, 4, the apex return and the K0nc cap calibration; Jacobians and sensitivities carry $\partial c_\gamma/\partial x$ and $\partial c_\gamma/\partial\sin\psi_m$. The PLAXIS $\psi_m$ threshold is ramped (C0, `kPsiRampFrac` = 0.05) because its jump leaves the coupled shear return without a root. Found by the independent validation in `hardening-soil-validation` (numgeo driver TXE, NC and OCR = 3). | Oracle 18/18 + C++ kernel check (FD tangents, parity <= 1e-12) on the new measure; material tests on the rebuilt binary |
| **P2c** (cont., round 4) | Tension cutoff above the apex: with the default $\sigma_t=0$ and $c>0$, $p_{cut}=0$ lies above the cone apex $-c\cot\varphi$, and collapsing to $p_{cut}\mathbf 1$ jumped $q$ from $\approx M_c a$ to 0 at $p_{tr}=p_{cut}$, stalling footing BVPs. `solve_tension_corner` holds $p=p_{cut}$ with $q$ continuous (trial, shear root, failure line or non-hardening cap; shear hardening with the $c_\gamma$ measure above); apex collapse kept only for $\sigma_t\ge c\cot\varphi$. The reported "shear+cap refusals" were the $\lvert\Delta\varepsilon\rvert>5$ guard on already-diverged Newton iterates; the regime-4 tangent is consistent (FD error $\propto h^2$) | Kernel check `tension_corner` (rc 18) + `tension_continuity` (rc 19); oracle T2-C tension row + continuity scan |
| **P3** | Tier 3 laboratory element & blind external suite (Hostun sand `TXC`/`TXE`, Brinkgreve RD sweep, Karlsruhe fine sand vs. `LadrunoSANISAND`, Bangkok clay `CIUC`, OPTUM G2 `HMC` Erksak & Lund Sand + Example 32, OpenSees `ASDPlasticMaterial3D` `StiffSoilShear` `TXC`/`TXE`) & Tier 4 BVP benchmarks (Strip/Square footing `mc` vs. `mn` bounding, Berlin Sand excavation) | Warrant package + user guide + `banner_features.txt` + Zone-A green (31/31 pytest gates) |

## Known Differences from PLAXIS HS / HSsmall (read before comparing results)

| Item | LadrunoHS | PLAXIS | Effect |
|---|---|---|---|
| Shear plastic potential | radial in $q$ at the trial Lode angle (the hardening measure $\gamma^p$ itself is PLAXIS's since P2c) | Mohr–Coulomb potential with $\psi_m$ | plane-strain dilatancy per unit $\gamma^p$ differs (order 10–15 %) in dilatant sand |
| Cap | circular in the $\pi$-plane ($q$) | uses $\tilde q$ (Lode-dependent) | cap differs away from TXC |
| Mobilised dilatancy threshold | PLAXIS rule, but C0: Rowe is ramped in linearly over $\sin\varphi_m \in [\tfrac34\sin\varphi,\ \tfrac34\sin\varphi + 0.05\sin\varphi]$ (`kPsiRampFrac`, round 4) | jumps from $\psi_m = 0$ to Rowe at $\tfrac34\sin\varphi$ when $\sin\varphi_{cv} < \tfrac34\sin\varphi$ | identical outside the band; inside it LadrunoHS dilates less. The jump left the shear return without a root once $\gamma^p$ depends on $\psi_m$ (dense sand TXC refused at $\varepsilon_a$ = 0.4 %) and stalls Newton for $\psi = \varphi$ |
| Tension cutoff | on MEAN stress ($p\ge-\sigma_t$, $q$ kept on the cone), not principal stresses | Rankine on principal stresses | cutoff fires later; no principal-stress tension cracking |
| HSsmall strain measure | $\gamma = \sqrt{2\,\mathbf e:\mathbf e}$ | $\gamma_s = \tfrac32\varepsilon_q$ | $\gamma = (2/\sqrt3)\gamma_s$: PLAXIS $\gamma_{0.7}$ degrades ~13 % early unless scaled by $2/\sqrt3$ |
| Masing rejoin | total deviatoric-strain norm from the strain origin | Benz (2007) history tensor | offset cyclic loops rejoin the backbone at a different point |
| IMPL-EX | previous-step correction, no $\Delta t$ ratio | n/a | use only with constant step size |
| Initial state | `-sig0`/`-sig03`, or stage 0 → 1 (OCR/POP applied at the transition); stress-free start is NC with cap at POP. OCR/POP: one construction for every route (WP-282 G03), PLAXIS's K0nc line by default; `-ocrPath radial`, and the default at an isotropic `-sig0`/`-sig03` start, scale p_eq of the given stress instead (FLAC3D-like, no shear memory). `InitialStateAnalysis on/off` supported with `InitialStateAnalysisWrapper` (WP-282); bare: state kept, displacements re-settle | K0 procedure / gravity loading | without `-sig0`, OCR is ignored until the stage 0 → 1 transition |
