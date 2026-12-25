"""gen_concrete3d_fixture.py — dump the numpy oracle's return-map + consistent-tangent
reference numbers to a plain-text fixture the standalone g++ kernel self-check
(concrete3d_kernel_check.cpp) reads and diffs. This is the "oracle-numeric-dump diff"
deliverable (ADR §5): it pins the C++ LadrunoConcrete3DKernel return map + analytic
tangent to the verified numpy oracle at the cross-platform tolerance floors
(stress 1e-7, kappa_p 1e-8, tangent 1e-6).

Run:  python tests/_testbed/gen_concrete3d_fixture.py [output_path]
Writes: tests/_testbed/concrete3d_oracle_fixture.txt   (committed; default), OR the path given as
        argv[1] (the pytest regenerates to a tmp dir so it never overwrites/validates-against-itself
        the committed artifact — PR #249 review).

Param block order (12 numbers): E nu fc ft e Df qh0 Hp Ah Bh Ch Dh
  (the C++ side sets m0 = m0Of(fc,ft,e); both sides derive K,G from E,nu identically.)

Dead-point state (WP concrete3d-hang-diagnosis #877 follow-up): every DMG / ETA / DMGC / DMGT record's history line
ends with three extra numbers `wt wc omega_dead` -- the COMMITTED omega_t / omega_c of the state and the dead-point
threshold in force (2.0 = the treatment disabled, used to keep the legacy-path probes) -- because the kernel decides
the dead-point branches on the committed damage, which the histories alone do not carry.

Deterministic (no Date/random) — regenerates byte-identically, so CI can assert the committed
fixture is up to date via a fresh regen + diff.
"""
import os
import sys
import numpy as np
import concrete3d_ref as ref

DEFAULT_OUT = os.path.join(os.path.dirname(__file__), "concrete3d_oracle_fixture.txt")


def _mp(E, nu, fc, ft, e, Df, qh0=0.3, Hp=0.5, Ah=0.08, Bh=0.003, Ch=2.0, Dh=1.0e-6):
    return ref.make_material(E, nu, fc, ft, Df=Df, e=e, qh0=qh0, Hp=Hp,
                             Ah=Ah, Bh=Bh, Ch=Ch, Dh=Dh)


def _pblock(mp):
    return [mp["E"], mp["nu"], mp["fc"], mp["ft"], mp["e"], mp["Df"],
            mp["qh0"], mp["Hp"], mp["Ah"], mp["Bh"], mp["Ch"], mp["Dh"]]


def _fmt(xs):
    return " ".join(repr(float(x)) for x in xs)


def run_path(mp, deps_list, hardening):
    """Replay a sequence of strain increments through the oracle's atomic tensor map,
    committing each step (sig_n, kp_n). Returns per-step (sig[6], kp)."""
    sig = np.zeros(6)
    kp = 0.0
    rows = []
    for deps in deps_list:
        sig, kp, _, _ = ref.return_map_tensor(sig, np.asarray(deps, float), mp, kp, hardening)
        rows.append((sig.copy(), kp))
    return rows


def driven_strain_path(mp, eps11_path, hardening, confine="free", sigma3=0.0):
    """Physical uniaxial-STRESS (or active-confined) driver: at each axial strain,
    Newton-solve the lateral strain el so the lateral stress residual vanishes, then
    record the REALIZED full total-strain increment deps[6] and the (sig, kp) the
    atomic tensor map returns. This keeps the path on the well-posed (compressive
    meridian, normal-return) regime — the pure-strain-control path drives into the
    low-kappa_p tiny-surface APEX regime, a documented known gap (handoff §6). Both
    the oracle and the C++ kernel must agree HERE; the apex regime is inherited, not
    gated.  Returns (deps_list, rows[(sig,kp)])."""
    eps = np.zeros(6)
    sig = np.zeros(6)
    kp = 0.0
    el = 0.0
    deps_list, rows = [], []
    for e11 in eps11_path:
        for _ in range(80):                      # inner lateral Newton (FD jacobian)
            deps = np.array([e11 - eps[0], el - eps[1], el - eps[2], 0, 0, 0])
            sn, _, _, _ = ref.return_map_tensor(sig, deps, mp, kp, hardening)
            res = ref.lateral_residual(0.5 * (sn[1] + sn[2]), el, confine, p=sigma3)
            if abs(res) < 1.0e-11 * (mp["fc"] + 1.0):
                break
            d = 1.0e-8 * (abs(el) + 1.0e-6)
            deps2 = np.array([e11 - eps[0], (el + d) - eps[1], (el + d) - eps[2], 0, 0, 0])
            sn2, _, _, _ = ref.return_map_tensor(sig, deps2, mp, kp, hardening)
            res2 = ref.lateral_residual(0.5 * (sn2[1] + sn2[2]), el + d, confine, p=sigma3)
            Jd = (res2 - res) / d
            if abs(Jd) < 1.0e-12:
                Jd = 1.0e-12 if Jd >= 0 else -1.0e-12
            el -= res / Jd
        deps = np.array([e11 - eps[0], el - eps[1], el - eps[2], 0, 0, 0])
        sig, kp, _, _ = ref.return_map_tensor(sig, deps, mp, kp, hardening)
        eps = np.array([e11, el, el, 0, 0, 0])
        deps_list.append(list(deps))
        rows.append((sig.copy(), kp))
    return deps_list, rows


def main(out=None):
    out = out or DEFAULT_OUT
    lines = []
    emitted = []   # (label, pblock, hardening, deps_list, rows)

    e30 = ref.eccentricity_from_kupfer(30.0, 3.0, 1.16)
    mp_pp = _mp(30000.0, 0.2, 30.0, 3.0, e30, 1.0)
    mp_na = _mp(30000.0, 0.2, 30.0, 3.0, e30, 0.3)
    mp_h = _mp(30000.0, 0.2, 30.0, 3.0, e30, 1.0)

    def add_fixed(mp, deps_list, hardening, label):
        emitted.append((label, _pblock(mp), hardening, deps_list, run_path(mp, deps_list, hardening)))

    def add_driven(mp, eps11_path, hardening, label, confine="free", sigma3=0.0):
        dl, rows = driven_strain_path(mp, eps11_path, hardening, confine, sigma3)
        emitted.append((label, _pblock(mp), hardening, dl, rows))

    # ---- perfect-plastic (failure surface) tensor paths ----
    # uniaxial-strain compression/tension + off-meridian shear (well-posed for perfect plasticity)
    add_fixed(mp_pp, [[-0.006 / 60, 0, 0, 0, 0, 0]] * 60, False, "pp_uniax_comp")
    add_fixed(mp_pp, [[0.0008 / 40, 0, 0, 0, 0, 0]] * 40, False, "pp_uniax_tens")
    add_fixed(mp_pp, [[-3.0e-3 / 50, 8.0e-4 / 50, 1.0e-4 / 50, 5.0e-4 / 50, 0, 0]] * 50,
              False, "pp_offmeridian_shear")
    add_fixed(mp_na, [[-2.0e-3 / 50, 6.0e-4 / 50, 2.0e-4 / 50, 1.0e-4 / 50, 0, 0]] * 50,
              False, "pp_nonassoc_shear")

    # ---- hardening (full CDPM2) tensor paths — PHYSICAL uniaxial/confined stress paths ----
    # COMPRESSION + CONFINEMENT only: these stay on the well-posed compressive meridian. A hardening
    # uniaxial-TENSION path is deliberately NOT included — it is apex-adjacent (the tensile vertex is
    # near), the documented KNOWN-GAP regime where the C++ kernel (post-PR-#249 admissibility fix)
    # correctly bails SAFE (honest non-convergence + elastic fallback) while the numpy oracle does
    # its buggy apex teleport, so they legitimately disagree there. Testing C++<->oracle AGREEMENT in
    # that regime is wrong; the SAFE behaviour is covered instead by the run_robustness fuzzer in
    # concrete3d_kernel_check.cpp (0 inadmissible over 180k random trials incl. tension). Tension is
    # damage-governed (P2) anyway.
    add_driven(mp_h, np.linspace(0, -0.006, 120), True, "hard_uniax_comp", confine="free")
    add_driven(mp_h, np.linspace(0, -0.012, 120), True, "hard_confined_comp",
               confine="active", sigma3=0.10 * 30.0)
    # VERTEX returns (WP concrete3d-oracle-diagnosis): strain-driven HYDROSTATIC paths through the dedicated
    # vertex return — compression onto the closed [1-qh1] cap vertex (pre-fix: elastic, never yielded) and
    # tension onto the apex with the consistent vertex kp (pre-fix: aborted-iterate kp, step-size dependent).
    add_fixed(mp_h, [[-5.0e-5, -5.0e-5, -5.0e-5, 0, 0, 0]] * 60, True, "hard_hydro_comp_vertex")
    add_fixed(mp_h, [[1.0e-5, 1.0e-5, 1.0e-5, 0, 0, 0]] * 40, True, "hard_hydro_tens_vertex")

    lines.append(f"NPATH {len(emitted)}")
    for label, pblock, hardening, deps_list, rows in emitted:
        lines.append(f"PATH {label} {_fmt(pblock)} {1 if hardening else 0} {len(deps_list)}")
        for deps, (sig, kp) in zip(deps_list, rows):
            lines.append(f"{_fmt(deps)}  {_fmt(sig)}  {repr(float(kp))}")

    # ---- tangent reference cases (committed state + deps -> oracle numerical 6x6) ----
    tans = []   # (mp, sig_n[6], kp_n, deps[6], hardening, label)

    def add_tan(mp, deps, hardening, label, prestep=None):
        """Optionally pre-load a committed plastic state by replaying `prestep` deps."""
        sig = np.zeros(6); kp = 0.0
        if prestep is not None:
            for d in prestep:
                sig, kp, _, _ = ref.return_map_tensor(sig, np.asarray(d, float), mp, kp, hardening)
        tans.append((mp, sig.copy(), kp, np.asarray(deps, float), hardening, label))

    # elastic step (perfect-plastic): tangent == elastic C
    add_tan(mp_pp, [-1.0e-5, 0, 0, 0, 0, 0], False, "tan_elastic")
    # plastic non-associated off-meridian w/ shear (the headline asymmetric case)
    add_tan(mp_na, [-2.0e-3, 6.0e-4, 2.0e-4, 1.0e-4, 0, 0], False, "tan_pp_nonassoc")
    # plastic associated (e=1, Df=1) w/ shear
    mp_as = _mp(30000.0, 0.2, 30.0, 3.0, 1.0, 1.0)
    add_tan(mp_as, [-2.0e-3, 6.0e-4, 2.0e-4, 1.0e-4, 0, 0], False, "tan_pp_assoc")
    # plastic, diagonal (axisymmetric -> repeated eigenvalues path)
    add_tan(mp_pp, [-2.0e-3, 5.0e-4, 7.0e-4, 0, 0, 0], False, "tan_pp_diag")
    # hardening tangent from a PHYSICAL mid-plastic committed state (uniaxial-stress driven to
    # ~half the pre-peak ramp), then a small probe increment. Reuses driven_strain_path so the
    # committed (sig_n,kp_n) is well-posed (compressive meridian), not an apex-regime artifact.
    dl_h, rows_h = driven_strain_path(mp_h, np.linspace(0, -0.0025, 60), True, "free")
    sig_h = rows_h[-1][0]; kp_h = rows_h[-1][1]
    tans.append((mp_h, sig_h.copy(), kp_h, np.array([-5.0e-5, 1.0e-5, 1.0e-5, 0, 0, 0]),
                 True, "tan_hard_uniax"))
    # same physical committed state, probe WITH shear => exercises the spectral spin / eigenvector
    # recompose AND the 4x4 hardening principal Jacobian on a non-axisymmetric trial.
    tans.append((mp_h, sig_h.copy(), kp_h, np.array([-5.0e-5, 1.0e-5, 1.0e-5, 8.0e-6, 0, 0]),
                 True, "tan_hard_shear"))
    # VERTEX tangent (analytic vertexPrincipalJacobian vs the oracle FD): committed plastic hydrostatic-
    # compression cap-vertex state, probe a further hydrostatic increment with a small shear (the trial
    # stays inside the compressive cone of normals, so every FD perturbation also returns to the vertex).
    add_tan(mp_h, [-5.0e-5, -5.0e-5, -5.0e-5, 2.0e-7, 0, 0], True, "tan_hard_vertex_comp",
            prestep=[[-5.0e-5, -5.0e-5, -5.0e-5, 0, 0, 0]] * 20)

    lines.append(f"NTAN {len(tans)}")
    for mp, sig_n, kp_n, deps, hardening, label in tans:
        C = ref.consistent_tangent(sig_n, deps, mp, kp_n, hardening=hardening)
        lines.append(f"TAN {label} {_fmt(_pblock(mp))} {1 if hardening else 0}")
        lines.append(_fmt(sig_n))
        lines.append(repr(float(kp_n)))
        lines.append(_fmt(deps))
        lines.append(_fmt(C.flatten()))

    # ---- P2 DAMAGE cases (committed damage state + deps -> oracle NOMINAL stress) ----
    # Build a well-posed committed damage state with the path drivers, then probe one more increment;
    # the C++ kernel reproduces it via returnMap (effective return on in.sigEff + damagedUpdate).
    Gf, Gc, As = 0.1, 5.0, 2.0
    dmgs = []   # (label, mp, Gf, Gc, lch, As, state_dict, deps[6], sig_nom[6])

    def add_dmg(label, mp, lch, build_path, deps):
        st = ref.make_damage_state(mp)
        st, _, _, _ = ref._advance_damaged(st, build_path, mp, Gf, Gc, lch, As)
        sig_nom, _, _ = ref.damaged_step_tensor(st, np.asarray(deps, float), mp, Gf, Gc, lch, As)
        dmgs.append((label, mp, lch, st, np.asarray(deps, float), sig_nom))

    lch = 50.0
    # tension-damaged, probe a small further tension increment
    tpath = [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 4.5e-4, 300)]
    add_dmg("dmg_tension", mp_h, lch, tpath, [1.0e-6, 0, 0, 0, 0, 0])
    # tension-damaged, probe a COMPRESSION increment (reversal -> unilateral re-split routing)
    add_dmg("dmg_reversal", mp_h, lch, tpath, [-2.0e-6, 0, 0, 0, 0, 0])
    # CONFINED compression-damaged (stress-controlled, off the sigma_lat=0 kink), probe compression
    dconf = ref.drive_damaged_unified(mp_h, np.linspace(0, -0.05, 2000), Gf, Gc, lch, As, sigma3=0.05 * 30.0)
    ic = int(np.argmax(dconf["wc"] > 0.5))
    cpath = [np.array([dconf["eps11"][i], dconf["eps_lat"][i], dconf["eps_lat"][i], 0, 0, 0]) for i in range(ic)]
    add_dmg("dmg_compression", mp_h, lch, cpath,
            [dconf["eps11"][ic] - cpath[-1][0], dconf["eps_lat"][ic] - cpath[-1][1], dconf["eps_lat"][ic] - cpath[-1][2], 0, 0, 0])
    # sheared damaged state, probe with shear (exercises the spectral recompose of the nominal split)
    spath = [np.array([e, -0.2 * e, -0.2 * e, 0.3 * e, 0, 0]) for e in np.linspace(0, 5.0e-4, 300)]
    add_dmg("dmg_shear", mp_na, lch, spath, [3.0e-6, -0.6e-6, -0.6e-6, 0.9e-6, 0, 0])
    # P2g CYCLIC no-heal (discriminating): load tension into softening, THEN elastically unload so the
    # committed sigt_max EXCEEDS the live drive; probe a further unload step. The kernel must drive
    # omega_t with the MONOTONE sigt_max (not the live stress) to reproduce the secant nominal stress —
    # a kernel that re-solved omega against the live drive would HEAL and diverge here.
    cyc_path = ([np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 9.0e-4, 300)]
                + [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(9.0e-4, 5.0e-4, 120)[1:]])
    add_dmg("dmg_cyclic_unload", mp_h, lch, cyc_path, [-2.0e-5, 0, 0, 0, 0, 0])
    # P2h ctTemper (discriminating). _CT maps the mode to the kernel int.
    _CT = {"none": 0, "alphat": 1, "proj": 2}
    # proj: PURE TENSION (loading) — the tensile-stress-projected weight w_t<1 reduces the damage vs the
    # 'none' kernel (discriminating STRESS) AND exercises the d(w_t)/deps tangent term under loading (B4).
    mp_pr = dict(mp_h); mp_pr["ct_temper"] = "proj"
    tp_pr = [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 5.0e-4, 300)]
    add_dmg("dmg_cttemper_proj", mp_pr, lch, tp_pr, [2.0e-6, 0, 0, 0, 0, 0])
    # alphat: a BIAXIAL loading state (axial TENSION + lateral COMPRESSION) where alpha_c is partial, so
    # w_t=1-alpha_c < 1 ACTIVELY shields the tensile damage in a smooth loading step: alphat damages LESS
    # than 'none' (wt ~0.78 vs ~0.82 => higher tensile stress), discriminating the mode, while the
    # damaged tangent stays well-defined (a 'none' kernel diverges on the STRESS here). PURE compression
    # gives ac=1 (full shield) but no tensile stress to show it; pure tension gives ac=0 (w_t=1, no shield);
    # the biaxial state exercises a genuine partial w_t in both the stress and the tangent.
    mp_at = dict(mp_h); mp_at["ct_temper"] = "alphat"
    bpth = [np.array([e, -0.5 * e, -0.5 * e, 0, 0, 0]) for e in np.linspace(0, 6.0e-4, 300)]
    add_dmg("dmg_cttemper_alphat", mp_at, lch, bpth, [2.0e-6, -1.0e-6, -1.0e-6, 0, 0, 0])
    # P2i MULTIAXIAL apportioning (discriminating): an UNEQUAL biaxial-tension damaged state — two POSITIVE
    # principals, so E*eps_tilde (Eq.37) drives BOTH the omega-solve and (in the tangent) its gradient
    # E*det_deps ABOVE the extreme tensile principal. A pre-P2i kernel (extreme-principal drive) gives a
    # different nominal stress AND tangent here; uniaxial cases (dmg_tension/_cyclic_unload/_cttemper_proj)
    # stay byte-identical because E*eps_tilde == sig_bar_t there. Unequal (e, 0.6e) keeps the tensile
    # principals DISTINCT (an equal biaxial has a degenerate eigenpair where the FD rotates frozen
    # eigenvectors — the P2e/I4 frozen-eigenvector limitation, not a drive bug).
    bipath = [np.array([e, 0.6 * e, 0, 0, 0, 0]) for e in np.linspace(0, 6.0e-4, 300)]
    add_dmg("dmg_biaxial_tension", mp_h, lch, bipath, [1.0e-6, 0.6e-6, 0, 0, 0, 0])
    # CDPM2 BILINEAR tension law (WP concrete3d-oracle-diagnosis; the nDMaterial default): uniaxial-strain
    # tension into branch 1 (w < wf1) and branch 2 (wf1 < w < wf), a biaxial-tension state (E*eps_tilde
    # drive), and 'proj' ctTemper (exercises the pre-peak kdt2 + d(w_t) chain). Pins omegaT/solveOmegaBilinear,
    # tensionHistUpdate (literal Eq.44/45) and the bilinear IFT tangent against the oracle.
    mp_hb = dict(mp_h); mp_hb["tension_law"] = "bilinear"
    add_dmg("dmg_tension_bilin_b1", mp_hb, lch,
            [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 2.5e-4, 300)], [1.0e-6, 0, 0, 0, 0, 0])
    add_dmg("dmg_tension_bilin_b2", mp_hb, lch,
            [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(0, 9.0e-4, 400)], [1.0e-6, 0, 0, 0, 0, 0])
    add_dmg("dmg_biaxial_bilin", mp_hb, lch, bipath, [1.0e-6, 0.6e-6, 0, 0, 0, 0])
    mp_hbp = dict(mp_hb); mp_hbp["ct_temper"] = "proj"
    add_dmg("dmg_cttemper_proj_bilin", mp_hbp, lch, tp_pr, [2.0e-6, 0, 0, 0, 0, 0])
    # direct eps_fc (the wrapper's -epsFc / its Gc-calibrated value) on the confined-compression state
    mp_efc = dict(mp_h); mp_efc["eps_fc"] = 2.0e-3
    add_dmg("dmg_compression_epsfc", mp_efc, lch, cpath,
            [dconf["eps11"][ic] - cpath[-1][0], dconf["eps_lat"][ic] - cpath[-1][1], dconf["eps_lat"][ic] - cpath[-1][2], 0, 0, 0])

    _TL = {"exp": 0, "bilinear": 1}
    lines.append(f"NDMG {len(dmgs)}")
    for label, mp, lch, st, deps, sig_nom in dmgs:
        lines.append(f"DMG {label} {_fmt(_pblock(mp))} {repr(float(Gf))} {repr(float(Gc))} "
                     f"{repr(float(lch))} {repr(float(As))} {_CT[mp.get('ct_temper', 'none')]} "
                     f"{_TL[mp.get('tension_law', 'exp')]} {repr(float(mp.get('eps_fc', 0.0)))}")
        lines.append(_fmt(st["eps"]))
        lines.append(_fmt(st["sig_bar"]))
        lines.append(repr(float(st["kp"])))
        lines.append(_fmt([st["et_max"], st["kdt1"], st["kdt2"], st["kdc"], st["kdc1"], st["kdc2"],
                           st["sigt_max"], st["sigc_max"],
                           st.get("wt", 0.0), st.get("wc", 0.0), float(mp.get("omega_dead", ref.OMEGA_DEAD))]))   # P2g history (8 fields) + committed omega_t/omega_c + dead-point mode
        lines.append(_fmt(deps))
        lines.append(_fmt(sig_nom))

    # ---- (B8) P5 CONFINED-FIBER (§4.6): a committed confined state (looped confined_step) + one more axial
    #      increment -> oracle NOMINAL axial stress + mobilized hoop pressure + converged lateral strain.
    #      The C++ driveConfinedFiber reproduces it (nested lateral Newton vs the hoop + damagedUpdate). The
    #      committed state is the kernel State (6-Voigt diagonal); epl_prev is NOT dumped (the kernel derives
    #      it via plasticStrain6(in.sigEff,in.eps) == the oracle's tracked epl_prev). ----
    cfibs = []   # (label, mp, lch, eps6, sig6, kp, hist8, e11_next, hoopK, hoopFy, sig_nom6, el_new, p_conf)

    def add_cfib(label, mp, lch, eps_build, ndiv, deps11, hoopK, hoopFy, Gc=Gc, path=None, hoopK_build=None):
        st = ref._confined_state0()
        for e in (np.linspace(0.0, eps_build, ndiv) if path is None else path):
            _s, _p, st, _d = ref.confined_step(st, e, mp, Gf, Gc, lch, As,
                                               hoopK if hoopK_build is None else hoopK_build, hoopFy)
        eps6 = [float(st["eps"][0]), float(st["eps"][1]), float(st["eps"][2]), 0.0, 0.0, 0.0]
        sig6 = [float(st["sig_eff"][0]), float(st["sig_eff"][1]), float(st["sig_eff"][2]), 0.0, 0.0, 0.0]
        hist8 = [st["et_max"], st["kdt1"], st["kdt2"], st["kdc"], st["kdc1"], st["kdc2"], st["sigt_max"], st["sigc_max"],
                 st.get("wt", 0.0), st.get("wc", 0.0), float(mp.get("omega_dead", ref.OMEGA_DEAD))]   # + committed omega_t / omega_c + dead threshold
        e11_next = float(st["eps"][0]) + deps11
        sig_nom, p_conf, stn, _d = ref.confined_step(st, e11_next, mp, Gf, Gc, lch, As, hoopK, hoopFy)
        sig_nom6 = [float(sig_nom[0]), float(sig_nom[1]), float(sig_nom[2]), 0.0, 0.0, 0.0]
        cfibs.append((label, mp, lch, eps6, sig6, float(st["kp"]), hist8, e11_next, Gc,
                      float(hoopK), float(hoopFy), sig_nom6, float(stn["el"]), float(p_conf)))

    # reduce-to-free (hoopK=0): driveConfinedFiber must match the free uniaxial-stress damaged step.
    add_cfib("cfib_free", mp_h, lch, -2.0e-3, 200, -1.0e-5, 0.0, 1.0e30)
    # confined compression (hoopK=1200): hoop mobilized, p_conf>0 — the headline Mander-by-mechanism path.
    add_cfib("cfib_confined", mp_h, lch, -3.0e-3, 250, -1.0e-5, 1200.0, 1.0e30)
    # hoop YIELD (hoopK=2000, low fy): p_conf capped at fy => hoopStiffness=0 in the condensation.
    add_cfib("cfib_yield", mp_h, lch, -4.0e-3, 300, -1.0e-5, 2000.0, 3.0)
    # DEAD POINTS in the fibre view (review M2): a free fibre driven past omega_t = omega_dead in tension then one more tension
    # step (the tensile part is carried elastically, kappa_p frozen, nominal at the floor); the same cracked fibre then loaded in
    # compression PARALLEL to the crack under a hoop (the strut keeps its plasticity and omega_c); and a crushed fibre
    # (omega_c >= omega_dead: frozen, nominal (1-OMEGA_MAX) sigma_eff).
    _t = np.linspace(0.0, 1.0e-2, 500)
    _stt = ref._confined_state0(); _hit = None
    for _i, _e in enumerate(_t):
        _s, _p, _stt, _dd = ref.confined_step(_stt, _e, mp_h, Gf, Gc, lch, As, 0.0, 1.0e30)
        if ref._tension_exhausted(mp_h, _stt):     # WP-299: dead = the tension law exhausted, not omega_t alone
            _hit = _i
            break
    assert _hit is not None, "the cracked fibre probe never reached a tension-dead (law-exhausted) state"
    add_cfib("cfib_cracked_tension", mp_h, lch, 0.0, 0, 1.0e-4, 0.0, 1.0e30, path=list(_t[:_hit + 1]))
    add_cfib("cfib_cracked_compress", mp_h, lch, 0.0, 0, -1.0e-5, 1200.0, 1.0e30,
             path=list(_t[:_hit + 1]) + list(np.linspace(_t[_hit], 3.0e-3, 100)) + list(np.linspace(3.0e-3, -1.5e-3, 300)),
             hoopK_build=1200.0)
    _c = np.linspace(0.0, -3.0e-2, 1500)
    _stc = ref._confined_state0(); _hitc = None
    for _i, _e in enumerate(_c):
        _s, _p, _stc, _dd = ref.confined_step(_stc, _e, mp_h, Gf, 0.3, lch, As, 0.0, 1.0e30)
        if _dd["wc"] >= ref.OMEGA_DEAD:
            _hitc = _i
            break
    assert _hitc is not None, "the crushed fibre probe never reached omega_c >= omega_dead"
    add_cfib("cfib_crushed", mp_h, lch, 0.0, 0, -1.0e-4, 0.0, 1.0e30, Gc=0.3, path=list(_c[:_hitc + 1]))

    lines.append(f"NCFIB {len(cfibs)}")
    for label, mp, lch, eps6, sig6, kp, hist8, e11_next, Gc_r, hoopK, hoopFy, sig_nom6, el_new, p_conf in cfibs:
        lines.append(f"CFIB {label} {_fmt(_pblock(mp))} {repr(float(Gf))} {repr(float(Gc_r))} "
                     f"{repr(float(lch))} {repr(float(As))} {_CT[mp.get('ct_temper', 'none')]}")
        lines.append(_fmt(eps6))
        lines.append(_fmt(sig6))
        lines.append(repr(float(kp)))
        lines.append(_fmt(hist8))
        lines.append(f"{repr(float(e11_next))} {repr(float(hoopK))} {repr(float(hoopFy))}")
        lines.append(_fmt(sig_nom6))
        lines.append(f"{repr(float(el_new))} {repr(float(p_conf))}")

    # ---- (B5) P3 Tier-2 IMPL-EX: a committed IMPLEX state (with the extrapolation increments) + a
    #      step -> the REPORTED explicit stress sig_rep. Pins the C++ returnMap(implex=true) reported
    #      stress to the oracle damaged_step_implex. Includes a dt-JUMP case (r clamped to implexRmax).
    rmax = float(ref._IMPLEX_RMAX)
    implexes = []   # (label, mp, lch, committed_state, deps[6], dt, sig_rep[6])

    def add_implex(label, mp, build_path, deps, dt):
        st = ref._advance_implex(mp, build_path, Gf, Gc, lch, As)          # uniform dt=1 => committed dt_n=1
        sig_rep, _C, _ns, _d = ref.damaged_step_implex(st, np.asarray(deps, float), dt, mp, Gf, Gc, lch, As)
        implexes.append((label, mp, st, np.asarray(deps, float), float(dt), sig_rep))

    itpath = [np.array([e, 0, 0, 0, 0, 0]) for e in np.linspace(4.5e-4 / 300, 4.5e-4, 300)]   # to softening
    add_implex("implex_tension", mp_h, itpath, [1.0e-6, 0, 0, 0, 0, 0], 1.0)                  # uniform dt (r=1)
    add_implex("implex_reversal", mp_h, itpath, [-2.0e-6, 0, 0, 0, 0, 0], 1.0)                # tension-damaged -> compression
    add_implex("implex_dtjump", mp_h, itpath, [1.0e-6, 0, 0, 0, 0, 0], 10.0)                  # r=10 -> CLAMPED to rmax

    lines.append(f"NIMPLEX {len(implexes)}")
    for label, mp, st, deps, dt, sig_rep in implexes:
        lines.append(f"IMPLEX {label} {_fmt(_pblock(mp))} {repr(float(Gf))} {repr(float(Gc))} "
                     f"{repr(float(lch))} {repr(float(As))} {repr(rmax)}")
        lines.append(_fmt(st["eps"]))
        lines.append(_fmt(st["sig_bar"]))
        lines.append(repr(float(st["kp"])))
        lines.append(_fmt([st["et_max"], st["kdt1"], st["kdt2"], st["kdc"], st["kdc1"], st["kdc2"],
                           st["sigt_max"], st["sigc_max"]]))   # P2g monotone-drive history (8 fields)
        lines.append(_fmt([st["wt"], st["wc"], st["dwt"], st["dwc"], st["dt_n"]]))
        lines.append(_fmt(st["depl"]))
        lines.append(repr(float(dt)))
        lines.append(_fmt(deps))
        lines.append(_fmt(sig_rep))

    # ---- (B6) P3 Duvaut-Lions -eta: a committed (INVISCID) damage state + a step -> the RELAXED nominal
    #      stress at eta>0/dt>0 (viscous) AND at dt<=0 (the inviscid fallback). Pins the C++
    #      returnMap(eta,dt) to the oracle damaged_step_tensor(...,dt) AND verifies the eta->0/dt<=0
    #      byte-identity (= the inviscid Tier-1 path). The committed history is eta-independent (built
    #      inviscid); only the current step relaxes. eta_plastic uses a clean uniaxial-STRESS pre-onset
    #      state (NOT uniaxial-strain, which hits the deep-compression apex chaos) so the viscous-inviscid
    #      gap is a genuine plastic overstress, not a near-elastic ~0 (the PV5b/PV6 oracle lesson).
    etas = []   # (label, mp_eta, lch, state, deps[6], eta, dt, sig_visc[6], sig_inv[6])

    def add_eta(label, mp, lch, build_path, deps, eta, dt):
        st = ref.make_damage_state(mp)
        st, _, _, _ = ref._advance_damaged(st, build_path, mp, Gf, Gc, lch, As)   # inviscid committed history
        me = dict(mp); me["eta"] = eta
        deps = np.asarray(deps, float)
        sig_visc, _, _ = ref.damaged_step_tensor(st, deps, me, Gf, Gc, lch, As, dt=dt)
        sig_inv, _, _ = ref.damaged_step_tensor(st, deps, me, Gf, Gc, lch, As, dt=0.0)   # dt<=0 => inviscid
        etas.append((label, me, lch, st, deps, float(eta), float(dt), sig_visc, sig_inv))

    add_eta("eta_tension", mp_h, lch, tpath, [1.0e-6, 0, 0, 0, 0, 0], 0.5, 1.0)
    add_eta("eta_compression", mp_h, lch, cpath,
            [dconf["eps11"][ic] - cpath[-1][0], dconf["eps_lat"][ic] - cpath[-1][1],
             dconf["eps_lat"][ic] - cpath[-1][2], 0, 0, 0], 0.5, 1.0)
    dpp = ref.drive_damaged_unified(mp_h, np.linspace(0.0, -3.0e-3, 120), Gf, Gc, lch, As)
    ipp = next(k for k in range(1, 120) if 0.5 < dpp["kp"][k] < 0.98 and dpp["wc"][k] < 1.0e-12)
    pppath = [np.array([dpp["eps11"][i], dpp["eps_lat"][i], dpp["eps_lat"][i], 0, 0, 0]) for i in range(ipp)]
    add_eta("eta_plastic", mp_h, lch, pppath,
            [dpp["eps11"][ipp] - pppath[-1][0], dpp["eps_lat"][ipp] - pppath[-1][1],
             dpp["eps_lat"][ipp] - pppath[-1][2], 0, 0, 0], 0.3, 1.0)

    lines.append(f"NETA {len(etas)}")
    for label, me, lch, st, deps, eta, dt, sig_visc, sig_inv in etas:
        lines.append(f"ETA {label} {_fmt(_pblock(me))} {repr(float(Gf))} {repr(float(Gc))} "
                     f"{repr(float(lch))} {repr(float(As))} {repr(eta)} {repr(dt)}")
        lines.append(_fmt(st["eps"]))
        lines.append(_fmt(st["sig_bar"]))
        lines.append(repr(float(st["kp"])))
        lines.append(_fmt([st["et_max"], st["kdt1"], st["kdt2"], st["kdc"], st["kdc1"], st["kdc2"],
                           st["sigt_max"], st["sigc_max"],
                           st.get("wt", 0.0), st.get("wc", 0.0), float(me.get("omega_dead", ref.OMEGA_DEAD))]))   # P2g history (8 fields) + committed omega_t/omega_c + dead-point mode
        lines.append(_fmt(deps))
        lines.append(_fmt(sig_visc))
        lines.append(_fmt(sig_inv))

    # ---- (B9) Gc-as-energy calibration (WP concrete3d-oracle-diagnosis): the post-peak uniaxial-compression
    #      energy per unit volume g(eps_fc) the wrapper tabulates and inverts at Gc/lch. Pins the C++
    #      compressionEnergyDensity (free uniaxial stress via driveConfinedFiber, fixed step, 1% stop + tail)
    #      to the oracle compression_energy_density at two direct eps_fc values (cheap, low-eps_fc end). ----
    gcts = []
    for k_rel in (0.05, 0.3):
        efc = mp_h["fc"] / mp_h["E"] * k_rel
        g, pk, n = ref.compression_energy_density(mp_h, efc, Gf, As)
        gcts.append((f"gct_{k_rel}", mp_h, efc, g, pk))
    lines.append(f"NGCT {len(gcts)}")
    for label, mp, efc, g, pk in gcts:
        lines.append(f"GCT {label} {_fmt(_pblock(mp))} {repr(float(Gf))} {repr(float(As))} {repr(float(efc))} "
                     f"{repr(float(g))} {repr(float(pk))}")

    # ---- (B10) FULL CDPM2 PLASTIC POTENTIAL (B1, WP concrete3d-flow-potential): hardening paths and tangents
    #      with flow_potential='cdpm2' (+ one sub-incremented large-step path). Pins cdpm2FlowGradJac, the
    #      Hessian-based analytic 4x4 Jacobian, the consistent tangent and returnMapTensor sub-incrementation
    #      to the oracle (numerical-Jacobian return + FD tangent). Legacy blocks above are untouched. ----
    mp_c = dict(mp_h); mp_c["flow_potential"] = "cdpm2"; mp_c["Df"] = 0.85; mp_c["Hp"] = 0.01
    mp_cs = dict(mp_c); mp_cs["max_subincr"] = 10
    pathfs = []

    def add_pathf(mp, dl, label):
        pathfs.append((label, mp, dl, run_path(mp, dl, True)))

    dlc, _ = driven_strain_path(mp_c, np.linspace(0, -0.006, 120), True, "free")
    add_pathf(mp_c, dlc, "cdpm2_uniax_comp")
    dlk, _ = driven_strain_path(mp_c, np.linspace(0, -0.012, 120), True, "active", sigma3=0.10 * 30.0)
    add_pathf(mp_c, dlk, "cdpm2_confined_comp")
    add_pathf(mp_c, [[-5.0e-5, -5.0e-5, -5.0e-5, 0, 0, 0]] * 60, "cdpm2_hydro_comp")
    add_pathf(mp_c, [[1.0e-5, 1.0e-5, 1.0e-5, 0, 0, 0]] * 40, "cdpm2_hydro_tens")
    add_pathf(mp_c, [[-4.0e-4, 1.5e-4, 0.5e-4, 1.0e-4, 0, 0]] * 12, "cdpm2_offaxis_shear")
    add_pathf(mp_cs, [[-3.0e-3, 0.8e-3, 0.8e-3, 0, 0, 0]] * 4, "cdpm2_subincr_bigstep")
    # #877 follow-up: the default sub-incrementation is DETERMINISTIC (every plastic-trial path above with
    # max_subincr > 0 is regenerated under it); this block keeps the ADAPTIVE path (-subIncr adaptive) pinned on the
    # big step (direct fails -> halving). (A first-crack ramp is NOT pinned: the adaptive path is discontinuous
    # there by construction -- that is why it is no longer the default -- so C++ and oracle may take different
    # branches within round-off of the same increment.)
    mp_ca = dict(mp_cs); mp_ca["subincr_mode"] = "adaptive"
    add_pathf(mp_ca, [[-3.0e-3, 0.8e-3, 0.8e-3, 0, 0, 0]] * 4, "cdpm2_subincr_bigstep_adaptive")
    # OOFEM con2dpm2 at ONE sub-step per 5e-4 step (SI units, the coordinator's C++ -3.22 MPa regression): the
    # far-outside uniaxial trial that the plain Newton failed sporadically on (=> sub-increment fallback =>
    # discontinuous map). Pins the globalized Newton + sub-incrementation on exactly this path.
    mp_oo = ref.make_material(30e9, 0.15, 3e6, 1e6, Df=0.85, e=0.525, qh0=0.3, Hp=0.01, flow_potential="cdpm2",
                              max_subincr=10)
    dlo, _ = driven_strain_path(mp_oo, np.array([-5.0e-4 * k for k in range(1, 6)]), True, "free")
    add_pathf(mp_oo, dlo, "cdpm2_con2dpm2_1substep")
    lines.append(f"NPATHF {len(pathfs)}")
    for label, mp, dl, rows in pathfs:
        lines.append(f"PATHF {label} {_fmt(_pblock(mp))} 1 {int(mp.get('max_subincr', 0))} "
                     f"{1 if mp.get('subincr_mode', 'det') == 'adaptive' else 0} {len(dl)}")
        for deps, (sig, kp) in zip(dl, rows):
            lines.append(f"{_fmt(deps)}  {_fmt(sig)}  {repr(float(kp))}")
    tanfs = []
    dlt, rt = driven_strain_path(mp_c, np.linspace(0, -0.0018, 60), True, "free")
    tanfs.append((mp_c, rt[-1][0].copy(), rt[-1][1], np.array([-5.0e-5, 1.0e-5, 1.0e-5, 0, 0, 0]), "tanf_cdpm2_uniax"))
    tanfs.append((mp_c, rt[-1][0].copy(), rt[-1][1], np.array([-5.0e-5, 1.0e-5, 1.0e-5, 8.0e-6, 0, 0]), "tanf_cdpm2_shear"))
    sgc = np.zeros(6); kpc = 0.0                    # a CAP state: low kp, compression-dominated triaxial trial
    tanfs.append((mp_c, sgc, 0.05, np.array([-2.0e-3, -1.2e-3, -1.0e-3, 1.0e-4, 0, 0]), "tanf_cdpm2_cap"))
    lines.append(f"NTANF {len(tanfs)}")
    for mp, sig_n, kp_n, deps, label in tanfs:
        C = ref.consistent_tangent(sig_n, deps, mp, kp_n, hardening=True)
        lines.append(f"TANF {label} {_fmt(_pblock(mp))} 1")
        lines.append(_fmt(sig_n))
        lines.append(repr(float(kp_n)))
        lines.append(_fmt(deps))
        lines.append(_fmt(C.flatten()))

    # ---- (B11) CDPM2 COMPRESSIVE DAMAGE DRIVE (B2): committed damage states driven with
    #      compression_drive='cdpm2' (+ the CDPM2 flow), one more increment -> the oracle NOMINAL stress. Carries
    #      the two extra history fields (eqc, etp). The C++ also checks its analytic damaged tangent against the
    #      numerical tangent of its own stress (the DMG B4 contract). ----
    mp_cd = dict(mp_c); mp_cd["compression_drive"] = "cdpm2"; mp_cd["tension_law"] = "bilinear"
    mp_cd["max_subincr"] = 10
    dmgcs = []

    def add_dmgc(label, mp, lch_, build_path, deps):
        st = ref.make_damage_state(mp)
        st, _, _, _ = ref._advance_damaged(st, build_path, mp, Gf, Gc, lch_, As)
        sig_nom, _, info = ref.damaged_step_tensor(st, np.asarray(deps, float), mp, Gf, Gc, lch_, As)
        dmgcs.append((label, mp, lch_, st, np.asarray(deps, float), sig_nom))

    mp_cd["eps_fc"] = 2.0e-4                      # a softening compressive branch inside the path range
    def _dpath(d, i):
        return [np.array([d["eps11"][k], d["eps_lat"][k], d["eps_lat"][k], 0, 0, 0]) for k in range(i)],             [d["eps11"][i] - d["eps11"][i - 1], d["eps_lat"][i] - d["eps_lat"][i - 1], d["eps_lat"][i] - d["eps_lat"][i - 1], 0, 0, 0]
    # a LIGHT confinement (0.02 fc) keeps the lateral effective principals off the sigma_lat = 0 Macaulay kink
    # (a pure uniaxial-stress state sits ON it: the numerical tangent straddles the tension/compression split)
    du = ref.drive_damaged_unified(mp_cd, np.linspace(0, -6.0e-3, 150), Gf, Gc, lch, As, sigma3=0.02 * 30.0)
    pu, du1 = _dpath(du, int(np.argmax(du["wc"] > 0.3)))
    add_dmgc("dmgc_uniax_softening", mp_cd, lch, pu, du1)
    pu0, du0 = _dpath(du, int(np.argmax(du["wc"] > 0.0)))         # the ONSET step (post-onset fraction)
    add_dmgc("dmgc_uniax_onset", mp_cd, lch, pu0, du0)
    dcf = ref.drive_damaged_unified(mp_cd, np.linspace(0, -8.0e-3, 150), Gf, Gc, lch, As, sigma3=0.05 * 30.0)
    pc, dc1 = _dpath(dcf, int(np.argmax(dcf["wc"] > 0.2)))
    add_dmgc("dmgc_confined", mp_cd, lch, pc, dc1)
    spc = [np.array([-e, 0.3 * e, 0.2 * e, 0.4 * e, 0, 0]) for e in np.linspace(0, 2.5e-3, 200)]
    add_dmgc("dmgc_shear_comp", mp_cd, lch, spc, [-1.0e-5, 3.0e-6, 2.0e-6, 4.0e-6, 0, 0])
    lines.append(f"NDMGC {len(dmgcs)}")
    for label, mp, lch_, st, deps, sig_nom in dmgcs:
        lines.append(f"DMGC {label} {_fmt(_pblock(mp))} {repr(float(Gf))} {repr(float(Gc))} {repr(float(lch_))} "
                     f"{repr(float(As))} {_CT[mp.get('ct_temper', 'none')]} {_TL[mp.get('tension_law', 'exp')]} "
                     f"{repr(float(mp.get('eps_fc', 0.0)))} 1 {int(mp.get('max_subincr', 0))} 1")
        lines.append(_fmt(st["eps"]))
        lines.append(_fmt(st["sig_bar"]))
        lines.append(repr(float(st["kp"])))
        lines.append(_fmt([st["et_max"], st["kdt1"], st["kdt2"], st["kdc"], st["kdc1"], st["kdc2"],
                           st["sigt_max"], st["sigc_max"], st.get("eqc", 0.0), st.get("etp", 0.0),
                           st.get("wt", 0.0), st.get("wc", 0.0), float(mp.get("omega_dead", ref.OMEGA_DEAD))]))
        lines.append(_fmt(deps))
        lines.append(_fmt(sig_nom))

    # ---- (B12) PV20 TENSION->COMPRESSION TEMPER (-tcTemper): committed damage states on the PV20 element strain
    #      path (plane stress, the PlateFiber-view kinematics), one more increment -> the oracle NOMINAL stress; the
    #      C++ also checks its analytic damaged tangent against the FD of its own stress. Same record as DMGC + the
    #      trailing tcTemper mode (0 none / 2 proj). ----
    dmgts = []
    D = ref.PV20_DMG
    for tc, knots, nst, pick, label in (
            ("none", ref.PV20_KNOTS, 128, lambda r: 0.2 < r[3] < 0.7, "dmgt_pv20_none_soft"),
            ("proj", ref.PV20_KNOTS, 128, lambda r: r[0] > 4.0e-3, "dmgt_pv20_proj_strut"),
            ("proj", np.vstack([ref.PV20_KNOTS, [[1.4e-2, 4.49e-4, 8.65e-4]]]), 200, lambda r: 0.2 < r[3] < 0.7,
             "dmgt_pv20_proj_soft")):
        mpt = ref.pv20_material(tc)
        if label.endswith("_soft") and tc == "proj":
            # the 'proj' strut no longer crushes on the default path (dead-point tension cutoff: 1.87 fc to the end of the
            # PV20 strain history), so the partially-crushed cracked-strut state this block probes is taken on the legacy
            # dead-point path (omega_dead = 2 = disabled, carried in the record).
            mpt["omega_dead"] = 2.0
        pp = ref.pv20_path(mpt, nst, knots)
        k = next(i for i, r in enumerate(pp) if pick(r))
        st0, dps = pp[k][4], pp[k][5]
        if label == "dmgt_pv20_none_soft":
            # The plane-stress solve leaves this dead-tension point with sigma_eff,33 = 0 EXACTLY (the mixed step only
            # requires the nominal sigma_33 = 0, which any sigma_eff,33 >= 0 satisfies to the 1e-6 floor), i.e. ON the
            # tension/compression kink of the split, where the central-difference reference of the tangent averages the two
            # branches. A small out-of-plane strain step moves the evaluated step off the kink (sigma_eff,33 ~ +0.3 MPa).
            dps = np.array(dps, float) + np.array([0.0, 0.0, 2.0e-5, 0.0, 0.0, 0.0])
        sig_nom, _, _ = ref.damaged_step_tensor(st0, dps, mpt, D["Gf"], D["Gc"], D["lch"], D["As"])
        dmgts.append((label, mpt, st0, dps, sig_nom))
    lines.append(f"NDMGT {len(dmgts)}")
    for label, mp, st, deps, sig_nom in dmgts:
        lines.append(f"DMGT {label} {_fmt(_pblock(mp))} {repr(float(D['Gf']))} {repr(float(D['Gc']))} "
                     f"{repr(float(D['lch']))} {repr(float(D['As']))} {_CT[mp.get('ct_temper', 'none')]} "
                     f"{_TL[mp.get('tension_law', 'exp')]} {repr(float(mp.get('eps_fc', 0.0)))} 1 "
                     f"{int(mp.get('max_subincr', 0))} 1 {_CT[mp.get('tc_temper', 'none')]}")
        lines.append(_fmt(st["eps"]))
        lines.append(_fmt(st["sig_bar"]))
        lines.append(repr(float(st["kp"])))
        lines.append(_fmt([st["et_max"], st["kdt1"], st["kdt2"], st["kdc"], st["kdc1"], st["kdc2"],
                           st["sigt_max"], st["sigc_max"], st.get("eqc", 0.0), st.get("etp", 0.0),
                           st.get("wt", 0.0), st.get("wc", 0.0), float(mp.get("omega_dead", ref.OMEGA_DEAD))]))
        lines.append(_fmt(deps))
        lines.append(_fmt(sig_nom))

    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {out}: {len(emitted)} paths, {len(tans)} tangent cases, {len(dmgs)} damage cases, "
          f"{len(implexes)} implex cases, {len(etas)} eta cases")
    return out


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
