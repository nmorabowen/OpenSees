"""WP-318, Amendments 3 and 4: what the engine reports about the mode-A tangent and the mass cut-off.

Normative text: Ladruno_implementation/318_mpm_modea_tangent.md, "Amendment 3" (findings F1 to F5) and "Amendment 4"
(rulings P2 and P3). Decks: ladruno_mpm_modea_tangent_harness.py. Oracle: mpm_modea_tangent_reference.py.

These rows are not in test_ladruno_mpm_modea_tangent.py on purpose: the floors of the five WP-318 mutants are shares
of that file's tests. That file also holds `test_the_build_has_wp318`, which fails on a build without the feature, so
the skips here cannot go unseen.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_modea_tangent_harness as M  # noqa: E402
import mpm_modea_tangent_reference as T  # noqa: E402

pytestmark = pytest.mark.zone_a

NEEDS = "needs `mpm tangent` (WP-318), which this opensees build does not have"
H = M.H


@pytest.fixture(scope="module")
def ops():
    try:
        from _testbed import ops as o
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(o, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return o


_HAS = []


def has(ops):
    if not _HAS:
        _HAS.append(M.has_tangent(ops))
    return _HAS[0]


def need(ops):
    if not has(ops):
        pytest.skip(NEEDS)


def said(call):
    """(refused, text): run `call`; the text is what the binary printed."""
    import ladruno_mpm_harness as H1
    refused = False
    with H1._StderrCapture() as cap:
        try:
            refused = (call() or 0) != 0
        except Exception:
            refused = True
    return refused, cap.text


# --------------------------------------------------------------------------- #
#  F1: `reactions -rayleigh`                                                   #
# --------------------------------------------------------------------------- #
BETAK = 0.02
BAND = 1e-10            # relative; the two solutions, and the hand calculation, are held to it too
DAMPED = {"one-phase-gimp": dict(basis="gimp", fbar=0, mat="el", level=1e-2, tol=1e-13),
          "one-phase-bspline2": dict(basis="bspline2", fbar=0, mat="el", level=1e-2, tol=1e-13),
          "one-phase-fbar-j2": dict(basis="gimp", fbar=1, mat="j2", level=1e-2, tol=1e-13),
          "two-phase-gimp": dict(basis="gimp", fbar=0, mat="el", level=1e-3, twophase=True),
          "two-phase-bspline2": dict(basis="bspline2", fbar=0, mat="el", level=1e-3, twophase=True)}
# the element answers are also checked with a mass-proportional part (the residual's damping is alphaM M v + betaK K v)
ANSWERED = {**DAMPED, "two-phase-alphaM": dict(DAMPED["two-phase-gimp"], alphaM=3.0)}
ANSWERS = ("forces", "dampingForces", "dynamicForces", "inertialForces")


def nodal(ops, f):
    """{node (i, j): all the values of f at the node}"""
    return {grid_index(ops.nodeCoord(t)): np.array([f(t, k + 1) for k in range(len(M.as_list(ops.nodeDisp(t))))])
            for t in ops.getNodeTags()}


def grid_index(X):
    return tuple(int(round(c / H)) for c in X)


def damped_run(ops, case, tangent):
    """The `betaK` block to its end: the nodal motion of the last step, the three kinds of reactions, and per element
    (one per particle, in their order) its nodes and its answers, one row per node."""
    m = M.block(ops, 2, tangent=tangent, betaK=BETAK, **ANSWERED[case])
    r = dict(u=nodal(ops, ops.nodeDisp), v=nodal(ops, ops.nodeVel), a=nodal(ops, ops.nodeAccel), retries=m["retries"])
    for kind, flag in (("static", ()), ("dynamic", ("-dynamic",)), ("rayleigh", ("-rayleigh",))):
        ops.reactions(*flag)
        r[kind] = nodal(ops, ops.nodeReaction)
    r["elements"] = []
    for tag in sorted(ops.getEleTags()):
        nodes = [grid_index(ops.nodeCoord(n)) for n in ops.eleNodes(tag)]
        r["elements"].append((nodes, {a: np.array(M.as_list(ops.eleResponse(tag, a))).reshape(len(nodes), -1)
                                      for a in ANSWERS}))
    return r


def particles_by_hand(ops, case, run, tangent):
    """[(nodes, damping, inertia)] per particle, for the last step, from numpy: (alphaM S_p m_p + betaK K_p) v with K_p
    the matrix of section 2.4 at the step's own displacements, and S_p m_p a. One row per node. The block runs again up
    to the start of that step."""
    m = M.block(ops, 2, tangent=tangent, betaK=BETAK, leave=1, **ANSWERED[case])
    out = []
    for p in range(m["N"]):
        P = M.particle(ops, m, p, 0.0)[0]
        J = M.blocks_json(ops, p, 0.0)
        nodes = [grid_index(X) for X in J["coords"]]
        u, v, a = (np.array([run[k][n][:2] for n in nodes]) for k in ("u", "v", "a"))
        mass = np.array(J["S"])[:, None] * J["m"]
        f = BETAK * (T.tangent_reduced(P, u) @ v.reshape(-1)).reshape(-1, 2)
        out.append((nodes, f + ANSWERED[case].get("alphaM", 0.0) * mass * v, mass * a))
    return out


def by_hand(ops, case, run, tangent):
    """(damping, inertia) per node: the sum of `particles_by_hand`."""
    sums = tuple({n: np.zeros(2) for n in run["u"]} for _ in range(2))
    for nodes, *forces in particles_by_hand(ops, case, run, tangent):
        for total, f in zip(sums, forces):
            for i, n in enumerate(nodes):
                total[n] += f[i]
    return sums


def table(d, k=slice(0, 2)):
    return np.array([d[n][k] for n in sorted(d)])


def off(a, b):
    return float(np.abs(a - b).max() / np.abs(b).max())


@pytest.mark.parametrize("case", DAMPED)
def test_f1_damping_reactions_do_not_depend_on_the_setting(ops, case):
    need(ops)
    a, b = (damped_run(ops, case, t) for t in ("full", "reduced"))
    ops.wipe()
    assert a["retries"] == b["retries"] == 0
    for kind in ("static", "dynamic"):               # the two solutions are the same one
        assert off(table(a[kind]), table(b[kind])) <= BAND, kind
    assert off(table(a["rayleigh"]), table(b["rayleigh"])) <= BAND


@pytest.mark.parametrize("tangent", ["reduced", "full"])
@pytest.mark.parametrize("case", DAMPED)
def test_f1_damping_reactions_are_the_damping_in_the_residual(ops, case, tangent):
    """What the residual holds is `-dynamic` minus the static reaction minus the inertia. The hand calculation gives
    the same force. `reactions -rayleigh` must report it, and nothing at a pressure unknown."""
    if tangent == "full":
        need(ops)
    t = tangent if has(ops) else None
    r = damped_run(ops, case, t)
    damping, inertia = (table(d) for d in by_hand(ops, case, r, t))
    ops.wipe()
    assert off(table(r["dynamic"]) - table(r["static"]) - inertia, damping) <= BAND, "the deck or the oracle is wrong"
    assert off(table(r["rayleigh"]), damping) <= BAND
    if "two-phase" in case:
        assert np.abs(table(r["rayleigh"], 2)).max() <= BAND * np.abs(damping).max(), "at the pressure unknowns"


# --------------------------------------------------------------------------- #
#  P2: `eleResponse <ele> dampingForces` and `inertialForces`                  #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("tangent", ["reduced", "full"])
@pytest.mark.parametrize("answer", ["dampingForces", "inertialForces"])
@pytest.mark.parametrize("case", ANSWERED)
def test_p2_element_answers_are_the_forces_in_the_residual(ops, case, answer, tangent):
    """Element by element: `dampingForces` is the damping force that the residual holds, and nothing at a pressure
    unknown; `inertialForces` is the mass times the acceleration at the displacement unknowns. At a pressure unknown it
    stays what Element.cpp defines, the rest of `dynamicForces` (there the storage and coupling rates, no inertia)."""
    if tangent == "full":
        need(ops)
    t = tangent if has(ops) else None
    r = damped_run(ops, case, t)
    hand = particles_by_hand(ops, case, r, t)
    ops.wipe()
    assert [n for n, _ in r["elements"]] == [n for n, _, _ in hand], "the elements are not in the particles' order"
    assert r["retries"] == 0
    scale = max(np.abs(f).max() for _, f, _ in hand)              # the inertia is a small difference of large forces
    worst = 0.0
    for (_, a), (_, damping, inertia) in zip(r["elements"], hand):
        u, p = slice(0, 2), slice(2, None)
        rest = a["dynamicForces"] - a["forces"]
        assert np.abs(rest[:, u] - damping - inertia).max() <= BAND * scale, "the deck or the oracle is wrong"
        if answer == "dampingForces":
            e = np.hstack([a[answer][:, u] - damping, a[answer][:, p]])
        else:
            e = np.hstack([a[answer][:, u] - inertia, a[answer][:, p] - (rest - a["dampingForces"])[:, p]])
        worst = max(worst, float(np.abs(e).max()) / scale)
    assert worst <= BAND, worst


# --------------------------------------------------------------------------- #
#  F2, F5: the refusal of a symmetric system                                   #
# --------------------------------------------------------------------------- #
# every name `system` knows (OPS_System in SRC/interpreter/OpenSeesCommands.cpp)
SYSTEMS = ("BandGeneral", "BandGEN", "BandGen", "BandSPD", "Diagonal", "MPIDiagonal", "SProfileSPD", "ProfileSPD",
           "ParallelProfileSPD", "PFEM", "PythonSparse", "SparseGeneral", "SuperLU", "SparseGEN", "SparseSPD",
           "SparseSYM", "UmfPack", "Umfpack", "FullGeneral", "Petsc", "Mumps", "MUMPS", "Pardiso", "PARDISO", "Itpack")


def symmetric_refusal(ops, fbar):
    M.block(ops, 2, "gimp", fbar, "el", 1e-3, tangent="full", system="ProfileSPD", run=False)
    refused, text = said(lambda: ops.mpm("analyze", 1, 1.0 / 16))
    assert refused and "is refused; use" in text, text
    return text


@pytest.mark.parametrize("fbar", [0, 1], ids=["the exact tangent", "the older reasons"])
def test_f5_refusal_names_only_systems_that_run(ops, fbar):
    """Every system that the message names runs the refused deck. Pardiso needs MKL; a build without it passes that
    name over."""
    need(ops)
    text = symmetric_refusal(ops, fbar)
    names = [s for s in SYSTEMS if re.search(rf"\b{s}\b", text.split("is refused; use")[1])]
    assert "UmfPack" in names and len(names) >= 3, text
    bad = {}
    for s in names:
        M.block(ops, 2, "gimp", fbar, "el", 1e-3, tangent="full", run=False)
        refused, why = said(lambda s=s: ops.system(s))
        if refused and s.lower() == "pardiso" and "unknown system type" in why:
            continue
        if not refused:
            refused, why = said(lambda: ops.mpm("analyze", 1, 1.0 / 16))
        if refused:
            bad[s] = why.strip()
    ops.wipe()
    assert not bad, bad


def test_f2_refusal_states_the_condition(ops):
    """The two settings give the same answer for the same accepted steps, not without that condition."""
    need(ops)
    text = symmetric_refusal(ops, 0)
    ops.wipe()
    assert "mpm tangent reduced" in text
    assert re.search(r"\bsteps?\b", text.split("mpm tangent reduced")[1]), text


# --------------------------------------------------------------------------- #
#  F3: the cut-off compares weights                                            #
# --------------------------------------------------------------------------- #
CUT = {"assembled": dict(),
       "matrix-free": dict(matrix_free=True),
       "matrix-free-threads": dict(matrix_free=True),
       "two-phase": dict(twophase=True),
       "two-phase-pressure": dict(twophase=True)}


@pytest.mark.parametrize("case", CUT)
def test_f3_cutoff_messages_speak_of_weights(ops, case):
    """A particle without an active node: the message must name the weights, which the rule compares."""
    need(ops)
    M.block(ops, 2, "gimp", 0, "el", 1e-3, run=False, **CUT[case])
    if "two-phase" in case:
        ops.mpm("pressureCutoff", 60.0)              # never below the other one
    if case != "two-phase-pressure":
        ops.mpm("massCutoff", 50.0)
    if case == "matrix-free-threads":                # the threaded loop has its own copy of the message
        ops.ladrunoThreads(2)
    try:
        refused, text = said(lambda: ops.mpm("analyze", 1, 1.0 / 16))
    finally:
        ops.ladrunoThreads(1)
    ops.wipe()
    line = next((s for s in text.splitlines() if "active support node" in s or "p-active node" in s), "")
    assert refused and line, text
    plain = line.replace("massCutoff", "")           # the command keeps its name
    assert "weight" in plain and "mass" not in plain, line


# --------------------------------------------------------------------------- #
#  F4, P3: a pack older than version 10                                        #
# --------------------------------------------------------------------------- #
def restore_older_pack(ops, tmp_path, kinematics, rho2=1.0, g=1.0):
    """Two blocks under gravity `g`, one step, saved as a version-7 pack and restored after `wipe`. Returns what the
    restore printed."""
    db = str(tmp_path / "db")
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3)
    ops.mpm("grid", 1, "-origin", 0.0, 0.0, "-h", H, "-cells", 8, 4)
    ops.mpm("mode", "quasiStatic")
    ops.mpm("kinematics", kinematics)
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    ops.mpm("body", 2, "box", 2.0, 0.0, 3.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", rho2)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -g)
    M.analysis(ops)
    assert ops.mpm("analyze", 1, 0.5) == 0
    ops.mpm("debug", "packVersion", 7)
    ops.database("File", db)
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    refused, text = said(lambda: ops.restore(1) and 0)
    assert not refused, text
    M.analysis(ops)
    return text


@pytest.mark.parametrize("rho2", [1.0, 3.0], ids=["equal masses", "unequal masses"])
@pytest.mark.parametrize("kinematics", ["small", "hypo"])
def test_f4_older_pack_warns_of_what_applies(ops, tmp_path, kinematics, rho2):
    """`mpm tangent` has no effect under the small kinematics, so an older pack of that kind says nothing about it.
    The cut-off part appears when the particle masses differ, under both."""
    need(ops)
    text = restore_older_pack(ops, tmp_path, kinematics, rho2)
    assert ops.mpm("analyze", 1, 0.5) == 0
    ops.wipe()
    assert ("tangent" in text) == (kinematics == "hypo"), text
    assert ("compares weights" in text) == (rho2 != 1.0), text
    if kinematics == "hypo":
        assert "carries no tangent setting" in text and "mpm tangent reduced" in text, text
    elif rho2 == 1.0:
        assert "WARNING" not in text, text


@pytest.mark.parametrize("kinematics", ["small", "hypo"])
def test_p3_older_pack_keeps_reduced_only_if_it_used_it(ops, tmp_path, kinematics):
    """The matrix of an older pack is `reduced`. Under the small kinematics the setting had no effect, so that pack
    comes back with the default; after `mpm reset` and `mpm kinematics hypo` the run then uses the exact matrix. A
    hypo pack stays on `reduced`, and `mpm reset` keeps it."""
    need(ops)
    restore_older_pack(ops, tmp_path, kinematics, g=200.0)
    want = 1 if kinematics == "small" else 0
    at_restore = int(ops.mpm("info", "tangent"))
    assert ops.mpm("analyze", 1, 0.5) == 0
    ops.mpm("reset")
    ops.mpm("kinematics", "hypo")
    after_reset = int(ops.mpm("info", "tangent"))
    assert ops.mpm("analyze", 1, 0.5) == 0
    error = M.as_list(ops.mpm("debug", "tangentCheck", 1e-6 * H, 1e-6 * H))[0]
    ops.wipe()
    assert (at_restore, after_reset) == (want, want)
    assert error <= 1e-6 if want else error >= 1e-4, error         # the matrix that the next steps use


# --------------------------------------------------------------------------- #
#  T1 on the Drucker-Prager cone                                               #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("fbar", [0, 1], ids=["off", "fbar"])
@pytest.mark.parametrize("basis", ["gimp", "bspline2"])
@pytest.mark.parametrize("d", [2, 3], ids=["2D", "3D"])
def test_t1_drucker_prager_cone(ops, d, basis, fbar):
    """T1's gate and band for a material whose own tangent is unsymmetric and depends on the pressure. Only the finite
    trial step, as for yielding J2. No trial state may lie on the apex: the material returns 1e-3 of its elastic matrix
    there in place of the exact zero (DruckerPrager.cpp, ADR-95), so the check cannot pass on it."""
    need(ops)
    m = M.block(ops, d, basis, fbar, "dp", 1e-2, tangent="full")
    assert m["retries"] == 0 and m["level"] >= 1e-2 and m["defgrad"] >= 2e-3, m
    for eps in (1e-6 * H, 1e-7 * H):
        r = M.as_list(ops.mpm("debug", "tangentCheck", 1e-2 * H, eps))
        # the branch of the last evaluated state, the trial one: 0 elastic, 1 cone, 2 tension cut-off, 3 apex
        branch = np.array(M.as_list(ops.mpm("particleResponse", "ladrunoBranch"))).reshape(-1, 8)[:, 0]
        assert len(branch) == m["N"] and set(branch) == {0.0, 1.0}, branch
        assert (branch == 1.0).sum() >= m["N"] // 4, branch
        assert r[4] == m["N"] and r[0] <= 1e-6, ("T1", eps, r)
    ops.mpm("tangent", "reduced")
    assert M.as_list(ops.mpm("debug", "tangentCheck", 1e-2 * H, 1e-6 * H))[0] >= 1e-3      # the row can see an error
    ops.wipe()
