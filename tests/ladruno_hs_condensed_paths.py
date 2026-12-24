"""Condensed stress paths (PlaneStress, PlateFiber) of LadrunoHSSmall and LadrunoHS, pinned.

The sigma_33 condensation Newton of the condensed views takes its slope from the material tangent, so a change of
the tangent alone can move these stress paths (WP-268 review m6).

`paths(ops)` runs a cyclic, non-proportional membrane strain path (partial small-strain resets every few steps) on a
PlaneStress quad and on a PlateFiber ASDShellQ4 / LayeredShell, implicit and -implex, and returns two digests of all
nodal reactions per step: a fixed weighted sum and the Euclidean norm. `paths(ops, PLAIN)` is the same with LadrunoHS.

The fixture `tests/data/ladruno_hs_condensed_pin.json` holds both sets:

    python tests/ladruno_hs_condensed_paths.py --write tests/data/ladruno_hs_condensed_pin.json <dist\\bin> hssmall|plain

  * "plain": written by the engine before WP-323 (its HS kernel is the one of origin/ladruno def96f84e). WP-323 must not
    move it.
  * "hssmall": written by the WP-323 engine. WP-323 measures the strain history in the axes of the strain increment, and
    the direction of this path turns in every step, so G_sec and with it the stress move on purpose. The two engines
    agree to round-off up to the step in brackets and then separate (largest difference, relative to the largest digest):
      PlaneStress implicit  amp 3e-4 (step 7) 0.16, 1.5e-3 (35) 0.13, 4e-3 (35) 0.096
      PlaneStress -implex   amp 3e-4 (13) 0.025, 1.5e-3 (36) 0.0034, 4e-3 not at all (1.2e-14)
      PlateFiber            the same steps and nearly the same sizes (1.5e-3 implicit: step 22, the engine before
                            WP-323 is ill-conditioned there, issue #1202)
    The mean norm of the implicit PlaneStress path falls by 11 % at amp 3e-4 and rises by 0.3 % at the other two.
    Also since WP-323 the -implex condensation uses the exact slope with a bracket (LadrunoHS::setTrialStrain); that
    alone moves the -implex paths by at most 1.1e-12.

Before WP-323 the fixture held the pre-WP-268 HSsmall paths, with two re-pinned for the tangent floor of WP-285 G07.
The implicit PlaneStress paths at amp 1.5e-3 and 4e-3 cross the tension cutoff (issue #1272).

WP-1264, WP-1368 and WP-324 do not move the two sets. These paths reach the mean cut with q inside the committed cap,
so the hardening cap of WP-1368 does not act on them. The condensation loop and the IMPL-EX update of the material, run
on a host with the kernel before and after the three changes, give the same bits on every step of the six strain
paths, with and without the small-strain overlay.
"""
import json
import math
import os
import sys

MAT = ("LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.55, 5.0, 38.0, 10.0, 112500.0, 2.0e-4,
       "-K0nc", 0.45, "-OCR", 2.0, "-sig0", 60.0)
AMPS = (3.0e-4, 1.5e-3, 4.0e-3)
NSTEP = 40
PLAIN = ("LadrunoHS",) + MAT[1:9] + MAT[11:]     # the same soil without the small-strain overlay


def _strain(amp, k):
    """Compression-biased, non-proportional cycle (tension-positive OpenSees strains).

    Biased toward compression to keep the paths out of the tension cutoff, where the sigma_33
    condensation is nearly flat (sigma_33 hardly depends on eps_33), so eps_33 and the void
    ratio drift with the element and any tangent change. A quad and a shell already disagree
    from step 8 on one engine (pre-existing, issue #1202), and a pin through it would measure
    that, not WP-268. The bias keeps only amp 3e-4 out of it: the implicit PlaneStress paths at
    amp 1.5e-3 and 4e-3 reach the tension regime from steps 9 and 7 (found in WP-285, issue
    #1272; module docstring).
    """
    exx = -amp * (2.0 + math.sin(0.31 * k))
    eyy = -0.6 * amp * (2.0 + math.sin(0.23 * k + 1.0))
    gxy = 1.2 * amp * math.cos(0.17 * k + 0.4)
    return exx, eyy, gxy


def _digest(vals):
    w = [math.sin(1.3 * i + 0.7) for i in range(len(vals))]
    return [sum(a * b for a, b in zip(w, vals)), math.sqrt(sum(v * v for v in vals))]


def _run(ops, view, implex, amp, mat):
    ops.wipe()
    shell = view == "PlateFiber"
    if shell:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
    else:
        ops.model("basic", "-ndm", 2, "-ndf", 2)
    xy = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)}
    for n, (x, y) in xy.items():
        if shell:
            ops.node(n, x, y, 0.0)
            ops.fix(n, 1, 1, 1, 1, 1, 1)
        else:
            ops.node(n, x, y)
            ops.fix(n, 1, 1)
    ops.nDMaterial(*(mat + (("-implex",) if implex else ())))
    if shell:
        ops.section("LayeredShell", 1, 3, 1, 0.1, 1, 0.1, 1, 0.1)
        ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)
    else:
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for k in range(1, NSTEP + 1):
        exx, eyy, gxy = _strain(amp, k)
        for n, (x, y) in xy.items():
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y, "-commit")
            ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y, "-commit")
        if ops.analyze(1) != 0:
            # pinned too: some legs refused mid-path on earlier engines
            out.append(["failed", k])
            break
        ops.reactions()
        ndf = 6 if shell else 2
        r = [ops.nodeReaction(n, d + 1) for n in xy for d in range(ndf)]
        out.append(_digest(r))
    ops.wipe()
    return out


def paths(ops, mat=MAT):
    res = {}
    for view in ("PlaneStress", "PlateFiber"):
        for implex in (False, True):
            for amp in AMPS:
                res[f"{view}|implex={int(implex)}|amp={amp:g}"] = _run(ops, view, implex, amp, mat)
    return res


if __name__ == "__main__":
    if len(sys.argv) != 5 or sys.argv[1] != "--write" or sys.argv[4] not in ("hssmall", "plain"):
        sys.exit("usage: ladruno_hs_condensed_paths.py --write <fixture.json> <dist\\bin> hssmall|plain")
    os.add_dll_directory(sys.argv[3])
    sys.path.insert(0, sys.argv[3])
    import opensees as _ops  # noqa: E402
    data = {}
    if os.path.exists(sys.argv[2]):
        with open(sys.argv[2], encoding="utf-8") as fh:
            data = json.load(fh)
    key = sys.argv[4]
    data[key] = {"ladrunoBuild": str(_ops.ladrunoBuild()), "paths": paths(_ops, MAT if key == "hssmall" else PLAIN)}
    with open(sys.argv[2], "w", encoding="utf-8", newline="\n") as fh:      # one path per line
        fh.write("{\n" + ",\n".join(
            f'"{k}": {{"ladrunoBuild": "{v["ladrunoBuild"]}", "paths": {{\n'
            + ",\n".join(f"{json.dumps(n)}: {json.dumps(r)}" for n, r in v["paths"].items()) + "\n}}"
            for k, v in sorted(data.items())) + "\n}\n")
    print("wrote", key, len(data[key]["paths"]), "paths")
