"""WP-232m gate C5: Hertz in plane strain, a deformable cylinder on an elastic half-space, mode F.

The decks are tests/mpm_contact_cases.txt `c5_hertz_a8` (h = a/8), `c5_hertz_a16` (h = a/16, the
gated resolution) and `c5_hertz_a16_bonded` (the control, reported only): a half model, the
cylinder R = 1 (explicit `rings` particles, body 1) on a 2R x 2R half-space (body 2, geostatic
initial stress), both E = 1e7, nu = 0.3, fix ymin xy / xmin x / xmax x, gravity ramped over
0.25 s, local damping 0.8, run to 0.75 s. The cylinder's density makes its weight the Hertz load
of a/R = 0.2 (mpm_contact_reference.c5_target): P = 1.72615e5 N/m on the full cylinder.

Measured from the LAST step's pair-node dump (interface section 7) with
mpm_contact_reference.c5_measure: p(x) = sum of dp_n / (dt w) per column (w = h, h/2 on the
symmetry column), P = 2 sum p w (half model), the semi-ellipse fit for a and p0, Hertz (Johnson
section 4.3) at the measured P. The pre-registered gate is at a/16 (case file): |P/P_target - 1|
<= 0.02, |a/a_H - 1| <= 0.10, |p0/p0_H - 1| <= 0.10, and a/16's a and p0 errors below a/8's
(convergence). a/8 is REPORTED ONLY: no band is asserted on it. The FE reference
(test_ladruno_mpm_contact_c5_fe_ref.py) is a/a_H = 0.992, p0/p0_H = 1.010 on the same geometry.

Measured (engine 32b1d5cd3, this box):

| deck | P/P_target | a/a_H | p0/p0_H | wall |
|---|---|---|---|---|
| a8, contact | 0.9919 | 1.632 | 0.607 | 180 s |
| a8, bonded (particle stress, vs target Hertz) | - | 1.83 | 1.34 | 165 s |

At a/8 (reported) a is 63 % wide and p0 39 % low; equilibrium is met, the last 10 steps agree
to 5e-5. The owner's ruling (Round 3a): a gap criterion (K5') joins 232m; the band stays. Diagnosis: the multi-velocity contact acts at every node where both fields have mass, with
no gap test, so the half-space's top-row pair nodes carry pressure where the surfaces are still
0.6 h to 1.5 h apart; the profile is flat (p/p0_H 0.5 to 0.65) out to x = 1.6 a. The engaged
half-width ~ sqrt(a^2 + 2 R c h), c ~ 1.5, predicts a/a_H ~ 1.7 at a/8 and ~ 1.4 at a/16 (a
miss there too); the 0.10 band needs h <~ a/70. Secondary: on the symmetry column x = 0 the
pressure is ~0, because the K4' normal (mass gradient, no mirror mass) tilts toward x and the
xmin fix undoes the impulse's x part. The bonded control is no Hertz either: one field glues
the bodies over the same band (an edge peak 2.6 p0 at x = 1.08 a).

Round 3a diagnostics (the table above is the engine BEFORE Amendment 1, K5'):
- extraction fix: c5_measure counts corrected nodes only (flags 2, 3) and drops the ghost column
  x < 0 (GIMP padding, ~0 impulse), which the fit's |x| folded onto x = h. Re-fitting the K5'
  prototype's a/8 profile without it: a/a_H 1.059, p0/p0_H 0.944 (with it: 1.185, 0.777).
- the symmetry column x = 0 carries ~0 pressure: not extraction. Its K4' normal is nearly
  horizontal (n = (-0.999, -0.041) at y = 2.0): the one-sided mass gradient has no mirror mass,
  and with ux fixed in both fields v_rn ~ 0, so the node is flag 1 and the bodies overlap 0.14 h
  there. A spec question (zero the gradient's fixed components before section 4.6), not a test fix.
- K5''s profile alternates with period 2 h (a grid checkerboard, not particle stepping: the
  lattice is h-periodic); even-only and odd-only columns fit a/a_H 1.15 and 0.90.

PRE-REGISTERED EXTRACTION RULE (orchestrator ruling, 2026-12-04, before any engine C5 number
under Amendment 1): the column forces f_k = sum dp_n / dt are filtered with the force-conserving
[1, 2, 1]/4 filter, mirrored at the axis (mpm_contact_reference.smooth121: g_0 = f_0/2 + f_1/4,
g_1 = f_0/2 + f_1/2 + f_2/4, g_k = f_{k-1}/4 + f_k/2 + f_{k+1}/4, sum g = sum f), and the gates
use the semi-ellipse fit of the filtered profile g / w. Reported beside it, as R rows (never
gated): the unfiltered fit and the fits of the even and of the odd columns alone. P is the
unfiltered sum. The bands are unchanged.

QUASI-STATIC CRITERION K-C5s (orchestrator ruling, 2026-12-05; a set-up fix from a diagnostic,
before any further engine number; bands unchanged). Evidence: esmeralda jobs 12512/12513 on engine
2b845a566 recorded every step of the last 1000: a/8 is settled (P/Pt 0.9914 +- 0.0001, cylinder
mean vy -1.8e-4 m/s); a/16 is NOT at step 18750 (t = 0.75 s): P/Pt climbs 0.924 -> 0.938, vy
-0.0136 m/s and decaying, so its P/Pt 0.938 was read mid-settling (the engine loses no force).
The rule: run the deck's `steps`; then, while not settled, continue in blocks of 1000 steps; a
block end is settled when (i) |P/Pt(end) - P/Pt(start of block)| < 0.002 and (ii) |v_cm,y| of
the cylinder (body 1, weighted by `mpm particleData m`) < 1e-3 m/s. The deck's last 1000 steps
are the first block (P/Pt also measured at steps - 1000). Cap 3 x `steps`: a run not settled by
then FAILS C5 and says so; it is never measured unsettled. P/Pt, a and p0 are read on the dump of
the first settled block end's step (the dump recorded for that step only). The same for a/8,
a/16 and the bonded control (its P from the top row's particle stress, 2 sum p h/2); the step at
which each settled is printed. The oracle has no C5 runner (its C5 side is the extraction only).

C5b, A SECOND READING, REPORTED AND NOT A GATE (WP-319, registered 2026-12-23: after the test
author's model numbers for Amendment 3, before any engine number under it). The cylinder settles in
stages: on the author's model of the a/16 deck K-C5s holds at 0.88 to 0.92 s with P/Pt 0.964, the
cylinder then sinks again and stops near 0.985. C5 above is unchanged and is judged on its own reading.
C5b goes on with the same run until K-C5s has held at EVERY block end over at least 0.2 s of simulated
time, counted from the first to the last of those block ends (a/8: 4 block ends, 0.24 s; a/16: 6 block
ends, 0.20 s), and reads P/Pt, a and p0 at the last one. Cap 4 x `steps` (3.0 s): with no such window by
then C5b says so and gives no reading. For the convergence clause it gives the errors at a/8 and a/16 and
no verdict. Nothing in C5b can fail a test: an engine error after C5's reading, or the wall limit
LADRUNO_C5B_WALL (seconds from the start of a run, default 21600), ends C5b with that reason. The bonded
control has no contact and no C5b.

MEASURED UNDER AMENDMENT 3 (WP-319, engine 28606e7d3, Windows, 2026-12-23), P/Pt, a/a_H, p0/p0_H:

| deck | C5's reading | C5b's reading |
|---|---|---|
| a/8 | 1.014, 1.004, 0.995 at 0.99 s | 1.010, 1.005, 0.995 at 1.23 s |
| a/16 | **0.964**, 0.982, 1.009 at 0.87 s | 0.993, 1.007, 0.998 at 1.87 s |

Two clauses of C5 miss and are strict xfails with these numbers: P at a/16 (band 0.02) and the convergence
clause (errors of a and p0: 0.018 and 0.009 at a/16, 0.0045 and 0.0050 at a/8). At a/16 the cylinder sinks
in stages and K-C5s holds during each pause: P/Pt 0.964 at 0.87 s, 0.985 at 1.31 to 1.39 s, 0.993 from 1.67 s.
THE OLDER RULE PASSES BOTH CLAUSES on the same machine: 0.989, 1.010, 0.990 at a/16 (1.43 s) and 1.004, 1.026,
0.956 at a/8 (0.99 s).
Owner, 2026-12-25: the miss of P at a/16 is accepted as recorded. From the next round on, K-C5s must hold for 0.2 s
before a reading is taken; the readings and the verdict of this round do not change. The owner did not rule on the
convergence clause: its miss is recorded, and its wording is open.

Tiers: every engine case is `slow`; the settling logic runs in Zone A on made-up block ends. a/16 and
the bonded control also need LADRUNO_C5_A16=1 (about 25 min each for the deck's 0.75 s on the box of the table;
C5b's cap is four times that). Measured 2026-12-23 on a busy Windows workstation, one thread, the older
rule: a/8 to C5's reading (step 12375) 670 s, to C5b's (step 15375) 868 s; a/16 takes 0.15 s a step at the
start (0.12 s with 4 or 8 threads), so at least 1 h to 0.92 s and 1.6 h to 1.52 s.
"""
from __future__ import annotations

import json
import os
import sys
import time
import types

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import test_ladruno_mpm_contact_c0 as T0

import mpm_contact_reference as C
import mpm_reference as R

pytestmark = pytest.mark.zone_a
slow = pytest.mark.slow

RAD, E, NU, G = 1.0, 1.0e7, 0.3, 10.0
TARGET = C.c5_target(0.2, RAD, E, NU, G)
A16 = pytest.mark.skipif(not os.environ.get("LADRUNO_C5_A16"),
                         reason="a/16 is an esmeralda job: set LADRUNO_C5_A16=1")
_RUNS: dict = {}


def _expect(name, key):
    for t in T0.CASES[name]:
        if t[0] == "expect" and t[1] == key:     # expect <key> eq <value> tol <abs> <rel>
            want = float(t[3])
            return want, float(t[5]) + float(t[6]) * abs(want)
    raise KeyError((name, key))


BLOCK = 1000           # K-C5s block length (steps)
TOL_P = 0.002          # K-C5s (i): |P/Pt(block end) - P/Pt(block start)|
TOL_V = 1.0e-3         # K-C5s (ii): |v_cm,y| of the cylinder, m/s
CAP = 3                # K-C5s: a run not settled by CAP x `steps` fails C5
C5B_SPAN = 0.2         # C5b: every block end over this much simulated time is settled (s)
C5B_CAP = 4            # C5b's own cap, x `steps`
C5B_WALL = float(os.environ.get("LADRUNO_C5B_WALL", "21600"))    # C5b only: seconds of wall time
READ = ("P_ratio", "a_ratio", "p0_ratio")


def settle(prev, advance, steps, dt, c5b=True, wall=lambda: 0.0):
    """K-C5s and C5b on one run. `prev` holds the measures at `steps` - BLOCK, `advance()` runs one block
    and returns those at its end. The result is C5's: the measures of the first settled block end, or of
    the last one inside CAP x `steps` with `settled` False. With `c5b` the run then goes on, and the
    entry "c5b" holds the second reading (module docstring); it changes nothing in C5's."""
    step, hist, out, first = steps - BLOCK, [], None, None
    while True:
        try:
            cur = advance()
        except Exception as exc:
            if out is None:
                raise
            why = f"engine error after step {step}: {exc}"
            break
        step += BLOCK
        settled = abs(cur["P_ratio"] - prev["P_ratio"]) < TOL_P and abs(cur["vcm_y"]) < TOL_V
        prev = cur
        hist.append((step, round(cur["P_ratio"], 5), round(cur["vcm_y"], 6)))
        if out is None and (settled or step + BLOCK > CAP * steps):
            out = dict(cur, settled=settled, settled_step=step if settled else None, last_step=step,
                       blocks=list(hist))
            if not c5b:
                return out
        first = (first or step) if settled else None
        if first and (step - first) * dt >= C5B_SPAN * (1.0 - 1e-9):
            out["c5b"] = dict(cur, held=True, window=(first, step), t=step * dt, blocks=hist)
            return out
        if step + BLOCK > C5B_CAP * steps:
            why = f"no window of {C5B_SPAN} s by the cap {C5B_CAP} x steps"
            break
        if out is not None and wall() > C5B_WALL:
            why = f"wall limit of {C5B_WALL:.0f} s"
            break
    out["c5b"] = {"held": False, "why": why, "blocks": hist}
    return out


def run_c5(name):
    """One deck through the documented commands, run to the quasi-static criterion K-C5s (module
    docstring): the deck's `steps`, then blocks of BLOCK steps until a block end is settled, at
    most 3 x `steps`; the measures are those of the first settled block end's step. The contact decks
    then go on for C5b."""
    if name in _RUNS:
        return _RUNS[name]
    t0 = time.monotonic()
    ops = T0._ops()
    H, c = T0._harness_case(name)
    for cmd, args in T0._ordered(H.setup_commands(c)):
        getattr(ops, cmd)(*H._py_args(args))
    rows = [t for t in T0.CASES[name] if t[0] == "contact"]
    # WP-232m ready-flip: no try/skip here -- a broken `mpm contact` must fail the gate, not skip it
    for t in rows:
        ops.mpm("contact", int(t[1]), int(t[2]), "-mu", float(t[3]))
    lines = C.expand_rings(T0.CASES[name])
    grid = R.Grid([float(v) for v in R._get(lines, "origin")], float(R._get(lines, "h")[0]),
                  [int(v) for v in R._get(lines, "cells")])
    nd, dt, steps = c["ndm"], c["dt"], c["steps"]
    body = np.array(T0._flat(ops.mpm("particleData", "body"))).astype(int)
    m = np.array(T0._flat(ops.mpm("particleData", "m")))          # the documented mass query
    X0 = np.array(T0._flat(ops.mpm("particleData", "x"))).reshape(-1, nd)
    cyl = body == 1
    M1 = float(np.sum(m[cyl]))

    def vcm_y():
        v = np.array(T0._flat(ops.mpm("particleData", "v"))).reshape(-1, nd)
        return float(np.sum(m[cyl] * v[cyl, 1]) / M1)

    def measure_step():
        """Advance ONE step and measure on it (the dump recorded for that step only)."""
        if rows:
            ops.mpm("debug", "contact", "record", "on")
        ops.mpm("analyze", 1, dt)
        if rows:
            nodes = np.array(T0._flat(ops.mpm("debug", "contact", "nodes"))).reshape(-1, 13 + 9 * nd)
            ops.mpm("debug", "contact", "record", "off")
            r = C.c5_measure(list(nodes), grid, dt, RAD, E, NU, E, NU)
            out = {"P_ratio": r["P"] / TARGET["P"], "a_ratio": r["a_ratio"], "p0_ratio": r["p0_ratio"]}
            # R rows, reported beside the gate (never gated): unfiltered, even and odd columns
            out.update({k: r[k] for k in ("a_raw_ratio", "p0_raw_ratio", "a_even_ratio",
                                           "p0_even_ratio", "a_odd_ratio", "p0_odd_ratio") if k in r})
        else:
            # the bonded control: no dump; the half-space top row's particle stress, its load
            # P = 2 sum p (h/2) over x >= 0 (the particles' tributary, half model)
            x = np.array(T0._flat(ops.mpm("particleData", "x"))).reshape(-1, nd)
            sig = np.array(T0._flat(ops.mpm("particleData", "sig"))).reshape(-1, 3)
            eng = types.SimpleNamespace(X0=X0, body=body, x=x, sig=sig,
                                        lp=np.full((len(body), nd), grid.h / 4))
            xs, p = C.particle_pressure(eng, 2, 2.0, 1000.0, G)
            keep = xs >= 0.0
            wq = np.full(int(keep.sum()), grid.h / 2)
            a, p0, _rms = C.fit_semi_ellipse(xs[keep], p[keep], wq)
            out = {"P_ratio": 2.0 * float(np.sum(p[keep] * wq)) / TARGET["P"],
                   "a_ratio": a / TARGET["a"], "p0_ratio": p0 / TARGET["p0"]}
        out["vcm_y"] = vcm_y()
        return out

    # the deck's last BLOCK steps are the first block: measure at steps - BLOCK and at steps
    def block():
        ops.mpm("analyze", BLOCK - 1, dt)
        return measure_step()

    ops.mpm("analyze", steps - BLOCK - 1, dt)
    out = settle(measure_step(), block, steps, dt, c5b=bool(rows), wall=lambda: time.monotonic() - t0)
    out["wall_s"] = round(time.monotonic() - t0)
    print(name, out)
    _RUNS[name] = out
    return out


def _settled(name, r):
    assert r["settled"], (f"{name}: NOT quasi-static by the cap 3 x steps (K-C5s), last block end "
                          f"{r['last_step']}: {r['blocks']}; C5 fails, nothing measured")


def test_settling_logic_of_c5_and_c5b():
    """K-C5s and C5b on made-up block ends (P/Pt, v), no engine: `steps` 10 blocks, so C5's cap is block 30
    and C5b's block 40; dt gives 0.04 s a block, so C5b's window has 6 block ends."""
    def run(ends, **kw):
        it = iter([(0.90, 0.0), *ends])
        nxt = lambda: dict(zip(("P_ratio", "vcm_y"), next(it)))  # noqa: E731
        return settle(nxt(), nxt, 10 * BLOCK, 4.0e-5, **kw)

    # settles in two stages: C5 reads the first, C5b the end of the first 0.2 s without a break
    two = [(0.95, -0.01), (0.964, -2e-3), (0.9645, -5e-4), (0.975, -4e-3)] + [(0.985 + 1e-4 * k, 0.0) for k in range(9)]
    r = run(two)
    assert (r["settled"], r["settled_step"], r["P_ratio"]) == (True, 12 * BLOCK, 0.9645)
    assert r["blocks"][-1][0] == r["last_step"] == 12 * BLOCK
    b = r["c5b"]                                             # block 14 moves by 0.01: the window is 15 to 20
    assert (b["held"], b["window"], b["P_ratio"]) == (True, (15 * BLOCK, 20 * BLOCK), 0.985 + 6e-4)
    only = run(two, c5b=False)
    assert "c5b" not in only and only == {k: v for k, v in r.items() if k != "c5b"}
    # a velocity above the limit at one block end breaks the window, P/Pt alone is not enough
    slip = [(0.985, 0.0)] * 5 + [(0.985, 2e-3)] + [(0.985, 0.0)] * 8
    assert run(slip)["c5b"]["window"] == (16 * BLOCK, 21 * BLOCK)
    # never settled: C5 stops at its cap and fails, C5b at its own; a window after C5's cap does not help C5
    never = [(0.95 - 0.05 * (k % 2), 0.0) for k in range(31)]
    r = run(never)
    assert not r["settled"] and r["settled_step"] is None and r["last_step"] == 30 * BLOCK
    assert not r["c5b"]["held"] and r["c5b"]["blocks"][-1][0] == 40 * BLOCK
    r = run(never[:21] + [(0.985, 0.0)] * 8)
    assert not r["settled"] and r["last_step"] == 30 * BLOCK and r["c5b"]["window"] == (32 * BLOCK, 37 * BLOCK)
    # the run ends early after C5's reading (here: no more block ends; the wall limit): C5 keeps its reading
    for r in (run(two[:5]), run(two, wall=lambda: C5B_WALL + 1.0)):
        assert r["settled_step"] == 12 * BLOCK and r["P_ratio"] == 0.9645 and not r["c5b"]["held"], r
    with pytest.raises(StopIteration):                       # before it, the error is C5's
        run(two[:2])


@slow
def test_c5_a8_reported():
    """Reported only: a/8 is the convergence baseline of the a/16 gate, no band."""
    r = run_c5("c5_hertz_a8")
    _settled("c5_hertz_a8", r)
    assert all(np.isfinite(r[k]) for k in READ), r


def _miss(text):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason="a recorded miss (WP-319, engine 28606e7d3): " + text)


@slow
@A16
@pytest.mark.parametrize("key", [
    pytest.param("P_ratio", marks=_miss("P/Pt 0.964 at the first settled block end, 0.87 s, band 0.02; 0.993 at 1.87 s; the older rule reads 0.989 at 1.43 s")),
    "a_ratio", "p0_ratio"])
def test_c5_a16(key):
    """The three registered bands at a/16, each on its own; a run that never settles fails a and p0."""
    r = run_c5("c5_hertz_a16")
    _settled("c5_hertz_a16", r)
    want, band = _expect("c5_hertz_a16", "c5_" + key)
    assert abs(r[key] - want) <= band, f"{key} = {r[key]:.4f}, band {band}"


@slow
@A16
@_miss("the errors of a and p0 are 0.018 and 0.009 at a/16, 0.0045 and 0.0050 at a/8; the older rule meets it")
def test_c5_converges_from_a8_to_a16():
    """The registered convergence clause: both errors at a/16 below those at a/8."""
    r8, r16 = run_c5("c5_hertz_a8"), run_c5("c5_hertz_a16")
    assert abs(r16["a_ratio"] - 1.0) < abs(r8["a_ratio"] - 1.0)
    assert abs(r16["p0_ratio"] - 1.0) < abs(r8["p0_ratio"] - 1.0)


@slow
@pytest.mark.parametrize("name", ["c5_hertz_a8", pytest.param("c5_hertz_a16", marks=A16)])
def test_c5b_reported(name, request):
    """C5's reading and C5b's side by side, each with its errors; no band and no verdict. The numbers are
    printed and stored as properties in the junit file."""
    r = run_c5(name)
    for tag, q in (("C5", r), ("C5b", r["c5b"])):
        row = ({k: round(q[k], 5) for k in READ} | {"err_" + k: round(abs(q[k] - 1.0), 5) for k in READ}
               if q.get("settled", q.get("held")) else {"no reading": q.get("why", "not settled by K-C5s's cap")})
        row["steps"] = q["window"] if "window" in q else q.get("settled_step")
        print(f"\n{tag} {name}: {row}; last block ends {q['blocks'][-6:]}")
        request.node.user_properties.append((f"{tag} {name}", json.dumps(row)))


@slow
@A16
def test_c5_a16_bonded_control_reported():
    """Reported only (clarification A9): the particle-stress pressure of the bonded deck."""
    r = run_c5("c5_hertz_a16_bonded")
    _settled("c5_hertz_a16_bonded", r)
    assert np.isfinite(r["a_ratio"]) and np.isfinite(r["p0_ratio"])
