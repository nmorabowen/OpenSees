"""WP-232n, gate N11: which tests each seam mutant must turn red.

    py -3.12 tests/mpm_seam_mutants.py <SLUG>       PYTHONPATH = the mutant build's opensees.pyd
    py -3.12 tests/mpm_seam_mutants.py              the same, the slug read from the build

A mutant is a build with -DLADRUNO_MUTATE_FAMILY=MPM -DLADRUNO_MUTATE_MODE=<SLUG>
(tests/mpm_seam_interface.md 13.5). `red` is the registered row of the plan's section 3: every test
there must FAIL. `green` must PASS on the same build: it shows that the red comes from the mutation
and not from a broken build. Everything else is collateral and only listed. Exit 0: killed as
registered; 1: not; 2: this build is not that mutant.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = "test_ladruno_mpm_seam.py"

MUTANTS = {
    # g carries the whole FE displacement from the second step on: the ties pull the block back
    # by about Delta per step, against a band of 1e-10 h.
    "SEAMNOG0": {"gate": "N7", "red": ["test_n7_rigid_translation"],
                 "green": ["test_n0_oracle_cases", "test_n0_closed_form_example_a", "test_n9_command_refusals"]},
    # No grid row of P: clause 1 reads -(0) against the FE side; clause 2 misses the footing's
    # weight, 0.7 % of the total, without reading the seam's own report. K still has the grid rows, so
    # Newton stops at the first step; with a fixed iteration count the two clauses judge the run.
    "SEAMONESIDE": {"gate": "N6", "red": ["test_n6_support_reactions_carry_the_weight"],
                    "green": ["test_k_auto_example_f", "test_n9_command_refusals"]},
    # N = S' unnormalised: only a tie that dropped a node can see it (its sum is 0.70 to 0.88).
    "SEAMRAWS": {"gate": "N0", "red": ["test_n0_example_b_dropped_node", "test_n0_oracle_cases[n0i_linear_2d_drop]",
                                       "test_n0_oracle_cases[n0i_gimp_2d_drop]",
                                       "test_n0_oracle_cases[n0i_bspline2_2d_drop]",
                                       "test_n0_oracle_cases[n0i_linear_3d_drop]",
                                       "test_n0_oracle_cases[n0ib_beam3d_gimp_drop]"],
                 "green": ["test_n0_closed_form_example_a", "test_n0_oracle_cases[n0i_linear_2d]",
                           "test_n0_oracle_cases[n0ib_beam3d_bspline3]", "test_n9_command_refusals"]},
    # s starts at the FE node's displacement at birth: the first tie force is 1e8 bands. A row present
    # from the start is born at u = 0, so only a test that births one later can see it.
    "SEAMBORNREF": {"gate": "N13", "red": ["test_n13_born_after_a_stage", "test_n0_row_born_on_a_displaced_node"],
                    "green": ["test_n0_oracle_cases", "test_n0_coupled_steps_against_the_oracle",
                              "test_n9_command_refusals"]},
}


def judge(slug: str, outcome: dict) -> tuple[bool, list[str]]:
    """outcome: {test id without the file: "passed" | "failed" | ...}. A name without [..] stands for all
    its parametrisations. Each registered red must fail in every one of them."""
    ok, lines = True, []
    for want, names in (("failed", MUTANTS[slug]["red"]), ("passed", MUTANTS[slug]["green"])):
        for name in names:
            got = {k: v for k, v in outcome.items() if k == name or k.split("[")[0] == name}
            good = bool(got) and all(v == want for v in got.values())
            ok &= good
            bad = [f"{k}: {v}" for k, v in got.items() if v != want] or (["not run"] if not got else [])
            lines.append(f"{'ok  ' if good else 'MISS'} must be {want}: {name} ({len(got)})"
                         + ("" if good else "  <- " + "; ".join(bad)))
    named = {n for row in ("red", "green") for n in MUTANTS[slug][row]}
    extra = sorted(k for k, v in outcome.items() if v == "failed" and k not in named
                   and k.split("[")[0] not in named)
    return ok, lines + [f"collateral reds: {len(extra)}"] + ["  " + k for k in extra]


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    import opensees
    built = str(opensees.ladrunoMutation())
    slug = argv[0].upper() if argv else next((s for s in MUTANTS if s in built), "")
    if slug not in MUTANTS or slug not in built:
        print(f"this build reports ladrunoMutation() = {built!r}, not {slug or 'a seam mutant'}", file=sys.stderr)
        return 2
    env = {**os.environ, "LADRUNO_REQUIRE_SEAM": "1"}
    out = subprocess.run([sys.executable, "-m", "pytest", str(HERE / FILE), "-v", "--tb=no", "-p", "no:cacheprovider"],
                         env=env, cwd=str(HERE.parent), capture_output=True, text=True, timeout=1800).stdout
    outcome = {m[1]: m[2].lower() for m in
               re.finditer(r"::(\S+)\s+(PASSED|FAILED|ERROR|SKIPPED|XFAIL|XPASS)", out)}
    ok, lines = judge(slug, outcome)
    print(f"{slug} -> {MUTANTS[slug]['gate']} ({built})", *lines, sep="\n")
    print("killed as registered" if ok else "NOT killed as registered")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
