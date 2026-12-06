"""WP-260 #1225 matrix driver: every case of study.py in its own process, one at a time.

    python Ladruno_files/testbed/wp260_contact_cutback/run.py --bin dist/bin [--only pound|footing]

Writes <out>/<case>.json (full record) and <out>/RESULTS.md (the tables). Cases run
serially, single-threaded (OMP/MKL = 1), so CPU time per attempt is comparable
even on a busy machine; wall time is reported too but is only as good as the box.
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import study  # noqa: E402

POUND = []
for _ps in (1.0, 10.0):
    for _kn in ("auto", "1e9"):
        for _dt in ("2e-4", "1e-3", "4e-3"):
            _a = ["--model", "pound", "--dt0", _dt, "--pscale", str(_ps)]
            if _kn != "auto":
                _a += ["--kn", _kn]
            POUND.append(("pound_p%g_kn%s_dt%s" % (_ps, _kn, _dt), _a))
for _dt in ("2e-4", "1e-3", "4e-3"):   # the stiff/fast family again, consistent NTS tangent
    POUND.append(("pound_p10_kn1e9_dt%s_exact" % _dt,
                  ["--model", "pound", "--dt0", _dt, "--pscale", "10", "--kn", "1e9", "--exact-tangent"]))
# slaves 1 cm inside the master facet instead of on its corner nodes (#1227)
POUND.append(("pound_p10_kn1e9_dt2e-4_inset0.01",
              ["--model", "pound", "--dt0", "2e-4", "--pscale", "10", "--kn", "1e9", "--inset", "0.01"]))

FOOTING = [
    ("footing_base", ["--model", "footing", "--hfrac", "0.25"]),
    ("footing_coarse", ["--model", "footing", "--hfrac", "0.25", "--dlam0", "0.25"]),
    ("footing_softkn", ["--model", "footing", "--hfrac", "0.25", "--kn", "1.5e4"]),
    ("footing_collapse", ["--model", "footing", "--hfrac", "0.35"]),
    ("footing_base_exact", ["--model", "footing", "--hfrac", "0.25", "--exact-tangent"]),
    ("footing_softkn_off0.1", ["--model", "footing", "--hfrac", "0.25", "--kn", "1.5e4", "--offset", "0.1"]),
    # H = 0.6 V > mu V: load control past the frictional sliding capacity (forensics sampled)
    # (each replay re-runs ~200 attempts here, so 4 sampled rejections, timing only for the twin)
    ("footing_slide", ["--model", "footing", "--hfrac", "0.6", "--max-rejected", "4", "--kcap", "6"]),
    ("footing_slide_off0.1", ["--model", "footing", "--hfrac", "0.6", "--offset", "0.1", "--no-forensics"]),
]


def reclassify(js):
    """Re-run the classifier on a saved record (the trajectories and norms are in it),
    so a classifier change does not need the expensive forensic replays again."""
    d = json.load(open(js))
    s = d["summary"]
    tol = s.get("tol_pen")
    if tol is None:   # records written before tol_pen was saved
        a = s["args"]
        tol = 0.1 * 5.0e-3 if a["model"] == "pound" else 0.02 * 4.0 / a["nel"]
    rej = [r for r in d["rejected"] if "traj" in r]
    for r in rej:
        r["kdiv"] = study.divergence_onset(r["norms"])
        r["class"] = study.classify(r["traj"], tol, r["norms"])
        r["overshoot"] = study.overshoot(r["traj"], r["norms"])
    run = {"accepted": d["accepted"], "rejected": d["rejected"], "wall_total": s["wall_total_s"],
           "t_reached": s["t_reached"], "finished": s["finished"]}
    s2 = study.summarize(run, rej)
    s2["replay_reproduced"] = sum(1 for r in rej if r.get("repro"))
    s2["accepted_only_replay_reproduced"] = sum(1 for r in rej if r.get("accepted_only_repro"))
    ov = [r["overshoot"] for r in rej if r.get("overshoot")]
    s2["overshoot_max"] = max(ov) if ov else None
    s2["args"], s2["tol_pen"] = s["args"], tol
    return s2


def table(rows):
    h = ("| case | done | accepted | rejected | rejected wall | rejected CPU | rejected Newton its"
         " | its/accepted step (mean/max) | max pen. (accepted) | CROSS / GROW / CHAT / DIVERGE / STALL / FREE"
         " | pen-origin share of rejected CPU | replays repro |")
    out = [h, "|" + "---|" * 12]
    for name, s in rows:
        c = s["class_counts"]
        cc = s.get("class_cpu_s", {})
        tot = sum(cc.values())
        pen = (cc.get("CROSS", 0.0) + cc.get("GROW", 0.0)) / tot if tot > 0 else 0.0
        out.append("| %s | %s | %d | %d | %.1f%% (%.2f s) | %.1f%% (%.2f s) | %.1f%% | %.2f / %d | %.2e"
                   " | %d / %d / %d / %d / %d / %d | %s | %d/%d |" % (
            name, "yes" if s["finished"] else "no (t=%.4g)" % s["t_reached"],
            s["n_accepted"], s["n_rejected"],
            100 * s["rejected_frac_of_analyze"], s["wall_rejected_s"],
            100 * s["rejected_cpu_frac"], s["cpu_rejected_s"],
            100 * s["rejected_iter_frac"],
            s["newton_iters_accepted_mean"], s["newton_iters_accepted_max"],
            s["max_pen_accepted"],
            c.get("CROSS", 0), c.get("GROW", 0), c.get("CHAT", 0), c.get("DIVERGE", 0),
            c.get("STALL", 0), c.get("FREE", 0),
            ("%.0f%%" % (100 * pen)) if tot > 0 else "-",
            s.get("replay_reproduced", 0), s["classified"]))
    return "\n".join(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bin", required=True)
    p.add_argument("--out", default=os.path.join(HERE, "_out"))
    p.add_argument("--only", choices=["pound", "footing"])
    p.add_argument("--case", action="append", help="run only these case names (repeatable)")
    p.add_argument("--reclass", action="store_true",
                   help="no runs: rebuild RESULTS.md from the JSON records already in --out")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cases = (POUND if a.only != "footing" else []) + (FOOTING if a.only != "pound" else [])
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", LADRUNO_OPENSEES_QUIET="1")
    rows = []
    for name, args in cases:
        js = os.path.join(a.out, name + ".json")
        if a.reclass or (a.case and name not in a.case):
            if os.path.exists(js):
                rows.append((name, reclassify(js)))
            continue
        t0 = time.time()
        r = subprocess.run([sys.executable, "-u", os.path.join(HERE, "study.py"), "--bin", a.bin,
                            "--out", js, "-v"] + args, stdin=subprocess.DEVNULL,
                           capture_output=True, text=True, env=env, encoding="utf-8", errors="replace")
        with open(os.path.join(a.out, name + ".log"), "w", encoding="utf-8") as f:
            f.write(r.stdout + "\n--- stderr ---\n" + r.stderr)
        if r.returncode != 0 or not os.path.exists(js):
            print("%-34s FAILED rc=%d (see %s.log)" % (name, r.returncode, name), flush=True)
            continue
        s = reclassify(js)
        rows.append((name, s))
        print("%-34s %5.0fs  rej=%d  cpu%%=%.1f  its%%=%.1f  %s" % (
            name, time.time() - t0, s["n_rejected"], 100 * s["rejected_cpu_frac"],
            100 * s["rejected_iter_frac"], s["class_counts"]), flush=True)
    md = os.path.join(a.out, "RESULTS.md")
    with open(md, "w", encoding="utf-8") as f:
        f.write("# WP-260 #1225 contact cutback study\n\nbinary: `%s`\n\n" % os.path.abspath(a.bin))
        f.write(table(rows) + "\n")
    print(table(rows))


if __name__ == "__main__":
    main()
