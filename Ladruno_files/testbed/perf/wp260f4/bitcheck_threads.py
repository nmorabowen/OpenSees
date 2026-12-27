"""WP-260f4 bit-identity across thread counts, on the WP-260 harness decks.

The WP-260f `bitcheck.py` compared two builds at one thread count. WP-260f4 changes which thread
runs an element (the chunk), so the claim to check is: one build gives the same bits at every
thread count. Per (deck, threads) a child process builds the deck at `size`, runs it, and hashes
every node displacement and every element force as float.hex (the WP-260f hash). MKL is pinned to
one thread in every child (quirk WP-260f MKL dgesv: a threaded MKL changes the serial run's dense
solves), so only the element loops vary. With a second build directory each thread count is also
compared across the two builds.

Usage: python bitcheck_threads.py <harness dir> <pyd dir> [<pyd dir B>] [--decks a,b] [--threads 1,2,4,8]
       [--size smoke]
"""
import argparse, hashlib, json, os, subprocess, sys


def child(harness, pyd_dir, deck, size, threads):
    if hasattr(os, "add_dll_directory"):      # Windows only
        os.add_dll_directory(pyd_dir)
    sys.path.insert(0, pyd_dir)
    sys.path.insert(0, harness)
    import decks
    import opensees as ops
    build = str(ops.ladrunoBuild()).strip()
    ops.ladrunoThreads(int(threads))
    cfg = decks.DECKS[deck](ops, size=size, h5drm_path=None)
    k = cfg["nsteps"] + 1
    rc = ops.analyze(k, cfg["dt"]) if cfg["kind"] == "Transient" else ops.analyze(k)
    h = hashlib.sha256()
    for n in sorted(ops.getNodeTags()):
        h.update(("n%d:" % n + ",".join(float(v).hex() for v in ops.nodeDisp(n))).encode())
    for e in sorted(ops.getEleTags()):
        h.update(("e%d:" % e + ",".join(float(v).hex() for v in ops.eleResponse(e, "forces"))).encode())
    print(json.dumps({"build": build[:9], "rc": rc, "hash": h.hexdigest()[:16],
                      "nodes": len(ops.getNodeTags()), "eles": len(ops.getEleTags())}))


def run(harness, pyd, deck, size, threads):
    env = dict(os.environ, OMP_NUM_THREADS=threads, MKL_NUM_THREADS="1",
               LADRUNO_OPENSEES_QUIET="1")
    cp = subprocess.run([sys.executable, __file__, "--child", harness, pyd, deck, size, threads],
                        env=env, capture_output=True, text=True)
    line = [l for l in cp.stdout.splitlines() if l.startswith("{")]
    if not line:
        return {"err": (cp.stderr or cp.stdout)[-400:]}
    r = json.loads(line[-1])
    # the announce lines say whether the loops really threaded (stderr: opserr)
    r["threaded"] = "THREADED on %s threads" % threads in cp.stderr
    return r


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        return child(*sys.argv[2:7])
    ap = argparse.ArgumentParser()
    ap.add_argument("harness")
    ap.add_argument("pyd", nargs="+")
    ap.add_argument("--decks", default="d1a_brick_sanisand,d1b_brick_concrete3d,"
                                       "d3c_explicit_sms_cons,d5_mcft_2cld12")
    ap.add_argument("--threads", default="1,2,4,8")
    ap.add_argument("--size", default="smoke")
    a = ap.parse_args()
    bad = 0
    for deck in a.decks.split(","):
        ref = None
        for threads in a.threads.split(","):
            res = [run(a.harness, p, deck, a.size, threads) for p in a.pyd]
            ok = all("hash" in r and r["rc"] == 0 for r in res)
            ok = ok and len({r["hash"] for r in res}) == 1
            if ok and ref is None:
                ref = res[0]["hash"]
            ok = ok and res[0]["hash"] == ref
            bad += not ok
            print(f"{deck:24s} {threads:>2s}T  {'IDENTICAL' if ok else 'DIFFERENT'}  "
                  + "  ".join(json.dumps(r) for r in res), flush=True)
    print("ALL_IDENTICAL" if not bad else f"MISMATCHES {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main() or 0)
