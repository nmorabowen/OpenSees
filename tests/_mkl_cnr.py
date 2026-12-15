"""Run a deck in a child process with oneMKL pinned to its reproducible path.

A dense ``system FullGeneral`` + ``KrylovNewton`` solve goes through MKL
LAPACK (``dgesv`` / the Krylov least squares). Without Conditional Numerical
Reproducibility, MKL picks a kernel per CPU (AVX2, AVX-512, ...) and its last
bits also depend on buffer alignment, so the SAME physics gives different
bits on different machines, MKL versions, or even two builds of one source
tree. A path-dependent multi-yield model (PDMY) amplifies those bits into a
different response: on the 2026-12 nmb box the PDMY02 deck stopped at step
79 instead of running 100.

``MKL_CBWR=COMPATIBLE`` fixes the kernel and makes results independent of
alignment. MKL reads it once, at its first call, so it cannot be set inside a
pytest process that may already have called MKL: the byte-identity and
crossing-step gates run their decks in a child interpreter with it set.
"""
import json
import os
import subprocess
import sys

CNR = "COMPATIBLE"


def pinned_env():
    env = dict(os.environ)
    env["MKL_CBWR"] = CNR
    env["LADRUNO_OPENSEES_QUIET"] = "1"
    return env


def run_child(args, timeout=300.0, check=True):
    """Run ``args`` with the pinned env; return (parsed RESULT json, output)."""
    r = subprocess.run(args, capture_output=True, text=True, timeout=timeout,
                       stdin=subprocess.DEVNULL, env=pinned_env(), check=False)
    out = (r.stdout or "") + (r.stderr or "")
    line = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
    if check:
        assert r.returncode == 0 and line, out[-3000:]
    return (json.loads(line[-1][7:]) if line else None), out


def python_child(script, *argv, timeout=300.0, check=True):
    return run_child([sys.executable, "-S", str(script), *map(str, argv)],
                     timeout=timeout, check=check)


def from_hex(res):
    """Inverse of the decks' ``to_hex``: lossless floats back."""
    return {"n": res["n"],
            "stress": [[float.fromhex(v) for v in row] for row in res["stress"]],
            "strain": [[float.fromhex(v) for v in row] for row in res["strain"]]}
