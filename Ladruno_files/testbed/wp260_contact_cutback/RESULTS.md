# #1225: wall time lost to rejected steps in implicit LadrunoContact runs

Measure-first study for WP-260 (program #1156): is a contact-aware step-length cap in
the Newton line search (CCD "Divide and Truncate") worth a WP? Go needs rejected
attempts at ≳30% of wall time AND most of them starting with penetration; ≲5% means
close as `wontfix`.

**Verdict: no-go.** The rejected-attempt share is 0% in every well-posed configuration.
Where it is large, the share that starts with penetration is 0–16% of the rejected
CPU, and the cause lies elsewhere: slave nodes sitting on master-facet corner nodes
(#1227), or load control pushed past the frictional capacity.

Binary: `dist\bin` from `Ladruno_scripts\build.bat` at `8f3a83341` (Windows, MSVC +
oneAPI). Single-threaded (OMP/MKL = 1). The box was shared with ~12 other Python
workers at 100% CPU, so per-step wall time is noisy. Read the CPU and Newton-iteration
shares: in every case with rejections the three measures agree within a few points.
Windows `process_time` ticks every 15.6 ms, coarse next to the ~1 ms pound steps;
the iteration share is the load-free check.

## Reproduce
```
python Ladruno_files/testbed/wp260_contact_cutback/run.py --bin dist/bin --only pound   --out <dir>
python Ladruno_files/testbed/wp260_contact_cutback/run.py --bin dist/bin --only footing --out <dir>
python Ladruno_files/testbed/wp260_contact_cutback/study.py --bin dist/bin --model pound --pscale 10 --kn 1e9 --dt0 2e-4 --out a.json -v
```
`study.py --help` documents the instrumentation, the decks and the classes.

## Classes (first match wins; only iterates up to the divergence onset count)
CROSS: a slave open at the step start is through the master surface at some iterate.
GROW: penetration > max(2·pen0, pen0 + tol) at some iterate.
CHAT: active set flips ≥ 2 times.
DIVERGE: blow-up with none of the above first.
STALL: no blow-up (cycling or stagnating norm), in contact.
FREE: contact not involved.
"Starts with penetration" = CROSS + GROW. The divergence onset is the first norm
> 10× the running minimum. Penetration that appears after it is a symptom.

## Pound (ADR-78 P4 columns, implicit Newmark + Newton, NormDispIncr 1e-8 / 25)
| case | done | accepted | rejected | rejected wall | rejected CPU | rejected Newton its | its/accepted step (mean/max) | max pen. (accepted) | CROSS / GROW / CHAT / DIVERGE / STALL / FREE | pen-origin share of rejected CPU | replays repro |
|---|---|---|---|---|---|---|---|---|---|---|---|
| pound_p1_knauto_dt2e-4 | yes | 300 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.01 / 3 | 1.49e-02 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p1_knauto_dt1e-3 | yes | 60 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.07 / 3 | 1.45e-02 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p1_knauto_dt4e-3 | yes | 15 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.27 / 3 | 1.25e-02 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p1_kn1e9_dt2e-4 | yes | 300 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.07 / 3 | 1.53e-04 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p1_kn1e9_dt1e-3 | yes | 60 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.23 / 3 | 6.07e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p1_kn1e9_dt4e-3 | yes | 15 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.47 / 3 | 7.99e-06 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_knauto_dt2e-4 | yes | 300 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.02 / 3 | 1.23e-01 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_knauto_dt1e-3 | yes | 60 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.08 / 3 | 1.18e-01 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_knauto_dt4e-3 | yes | 15 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.07 / 3 | 1.13e-01 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_kn1e9_dt2e-4 | yes | 442 | 58 | 55.2% (0.33 s) | 51.4% (0.30 s) | 60.1% | 2.27 / 4 | 2.43e-03 | 8 / 2 / 0 / 0 / 48 / 0 | 16% | 58/58 |
| pound_p10_kn1e9_dt1e-3 | yes | 60 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.32 / 3 | 1.40e-04 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_kn1e9_dt4e-3 | yes | 15 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.13 / 3 | 5.72e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_kn1e9_dt2e-4_exact | yes | 440 | 63 | 57.1% (0.18 s) | 65.0% (0.20 s) | 62.3% | 2.26 / 5 | 3.85e-03 | 9 / 0 / 0 / 0 / 51 / 0 | 15% | 60/60 |
| pound_p10_kn1e9_dt1e-3_exact | yes | 60 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.32 / 3 | 1.40e-04 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_kn1e9_dt4e-3_exact | yes | 15 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.13 / 3 | 5.72e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| pound_p10_kn1e9_dt2e-4_inset0.01 | yes | 300 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.22 / 5 | 3.10e-03 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |

`p10` = 10× the falling body's load; `exact` = `contactTangent 1 exact`; `inset0.01`
= slaves 1 cm inside the master facet instead of on its corner nodes. Forensics
capped at 60 rejected attempts (hence 60/60 on the 63-attempt case).

## Footing (J2 soil block, elastic footing, NTS + friction μ = 0.5, LoadControl)
| case | done | accepted | rejected | rejected wall | rejected CPU | rejected Newton its | its/accepted step (mean/max) | max pen. (accepted) | CROSS / GROW / CHAT / DIVERGE / STALL / FREE | pen-origin share of rejected CPU | replays repro |
|---|---|---|---|---|---|---|---|---|---|---|---|
| footing_base | yes | 20 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.40 / 4 | 2.37e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| footing_coarse | yes | 8 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.88 / 4 | 2.37e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| footing_softkn | no (t=0.9733) | 18 | 13 | 80.5% (4.59 s) | 81.3% (4.55 s) | 86.0% | 3.06 / 9 | 1.33e-03 | 0 / 0 / 0 / 10 / 3 / 0 | 0% | 13/13 |
| footing_collapse | yes | 20 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.80 / 7 | 2.87e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| footing_base_exact | yes | 20 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 2.65 / 4 | 2.37e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| footing_softkn_off0.1 | yes | 20 | 0 | 0.0% (0.00 s) | 0.0% (0.00 s) | 0.0% | 3.10 / 4 | 1.94e-03 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |
| footing_slide | no (t=1.838) | 134 | 65 | 59.1% (57.82 s) | 59.0% (56.92 s) | 59.2% | 8.69 / 14 | 4.33e-05 | 0 / 0 / 3 / 1 / 0 / 0 | 0% | 4/4 |
| footing_slide_off0.1 | no (t=1.838) | 88 | 45 | 59.5% (39.76 s) | 59.5% (38.75 s) | 60.0% | 8.88 / 16 | 3.78e-05 | 0 / 0 / 0 / 0 / 0 / 0 | - | 0/0 |

V = 0.5·q_ult·B² held after λ = 1, then H = hfrac·V at the footing top (base/coarse/
exact 0.25, collapse 0.35, slide 0.6 > μ). `softkn` kn = 1.5e4 (≈ soil nodal stiffness)
vs 1.5e6 default; `off0.1` shifts the footing 0.1 element so its slaves no longer sit
on soil-surface nodes. `slide` forensics are sampled (first 4 rejections; each replay
re-runs ~200 attempts).
