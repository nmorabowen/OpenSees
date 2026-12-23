---
title: "WP-320 — MPM: soil that opens remembers the gap"
program: "#1075 (MPM); #1339"
status: "brief and gates registered 2026-12-23, before any code"
---

# WP-320 — memory of the opening

**Why.** When particles move apart, `DruckerPrager` returns to its tension cut-off and adds the opening to the plastic
strain (`DruckerPrager.cpp`, `mEpsilon_n1_p`, the `gamma(1)` part). On the way back the material builds pressure from the
opened volume instead of closing the gap first. The body gains volume: +9.4 % to +32.4 % in V1. In an undrained saturated
column the same term turns small volume noise into effective pressure, and the column holds itself up. `LadrunoHS` and the
default SANISAND scheme fail the same one-point cycle.

With the opening remembered inside a copy of the law, V1 gave +1.5, +3.7, +4.5, +7.0 and +10.3 % at a = 0.5, 1, 2, 3
and 6. With F-bar as well it gave +1.6, +1.7, +3.0 and +4.9 % up to a = 3, and +7.5 % at a = 6 in a run that left the
grid at 5.0 s. These are measurements made before this brief, on one grid.

## 1. The choice to make first

The owner accepted a recommendation to put the memory in the engine, for two reasons: it covers every admitted soil, and
finite element users of the material see no change. Compare two forms on those reasons before writing C++:

- **E, engine:** one scalar per particle. While the gap is open the material is not fed volumetric strain.
- **M, material behind an engine switch:** the engine asks each admitted soil for a recoverable cut-off; the material
  keeps the cut-off strain apart from the plastic strain. Off by default, so finite element runs do not change.

Score each on: the one-point cycles of O1 for the four soils; whether it needs to guess that a material is at its
cut-off; dilative plasticity kept intact; the consistent tangent in mode A; the undrained u–p column; restart. Write the
comparison and the choice here. If M wins, say plainly that it departs from the recommendation and why.

## 2. Command

`mpm opening off|closed`, default `off`. `off` is bit-identical to today. `closed` is refused for a material that has no
recoverable cut-off, by name. The restart pack carries the gap; a pack without it reads as zero.

## 3. Gates, registered now

| Row | Gate |
|---|---|
| **O1 one-point cycle** | Prescribed volume cycle from p₀: open by 0.2, 1 and 5 %, then return to the same volume. Mean stress returns to p₀ within 1 % for DruckerPrager (ρ̄ 0 and ρ̄ > 0), LadrunoHS (c 0 and 10 kPa) and LadrunoSANISAND, or the material is refused by name. Fails today (9.5 MPa from 19 kPa at 5 %). |
| **O2 shear while open** | Shearing an open point gives no stress, and closing it afterwards gives p₀ within 1 %. |
| **O3 legitimate dilation** | A dilative Drucker–Prager point sheared under constant pressure keeps its plastic volume: equal to `off` within 1e-10 while the cut-off is not reached. |
| **O4 no effect in compression** | A geostatic column, the V3 footing at 4 and 8 cells, and the soil gates give the same answer with `closed` as with `off` to 1e-12 wherever the cut-off is never reached. |
| **O5 V1 volume** | a = 0.5, 1, 2 and 3 at R₀/8 with `closed` and F-bar: ΣV within ±5 % (#1339's guard). a = 6 on a grid long enough to finish: reported. a = 1 at R₀/16: within ±5 %. |
| **O6 undrained column** | The two-phase column of the review (φ 30°, sudden gravity): mean cut-off pressure falls by at least 80 % against `off`. |
| **O7 mode A** | The tangent check of `mpm debug tangentCheck` on an open, a closing and a closed point: ≤ 1e-6 away from the switch point. |
| **O8 restart** | Save with open gaps, `wipe`, restore, continue: bit-identical to the uninterrupted run, modes F and A. |
| **O9 mutant** | `GAPFORGET` (the gap is reset each step) turns O1, O2 and O5 red. |
| **O10 cost** | WP-253 regression rows with `off` unchanged; `closed` reported. |

**Run-out is not a gate here.** It still depends on numerical damping (a mild filter at a = 2 moves it from 4.3 to 2.8),
and V1's published reference includes side walls. V1's run-out needs a reference matched in friction angle, registered in
its own change. Until then V1 stays a recorded miss on run-out, whatever O5 gives.

## 4. Work split

The comparison of §1, the numpy oracle and the gate decks come first and never read the new C++. The C++ is written from
this file and the cases by another agent.
