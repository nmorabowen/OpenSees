---
wp: WP-273
title: "Dual lanes never mix: a pass over a subset of the directions returns those columns bit for bit"
pr: "#1206"
date: 2026-11-29
status: "resolved in WP-273"
---
### Seeding only the directions that carry equations changes no assembled number

- **What holds:** every LadrunoDual operation computes lane k from lane k of its operands and
  the values only (`r.d[k] = a.d[k]*b.v + a.v*b.d[k]`, and so on). So a `Dual<M>` pass seeded
  along a subset of the directions returns, in lane j, the bits the full `Dual<N>` pass returns
  in that direction's lane. A tangent column for a dof with a negative equation number never
  reaches the SOE (every `addA` skips it), so it need not be computed at all.
- **Used by WP-273:** `LadrunoMortarKernel::pairNormalTangent(..., eqn)` seeds only the columns
  with `eqn >= 0` and runs on `Dual<12>` when at most 12 are live (a fixed master, as in the
  WP-270 deck: 12 of 24). `LadrunoContactFE::addMortarTang` passes `myID`. Leg M of
  `tests/ladruno_dual_perf_check.cpp` checks the live columns bit for bit against the
  all-direction pass on 600 random pairs. Measured: 48 → 23 µs per quad-quad pair.
- **Where it does not apply:** a decision that reads the whole derivative. SANISAND's
  conditioning cap compares the Frobenius norm of the full 6x6 dual tangent with ‖Ce‖, so a
  plane-strain `Dual<3>` pass (only εxx, εyy, γxy vary) would change which updates are capped.
  Not done; it would need the owner to accept a plane-strain-block cap.
- **Caution:** a constrained dof under the Penalty or Lagrange handler HAS an equation number,
  so nothing is skipped there; only the plain/transformation handlers' −1 entries are.
