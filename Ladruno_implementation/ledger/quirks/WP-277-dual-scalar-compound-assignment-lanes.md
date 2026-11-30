---
wp: WP-277
title: "Dual x op= s with a scalar s: the v*0 lane term is gone, and x /= s still rounds its lanes unlike x / s"
pr: "#1211"
date: 2026-11-30
status: "resolved in WP-277"
---
### Before WP-277, `x op= s` with a scalar ran the full Dual/Dual loop

- **What it was:** `Dual` had only the member forms `operator op=(const Dual&)`. So `x *= s`,
  with `s` a `double`, built `Dual(s)` (zero lanes) and ran `d[i] = d[i]*s + v*0.0`. `x += s`
  ran `d[i] += 0.0` and `x /= s` ran `(d[i] - v*0.0)*(1/s)`. The binary forms `x + s`, `x - s`
  and `x * s` never had that term. So `x *= s` and `x = x * s` differed in two cases: a lane
  that was a signed zero (`-0.0*s + (+0.0)` is `+0.0`), and a non-finite value, where
  `inf*0 = NaN` poisoned every lane.
- **WP-277:** scalar `op=` overloads (arithmetic `s`, or the inner type of a nested Dual) drop
  the term. The value is bit for bit what it was. `x += s`, `x -= s` and `x *= s` now equal
  `x + s`, `x - s` and `x * s` bit for bit (double, float or integer `s`). A lane differs from
  the pre-WP-277 result only as a signed zero, or where the value, `s` or the resulting value
  is non-finite (`x /= 0`, or a quotient that overflows, used to give all-NaN lanes). Leg C of `tests/ladruno_dual_check.cpp`
  counts both on 83k cases and fails on any other difference. Every existing g++ dual gate suite
  prints the same bytes before and after (outputs diffed, timing lines aside).
- **The trap that remains:** `x /= s` keeps the old lane rounding `d*(1/s)`, so it is
  bit-identical to the pre-WP-277 `x /= s` on finite lanes. But `x / s` computes `d/s`, a
  different rounding in the last bit. Do not rewrite `x = x / s` as `x /= s`, or the reverse,
  in a kernel whose derivative is held bit-identical: the value is the same, the lanes are not.
- **Nested:** `v op= s` recurses, so a `Dual<N, Dual<M>>` drops the inner `v*0` terms too.
- **Aliasing (review F2):** the operand is taken by reference, so the operators COPY it first.
  Without the copy, `x *= x.d[0]` overwrote `d[0]` and then multiplied the remaining lanes and
  `v` by the new value: {2; 3, 5, 7} gave {18; 9, 45, 63} instead of {6; 9, 15, 21}. Leg K
  gates `x op= x.v` and `x op= x.d[k]`, plain and nested.
- **long double:** an arithmetic `s` is converted to `double` first, as `Dual(s)` did, so a
  `long double` operand keeps the old value. Under g++ the binary forms `x + s` with a
  `long double` compute in extended precision. MSVC has no such difference, since its
  `long double` is `double`.
