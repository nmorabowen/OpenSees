---
wp: WP-324
title: "A tangent check whose state sits on a flat part of a flow rule passes with a wrong derivative"
date: 2026-12-24
status: "open (method; the LadrunoHS legs are moved)"
---
### A tangent leg on a flat part of a flow rule passes with a wrong derivative
- **Bites:** a new or changed flow rule with a constant part (a limit, a plateau, a clamp). The finite-difference and dual-number legs of the harness stay green although the hand derivative of the rule is wrong.
- **Why:** on the flat part the derivative is 0 and the wrong term is never read. The legs keep their states when the rule changes, so a leg that tested the slope can end up on the plateau. LadrunoHS WP-324: with the limit sin phi_m >= sin phi / (2 - sin phi) both `ld_` legs moved onto the plateau. With half of the derivative deleted on purpose, `ladruno_hs_dual_check.cpp` still passed.
- **A second blind spot:** the shear and cap corner of LadrunoHS never reads the hand derivative. Its sensitivities come from a finite difference of the residual, or from a dual pass on the value. A leg there proves the corner, not the derivative. The shear return and the mean-cut corner (`solve_tension_corner`, modes 1 and 4) do read it.
- **Do this:** print the slope of the rule at the solution of each leg and require it to be away from 0 where the slope is what the leg is for (`G11FD ... dvds`, bar 0.05). Put one leg in every return that reads the derivative. Then delete a term of the derivative once and see the legs fail.
- **Measured (WP-324):** that deletion fails `contract_ld_shear_slope_*`, `tension_ld_m1_*` and `tension_ld_m4_*` at 6e-5 to 1.4e-4 (bar 1e-12), and none of the legs that existed before.
