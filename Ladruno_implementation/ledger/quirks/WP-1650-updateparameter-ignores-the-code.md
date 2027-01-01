---
wp: WP-1650
title: "updateParameter ignores the code an object returns; an object that refuses a value returns LADRUNO_PARAMETER_REFUSED"
date: 2026-12-28
pr: "#1658"
---
### `updateParameter` ignores the code an object returns

- **Bites:** an object whose `updateParameter` returns -1 to refuse a value. The command succeeds, and the parameter
  shows the new value.
- **Why:** `Parameter::update` adds the codes up and the commands drop the sum. Turning every negative code into an error
  would break scripts: most of the classes with an `updateParameter` return -1 for an id they do not know, and some take
  a name and then answer its update with -1 (`HystereticPoly tol`).
- **Fix (#1650):** return `LADRUNO_PARAMETER_REFUSED` (`Parameter.h`), keep the old value and print why. The code passes
  through `Parameter`, `RVParameter`, `Domain` and `PartitionedDomain` unchanged, the parameter gets its old value back,
  and `updateParameter` (Python and Tcl), FOSM, importance sampling, the design point search and the finite difference
  gradient and Hessian stop. Do not add it to other codes: it is `INT_MIN`.
- **Limit:** a parameter with several objects of which only some refuse is not undone in the others. The loads of one
  parameter name all judge the value alike, so they agree.
- **OpenSeesSP on several ranks:** update before the first `analyze`. On 3 ranks an update of `aOverL` after it returned
  without an error and did not reach the load.
- **A pair of parameters** (`aOverL`, `bOverL`) is updated one at a time and can be reversed in between. Judge the pair
  where it is used, not in `updateParameter`.
