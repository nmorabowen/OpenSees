---
wp: WP-274
title: "setParameter discarded every updateParameter result, ran only with a selector in classic Tcl, and lost the name without one in the DL engines"
pr: "#1207"
date: 2026-11-30
status: "fixed-by WP-274"
---
### `setParameter -val ... <name>` returns OK although the object refused the value (or although nothing was set at all)

- **Bites:** anyone who relies on `setParameter` to fail when a value is rejected — a runtime
  switch (WP-274), a staged-analysis knob, a DDM parameter edit. Issue #1204 is the same defect on
  the `parameter` / `addToParameter` path.
- **Why (vanilla, three separate holes):**
  - DL `OPS_setParameter` (`SRC/interpreter/OpenSeesParameterCommands.cpp`) and the classic-Tcl
    `setParameter` (`SRC/tcl/commands.cpp`, a SEPARATE implementation: fixing one leaves the other)
    both built a transient `ElementStateParameter`, added and removed it. Its `setDomain` calls
    `Parameter::update` per claiming element and throws the sum away; `setDomain` is `void`. A
    material that returned -1 from `updateParameter` printed its warning and the command returned 0.
  - DL: with no `-ele`/`-eleRange` the first token was consumed as the selector and dropped, so
    `setParameter -val v name` found `argv` empty and returned 0 — a silent no-op, not "every element".
  - Classic Tcl: without `-ele*` nothing ran at all (and `setParameter -val v` with nothing after it
    read `argv[argc]`).
- **Fix (WP-274):** both commands call `ladruno_tangent_switch::applyElementState` (the same loop,
  counting claims and refusals) and `verdict()`: a refusal (`update < 0`) fails the command for
  every token; a WP-274 switch token that no element claims fails it too; other unclaimed tokens
  keep vanilla's silence. No selector = every element, in both engines.
- **A refusal is per object:** the elements before the refusing one in the loop are already
  switched. The refusing object keeps its value; the command fails so the script knows.
- **Not fixed here:** `updateParameter $tag $v` (`OPS_updateParameter`) still ignores
  `Domain::updateParameter`'s return, and the `parameter` command's `addComponent` failures (#1204).
- **Grep:** `ladruno_tangent_switch::verdict` in `SRC/`.
