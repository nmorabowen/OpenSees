---
wp: WP-278
title: "LadrunoSANISAND without -dualTangent runs the DUAL tangent since WP-278; TanType 2's mCep_Consistent took a different load path on a real model (#1215)"
date: 2026-12-01
status: "open"
---
### A `LadrunoSANISAND` deck without `-dualTangent` changed its Newton path in WP-278: the default tangent is now the dual one (TanType 2's `mCep_Consistent` converged to a DIFFERENT load path on SFIM, #1215)
- **Bites:** every `LadrunoSANISAND` deck on `IntScheme` 1 or 2 with `TanType 2` (the
  ADR-86b parser default) and no `-implex`. From WP-278 on, such a deck runs `-dualTangent on`
  (WP-272: the exact derivative of the executed ModifiedEuler chain, or the implicit-function
  tangent at the CPPM root, capped at 3 ||Ce|| where it hands out `mCep`). The stress update is
  the same bits (the dual pass's value path), so a zero-free-DOF deck commits the same state;
  the `tangent` response, the global Newton path, the iteration counts and every free-DOF
  answer move. A pin taken before WP-278 on such a deck is a pin of the OLD tangent.
- **Why the default moved (owner, 2026-12-01, program #1174):** on the SFIM model (9,248
  SANISAND elements) `mCep_Consistent` -- about `(1 + T) Cep` after any drift correction, O(1)
  off the map's derivative (quirk WP-272-tantype2-chain-reset-by-drift-correction) -- did not
  merely converge slower: it converged to a DIFFERENT load path, -29 % settlement at step 20
  against a 1e-8 reference (#1215). The dual tangent and TanType 1 agree with the reference. On
  small decks the dual needs 3-12x fewer iterations with no failed steps (research bench
  `gitAPE/dual-numbers-opensees/research/07_dsan_measurement.md`, `09_large_model_measurement.md`).
- **Reproducing a pre-WP-278 run:** `-dualTangent off` restores it bit for bit (the WP-127 /
  129 / 130 byte-id baselines run that way). By the owner's ruling (2026-12-01) `off` is
  accepted on EVERY deck: where the dual cannot act (IntScheme other than 1 or 2 -- SAS-ME 129
  included --, TanType 0 or 1, `-implex`) it is a no-op, and the startup line says so
  (`-dualTangent off (user; a no-op on this deck: ...)`), with no WARNING -- so a deck can name
  `off` unconditionally. An explicit `-dualTangent on` there is still refused (ADR 86). Where
  it cannot act the default is quietly off (one echo line, no WARNING). `-cppmTangent vanilla`
  on IntScheme 2 also turns the default off (the dual would replace the reproduction the deck
  asks for; owner-confirmed).
- **IntScheme 2 at the default local TolR 1e-7 keeps the dual default (owner-confirmed):** the
  implicit-function tangent is the derivative of the CPPM's exact root, not of the return the
  loose local Newton stopped at, yet the WP-272 review measured it off-axis at a median 5.7e-5
  from the FD of the executed return, against 1.7e-2 for the CPPM's own `+CSigma`. Tighten TolR
  (1e-10 .. 1e-12) for a tangent exact to the executed map.
- **Persistence (the trap avoided):** the default lives in the PARSER, applied after
  construction; the member's construction value is still 0. getCopy, recvSelf and the wire
  (`LWIRE_DUAL`, layout tag 272.1 unchanged) carry the value they are handed, so a database
  written before WP-278 (flag 0) restores OFF even onto a skeleton built with the new default.
  A default put in the constructor would have been overwritten by recvSelf anyway, but a
  default put in `recvSelf`'s fallback, or a "flag absent -> default" read, would have flipped
  old databases silently. Gate: `tests/test_wp278_sanisand_dual_default.py` (an off database
  onto a default skeleton; with `LADRUNO_PRE_WP278_DIST`, a database written by a genuine
  pre-WP-278 engine).
- **Test rule:** a test ABOUT the old tangent names `-dualTangent off`; a test about the default
  runs the default. WP-278's per-test decisions are in PR #1216.
