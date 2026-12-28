---
wp: WP-207
pr: "#1015"
title: "responseSpectrumAnalysis -mode k wipes the gravity state (replace + commit)"
date: 2026-10-22
---
### `responseSpectrumAnalysis -mode k` wipes the gravity state (axial forces go to 0, later `eigen` loses P-Delta)

- **Bites:** gravity, `loadConst`, `eigen`, `modalProperties`, then per-mode
  `responseSpectrumAnalysis ... -mode k`. After the first mode the committed
  displacement is exactly the modal one, the column axial force is 0, a P-Delta
  element's mode force lacks its `N_g·u_k` term, and a second `eigen` returns the
  unsoftened eigenvalues (3-storey PDelta column: λ 32.28 → 39.60).
- **Why:** stock `solveMode()` calls `node->setTrialDisp(u_modal, i)` with the
  *absolute* modal displacement and `endMode()` commits it, so there is nothing
  for `revertToLastCommit` to return to. Per-mode displacements (from the
  eigenvectors) are still right; per-mode forces of geometric-stiffness elements
  are first-order only.
- **Fix/status:** use `-increment` (WP-207): trial = committed + sign·u_k, update,
  record, no commit; `responseSpectrumAnalysis -revert` to return to gravity.
  Without it, re-run gravity before any later `eigen`. Learned 2026-10-22.

#### Follow-up (WP-1651): the forces of `-increment` are not linear in the mode with P-Delta members

- **Bites:** forces recorded after `-mode k -increment` less the committed ones
  hold `dP·dΔ/L` with `geomTransf PDelta` (ledger quirk WP-223): quadratic in the
  spectrum and with the same sign for `+u` and `-u`. Two equal columns that carry
  588.60 each read 592.43 and 584.77. The recorded state is right; the difference
  is not a mode's force.
- **Fix:** `-increment -sign both` records two rows per mode, `+u` then `-u`; half
  their difference is the odd part, in any recorder. The default is unchanged.
- **Traps:** both rows have the committed time, so a recorder with `-dT` drops the
  second one in silence. Do not drop the update of the revert between the two
  signs to save time: the stresses that a default `ASDShellQ4` records depend on
  the sequence of updates (#1587). Learned 2026-12-28.
