---
wp: WP-1614
title: "a setting that a second step path does not know fails without a message"
pr: "#1694"
date: 2026-12-28
status: "fixed"
---
### An MPM setting has no effect, and `mpm info` still says that it is on

- **Symptom.** `mpm antiLocking fbar` with one `mpm traction` in mode A gave the digits of `antiLocking off`. `mpm info
  antiLocking` said 1. `mpm info antiLockingCounts` stayed at 0, but not when the traction came in mid run: then it went on
  counting the flags of the last step without it.
- **Why.** Mode A prepares a step in two places: `prepareStep` (one phase) and `prepareStepUP` (a two-phase body, a plate).
  The second one has no F-bar. The admission table knew that for two-phase bodies and plates, but a traction took the
  second path too.
- **For the next change.** A setting or a load of mode A has to be looked up in both functions. What belongs to both is one
  function that both call, as `assembleTractions` is; what one of them lacks is a refusal in `settingsAdmission`.
- **How to see it in a test:** the setting on, with a load of zero that selects the other path, against the run without
  that load: the same bits. A count or an info number is not enough.
