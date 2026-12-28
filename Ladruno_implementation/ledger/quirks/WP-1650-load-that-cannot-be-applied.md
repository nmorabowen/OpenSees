---
wp: WP-1650
title: "A load that cannot be applied has no way to say so: Load::applyLoad is void"
date: 2026-12-28
pr: "#1658"
---
### A load that cannot be applied has no way to say so: `Load::applyLoad` is void

- **Bites:** a check in a load's own `applyLoad`. It can print, but `analyze` still returns 0.
- **Fix (#1650):** call `Domain::ladrunoLoadNotApplied()` and return without giving the load to the element.
  `Domain::update()` then returns an error, and `Domain::commit()` refuses before a node or an element has committed,
  because some integrators ignore `update()`'s code (#1546). The next `applyLoad` of the Domain starts clean. Print only
  when the call returns true: the revert after the failed step applies the loads again.
- **Do not use** `ladrunoNoteCommitRefusal()` there: that revert would leave a refusal pending for the next good step.
- **A load factor of zero or a load of zero intensity loses nothing:** do not fail the step for it.
- **An analysis that retries a failed step** asks `Domain::ladrunoIsLoadMissing()` before it reverts, and stops: a
  shorter step does not repair the load. `VariableTransient` retried without end.
