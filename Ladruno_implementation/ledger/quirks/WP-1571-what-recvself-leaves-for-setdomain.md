---
wp: WP-1571
title: "A restore into a live model never calls setDomain() on the elements, and after a wipe setDomain() skips what an 'initialized' flag guards"
date: 2027-01-01
pr: "#@@PR@@"
---
### `recvSelf()` has to leave an element that works in both restores: after a `wipe`, and into a live model

- **Bites:** `ASDShellQ4` and `ASDShellT3` until WP-1571. A restore into the model in memory
  crashed (#1581), and with `-damp` the first step after any restore crashed.
- **Why:** `Domain::recvSelf` reuses the elements when the model has not changed. It calls
  `recvSelf()` and then `update()`, and **no `setDomain()`**. So whatever `recvSelf()` makes
  new (here the coordinate transformation) has no nodes. After a `wipe` the order is
  `recvSelf()`, then `setDomain()`; but there `m_initialized` comes back true from the record,
  and everything under `if (!m_initialized)` is skipped, here the `setDomain()` of the damping.
- **Rule:** end `recvSelf()` with `if (getDomain()) setDomain(getDomain());` and ask for each
  object that `setDomain()` prepares whether it is in the record. Test both restores, and the
  steps after them, not only the state.
- **Two more ways to lose a record**, both silent. A helper that takes the position **by value**
  does not move it, and the next block lands on the one before (#1571). `f(v(pos++), v(pos++))`
  reads in an order that C++ does not define; GCC and MSVC went from right to left (#1572; the
  lint rule `argument-order` finds it).
- **Such a test needs a start that is not zero.** With zero initial displacements, and with
  x, y, z alike, both mistakes can pass. `tests/test_wp1571_asdshell_restore.py` gives every node
  six different ones. Learned 2027-01-01.
- **Still open:** the memory of the damping filters is not in the record (#1742).
