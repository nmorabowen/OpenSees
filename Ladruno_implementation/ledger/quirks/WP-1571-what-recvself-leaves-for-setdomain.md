---
wp: WP-1571
title: "A restore into a live model never calls setDomain() on the elements, and after a wipe setDomain() skips what an 'initialized' flag guards"
date: 2027-01-01
pr: "#1743"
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
- **Keep the objects whose class is right.** Recorders and Parameters live through a restore into
  the live model and hold pointers to the sections, the materials and the damping. An element that
  deletes and remakes them in `recvSelf()` leaves those pointers behind: the recorder of a layer
  wrote the stresses of another Gauss point **without a message**, or the next step crashed. The
  first repair of #1581 turned a crash into this. `ShellMITC4` is the pattern: a new object only if
  the class tag differs. A test on Linux can pass by luck, because the freed memory is handed out
  again for the same object; `LD_PRELOAD=libasan.so` takes the luck away.
- **Then a kept object gets a record that does not fit it,** and what only worked in an empty one
  fails: five layers over three ended the process, because the new number was stored before the
  old layers were deleted by it; `setDbTag()` only for a new inner object read at the place of
  the last save; an optional part that the record does not have (`-factor`) stayed; `betaKc` came
  back without its matrix. Test it with the save of **another process** (or of the model before
  a `wipe`) into a model with the same elements and other sections. In one process a changed
  model is made anew, and the test passes without looking. Others with the same fault: #1750.
- **Two more ways to lose a record**, both silent. A helper that takes the position **by value**
  does not move it, and the next block lands on the one before (#1571). `f(v(pos++), v(pos++))`
  reads in an order that C++ does not define; GCC and MSVC went from right to left (#1572; the
  lint rule `argument-order` finds it).
- **Compare the state, not only the path.** In a plane wall whose nodes turn about one axis the
  exchange of x and z (#1572) does not change the path: six of the restore tests of WP-1499 pass
  with the mistake, and their six tests of the state fail. Learned 2027-01-01.
- **An array is never null.** `if (!m_damping)` with `Damping* m_damping[4]` tests nothing; ask for
  `m_damping[0]`.
- **Still open:** the memory of the damping filters is not in the record (#1742); `damping` with
  `-factor`, `URD` and `URDbeta` (#1744).
