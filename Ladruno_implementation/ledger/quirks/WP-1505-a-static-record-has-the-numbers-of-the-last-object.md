---
wp: WP-1505
title: "sendSelf with a static Vector, recvSelf into a new object: a slot or a member that is not set has the number of another object"
date: 2026-12-27
status: "fixed-by WP-1505"
---
### A truss or a `Hysteretic` spring after a restore has numbers of another object, and the answer changes from process to process

- **Bites (builds before WP-1505, upstream too), without a message:**
  - `Truss`, `TrussSection`, `InertiaTruss`: `sendSelf` packs into a `static Vector` and wrote the initial displacement only for
    an element that has one. The others were saved with that of the last element before them. A staged model was wrong from its
    second save on, in place too: 25.0 and -5.0 for 20.0 and -10.0 in two bars.
  - `Hysteretic`: `recvSelf` did not set `energyA`. In a new object it held what was in the memory. With `damfc2` every restore in
    a new process was wrong (0.68 for 255), without damage some were (302 for 257).
  - `HystereticSM`: the same for the stiffnesses of `-rotY`, the sign of `damfc1` and the peak of the damage. With `-damage` it is
    still not exact, see the quirk of WP-1505 on what a restore does not bring back.
- **Rule for `sendSelf`:** a slot that is written under an `if` needs an `else`, because the record is static. Or send a flag that
  `recvSelf` reads.
- **Rule for `recvSelf`:** the broker makes the object with the empty constructor. Every member has to come from the record, follow
  from it, or be set in that constructor. One restore in one process does not show it. Fill the memory with other objects of the
  class first, as `test_the_energy_of_a_hysteretic_material` does.
- **Old databases:** a truss that was saved with the numbers of another one stays wrong. `Hysteretic` and `HystereticSM` without
  damage come back right: what was not set follows from their record.
