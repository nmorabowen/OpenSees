---
wp: WP-302
title: "ASDPlasticMaterial3D::setParameter claims every unknown parameter name, so 'some object answered' proves nothing about an opt-in"
pr: "#1303"
date: 2026-12-14
status: "documented (WP-302 counts vouchers, not Parameter objects)"
---
### A Parameter-name probe passes on a material that never implemented the name (ASDPlasticMaterial3D catch-all)
- **Bites:** any "does this object implement name X?" check done by passing X through
  `setParameter` and counting the objects added to the `Parameter` (`numObjects`), e.g. the
  `ladrunoSnapshot` opt-in check, or a script that reads `parameter` acceptance as support.
- **Why:** the fork's `ASDPlasticMaterial3D::setParameter` ends with a catch-all that stores
  ANY unrecognised name in `current_parameter_name` and returns `param.addObject(1000, this)`
  (and prints `ASDPlasticMaterial3D::setParameter argv = ...` to stdout every call). Before
  WP-302 the snapshot names reached that catch-all, so a save "counted" every ASDP point while
  `updateParameter(1000)` did something unrelated with `info.theDouble`.
- **Do:** answer the name explicitly BEFORE the catch-all (WP-302 does, at the top of both
  methods), and make the check positive: an object that keeps a snapshot calls
  `LadrunoSnapshotProbe::vouch(param)`; `ladrunoSnapshot` counts vouchers, never objects. A new
  stateful element or material that wants to be saved must vouch (see `LadrunoStateSlots.h`),
  or `ladrunoSnapshot save` refuses the model by class and tag.
