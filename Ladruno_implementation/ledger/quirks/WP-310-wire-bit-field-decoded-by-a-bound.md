---
wp: WP-310
title: "A wire bit field decoded by an upper bound (v <= 2^n - 1) admits a bit allocated on another branch: when two packages each add a bit and raise the bound, the one that lands first reads the other's bit as unknown-but-accepted"
date: 2026-12-11
status: "designed out of LadrunoHS slot 30 in WP-310 G10 (known-bit mask); the rule stands for every bit-field slot"
pr: "#1280"
---
### A bit field decoded by a bound reads a bit it does not know as the default
- **Bites:** a `recvSelf` that decodes a bit-field slot (an exact integer in a double) with a range test,
  `v <= 511` for bits 0-8, and extracts the bits it knows. While every bit below the bound is known, the
  bound is exact. It stops being exact when two work packages allocate bits in parallel: package A takes bit
  9 and raises the bound to 1023, package B takes bit 10 and raises it to 2047. Whichever lands second gets
  a merge with one bound; the build with only B's code accepts a database written with A's bit 9 (it is
  below B's bound) and reads it as the default, silently. The same happens to a database from a newer build
  read by an older one whose bound was raised for an unrelated reason.
- **How it showed up:** WP-310 wave C allocates LadrunoHS slot-30 bits across gaps (G10 bit 9, later gaps
  bits 10+), in commits that can land in any order. The critic of the wave asked G10 to convert the decode
  before any further bit is taken. LadrunoHS before G10: `v <= 511.0` (WP-285 G14's bits 5-8 the last).
- **What is right:** decode by a known-bit mask: finite, integer, `0 <= v < 65536` (so the int cast is
  safe), then `(f & ~kSlot30KnownBits) == 0`, and every package adds exactly its own bits to the mask
  (`kSlot30KnownBits = 0x3FF` after G10, 0xFFF after G11, 0x1FFF after G05, 0x3FFF after G13: bit 13, the
  phi = 0 marker, cross-checked against slot 6). A bit the build does not know is refused, whatever the merge
  order; a bit whose meaning needs another slot is refused without it (G10: bit 9, `-smallStrainMeasure
  plaxis`, without slot 17's `-smallStrain`). A build from before G10 refuses a G10 `plaxis` database by its
  bound (v > 511), so the conversion keeps every earlier database readable and fails closed on the new bit.
  Gate: `tests/test_wp293_g10_hssmall_conventions.py::test_slot30_unknown_bit_is_refused` (the two lowest
  bits above `kSlot30KnownBits`, patched into a FileDatastore record; the parametrisation moves up with
  each bit a package takes, the count stays 2) and `::test_slot30_plaxis_bit_without_small_strain_is_refused`.
- **Generalises to:** every bit-field wire slot of a fork material or element (LadrunoHS slot 31,
  LadrunoSANISAND, the hinges): a bound is a mask only while the bits are allocated in one line of history.
