---
wp: WP-260s
title: "A mutated header-only kernel is silently replaced by the real one if another object of the link also includes it"
date: 2026-12-25
---
### A mutation test of a header-only kernel survives, or tests the unmutated kernel

- **Bites:** a stand-alone check that compiles its own file against a mutated copy of a header (`-I <mutant dir>` first)
  and links it with objects built once from `SRC/`, when one of those objects includes the same header.
- **Why:** the `inline` functions of the header are weak symbols. The linker keeps one definition for the whole program,
  usually the first on the command line. If that is the real one, the mutant is never called. With optimisation some calls
  are inlined and use the mutant, the rest do not, so the result also depends on `-O`.
- **Fix:** compile every source that includes the header once per mutant, and link no object with another version of it.
  `tests/test_wp260s_asd_ps_kernel_cpp.py` does that for `LadrunoASDConcretePS.cpp`.
- **Also:** `#define private public` around a header lets a check read data members, but with MSVC not call private
  functions: access is part of the mangled name, so the link fails (`QEBA` against `AEBA`). g++ does not mind.
