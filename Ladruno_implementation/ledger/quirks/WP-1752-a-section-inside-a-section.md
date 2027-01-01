---
wp: WP-1752
title: "Sections that contain sections returned one static array"
date: 2027-01-01
status: "fixed"
---
### A `SectionAggregator` inside a `SectionAggregator` has no bending stiffness (#1752)

- **Symptom.** Most models stop with `analyze` -3. Some run to the end with `analyze` 0 and a wrong answer: an
  `elasticForceBeamColumn` under `KrylovNewton` gave a tip displacement 45,000 times too large. Before #1697
  `forceBeamColumn` had silent cases too.
- **Cause.** Every aggregator kept `e`, `s`, `ks` and `fs` in one class-wide `static double workArea[]`. The outer one
  reads the n x n matrix of the inner one while it writes its own m x m matrix over it. With `P, Mz` inside and `Vy`
  outside the third number it writes is a zero, and it lands on `EI`. The strains and the forces came out right, because
  a vector keeps its places.
- **`ParallelSection` was worse, nesting or not.** Its component codes and its deformations were static too, and they are
  written once. Two `Parallel` sections with different components in one model: the first one took the codes of the
  second. Everything that reads the deformation of a `Parallel` got the numbers of the last section that moved: the
  recorder `deformation`, `sectionDisplacements`, and `AxEqDispBeamColumn2d`, which failed in every lateral step with a
  single `Parallel` section and passes now. `Parallel` in `Parallel` ended with `analyze` 0 and 5/3 of the stiffness.
- **Other effects of the shared array,** without nesting: `section material Vy ...` looked for the component with the
  codes of the section asked last. When the sections of a model differ it gave nothing, or another component without a
  message (`Vz` in place of `Vy` in one 3-D model), so old recorder files of such models need a check. `ForceBeamColumnWarping2d` and
  `ElasticForceBeamColumnWarping2d` hold the matrices of the first and the last section at the same time.
- **Fix.** One array per object, 2 n (n + 1) numbers: 192 bytes for three components, 672 for six.
- **Threads.** Neither class declares itself safe for threads, so a member with one of them stays on one thread, before
  and after the fix.
- **Rule.** A class that can contain its own kind must not return static storage, and `thread_local` does not help: the
  two objects are on the same thread.
- **Still static, and harmless:** `LadrunoShellModifierSection`. It scales number by number, and inner and outer have
  the same size.
