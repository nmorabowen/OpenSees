---
wp: WP-1797
title: "A section of layers: what a parameter, a copy, a record and a refused strain do to it"
date: 2027-01-02
pr: "#1814"
---
### A section of layers does not hear when a parameter changes a layer, and some laws have no initial tangent of their own (#1797)

For anyone who writes a section or an element that keeps an answer of its layers:

- **`Parameter::update` calls the objects that took the parameter, and nobody above them.** A section that keeps a sum must
  add itself (`param.addObject`) **behind** its layers: the objects are called in the order in which they came. And only if a
  layer took the name, or the warning `no objects were able to identify parameter` never comes again. The return code of
  `setParameter` does not tell: a `Parallel` bar answers 0 for every name. Count the objects (`Parameter::getNumObjects`).
- **`getInitialTangent` is the current tangent in some laws:** `PlaneStressSimplifiedJ2`, `CapPlasticity`, `TruncatedDP`, the
  reinforced concrete plane stress family and every law that does not override `NDMaterial`. Before the first strain it is 0
  or nan there. So a copy of a used section, or a restored one, cannot make it again: it has to be copied and sent. `LayeredShell`
  makes theirs from copies of the virgin layers at the first strain.
- **Constant is not the same as elastic.** For the reinforced concrete plane stress laws that matrix is the tangent at a strain of
  exactly 0. For a concrete of 30 MPa it gives 15.5 GPa (RC) and 20.5 GPa (FA), and the same laws give 23.2 GPa in tension and
  33.3 GPa in compression at a strain of 1e-7. `betaK0` is steady with them now, but only about half to two thirds of the stiffness.
- **Those laws want stresses in MPa** (`0.31*sqrt(fpc)` in the source): N and mm, or MN and m. In kN and m the same matrix gives
  2.7 GPa, without a word.
- **But the copy of an unused section must keep its own.** `getCopy` makes the thicknesses again (`0.5*wg*h`), and in 45 of 350
  usual stacks one of them differs in the last bit. Every shell works on copies: with the matrix of the original, ordinary walls
  moved by round-off, also elastic ones.
- **A shell can make a strain of nan from a missing initial tangent.** `ASDShellT3` takes a thickness from it before the first strain,
  and for `CapPlasticity` and `TruncatedDP` it is nan. Whoever refuses nan locks that shell out, and a load step asks for the
  tangent before it gives a second strain. So the section refuses this one, makes the tangent, and stays at the strain that it was at.
- **With a soil in a layer, `updateMaterialStage` reaches one section of the model.** An initial tangent that is made again
  after each parameter would then differ between sections. It stays the old one unless all layers declare
  `ladrunoResponseStored()`, and one line in the log says so: with `LadrunoJ2` or `J2Plasticity` a parameter on a modulus
  does not reach `betaK0`. The same for `ElasticIsotropic` in `PlateFiber`, because the elastic 3D law does not declare it. And for
  `-noeas -drillingNL`, whose elastic step reads that matrix (up to 0.5 % of the force). Build the model again for that.
- **`betaK0` is not the only reader of it:** `ASDShellT3` takes the thickness of its shear stabilization from it at every
  update, `-drillingNL` its elastic step, the default `ASDShellQ4` the tolerance of the search for its enhanced strains, and
  `Newton -initial` its stiffness. With the laws of the second point their results moved here; with no other law.
- **A refusal is a value, not a sign.** The elements look for `LADRUNO_MATERIAL_REFUSED` (-33086). The sum over four layers
  that refuse is another number, and passes for some other failure.
- **The laws take nan,** and some shells do not look at the code of the strain: `ShellMITC4` and the `ShellDKGQ` family. The
  section refuses it, lets nobody commit on it, and its force is nan then, so that an implicit step fails as before. An explicit
  run with those shells still goes on with nan and reports success.
- **Ask for a strain again with `ops_Dt = 0` and `LADRUNO_STEP_HELD`,** or an IMPL-EX law takes it for a step in time. Both belong
  to the process: one thread at a time.
- **`FileDatastore` finds a vector by its length** and its `dbTag`. A second vector of an object must have a length that the
  first one can never have: 72 here, where the first has 4n + 1. A number of an `ID` that was never set is 0 in old records,
  because the `ID` is static: that makes it a place for the kind of the record.
- **An old record does not say the strain, and 0 is not the same as unknown.** Given to the cracked layers after a refused step, it
  put the force off by more than its largest value. The section remembers that it does not know, also in the next record (kind 2).
- **Compare bits on one kind of processor.** The RC laws use `exp` and `pow`, and glibc takes other versions on another
  processor: the same build gave other bits on the login host of Esmeralda than on a node.

#### What stays red

- **#1603:** a law that computes the stress of its commit again gives another one, up to 0.15 of the cracking force. The
  section now asks again by itself after a restore. So with `ShellMITC4`, which gives no strain there, the force that a recorder
  reads before the next step carries this miss; the restored layers answered without it before, beside a strain of 0.
- **Such a look can move the last bits of what follows,** with `ShellMITC4` after a restore or a refused step: 2e-16 to 5e-15 of the
  largest force. The layers then start their next search from another trial. Before, a look moved nothing and showed a wrong force.
- **`LadrunoShellModifier` shows the strain that it was given last,** not the committed one, after a revert or a restore.
