---
wp: WP-1509
title: "A restore into a live finite element model: an analysis that was not rebuilt keeps its old vectors"
date: 2026-12-25
---
### `restore` without `wipe` and with the same transient analysis: a wrong answer, or a crash

- **Bites:** a finite element model (no MPM needed) that runs `database`, `save`, some steps, `restore`, and steps again
  without `wipeAnalysis` and a new analysis.
- **Why:** an analysis builds its links and its vectors again only when the Domain's change stamp (`currentGeoTag`) differs
  from the one it stored.
  - **Stamp unchanged since the save:** `Domain::recvSelf` writes into the live nodes and elements, and the stamp stays. The
    integrator does not notice, and `Newmark` goes on from its own displacement, velocity and acceleration of before the
    restore. Measured on one truss with a mass: 1.813e-4 instead of 9.946e-5 after one step. Nothing is printed. A static
    `LoadControl` run was right.
  - **Stamp changed, or a second `database` command:** `recvSelf` deletes every object, makes new ones and sets the stamp
    **back** to the saved number. If as many changes follow as came between the save and the analysis' last look, the stamp
    equals the stored one again, and the analysis writes to deleted nodes: a segmentation fault. MPM mode A changes the
    Domain at every step, so exactly one step after the save was enough (#1512).
  - **A new `integrator` alone, after the nodes were deleted:** `DirectIntegrationAnalysis::setIntegrator` calls
    `domainChanged()` on the old DOF_Groups at once: a segmentation fault inside the command. Measured on the truss (with a
    second `database`) and on MPM mode A, there after `mpm reset` too. A new `system`,
    `algorithm`, `test`, `numberer` or `constraints` did not end it in mode A.
- **Rule:** after a `restore` build the analysis again. `mpm analyze` no longer needs it: it compares the two stamps before
  each step (`LadrunoMPMPattern::freshDomainStamp`). Plain `analyze` still does; that is not repaired here.
- **For code that restores a Domain:** a stamp that goes backwards does not mean "changed". Compare it with what the
  analysis holds (`ladrunoDomainStamp()`), or raise it past that.
