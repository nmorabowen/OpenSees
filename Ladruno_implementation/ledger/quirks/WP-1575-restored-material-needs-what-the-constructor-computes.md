---
wp: WP-1575
title: "A restored material has only what recvSelf sets: what the constructor computes, the tangent and the class tag are lost without a message"
pr: "#1703"
date: 2027-01-01
---
### A restored material has only what `recvSelf` sets: what the constructor computes, the tangent and the class tag are lost without a message (WP-1575, 2027-01-01)
- **Bites:** `restore` makes each material with its null constructor and then calls `recvSelf`. Whatever neither of the two sets is a default or old memory. Found in four families at once: the ratio fc/ft of `ASDConcrete3D` came back as 10 (#1414, one brick in tension and compression with fc/ft 3, 7 and 20: 1.6 to 12 % of the largest stress); the tangent of `J2ThreeDimensional` was unset memory and that of the other J2 views zero (#1497, a `ShellMITC4` on a `PlateFiber` section then had another drilling stiffness, or a singular matrix); four J2 views came back with class tag 0, so the database saved *after* a restore could not be restored; `J2BeamFiber2d` lost its hardening if the next step was elastic.
- **Check when you write or read a `recvSelf`:** every member that the full constructor computes; the tangent that an element may ask for in `setDomain()`, before any strain; the class tag in the null constructor; each trial value that a commit copies as it is.
- **Test:** save, `wipe`, `restore`, go on, and compare with the run that never stopped. Save in a step that yields and in one that unloads, restore a second time from a database that the restored model wrote, and restore over another material with the same tag. Compare the path after the restore: a cracked `ASDConcrete3D` that is asked before the next step answers another stress than it had (#1603).
- **Free slots of a fixed array:** a struct with an array of fixed size and a count writes old memory into the record if it is sent whole. `LadrunoRCConcrete` did (#1495), so two equal runs saved different files. Give the array an initialiser (`double x[MAXPTS] = {};`).
- **Showing unset memory with glibc:** `MALLOC_PERTURB_` alone does not reach small blocks, because they come from the thread cache: add `GLIBC_TUNABLES=glibc.malloc.tcache_count=0`. It does not reach the stack either: the free slots of #1495 held numbers of the material defined just before, so a test defines one with many points first.
