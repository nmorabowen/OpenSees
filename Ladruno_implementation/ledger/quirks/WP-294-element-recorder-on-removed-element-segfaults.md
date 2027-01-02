---
wp: WP-294
title: "An Element recorder on an element that is then removed segfaults the next analyze: the recorder keeps the element's Response objects"
pr: "#1281"
date: 2026-12-11
status: "fixed-by WP-1389 (element recorders; a recorder of a removed NODE still crashes)"
---
### An Element recorder on an element that is then removed segfaults the next analyze
- **Bites:** excavation or any staged removal (`remove element`) of an element that an `Element` recorder records. Measured (WP-294 G20, a two-quad LadrunoHS column, `recorder Element -file ... -ele 2 material 1 stress`, two steps, then `remove element 2` with its load pattern, `sp` and nodes): the next `analyze` kills the process (exit 139, segmentation fault), in OpenSeesPy and so the whole Python session. No test reproduces it in-process on purpose.
- **Why:** `ElementRecorder::record` (`SRC/recorder/ElementRecorder.cpp`) calls `theResponses[i]->getResponse()` on the `Response` objects it built at its first `record`; they point into the element (and its materials), which `remove element` deleted. `Domain::removeElement` marks the domain changed, but `ElementRecorder` does not rebuild or drop its responses on a domain change.
- **Workaround:** record elements that will be removed in their own recorder and remove that recorder before the elements: `set r [recorder Element ...]` ... `remove recorder $r`, then `remove element ...` (measured: rc 0 on the following steps, and a second recorder on a kept element goes on writing). A recorder on kept elements only is safe.
- **Rule:** never leave a recorder that names a removed element; check `MPCO` and the Ladruno recorder the same way before relying on them in a removal (not probed here).

#### Follow-up (WP-1389, 2027-01-02): repaired for the recorders that keep `Response` objects
- **Now:** `Element`, `EnvelopeElement`, `NormElement`, `NormEnvelopeElement`, `ElementRMS`, `ElementDamage` and the stress and strain of `VTKHDF` go on after the removal. The workaround above is no longer needed for them. The columns stay. Step output is nan from the removal on; envelopes and the root mean square keep the values reached; one warning per element names the recorder and its tag.
- **A new element with the same tag is another element.** Its values do not go into the old columns; give it a new recorder. Before the repair this case often did NOT crash: the allocator gave the new element the address of the old one, and the recorder wrote the values of the new element without a word. With another type or other nodes it crashed.
- **nan and not 0:** 0 is a result (an unloaded element). Use `numpy.nansum` and the like where the columns are added up. Elements that `recorder Collapse` removes are nan too; until now they were the zeros of an element set back to its start, because that recorder keeps the removed elements in memory.
- **How, for a new recorder that caches `Response*`:** `SRC/recorder/LadrunoRecordedElements.h`. Ask `Domain::ladrunoElementGeneration()` at each `record()`. Do not wait for `domainChanged()` (nobody calls it) or `hasDomainChanged()` (moves at the next analysis step; the command `record` comes before that).
- **Probed in the same way, one removal each:** `mpco`, `ladruno`, `gmsh`, `PVD`, `EnergyBalance` and `Monitor` ask the Domain again by tag or rebuild, and survive. `Node`, `EnvelopeNode` and `VTKHDF` die after `remove node` of a recorded node; `Drift`, `EnvelopeDrift` and `NodeRMS` read the deleted node too: they wrote plausible numbers from freed memory in one probe, and `Drift` died in another. Those keep `Node` pointers and are open.
- **The columns are fixed at the first record, not at the `recorder` command.** An element removed before that counts as a tag that never existed (no columns, no warning), and a new element with its tag is the one recorded. `ElementDamage` binds at the command.
- **Test:** `tests/test_wp1389_recorder_removed_element.py`, each case in a child process.
