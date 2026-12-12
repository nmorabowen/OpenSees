---
wp: WP-294
title: "An Element recorder on an element that is then removed segfaults the next analyze: the recorder keeps the element's Response objects"
pr: "#1281"
date: 2026-12-11
status: "open (documented by WP-294 G20; the recorder is unchanged; follow-up draft: ElementRecorder drops or refuses responses of removed elements)"
---
### An Element recorder on an element that is then removed segfaults the next analyze
- **Bites:** excavation or any staged removal (`remove element`) of an element that an `Element` recorder records. Measured (WP-294 G20, a two-quad LadrunoHS column, `recorder Element -file ... -ele 2 material 1 stress`, two steps, then `remove element 2` with its load pattern, `sp` and nodes): the next `analyze` kills the process (exit 139, segmentation fault), in OpenSeesPy and so the whole Python session. No test reproduces it in-process on purpose.
- **Why:** `ElementRecorder::record` (`SRC/recorder/ElementRecorder.cpp`) calls `theResponses[i]->getResponse()` on the `Response` objects it built at its first `record`; they point into the element (and its materials), which `remove element` deleted. `Domain::removeElement` marks the domain changed, but `ElementRecorder` does not rebuild or drop its responses on a domain change.
- **Workaround:** record elements that will be removed in their own recorder and remove that recorder before the elements: `set r [recorder Element ...]` ... `remove recorder $r`, then `remove element ...` (measured: rc 0 on the following steps, and a second recorder on a kept element goes on writing). A recorder on kept elements only is safe.
- **Rule:** never leave a recorder that names a removed element; check `MPCO` and the Ladruno recorder the same way before relying on them in a removal (not probed here).
