---
wp: WP-1389
title: "LadrunoRecordedElements: recorders that outlive the elements they record"
date: 2027-01-02
status: "draft"
section: "table"
---
| **WP-1389 — recorders survive the removal of an element they record** (issue 1389). `LadrunoRecordedElements` is the one list that the seven recorders with cached `Response` objects share (`Element`, `EnvelopeElement`, `NormElement`, `NormEnvelopeElement`, `ElementRMS`, `ElementDamage`, `VTKHDF`): tag, Domain serial number and number of columns of each recorded element. Rules: (1) one integer comparison per `record()`; the list is walked only after an element was added or removed. (2) An element is its serial number: a new element with the tag of a removed one does not take its columns over. (3) The columns stay, in number and order. Step output is nan from the removal on; envelopes and the root mean square keep what was reached. (4) One warning per element and recorder, with the recorder's tag. Without a removal the output is the same, byte for byte. Not covered: recorders that cache `Node` pointers (`Node`, `EnvelopeNode`, `NodeRMS`, `Drift`, `EnvelopeDrift`) and node output of `VTKHDF`. | recorder infrastructure | — | `SRC/recorder/LadrunoRecordedElements.{h,cpp}`; test `tests/test_wp1389_recorder_removed_element.py` | draft | #1812 |
