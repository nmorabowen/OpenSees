---
wp: WP-1389
title: "Element recorders survive the removal of an element they record"
date: 2027-01-02
files: ["`SRC/domain/domain/Domain.h`", "`SRC/recorder/ElementRecorder.{h,cpp}`", "`SRC/recorder/EnvelopeElementRecorder.{h,cpp}`", "`SRC/recorder/NormElementRecorder.{h,cpp}`", "`SRC/recorder/NormEnvelopeElementRecorder.{h,cpp}`", "`SRC/recorder/ElementRecorderRMS.{h,cpp}`", "`SRC/recorder/DamageRecorder.{h,cpp}`", "`SRC/recorder/VTKHDF_Recorder.{h,cpp}`", "`SRC/recorder/CMakeLists.txt`"]
table: "main"
---
| `SRC/domain/domain/Domain.h` | `// Ladruno (issue 1389)`: `ladrunoElementGeneration()`, a public read of the counter that `addElement`, `removeElement` and `clearAll` already raise. It moves at the removal itself; `hasDomainChanged()` moves at the next analysis step, too late for the command `record`. | #1812 |
| `SRC/recorder/ElementRecorder.{h,cpp}` | `// Ladruno (issue 1389)`: a `LadrunoRecordedElements` beside `theResponses`. `record()` compares one integer; after a removal it deletes the responses of the elements that are gone (known by serial number, not by tag) and writes nan in their columns. Before, `getResponse()` read a deleted element. | #1812 |
| `SRC/recorder/EnvelopeElementRecorder.{h,cpp}` | The same. The columns of a removed element keep the values reached before the removal; after `reset` they are nan. `restart()` no longer uses the table before the first `record()` has made it. | #1812 |
| `SRC/recorder/NormElementRecorder.{h,cpp}` | The same as `ElementRecorder`. | #1812 |
| `SRC/recorder/NormEnvelopeElementRecorder.{h,cpp}` | The same as `EnvelopeElementRecorder`, with the same guard in `restart()`. | #1812 |
| `SRC/recorder/ElementRecorderRMS.{h,cpp}` | The same test. The columns of a removed element keep the root mean square of the steps that it was there for (`countAtRemoval`), and the same guard in `restart()`. A debug print took the element's place in the list as the place of a response word; with more elements than words it read past the array and ended the process at the first `record()`, without any removal. | #1812 |
| `SRC/recorder/DamageRecorder.{h,cpp}` | The same test; the damage index of a removed element is nan, and its damage model gets no more steps. | #1812 |
| `SRC/recorder/VTKHDF_Recorder.{h,cpp}` | The same test for the four lists of cell stress and strain responses; nan for a removed element, whose cell stays in the mesh. A removed NODE still ends the process there (not part of this change). | #1812 |
| `SRC/recorder/CMakeLists.txt` | adds `LadrunoRecordedElements.{h,cpp}`. | #1812 |
