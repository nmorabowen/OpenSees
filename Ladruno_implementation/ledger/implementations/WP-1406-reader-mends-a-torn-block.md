---
wp: WP-1406
title: "WP-1406 — a .ladruno torn by SIGKILL on Linux reads every committed output"
pr: "#1417"
date: 2026-12-21
status: "shipped"
section: "table"
---
| **WP-1406 — reader rule step 4: mend the metadata block a SIGKILL tore** (#1406; schema §7b.2, 232a §2.5). On Linux a kill can stop a write at a page boundary and leave one block half new, half old. `open_ladruno` finds it at the open and raises `TornBlockError`; `repair_copy` mends it on a copy, never the original: a new checksum, plus the fields that a split makes wrong (a dataset's length, the index's `max_idx_set`, a link being added, the stage's `KIND`). It refuses a rewritten index entry (#1416). Both crash replays gain `--tear page/any/every`. No writer change. | reader | — | `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py`, `Ladruno_scripts/ladruno_recorder_tests/recorder_crash_replay.py`, `Ladruno_scripts/mpm_crash_tests/hdf5_crash_replay.py`, `tests/mpm_contracts.py`, `tests/test_ladruno_torn_block.py` | shipped | #1417 |
