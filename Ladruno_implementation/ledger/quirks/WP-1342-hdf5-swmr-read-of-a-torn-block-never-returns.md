---
wp: WP-1342
title: "An SWMR read of a killed HDF5 file can sleep for ever on one torn metadata block"
pr: "#1408"
date: 2026-12-21
---
### h5py hangs on a killed SWMR file: HDF5 retries a torn metadata block with a doubling sleep

- **Bites:** any reader that opens a killed `.ladruno` with `swmr=True` on Linux. It hangs with no
  error and no CPU use. In Zone-A it held `test_a_killed_run_leaves_a_readable_file` until the
  100-minute job limit, five times from 2026-12-14 to 2026-12-19 (#1302, #1342).
- **Why it hangs:** under an SWMR read HDF5 retries a metadata block whose checksum fails, because a
  live writer would finish it. It makes 100 attempts and sleeps 1 ns, 2 ns, 4 ns... between them
  (`H5Centry.c`, HDF5 1.14.0 to 2.0.0 and `develop`): 1.1 s by attempt 30, 73 minutes by attempt
  42. After a kill nobody finishes the block. The stack is `H5_nanosleep` < `H5C_protect` <
  `H5EA__dblock_protect` < `H5Dread`.
- **Why the block is torn:** SIGKILL stops a buffered `write` between two pages, so a block that
  crosses a 4096-byte boundary keeps its new first page and its old second one. Each stalled file
  had exactly one bad block, across a page boundary: a dataset's object header (rewritten at every
  output, at an address the layout fixes) or a chunk-index block. About 1 kill in 100 on
  esmeralda; never seen on Windows (`kill_stress.py`, 0 in 400).
- **Fix/status:** `ladruno_format.open_ladruno` caps the attempts at 30, so the read raises
  "incorrect metadata checksum after all read attempts" in about a second. h5py has no setter: it
  goes through ctypes. Gate: `tests/test_mpm_contracts.py::
  test_a_torn_metadata_block_is_refused_not_retried_for_ever`. The torn block is a writer defect,
  still open (#1406), so the strict kill test can still fail on Linux, by name.
- **The data is not lost.** With the torn block's checksum recomputed on a copy, all 7 files
  checked passed the strict test (#1406).
- **To debug a silent stall:** `pytest -o faulthandler_timeout=<s> -o
  faulthandler_exit_on_timeout=true` prints the Python line; `gdb -p <pid>` the native one. A
  signal-based timeout does not help here: `H5_nanosleep` resumes after a signal.
