---
wp: WP-1342
title: "An SWMR read of a killed HDF5 file can sleep for ever on one torn metadata block"
pr: "#1408"
date: 2026-12-21
status: "fixed-by WP-1406"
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
  test_a_torn_metadata_block_is_refused_not_retried_for_ever`.
- **The data is not lost.** A copy with that block mended reads every committed output (the
  follow-up below).
- **To debug a silent stall:** `pytest -o faulthandler_timeout=<s> -o
  faulthandler_exit_on_timeout=true` prints the Python line; `gdb -p <pid>` the native one. A
  signal-based timeout does not help here: `H5_nanosleep` resumes after a signal.

#### Follow-up (WP-1406, #1406): mending the torn block, and why a new checksum is not enough

- **`recorder ladruno` was exposed too**, and worse: a kill while a new stage is linked can tear
  the root's header, and then no stage reads at all.
- **Fix:** reader rule step 4 (schema §7b.2). `ladruno_format.open_ladruno` raises
  `TornBlockError`; `repair_copy` mends the block on a copy. The writer is unchanged.
- **A re-checksummed block can lose every row without an error.** Its fields are old or new, but
  a field the page boundary splits is neither. A length going 255 -> 256 cut after its low byte
  reads 0. An index header's `max_idx_set` that reads low makes HDF5 return *fill* for every
  chunk past it (`H5EA_get`), not an error.
- **The neighbours do not vouch for a length by themselves.** The metadata cache can evict DATA's
  header with row n + 1 while TIME's, being written, holds n. Rounding TIME up to n + 1 can add
  256 rows of fill. Hence the "less one" in the schema's bound.
- **Only a set-once index entry is safe to split.** A deflated chunk that holds several outputs
  moves at each flush, and its entry is rewritten (#1416). That block is refused.
- **Paged file space is not the fix:** an index page (1,024 entries, 8 KB) and the presized root
  (44 KB) are larger than a page.
- **To reproduce any tear without a kill:** `hdf5_crash_replay.LogFile` logs every write; stop one
  at a byte of your choice. `python recorder_crash_replay.py --tear every` does it for a window.
