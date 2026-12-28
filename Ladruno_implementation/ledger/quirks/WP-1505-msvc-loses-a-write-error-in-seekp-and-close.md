---
wp: WP-1505
title: "MSVC: a write error that shows up inside seekp() or close() of an fstream is lost"
date: 2026-12-27
---
### A full disk, and `fstream` says that all is well (MSVC)

- **Bites:** code that writes with `std::fstream` and looks at the state of the stream after `seekp()` or `close()`. The bytes
  of `write()` lie in a buffer. When `seekp()` or `close()` empties it and that fails, the MSVC library leaves the stream
  good. `save` reported success for a file that it could not write (#1505).
- **Rule:** `flush()` before every `seekp()` and before `close()`, then look at the stream. `FileDatastore::writeRecord` and
  `closeFiles` do it; without the flushes `test_a_save_that_cannot_be_written_fails` fails.
- **A full disk in a test:** another handle that locks the bytes behind the header (Windows), `RLIMIT_FSIZE` (Linux).
