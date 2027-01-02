---
wp: WP-237f
title: "HDF5 attributes opened by index cost quadratic time or worse, and h5py lists them in another order than the C library"
date: 2027-01-02
---
### HDF5 attributes opened by index cost quadratic time or worse, and h5py lists them in another order than the C library

- **Bites:** a loop over `H5Aopen_by_idx` builds and sorts the whole table of names again for every attribute. With h5py's HDF5 1.14.6, 1,000 attributes on one
  group took 0.1 s and 8,000 took 25 s, in a file of 386 KB. The loop does no harm where an unknown name ends it, and it stalls where any name is accepted.
- **Bites too, when a C++ and a Python reader must name the same fault first:** h5py lists the attributes of a group made with `track_order=True` in the order of
  creation, and a name that is not UTF-8 comes back as `bytes`, on which a text pattern or `sorted()` raises `TypeError`.
- **Workaround:** collect the names in one pass with `H5Aiterate2`, limit their number (`H5Oget_info3` has it), and sort them in both readers, as
  `checkProvenance()` in `SRC/analysis/limit/LadrunoLimitIO.cpp` and `_provenance_names()` in `tests/limit_problem_file.py` do.
- Learned 2027-01-02 (WP-237f part 2), from a review of the proposal in #1805.
