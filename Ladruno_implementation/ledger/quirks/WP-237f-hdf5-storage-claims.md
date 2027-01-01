---
wp: WP-237f
title: "An HDF5 dataset's shape says nothing about what is stored: check its storage before taking memory for it"
date: 2027-01-01
---
### An HDF5 dataset's shape says nothing about what is stored: check its storage before taking memory for it

- **Bites:** a reader that sizes a buffer by `H5Sget_simple_extent_dims` trusts the file. A chunked dataset that was never written states any number
  of rows at no cost, and `H5Dread` fills them with zeros: a 30 KB file made the limit-analysis reader ask for 3 GB. `H5Dget_space_status` is not
  enough to notice. It reports virtual and external datasets as allocated, and HDF5 1.14.0 creates a contiguous `(2^64/3 + 1, 3)` dataset with
  16 bytes of storage, because the product wraps around, and reports that one as allocated too.
- **Workaround:** before the read, require no filter, no external file, a layout that is not virtual and `H5D_SPACE_STATUS_ALLOCATED`, and check
  the product of the dimensions for overflow. `storedHere()` and `Dataset::read()` in `SRC/analysis/limit/LadrunoLimitIO.cpp` do both.
- Learned 2027-01-01 (WP-237f), from the review of #1696.
