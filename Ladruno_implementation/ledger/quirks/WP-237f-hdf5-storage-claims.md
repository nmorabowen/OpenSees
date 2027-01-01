---
wp: WP-237f
title: "An HDF5 dataset's shape says nothing about what is stored: check its storage before taking memory for it"
date: 2027-01-01
---
### An HDF5 dataset's shape says nothing about what is stored: check its storage before taking memory for it

- **Bites:** a reader that sizes a buffer by `H5Sget_simple_extent_dims` trusts the file. A chunked dataset that was never written states any number
  of rows at no cost, and `H5Dread` fills them with zeros: a 30 KB file made the limit-analysis reader ask for 3 GB. `H5Dget_space_status` is not
  enough to notice. It reports virtual and external datasets as allocated, and it counts chunks without looking at their size: `H5Dwrite_chunk`
  accepts 8 bytes for a chunk that needs a megabyte, and `H5Dread` then copies from beyond its buffer (access violation, or values that were
  never stored). HDF5 1.14.0 also creates a contiguous `(2^64/3 + 1, 3)` dataset with 16 bytes of storage, because the product wraps around, and
  reports that one as allocated.
- **Workaround:** before the read, require a contiguous or compact layout, no external file, and `H5Dget_storage_size` equal to the product of
  the dimensions and the size of the type, computed with an overflow check, as `storedHere()` in `SRC/analysis/limit/LadrunoLimitIO.cpp` does.
  A dataset that was never written stores 0 bytes. To accept chunks, compare the size of each with the one it needs; in 1.14.0
  `H5Dget_chunk_storage_size` answers the nominal size of an unfiltered chunk, so it does not show the fault.
- Learned 2027-01-01 (WP-237f), from the review of #1696.
