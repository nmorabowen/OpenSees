---
wp: WP-237f
title: "HDF5 can lose a write error at H5Dclose: check its return value, not only H5Dwrite's"
date: 2027-01-01
---
### HDF5 can lose a write error at `H5Dclose`: check its return value, not only `H5Dwrite`'s

- **Bites:** HDF5 keeps a small contiguous dataset (below 64 KiB) in a buffer, and it reaches the disk only in `H5Dclose`. If the disk is
  full then, `H5Dwrite` has already succeeded, `H5Dclose` fails, the data are dropped, and `H5Fclose` can still succeed. A writer that closes the
  dataset in a destructor reports success and leaves a file whose dataset holds zeros. The limit-analysis engine did so in 19 of the simulated
  cases, and the contract's validator accepted most of those files.
- **Workaround:** close every dataset and attribute explicitly and treat a negative return value as a failed write, as `writeDataset()` in
  `SRC/analysis/limit/LadrunoLimitIO.cpp` does. Write to a temporary name and rename it only after all of them closed.
- Learned 2027-01-01 (WP-237f), by failing `WriteFile` after a chosen number of blocks.
