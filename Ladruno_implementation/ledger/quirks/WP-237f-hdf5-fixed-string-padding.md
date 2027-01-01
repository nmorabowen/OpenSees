---
wp: WP-237f
title: "A fixed-length HDF5 string has three paddings, and each one ends differently"
date: 2027-01-01
---
### A fixed-length HDF5 string has three paddings, and each one ends differently

- **Bites:** a C++ reader that strips trailing zeros from every fixed-length attribute reads another text than h5py does. `H5T_STR_NULLTERM`
  ends at the first zero, `H5T_STR_NULLPAD` keeps zeros inside the text and drops the trailing ones, and `H5T_STR_SPACEPAD` (Fortran) drops
  trailing blanks. With a hash over the contents, the same file is then accepted by one reader and refused by the other.
- **Workaround:** ask `H5Tget_strpad(type)` and cut by it, as `text()` in `SRC/analysis/limit/LadrunoLimitIO.cpp` does. A variable-length string can
  also come back as a NULL pointer, which is the empty text.
- Learned 2027-01-01 (WP-237f).
