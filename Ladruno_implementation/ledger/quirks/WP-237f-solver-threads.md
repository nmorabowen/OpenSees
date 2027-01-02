---
wp: WP-237f
title: "Clarabel's faer on all cores is slower than on one for a small program, and much slower on a busy PC"
pr: "#1813"
date: 2027-01-02
---
### Clarabel's `faer` on all cores is slower than on one for a small program, and much slower on a busy PC

`max_threads = 0` gives Clarabel's built-in linear solver `faer` every core through rayon. A Lower of 768 tetrahedra took 1.9 s with one thread,
2.6 s with four and 11.4 s with 24 on a workstation that other sessions were building on; four such solves side by side passed 60 s. Up to 6,144
tetrahedra (Lower) and 1,536 (Upper) one, four and eight threads made no clear difference. A solve that suddenly needs 100 times longer on a slightly
larger mesh is this, and not the program. `limitAnalysis solve` uses one thread up to 1,500 tetrahedra and at most four above; `-threads` changes it.
MKL PARDISO is the other way round: `max_threads` stays 0 and `MKL_NUM_THREADS` sets the number, because a positive value gives non-finite numbers in
Clarabel 0.11.1.
