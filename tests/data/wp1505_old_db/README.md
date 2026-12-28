# Databases of a build without the save/restore repair (#1505, #1540, #1541, #1577, #1578)

Written by the build `ladrunoBuild` = `d1c9b9e0322739209a1bad99a20d3c54b026d9b9`, 2026-12-27, whose `SRC` is that of
ladruno 9908efda7. That build kept the lists of the components under the domain stamp (`*.1`, `*.6` and others), wrote no
`<database>.save.<number>`, and put the records of a new save behind those of a save that was refused. A build with the repair
cannot write such files, and it has to read them with the same result.

| Database | Model | Saves |
|---|---|---|
| `fe` | two bars of stiffness 1 and 10 on one node | 9; its lists lie in `*.1` |
| `par` | the same two bars | 9 with two Parameters of elements alive, 8 with two of a pattern. No older build can open them (#1252) |
| `steel1`, `steel2`, `steel3` | two quads in plane stress, `_steel()` | 4, refused after 5 steps, then saved once, twice, three times, every 10 steps |
| `mpm` | a block of 16 particles in mode A, `_model(h=0.5)` | 1 after 6 steps; 3, 4 and 5, refused after a restore, then saved once, twice, three times, the last time after 12 steps |

A number that was refused holds its first records twice. The first copy is the one that the old build reads. After one good save
it is the refused state (`steel1`, `mpm` 3); the second good save went over it (`steel2`, `steel3`, `mpm` 4 and 5). The files do
not tell the two apart.

Used by `test_ladruno_database_files.py` (`fe`, `par`, `steel*`) and `test_ladruno_mpm_restore_before_step.py` (`mpm`). The tests copy
the files first. With `mpm`, 14 steps in all give a largest particle speed of 0.3158893139386745 in the run that was never saved,
and from saves 1, 4 and 5; the writing build gives 0.3159795 from save 3.

To write them again, only on a build before the repair, in `tests/`:

    python -c "import test_ladruno_database_files as A, test_ladruno_mpm_restore_before_step as B; A.write_fixture('data/wp1505_old_db'); B.write_fixture('data/wp1505_old_db')"

The files are binary (`.gitattributes`); git must not change them.
