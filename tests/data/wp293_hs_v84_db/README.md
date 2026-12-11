# WP-293 G17 LadrunoHS 84-double fixture

A `database File` written by a pre-G17 binary (`ladrunoBuild` =
`b3119501ceee98396f8773437339e4ee55d100f6`, the WP-293 ledger stub on ladruno
0d9991371, 2026-12-11), whose LadrunoHS wire is 84 doubles (`db.VECs.84.1`).
WP-293 G17 appended the plastic strain tensor `st_n_.eps_p` (doubles 84-89, wire
90), so a current binary must refuse this database: FileDatastore keys vectors
by size, `LadrunoHS::recvSelf - failed to recv vector`, and `restore` raises.
G10, G11 and G05 keep 84 doubles, so this is the "before WP-293" database for
every gap of the WP.

The model (`_v84_deck()` in `tests/test_wp293_g17_hs_state_responses.py`): one
stdBrick, unit cube, equalDOF faces, lateral loads 100 at nodes 2 and 4,
material `LadrunoHS 1 35000 35000 105000 0.5 0 42 12 -sig0 100 -OCR 5`,
`DisplacementControl 5 3 -5e-4`, 10 steps, then `save 1`. On the writing build
the restore gave the saved state back bit for bit (stress
[-100.00000000001883, -100.00000000001882, -286.2890645909358, ...],
gamma_p 0.006451636864934608, regime 1).

`test_v84_database_fails_closed` copies the files to a temporary folder first:
a refused restore leaves an empty `db.VECs.90.1` behind.

Regenerate only on a binary with the 84-double wire (b3119501c to f37466ae5).
The files are binary (`.gitattributes`); never let git normalise them.
