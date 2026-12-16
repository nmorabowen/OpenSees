---
wp: WP-260
title: "A failed step's Newton iterates are gone: read them by replay under test FixedNumIter k"
date: 2026-12-06
---
### Script can't see what a failed analyze() step did (gaps, penetration, active set per iteration)

`StaticAnalysis` / `DirectIntegrationAnalysis::analyzeStep` call
`Domain::revertToLastCommit()` on every failure path, so when `analyze()` returns
non-zero the trial state of the failed iterates is already gone. `testNorm()` still
holds the per-iteration norms; nothing else does. Newton is deterministic, so to get
iterate k: rebuild the model, replay every earlier attempt (the failed ones too: in
a frictional contact run, replaying only the accepted increments did not reproduce a
later step), then re-run the failed increment under `test FixedNumIter k`. The step
then "converges" after exactly k iterations and commits iterate k, which the script
reads. Check that the replay reproduces the failure (same `testIter()`) before
trusting it. Reference implementation: `study.py::forensics` under
`Ladruno_files/testbed/wp260_contact_cutback/` on branch `study/1225-contact-cutback`
(closed unmerged as PR #1228; results in #1225). Reproduce with
`git checkout origin/study/1225-contact-cutback -- Ladruno_files/testbed/wp260_contact_cutback`.

Two traps from the same study. (1) Penetration that grows only after the norm has
blown up is a symptom of the divergence, not its cause. Classify only the iterates
up to the divergence onset. (2) On a 1.2k-DOF LadrunoContact footing deck,
`system UmfPack` ran ~40× slower per step than `BandGeneral` (3 s vs 0.08 s,
RCM): profile the solver before blaming contact.
