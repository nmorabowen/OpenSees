---
wp: WP-1806
title: "WP-1806 — CI: the Zone-A tests run in three parts side by side"
pr: "#PRNUM"
date: 2027-01-02
status: "draft"
section: "table"
---
| **WP-1806 — CI: Zone-A in three parts** — The suite (17,700 tests in 699 files) took 65 min in one process, 92 on a slow runner, and two of 17 runs were cancelled at the 100-min limit on 2027-01-02. Now `Zone-A (Ubuntu)` runs part 1 and the new job `zone-a-part` parts 2 and 3 at the same time. `ci/zone_a_parts.py` is a pytest plugin that shares whole files out by their time (`ci/zone_a_times.json`; a file without a time still gets a part): every part collects the whole suite and leaves out what is not its own. As its last step `Zone-A (Ubuntu)` waits for the other two and fails if one did not succeed, if the parts collected different tests, or if a test did not run. It waits itself, and is not a last job behind `needs:`, because such a job has no check run until the parts end and the "skipped" of the draft run would stand for it (WORKFLOW_GOTCHAS section 8). The build steps are in the action `.github/actions/zone-a-build`, the environment of the tests in `ci/run_zone_a_part.sh`. Leaks from one file to another are seen less in shorter processes; the nightly job with the whole suite in one process stays. | CI | — | `.github/workflows/ladruno.yml`, `.github/actions/zone-a-build/action.yml`, `ci/zone_a_parts.py`, `ci/zone_a_times.json`, `ci/run_zone_a_part.sh`, `ci/test_zone_a_parts.py` | draft | #PRNUM |
