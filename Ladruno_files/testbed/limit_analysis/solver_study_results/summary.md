# WP-237d solver study, rechecked under the amended checker

Base: reference 0efe74701 + checker 98224768c (0.3.1, contract amendment 6). Driver: `Ladruno_files/testbed/limit_analysis/solver_study.py` (`table`). Data: `limit_study_237d_031`. Date: 2026-12-24. Rows 214; failed jobs 10; failed rechecks 0; gate-admissible certificates 159; classification changes 15.

Every value below is a certified bound read through `read_gate_certificate`, unless it is in the estimates column. Gap = (U - L) / ((U + L) / 2), computed only for a certified pair on one mesh.

## Frozen gap gates (contract `evaluate_case`)

| case | gate | limit | gate mesh run | meshes run | gap gate | case passed | withheld | P0 blocking |
|---|---|---|---|---|---|---|---|---|
| dp_prandtl_cohesion_thin_slab | MAX_GAP_PRANDTL m3 | 0.1 | True | [0, 1, 2, 3] | pass | True | False | False |
| dp_prandtl_surcharge_thin_slab | MAX_GAP_PRANDTL m3 | 0.1 | True | [0, 1, 2, 3] | pass | True | False | False |
| tresca_strip_vm_thin_slab | MAX_GAP_STRIP m3 | 0.05 | True | [0, 1, 2, 3] | pass | True | False | False |
| tresca_strip_weighted_insensitive | MAX_GAP_STRIP m3 | 0.05 | True | [0, 1, 2, 3] | pass | True | False | False |

## P0 gate of the true-3D cases (contract `evaluate_case`, amendment 3)

Every gate line of the contract: meshes 0 to 4 and the nested pair (0, 4). Mesh 5 gates nothing. A cell is `pass` or the evaluator's cause with its meshes; `missing` means that no record was offered, `unchecked` that a stored result has neither a certificate nor a refusal. For kinematic_status the evaluator says `missing` also of a record that is no pass; those are listed below the table.

| case | meshes run | kinematic_status | certified_upper | certified_bracket | upper_nonincrease | lower_nondecrease | invalid records | case passed | withheld | P0 blocking | stop |
|---|---|---|---|---|---|---|---|---|---|---|---|
| upper3d_fixed_phi00 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_fixed_phi10 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_fixed_phi20 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_fixed_phi30 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_roller_phi00 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_roller_phi10 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_roller_phi20 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |
| upper3d_roller_phi30 | [0, 1, 2, 3, 4, 5] | pass | pass | pass | pass | pass | - | True | False | False | False |

Kinematic records that are no pass:

- none

## Lost and unreadable files

Left by a job killed while it wrote, or by a recheck directory whose results were moved. None of them is a pass in the gates above. A certificate or refusal without its result is the invalid record `certificate_without_candidate`. An unreadable result, the result of an unreadable certificate or row, and a result that a recheck no longer found are `unchecked`. A result that is gone and never had a certificate or refusal leaves nothing to offer: `missing`.

- none

## P4 targets of the true-3D cases (targets, not gates)

The certified gap that adaptive meshing must reach at P4 at a fixed budget. The gaps are the contract's `record gap` lines on the uniform meshes, mesh 5 included: evidence, judged by nothing here.

| case | P4 target | value | gap m0 | gap m1 | gap m2 | gap m3 | gap m4 | gap m5 |
|---|---|---|---|---|---|---|---|---|
| upper3d_fixed_phi00 | MAX_GAP_3D_VM | 0.3 | 1.29797 | 0.608033 | 0.859308 | 0.341182 | 0.936369 | missing |
| upper3d_fixed_phi10 | MAX_GAP_3D_DP | 0.5 | 1.21972 | 1.46751 | 0.911692 | 0.509607 | 0.907091 | missing |
| upper3d_fixed_phi20 | MAX_GAP_3D_DP | 0.5 | 1.60341 | 1.44974 | 1.25123 | 0.702591 | 1.14374 | missing |
| upper3d_fixed_phi30 | MAX_GAP_3D_DP | 0.5 | 1.79604 | 1.61206 | 1.50981 | 0.9925 | 1.4222 | missing |
| upper3d_roller_phi00 | MAX_GAP_3D_VM | 0.3 | 1.28041 | 0.604564 | 0.857828 | 0.3412 | 0.935676 | missing |
| upper3d_roller_phi10 | MAX_GAP_3D_DP | 0.5 | 1.18199 | 1.46715 | 0.910275 | 0.509603 | 0.900974 | missing |
| upper3d_roller_phi20 | MAX_GAP_3D_DP | 0.5 | 1.57055 | 1.44218 | 1.22633 | 0.702188 | 1.13233 | missing |
| upper3d_roller_phi30 | MAX_GAP_3D_DP | 0.5 | 1.7476 | 1.58289 | 1.49036 | 0.984922 | 1.39676 | missing |

## Best certified bounds per mesh

| case | m | Lower | Upper jump | gap jump | Upper P2c | gap P2c | estimates (no certificate) |
|---|---|---|---|---|---|---|---|
| dp_prandtl_cohesion_thin_slab | 0 | 12.3166 | 15.9171 | 0.25505 | 18.1116 | 0.380897 |  |
| dp_prandtl_cohesion_thin_slab | 1 | 13.6399 | 15.4066 | 0.121641 | 16.5047 | 0.190069 |  |
| dp_prandtl_cohesion_thin_slab | 2 | 13.3896 | 15.398 | 0.13953 | 16.4863 | 0.207304 |  |
| dp_prandtl_cohesion_thin_slab | 3 | 13.9598 | 15.1256 | 0.0801647 | 15.6873 | 0.11654 |  |
| dp_prandtl_surcharge_thin_slab | 0 | 5.48284 | 6.79336 | 0.213506 | 7.59208 | 0.32264 |  |
| dp_prandtl_surcharge_thin_slab | 1 | 5.96447 | 6.60761 | 0.102312 | 7.00727 | 0.16078 |  |
| dp_prandtl_surcharge_thin_slab | 2 | 5.87335 | 6.60446 | 0.117187 | 7.00056 | 0.175116 |  |
| dp_prandtl_surcharge_thin_slab | 3 | 6.08106 | 6.50554 | 0.0674499 | 6.70979 | 0.0983092 |  |
| tresca_strip_vm_thin_slab | 0 | 4.68445 | 5.32841 | 0.128627 | 6.16882 | 0.273535 |  |
| tresca_strip_vm_thin_slab | 1 | 4.9398 | 5.23422 | 0.057876 | 5.67984 | 0.139371 |  |
| tresca_strip_vm_thin_slab | 2 | 4.90825 | 5.23301 | 0.0640474 | 5.67342 | 0.144622 |  |
| tresca_strip_vm_thin_slab | 3 | 5.00521 | 5.18571 | 0.0354231 | 5.41681 | 0.0789869 |  |
| tresca_strip_weighted_insensitive | 0 | 4.68445 | 5.32841 | 0.128627 | 6.16882 | 0.273535 |  |
| tresca_strip_weighted_insensitive | 1 | 4.9398 | 5.23422 | 0.057876 | 5.67984 | 0.139371 |  |
| tresca_strip_weighted_insensitive | 2 | 4.90825 | 5.23301 | 0.0640474 | 5.67342 | 0.144622 |  |
| tresca_strip_weighted_insensitive | 3 | 5.00521 | 5.18571 | 0.0354233 | 5.41681 | 0.0789871 |  |
| upper3d_fixed_phi00 | 0 | 2.62056 | 12.3108 | 1.29797 | - | - |  |
| upper3d_fixed_phi00 | 1 | 3.95218 | 7.40493 | 0.608033 | - | - |  |
| upper3d_fixed_phi00 | 2 | 3.11259 | 7.80215 | 0.859308 | - | - |  |
| upper3d_fixed_phi00 | 3 | 4.54801 | 6.41885 | 0.341182 | - | - | upper_control=41.2072 |
| upper3d_fixed_phi00 | 4 | 3.3484 | 9.24394 | 0.936369 | - | - |  |
| upper3d_fixed_phi00 | 5 | - | - | - | - | - | upper_jump=5.92864 |
| upper3d_fixed_phi10 | 0 | 4.49309 | 18.5401 | 1.21972 | 50.7729 | 1.6748 |  |
| upper3d_fixed_phi10 | 1 | 2.20871 | 14.3829 | 1.46751 | 31.2242 | 1.73574 |  |
| upper3d_fixed_phi10 | 2 | 5.21902 | 13.9631 | 0.911692 | 24.5811 | 1.29946 |  |
| upper3d_fixed_phi10 | 3 | 6.77762 | 11.4125 | 0.509607 | 14.8957 | 0.749132 |  |
| upper3d_fixed_phi10 | 4 | 5.27308 | 14.0262 | 0.907091 | - | - |  |
| upper3d_fixed_phi10 | 5 | - | - | - | - | - |  |
| upper3d_fixed_phi20 | 0 | 3.41074 | 30.9903 | 1.60341 | 69.1953 | 1.8121 |  |
| upper3d_fixed_phi20 | 1 | 4.4873 | 28.1324 | 1.44974 | 56.0415 | 1.70346 |  |
| upper3d_fixed_phi20 | 2 | 6.72196 | 29.1876 | 1.25123 | 48.8333 | 1.51602 |  |
| upper3d_fixed_phi20 | 3 | 10.3327 | 21.5237 | 0.702591 | 28.1901 | 0.927109 |  |
| upper3d_fixed_phi20 | 4 | 6.08652 | 22.3464 | 1.14374 | - | - |  |
| upper3d_fixed_phi20 | 5 | - | - | - | - | - |  |
| upper3d_fixed_phi30 | 0 | 5.55602 | 103.406 | 1.79604 | 278.194 | 1.92168 |  |
| upper3d_fixed_phi30 | 1 | 8.32297 | 77.4934 | 1.61206 | 156.729 | 1.79829 |  |
| upper3d_fixed_phi30 | 2 | 9.28002 | 66.4453 | 1.50981 | 108.097 | 1.68375 |  |
| upper3d_fixed_phi30 | 3 | 16.2393 | 48.2345 | 0.9925 | 61.9739 | 1.16948 |  |
| upper3d_fixed_phi30 | 4 | 9.52199 | 56.3969 | 1.4222 | - | - |  |
| upper3d_fixed_phi30 | 5 | - | - | - | - | - |  |
| upper3d_roller_phi00 | 0 | 2.62055 | 11.9463 | 1.28041 | 26.9961 | 1.64607 |  |
| upper3d_roller_phi00 | 1 | 3.95213 | 7.3766 | 0.604564 | 20.0405 | 1.34111 |  |
| upper3d_roller_phi00 | 2 | 3.1127 | 7.7883 | 0.857828 | 19.3479 | 1.44566 |  |
| upper3d_roller_phi00 | 3 | 4.54799 | 6.41895 | 0.3412 | - | - | upper_control=19.041 |
| upper3d_roller_phi00 | 4 | 3.34842 | 9.23579 | 0.935676 | - | - |  |
| upper3d_roller_phi00 | 5 | - | - | - | - | - | upper_jump=5.92781 |
| upper3d_roller_phi10 | 0 | 4.49281 | 17.4767 | 1.18199 | 32.2713 | 1.51117 |  |
| upper3d_roller_phi10 | 1 | 2.20372 | 14.3392 | 1.46715 | 25.6691 | 1.68375 |  |
| upper3d_roller_phi10 | 2 | 5.21882 | 13.9377 | 0.910275 | 22.6274 | 1.25034 |  |
| upper3d_roller_phi10 | 3 | 6.7774 | 11.4121 | 0.509603 | 14.8644 | 0.747348 |  |
| upper3d_roller_phi10 | 4 | 5.27302 | 13.9186 | 0.900974 | - | - |  |
| upper3d_roller_phi10 | 5 | - | - | - | - | - |  |
| upper3d_roller_phi20 | 0 | 3.38748 | 28.164 | 1.57055 | 46.4855 | 1.72831 |  |
| upper3d_roller_phi20 | 1 | 4.48346 | 27.6664 | 1.44218 | 42.006 | 1.61424 |  |
| upper3d_roller_phi20 | 2 | 6.71953 | 28.0216 | 1.22633 | 38.8173 | 1.40975 |  |
| upper3d_roller_phi20 | 3 | 10.3272 | 21.5024 | 0.702188 | 27.307 | 0.90236 |  |
| upper3d_roller_phi20 | 4 | 6.08628 | 21.9718 | 1.13233 | - | - |  |
| upper3d_roller_phi20 | 5 | - | - | - | - | - | upper_jump=17.9527 |
| upper3d_roller_phi30 | 0 | 5.53594 | 82.1978 | 1.7476 | 116.39 | 1.81838 |  |
| upper3d_roller_phi30 | 1 | 8.31374 | 71.4128 | 1.58289 | 93.3954 | 1.67304 |  |
| upper3d_roller_phi30 | 2 | 9.27967 | 63.554 | 1.49036 | 82.4031 | 1.59514 |  |
| upper3d_roller_phi30 | 3 | 16.2367 | 47.7454 | 0.984922 | 57.8532 | 1.12341 |  |
| upper3d_roller_phi30 | 4 | 9.52204 | 53.6169 | 1.39676 | - | - |  |
| upper3d_roller_phi30 | 5 | - | - | - | - | - | upper_jump=34.9572 |

## Classification changes under the amended checker

- `dp_prandtl_cohesion_thin_slab.m1.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: no_value -> certified_bound, gate admissible True, reasons []
- `dp_prandtl_cohesion_thin_slab.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: no_value -> certified_bound, gate admissible True, reasons []
- `dp_prandtl_surcharge_thin_slab.m1.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: no_value -> certified_bound, gate admissible True, reasons []
- `dp_prandtl_surcharge_thin_slab.m3.q.lower.p1d-vertex.v0.clarabel-faer.nodyn_relgap1e-3`: no_value -> certified_bound, gate admissible True, reasons []
- `dp_prandtl_surcharge_thin_slab.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: no_value -> certified_bound, gate admissible True, reasons []
- `upper3d_fixed_phi10.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_fixed_phi10.m3.q.upper.p2c-vertex.v0.clarabel-faer`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_fixed_phi10.m3.q.upper.p2d-jump-bernstein.v0.clarabel-faer`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_fixed_phi10.m5.q.upper.p2d-jump-bernstein.v0.clarabel-faer`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_roller_phi10.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_roller_phi10.m3.q.upper.p2c-vertex.v0.clarabel-faer`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_roller_phi10.m3.q.upper.p2d-jump-bernstein.v0.clarabel-faer`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_roller_phi10.m5.q.upper.p2d-jump-bernstein.v0.clarabel-faer`: certified_bound -> certified_bound, gate admissible False, reasons [] superseded_problem: the contract lists another problem for this case and mesh
- `upper3d_roller_phi30.m0.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: estimate -> certified_bound, gate admissible True, reasons []
- `upper3d_roller_phi30.m4.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`: estimate -> certified_bound, gate admissible True, reasons []

## Failed jobs (error, crash, incomplete, memory guard, timeout)

- `dp_prandtl_cohesion_thin_slab.m1.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3: timeout`
- `dp_prandtl_cohesion_thin_slab.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3: timeout`
- `dp_prandtl_surcharge_thin_slab.m1.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3: timeout`
- `dp_prandtl_surcharge_thin_slab.m3.q.lower.p1d-vertex.v0.clarabel-faer.nodyn_relgap1e-3: timeout`
- `dp_prandtl_surcharge_thin_slab.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3: timeout`
- `upper3d_fixed_phi10.m5.q.lower.p1d-vertex.v0.clarabel-faer.presolve_diag: incomplete`
- `upper3d_fixed_phi10.m5.q.lower.p1d-vertex.v0.clarabel-faer.presolve_reg_ir: incomplete`
- `upper3d_fixed_phi10.m5.q.lower.p1d-vertex.v0.clarabel-faer.presolve_relgap5e-3: incomplete`
- `upper3d_fixed_phi20.m5.q.upper.p2d-jump-bernstein.v0.clarabel-faer: timeout`
- `upper3d_fixed_phi30.m5.q.upper.p2d-jump-bernstein.v0.clarabel-faer: timeout`

## Rows on a superseded mesh (true of the old problem, counted nowhere above)

- `upper3d_fixed_phi10.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`
- `upper3d_fixed_phi10.m3.q.upper.p2c-vertex.v0.clarabel-faer`
- `upper3d_fixed_phi10.m3.q.upper.p2d-jump-bernstein.v0.clarabel-faer`
- `upper3d_fixed_phi10.m5.q.lower.p1d-vertex.v0.clarabel-faer.presolve_relgap5e-3`
- `upper3d_fixed_phi10.m5.q.upper.p2d-jump-bernstein.v0.clarabel-faer`
- `upper3d_roller_phi10.m3.q.lower.p1d-vertex.v0.clarabel-faer.relgap1e-3`
- `upper3d_roller_phi10.m3.q.upper.p2c-vertex.v0.clarabel-faer`
- `upper3d_roller_phi10.m3.q.upper.p2d-jump-bernstein.v0.clarabel-faer`
- `upper3d_roller_phi10.m5.q.upper.p2d-jump-bernstein.v0.clarabel-faer`

## Rows

| case | m | formulation | solver | outcome | status | it | solve s | peak GB | old cert | cert | value | kappa_eq |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dp_prandtl_cohesion_thin_slab | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 23 | 10.472 | 0.282 | certified_bound | certified_bound | 12.3166 | 134.1279284578997 |
| dp_prandtl_cohesion_thin_slab | 0 | p2c-vertex | clarabel-faer | completed | solved | 22 | 6.523 | 0.17 | certified_bound | certified_bound | 18.1116 | 4.000000000000614 |
| dp_prandtl_cohesion_thin_slab | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 26 | 20.28 | 0.301 | certified_bound | certified_bound | 15.9171 | 5.000000000001396 |
| dp_prandtl_cohesion_thin_slab | 1 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | almost_solved | 28 | 140.236 | 11.628 | certified_bound | certified_bound | 13.6399 | 610.201030585892 |
| dp_prandtl_cohesion_thin_slab | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | timeout | almost_solved | 27 | 132.543 | 9.54 | no_value | certified_bound | 13.6398 | 610.2010306214179 |
| dp_prandtl_cohesion_thin_slab | 1 | p2c-vertex | clarabel-faer | completed | solved | 22 | 66.004 | 0.909 | certified_bound | certified_bound | 16.5047 | 6.782329983129692 |
| dp_prandtl_cohesion_thin_slab | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 38 | 456.935 | 3.397 | certified_bound | certified_bound | 15.4066 | 9.848857801814733 |
| dp_prandtl_cohesion_thin_slab | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 30 | 60.22 | 2.071 | certified_bound | certified_bound | 13.3896 | 346.67439629153023 |
| dp_prandtl_cohesion_thin_slab | 2 | p2c-vertex | clarabel-faer | completed | solved | 23 | 32.328 | 0.476 | certified_bound | certified_bound | 16.4863 | 5.291502622130908 |
| dp_prandtl_cohesion_thin_slab | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 35 | 127.62 | 1.04 | certified_bound | certified_bound | 15.398 | 7.000000000004985 |
| dp_prandtl_cohesion_thin_slab | 3 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | almost_solved | 28 | 248.752 | 37.285 | certified_bound | certified_bound | 13.9598 | 938.3904276739399 |
| dp_prandtl_cohesion_thin_slab | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | timeout | almost_solved | 26 | 230.101 | 25.784 | no_value | certified_bound | 13.9587 | 938.3904276795798 |
| dp_prandtl_cohesion_thin_slab | 3 | p2c-vertex | clarabel-faer | completed | solved | 28 | 181.925 | 1.883 | certified_bound | certified_bound | 15.6873 | 7.21110255093357 |
| dp_prandtl_cohesion_thin_slab | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 60 | 996.108 | 4.254 | certified_bound | certified_bound | 15.1256 | 9.848857801814733 |
| dp_prandtl_surcharge_thin_slab | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 20 | 8.888 | 0.297 | certified_bound | certified_bound | 5.48284 | 136.83642880058224 |
| dp_prandtl_surcharge_thin_slab | 0 | p2c-vertex | clarabel-faer | completed | solved | 21 | 5.875 | 0.17 | certified_bound | certified_bound | 7.59208 | 4.000000000000614 |
| dp_prandtl_surcharge_thin_slab | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 26 | 19.478 | 0.301 | certified_bound | certified_bound | 6.79336 | 5.000000000001395 |
| dp_prandtl_surcharge_thin_slab | 1 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | solved | 25 | 133.444 | 11.944 | certified_bound | certified_bound | 5.96447 | 615.8658313401884 |
| dp_prandtl_surcharge_thin_slab | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | timeout | solved | 25 | 124.929 | 9.596 | no_value | certified_bound | 5.96447 | 615.8658313401884 |
| dp_prandtl_surcharge_thin_slab | 1 | p2c-vertex | clarabel-faer | completed | solved | 22 | 72.574 | 0.903 | certified_bound | certified_bound | 7.00727 | 6.782329983129692 |
| dp_prandtl_surcharge_thin_slab | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 38 | 544.732 | 3.379 | certified_bound | certified_bound | 6.60761 | 9.848857801814733 |
| dp_prandtl_surcharge_thin_slab | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 27 | 54.234 | 2.463 | certified_bound | certified_bound | 5.87335 | 350.3598181351096 |
| dp_prandtl_surcharge_thin_slab | 2 | p2c-vertex | clarabel-faer | completed | solved | 22 | 31.53 | 0.477 | certified_bound | certified_bound | 7.00056 | 5.291502622130908 |
| dp_prandtl_surcharge_thin_slab | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 36 | 136.569 | 1.038 | certified_bound | certified_bound | 6.60446 | 7.000000000004985 |
| dp_prandtl_surcharge_thin_slab | 3 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | timeout | solved | 26 | 239.717 | 25.869 | no_value | certified_bound | 6.08103 | 943.440866614509 |
| dp_prandtl_surcharge_thin_slab | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | timeout | solved | 26 | 229.125 | 25.871 | no_value | certified_bound | 6.08106 | 943.4408666064563 |
| dp_prandtl_surcharge_thin_slab | 3 | p2c-vertex | clarabel-faer | completed | solved | 28 | 198.184 | 1.879 | certified_bound | certified_bound | 6.70979 | 7.21110255093357 |
| dp_prandtl_surcharge_thin_slab | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 60 | 1123.592 | 4.301 | certified_bound | certified_bound | 6.50554 | 9.848857801814733 |
| tresca_strip_vm_thin_slab | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 21 | 0.136 | 0.515 | certified_bound | certified_bound | 4.68445 | 52.528272420757695 |
| tresca_strip_vm_thin_slab | 0 | p2c-vertex | clarabel-faer | completed | solved | 10 | 0.788 | 0.18 | certified_bound | certified_bound | 6.16882 | 80.76769597976774 |
| tresca_strip_vm_thin_slab | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 19 | 3.108 | 0.506 | certified_bound | certified_bound | 5.32841 | 141.83873472229698 |
| tresca_strip_vm_thin_slab | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 13.95 | 0.824 | certified_bound | certified_bound | 4.9398 | 382.0840360688859 |
| tresca_strip_vm_thin_slab | 1 | p2c-vertex | clarabel-faer | completed | solved | 13 | 9.26 | 1.31 | certified_bound | certified_bound | 5.67984 | 260.17403785104466 |
| tresca_strip_vm_thin_slab | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 33 | 77.234 | 0.592 | certified_bound | certified_bound | 5.23422 | 625.0669861452997 |
| tresca_strip_vm_thin_slab | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 27 | 8.695 | 0.289 | certified_bound | certified_bound | 4.90825 | 179.73182678237677 |
| tresca_strip_vm_thin_slab | 2 | p2c-vertex | clarabel-faer | completed | solved | 13 | 4.412 | 0.614 | certified_bound | certified_bound | 5.67342 | 110.8583281446743 |
| tresca_strip_vm_thin_slab | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 31 | 24.696 | 0.268 | certified_bound | certified_bound | 5.23301 | 258.08704353047744 |
| tresca_strip_vm_thin_slab | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 23 | 32.138 | 1.99 | certified_bound | certified_bound | 5.00521 | 465.1382552444589 |
| tresca_strip_vm_thin_slab | 3 | p2c-vertex | clarabel-faer | completed | solved | 16 | 26.173 | 1.142 | certified_bound | certified_bound | 5.41681 | 342.24437332360304 |
| tresca_strip_vm_thin_slab | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 45 | 177.841 | 0.805 | certified_bound | certified_bound | 5.18571 | 731.3158479620089 |
| tresca_strip_weighted_insensitive | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 21 | 0.128 | 0.519 | certified_bound | certified_bound | 4.68445 | 52.71102027243082 |
| tresca_strip_weighted_insensitive | 0 | p2c-vertex | clarabel-faer | completed | solved | 10 | 0.757 | 0.169 | certified_bound | certified_bound | 6.16882 | 80.76769597976774 |
| tresca_strip_weighted_insensitive | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 19 | 3.016 | 0.501 | certified_bound | certified_bound | 5.32841 | 141.83873472229698 |
| tresca_strip_weighted_insensitive | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 13.315 | 0.826 | certified_bound | certified_bound | 4.9398 | 382.6768250706887 |
| tresca_strip_weighted_insensitive | 1 | p2c-vertex | clarabel-faer | completed | solved | 13 | 9.053 | 1.31 | certified_bound | certified_bound | 5.67984 | 260.17403785104466 |
| tresca_strip_weighted_insensitive | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 33 | 72.453 | 0.591 | certified_bound | certified_bound | 5.23422 | 625.0669861452997 |
| tresca_strip_weighted_insensitive | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 29 | 10.017 | 0.286 | certified_bound | certified_bound | 4.90825 | 180.42947854115636 |
| tresca_strip_weighted_insensitive | 2 | p2c-vertex | clarabel-faer | completed | solved | 13 | 4.525 | 0.613 | certified_bound | certified_bound | 5.67342 | 110.8583281446743 |
| tresca_strip_weighted_insensitive | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 31 | 25.241 | 0.268 | certified_bound | certified_bound | 5.23301 | 258.08704353047744 |
| tresca_strip_weighted_insensitive | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 23 | 34.248 | 2.178 | certified_bound | certified_bound | 5.00521 | 466.09700657804274 |
| tresca_strip_weighted_insensitive | 3 | p2c-vertex | clarabel-faer | completed | solved | 16 | 27.298 | 1.111 | certified_bound | certified_bound | 5.41681 | 342.24437332360304 |
| tresca_strip_weighted_insensitive | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 45 | 184.805 | 0.805 | certified_bound | certified_bound | 5.18571 | 731.3158479617715 |
| upper3d_fixed_phi00 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 16 | 2.757 | 1.013 | certified_bound | certified_bound | 2.62056 | 190.30557581623376 |
| upper3d_fixed_phi00 | 0 | p2c-vertex | clarabel-faer | completed | primal_infeasible | 7 | 0.36 | 0.097 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 26 | 6.84 | 0.707 | certified_bound | certified_bound | 12.3108 | 54.771413964516384 |
| upper3d_fixed_phi00 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 18 | 6.844 | 0.242 | certified_bound | certified_bound | 3.95218 | 326.93008648497954 |
| upper3d_fixed_phi00 | 1 | p2c-vertex | clarabel-faer | completed | primal_infeasible | 7 | 0.735 | 0.124 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 22 | 12.132 | 0.283 | certified_bound | certified_bound | 7.40493 | 130.07749573970202 |
| upper3d_fixed_phi00 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 17 | 16.062 | 0.305 | certified_bound | certified_bound | 3.11259 | 1302.694072610667 |
| upper3d_fixed_phi00 | 2 | p2c-vertex | clarabel-faer | completed | primal_infeasible | 9 | 1.796 | 0.181 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 25 | 34.023 | 0.411 | certified_bound | certified_bound | 7.80215 | 155.28068610955668 |
| upper3d_fixed_phi00 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 15 | 67.528 | 1.027 | certified_bound | certified_bound | 4.54801 | 8299.439722091878 |
| upper3d_fixed_phi00 | 3 | p2c-vertex | clarabel-faer | completed | solved | 97 | 58.748 | 0.962 | capacity_refusal | capacity_refusal | None | None |
| upper3d_fixed_phi00 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 38 | 270.19 | 3.548 | certified_bound | certified_bound | 6.41885 | 798.6907097998621 |
| upper3d_fixed_phi00 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 46.488 | 0.866 | certified_bound | certified_bound | 3.3484 | 50396.994635045805 |
| upper3d_fixed_phi00 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 33 | 119.535 | 0.96 | certified_bound | certified_bound | 9.24394 | 252.99098450576759 |
| upper3d_fixed_phi00 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 14 | 1534.616 | 20.173 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 14 | 1546.774 | 20.182 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 14 | 1473.175 | 20.202 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 14 | 1502.114 | 20.164 | no_value | no_value | None | None |
| upper3d_fixed_phi00 | 5 | p2d-jump-bernstein | clarabel-faer | completed | solved | 59 | 10268.417 | 32.205 | capacity_refusal | capacity_refusal | None | None |
| upper3d_fixed_phi10 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 20 | 4.958 | 1.234 | certified_bound | certified_bound | 4.49309 | 201.49417062556378 |
| upper3d_fixed_phi10 | 0 | p2c-vertex | clarabel-faer | completed | solved | 15 | 1.146 | 0.159 | certified_bound | certified_bound | 50.7729 | 5.478909829040178 |
| upper3d_fixed_phi10 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 20 | 6.698 | 0.18 | certified_bound | certified_bound | 18.5401 | 7.816403345147599 |
| upper3d_fixed_phi10 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 18 | 6.653 | 0.238 | certified_bound | certified_bound | 2.20871 | 431.2789052780773 |
| upper3d_fixed_phi10 | 1 | p2c-vertex | clarabel-faer | completed | solved | 18 | 1.871 | 0.167 | certified_bound | certified_bound | 31.2242 | 8.124041368595996 |
| upper3d_fixed_phi10 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 19 | 9.876 | 0.249 | certified_bound | certified_bound | 14.3829 | 12.52996432951544 |
| upper3d_fixed_phi10 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 23.299 | 0.313 | certified_bound | certified_bound | 5.21902 | 1084.6988996450375 |
| upper3d_fixed_phi10 | 2 | p2c-vertex | clarabel-faer | completed | solved | 18 | 5.032 | 0.258 | certified_bound | certified_bound | 24.5811 | 9.899495441874516 |
| upper3d_fixed_phi10 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 28 | 47.309 | 0.528 | certified_bound | certified_bound | 13.9631 | 15.52417772827333 |
| upper3d_fixed_phi10 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 17 | 81.49 | 0.902 | certified_bound | certified_bound | None | 5478.477360247055 |
| upper3d_fixed_phi10 | 3 | p1d-vertex | clarabel-pardiso.relgap1e-3 | completed | almost_solved | 20 | 6.494 | 0.938 | None | certified_bound | 6.77762 | 5478.477702411783 |
| upper3d_fixed_phi10 | 3 | p2c-vertex | clarabel-faer | completed | solved | 21 | 18.024 | 0.408 | certified_bound | certified_bound | None | 21.400958095372744 |
| upper3d_fixed_phi10 | 3 | p2c-vertex | clarabel-pardiso | completed | solved | 21 | 9.671 | 0.494 | None | certified_bound | 14.8957 | 21.40095803445755 |
| upper3d_fixed_phi10 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 34 | 228.243 | 1.736 | certified_bound | certified_bound | None | 47.452211867652515 |
| upper3d_fixed_phi10 | 3 | p2d-jump-bernstein | clarabel-pardiso | completed | solved | 34 | 38.508 | 1.952 | None | certified_bound | 11.4125 | 47.45221186765596 |
| upper3d_fixed_phi10 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 20 | 68.943 | 0.965 | certified_bound | certified_bound | 5.27308 | 12357.078334524764 |
| upper3d_fixed_phi10 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 29 | 130.954 | 1.376 | certified_bound | certified_bound | 14.0262 | 21.719349611798553 |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 41 | 4066.284 | 19.114 | no_value | no_value | None | None |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 41 | 4066.993 | 19.138 | no_value | no_value | None | None |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer.presolve_diag | incomplete | numerical_error | 16 | 1663.593 | None | no_value | no_value | None | None |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer.presolve_reg_ir | incomplete | numerical_error | 7 | 791.846 | None | no_value | no_value | None | None |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer.presolve_relgap5e-3 | incomplete | almost_solved | 16 | 1573.085 | None | capacity_refusal | capacity_refusal | None | None |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 16 | 1790.89 | 19.054 | no_value | no_value | None | None |
| upper3d_fixed_phi10 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 16 | 1646.941 | 19.054 | no_value | no_value | None | None |
| upper3d_fixed_phi10 | 5 | p2d-jump-bernstein | clarabel-faer | completed | solved | 52 | 8367.757 | 35.093 | certified_bound | certified_bound | None | 100.36734847079913 |
| upper3d_fixed_phi20 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 20 | 4.795 | 1.321 | certified_bound | certified_bound | 3.41074 | 94.36028085751488 |
| upper3d_fixed_phi20 | 0 | p2c-vertex | clarabel-faer | completed | solved | 15 | 1.175 | 0.16 | certified_bound | certified_bound | 69.1953 | 5.831120331489967 |
| upper3d_fixed_phi20 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 19 | 6.514 | 0.216 | certified_bound | certified_bound | 30.9903 | 8.544477161714893 |
| upper3d_fixed_phi20 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 7.785 | 0.244 | certified_bound | certified_bound | 4.4873 | 796.1280382617884 |
| upper3d_fixed_phi20 | 1 | p2c-vertex | clarabel-faer | completed | solved | 17 | 2.06 | 0.193 | certified_bound | certified_bound | 56.0415 | 8.124038404662459 |
| upper3d_fixed_phi20 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 21 | 11.749 | 0.252 | certified_bound | certified_bound | 28.1324 | 17.41006312846692 |
| upper3d_fixed_phi20 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 21.959 | 0.315 | certified_bound | certified_bound | 6.72196 | 1882.3570137348072 |
| upper3d_fixed_phi20 | 2 | p2c-vertex | clarabel-faer | completed | solved | 19 | 5.128 | 0.197 | certified_bound | certified_bound | 48.8333 | 9.8994951933521 |
| upper3d_fixed_phi20 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 28 | 43.666 | 0.57 | certified_bound | certified_bound | 29.1876 | 21.665999964615434 |
| upper3d_fixed_phi20 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 20 | 90.051 | 1.003 | certified_bound | certified_bound | 10.3327 | 5244.464186875675 |
| upper3d_fixed_phi20 | 3 | p2c-vertex | clarabel-faer | completed | solved | 21 | 16.634 | 0.406 | certified_bound | certified_bound | 28.1901 | 21.213221203407883 |
| upper3d_fixed_phi20 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 37 | 225.013 | 1.924 | certified_bound | certified_bound | 21.5237 | 55.006041356031304 |
| upper3d_fixed_phi20 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 23 | 72.453 | 0.939 | certified_bound | certified_bound | 6.08652 | 2095.2421139887456 |
| upper3d_fixed_phi20 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 27 | 114.492 | 1.316 | certified_bound | certified_bound | 22.3464 | 27.57491071932136 |
| upper3d_fixed_phi20 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 27 | 2740.356 | 19.277 | no_value | no_value | None | None |
| upper3d_fixed_phi20 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 27 | 2746.52 | 19.311 | no_value | no_value | None | None |
| upper3d_fixed_phi20 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 17 | 1895.123 | 19.288 | no_value | no_value | None | None |
| upper3d_fixed_phi20 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 17 | 1721.355 | 19.26 | no_value | no_value | None | None |
| upper3d_fixed_phi20 | 5 | p2d-jump-bernstein | clarabel-faer | timeout | solved | 55 | 9492.776 | 31.345 | no_value | no_value | None | None |
| upper3d_fixed_phi30 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 21 | 6.22 | 0.232 | certified_bound | certified_bound | 5.55602 | 380.01356872394825 |
| upper3d_fixed_phi30 | 0 | p2c-vertex | clarabel-faer | completed | solved | 16 | 1.439 | 0.163 | certified_bound | certified_bound | 278.194 | 5.831034236608617 |
| upper3d_fixed_phi30 | 0 | p2d-jump-bernstein | clarabel-faer | completed | almost_solved | 17 | 6.687 | 0.226 | certified_bound | certified_bound | 103.406 | 12.556477903413526 |
| upper3d_fixed_phi30 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 9.909 | 0.252 | certified_bound | certified_bound | 8.32297 | 564.1915438963316 |
| upper3d_fixed_phi30 | 1 | p2c-vertex | clarabel-faer | completed | solved | 21 | 2.926 | 0.14 | certified_bound | certified_bound | 156.729 | 8.124038404662462 |
| upper3d_fixed_phi30 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 18 | 13.152 | 0.284 | certified_bound | certified_bound | 77.4934 | 18.644965926656702 |
| upper3d_fixed_phi30 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 23 | 32.891 | 0.333 | certified_bound | certified_bound | 9.28002 | 4783.899646431996 |
| upper3d_fixed_phi30 | 2 | p2c-vertex | clarabel-faer | completed | solved | 22 | 7.21 | 0.266 | certified_bound | certified_bound | 108.097 | 9.899495276734779 |
| upper3d_fixed_phi30 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 23 | 45.668 | 0.657 | certified_bound | certified_bound | 66.4453 | 26.290050762146404 |
| upper3d_fixed_phi30 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 18 | 98.034 | 1.072 | certified_bound | certified_bound | 16.2393 | 2406.902688145411 |
| upper3d_fixed_phi30 | 3 | p2c-vertex | clarabel-faer | completed | solved | 23 | 21.676 | 0.447 | certified_bound | certified_bound | 61.9739 | 21.21320344168948 |
| upper3d_fixed_phi30 | 3 | p2d-jump-bernstein | clarabel-faer | completed | almost_solved | 33 | 240.429 | 2.243 | certified_bound | certified_bound | 48.2345 | 61.11477910385186 |
| upper3d_fixed_phi30 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 25 | 96.078 | 1.078 | certified_bound | certified_bound | 9.52199 | 3575.5884981724876 |
| upper3d_fixed_phi30 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 25 | 140.837 | 1.636 | certified_bound | certified_bound | 56.3969 | 33.5642648976858 |
| upper3d_fixed_phi30 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | time_limit | 43 | 5533.718 | 24.748 | no_value | no_value | None | None |
| upper3d_fixed_phi30 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | time_limit | 44 | 5638.443 | 24.732 | no_value | no_value | None | None |
| upper3d_fixed_phi30 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 15 | 2319.184 | 24.729 | no_value | no_value | None | None |
| upper3d_fixed_phi30 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 15 | 2021.802 | 24.695 | no_value | no_value | None | None |
| upper3d_fixed_phi30 | 5 | p2d-jump-bernstein | clarabel-faer | timeout | solved | 52 | 12974.273 | 39.96 | no_value | no_value | None | None |
| upper3d_roller_phi00 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 17 | 3.257 | 0.967 | certified_bound | certified_bound | 2.62055 | 211.5163413642738 |
| upper3d_roller_phi00 | 0 | p2c-vertex | clarabel-faer | completed | solved | 10 | 0.557 | 0.231 | certified_bound | certified_bound | 26.9961 | 531.7359399492665 |
| upper3d_roller_phi00 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 15 | 4.098 | 0.942 | certified_bound | certified_bound | 11.9463 | 53.69941231318064 |
| upper3d_roller_phi00 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 24 | 9.436 | 0.242 | certified_bound | certified_bound | 3.95213 | 461.9739500340583 |
| upper3d_roller_phi00 | 1 | p2c-vertex | clarabel-faer | completed | solved | 10 | 1.108 | 0.363 | certified_bound | certified_bound | 20.0405 | 588.8366173986424 |
| upper3d_roller_phi00 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 24 | 13.821 | 0.282 | certified_bound | certified_bound | 7.3766 | 129.40491107847834 |
| upper3d_roller_phi00 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 18.816 | 0.309 | certified_bound | certified_bound | 3.1127 | 2233.1114958498947 |
| upper3d_roller_phi00 | 2 | p2c-vertex | clarabel-faer | completed | solved | 10 | 2.464 | 0.922 | certified_bound | certified_bound | 19.3479 | 2282.1659550191594 |
| upper3d_roller_phi00 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 25 | 36.031 | 0.424 | certified_bound | certified_bound | 7.7883 | 153.71892334614503 |
| upper3d_roller_phi00 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 22 | 107.869 | 1.027 | certified_bound | certified_bound | 4.54799 | 8302.78213841278 |
| upper3d_roller_phi00 | 3 | p2c-vertex | clarabel-faer | completed | solved | 23 | 14.97 | 0.934 | capacity_refusal | capacity_refusal | None | None |
| upper3d_roller_phi00 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 37 | 268.21 | 3.56 | certified_bound | certified_bound | 6.41895 | 752.8452992313843 |
| upper3d_roller_phi00 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 6 | 15.213 | 0.5 | no_value | no_value | None | None |
| upper3d_roller_phi00 | 4 | p1d-vertex | clarabel-pardiso.relgap1e-3 | completed | almost_solved | 25 | 4.391 | 0.682 | None | certified_bound | 3.34842 | 51952.05357612053 |
| upper3d_roller_phi00 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 28 | 98.949 | 0.942 | certified_bound | certified_bound | 9.23579 | 250.3081780867235 |
| upper3d_roller_phi00 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 20 | 2134.284 | 20.212 | no_value | no_value | None | None |
| upper3d_roller_phi00 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 20 | 2129.485 | 20.21 | no_value | no_value | None | None |
| upper3d_roller_phi00 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 12 | 1279.354 | 20.197 | no_value | no_value | None | None |
| upper3d_roller_phi00 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 12 | 1311.822 | 20.167 | no_value | no_value | None | None |
| upper3d_roller_phi00 | 5 | p2d-jump-bernstein | clarabel-faer | completed | solved | 60 | 11904.293 | 31.586 | capacity_refusal | capacity_refusal | None | None |
| upper3d_roller_phi10 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 22 | 5.661 | 1.192 | certified_bound | certified_bound | 4.49281 | 335.6599546380243 |
| upper3d_roller_phi10 | 0 | p2c-vertex | clarabel-faer | completed | solved | 11 | 0.848 | 0.158 | certified_bound | certified_bound | 32.2713 | 5.477727941422222 |
| upper3d_roller_phi10 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 16 | 5.527 | 0.209 | certified_bound | certified_bound | 17.4767 | 7.813764764223074 |
| upper3d_roller_phi10 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 21 | 8.138 | 0.237 | certified_bound | certified_bound | 2.20372 | 697.1139621522365 |
| upper3d_roller_phi10 | 1 | p2c-vertex | clarabel-faer | completed | solved | 13 | 1.343 | 0.185 | certified_bound | certified_bound | 25.6691 | 8.124038437025208 |
| upper3d_roller_phi10 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 20 | 10.733 | 0.234 | certified_bound | certified_bound | 14.3392 | 12.529964350884468 |
| upper3d_roller_phi10 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 24 | 30.563 | 0.314 | certified_bound | certified_bound | 5.21882 | 2550.0708070607157 |
| upper3d_roller_phi10 | 2 | p2c-vertex | clarabel-faer | completed | solved | 14 | 3.698 | 0.212 | certified_bound | certified_bound | 22.6274 | 9.899495441874508 |
| upper3d_roller_phi10 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 24 | 40.894 | 0.524 | certified_bound | certified_bound | 13.9377 | 15.52417764031314 |
| upper3d_roller_phi10 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 24 | 118.624 | 0.921 | certified_bound | certified_bound | None | 5494.207516648121 |
| upper3d_roller_phi10 | 3 | p1d-vertex | clarabel-pardiso.relgap1e-3 | completed | almost_solved | 19 | 6.602 | 0.949 | None | certified_bound | 6.7774 | 5494.207561379486 |
| upper3d_roller_phi10 | 3 | p2c-vertex | clarabel-faer | completed | solved | 17 | 14.762 | 0.409 | certified_bound | certified_bound | None | 21.400940489090686 |
| upper3d_roller_phi10 | 3 | p2c-vertex | clarabel-pardiso | completed | solved | 17 | 6.591 | 0.498 | None | certified_bound | 14.8644 | 21.400940489098996 |
| upper3d_roller_phi10 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 33 | 225.11 | 1.712 | certified_bound | certified_bound | None | 47.45221183445427 |
| upper3d_roller_phi10 | 3 | p2d-jump-bernstein | clarabel-pardiso | completed | solved | 33 | 33.914 | 1.949 | None | certified_bound | 11.4121 | 47.452211834474454 |
| upper3d_roller_phi10 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 21 | 76.546 | 0.877 | certified_bound | certified_bound | 5.27302 | 12365.8340497456 |
| upper3d_roller_phi10 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 27 | 125.912 | 1.353 | certified_bound | certified_bound | 13.9186 | 21.718155571016407 |
| upper3d_roller_phi10 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 22 | 2294.196 | 19.095 | no_value | no_value | None | None |
| upper3d_roller_phi10 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 22 | 2296.138 | 19.079 | no_value | no_value | None | None |
| upper3d_roller_phi10 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 19 | 1900.001 | 19.067 | no_value | no_value | None | None |
| upper3d_roller_phi10 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 19 | 1900.608 | 19.082 | no_value | no_value | None | None |
| upper3d_roller_phi10 | 5 | p2d-jump-bernstein | clarabel-faer | completed | solved | 50 | 8466.568 | 31.695 | certified_bound | certified_bound | None | 100.3671197325767 |
| upper3d_roller_phi20 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 25 | 6.282 | 1.28 | certified_bound | certified_bound | 3.38748 | 123.1318269976149 |
| upper3d_roller_phi20 | 0 | p2c-vertex | clarabel-faer | completed | solved | 12 | 0.921 | 0.174 | certified_bound | certified_bound | 46.4855 | 5.831120331489964 |
| upper3d_roller_phi20 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 17 | 5.763 | 0.212 | certified_bound | certified_bound | 28.164 | 8.54447716170925 |
| upper3d_roller_phi20 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 22 | 9.376 | 0.244 | certified_bound | certified_bound | 4.48346 | 797.7783412008182 |
| upper3d_roller_phi20 | 1 | p2c-vertex | clarabel-faer | completed | solved | 12 | 1.439 | 0.165 | certified_bound | certified_bound | 42.006 | 8.124038404662457 |
| upper3d_roller_phi20 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 18 | 10.068 | 0.252 | certified_bound | certified_bound | 27.6664 | 17.410063128441276 |
| upper3d_roller_phi20 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 26 | 31.167 | 0.318 | certified_bound | certified_bound | 6.71953 | 3188.6106456650027 |
| upper3d_roller_phi20 | 2 | p2c-vertex | clarabel-faer | completed | solved | 14 | 3.75 | 0.19 | certified_bound | certified_bound | 38.8173 | 9.899495193352116 |
| upper3d_roller_phi20 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 22 | 35.135 | 0.545 | certified_bound | certified_bound | 28.0216 | 21.666006058457913 |
| upper3d_roller_phi20 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 89.724 | 0.999 | certified_bound | certified_bound | 10.3272 | 9519.749770570037 |
| upper3d_roller_phi20 | 3 | p2c-vertex | clarabel-faer | completed | solved | 18 | 14.392 | 0.408 | certified_bound | certified_bound | 27.307 | 21.213203498151223 |
| upper3d_roller_phi20 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 34 | 212.941 | 1.889 | certified_bound | certified_bound | 21.5024 | 55.005995818506214 |
| upper3d_roller_phi20 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 26 | 86.374 | 0.93 | certified_bound | certified_bound | 6.08628 | 2142.8783493817564 |
| upper3d_roller_phi20 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 26 | 119.844 | 1.332 | certified_bound | certified_bound | 21.9718 | 27.575054109226926 |
| upper3d_roller_phi20 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 34 | 3304.05 | 19.319 | no_value | no_value | None | None |
| upper3d_roller_phi20 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 34 | 3302.055 | 19.312 | no_value | no_value | None | None |
| upper3d_roller_phi20 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 16 | 1655.796 | 19.284 | no_value | no_value | None | None |
| upper3d_roller_phi20 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 16 | 1641.77 | 19.295 | no_value | no_value | None | None |
| upper3d_roller_phi20 | 5 | p2d-jump-bernstein | clarabel-faer | completed | solved | 52 | 9015.332 | 32.694 | capacity_refusal | capacity_refusal | None | None |
| upper3d_roller_phi30 | 0 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | solved | 22 | 6.248 | 1.567 | estimate | certified_bound | 5.53594 | 263.02051173050404 |
| upper3d_roller_phi30 | 0 | p2c-vertex | clarabel-faer | completed | solved | 13 | 1.104 | 0.178 | certified_bound | certified_bound | 116.39 | 5.831134483302971 |
| upper3d_roller_phi30 | 0 | p2d-jump-bernstein | clarabel-faer | completed | solved | 16 | 6.379 | 0.225 | certified_bound | certified_bound | 82.1978 | 12.557218013768432 |
| upper3d_roller_phi30 | 1 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 19 | 9.291 | 0.253 | certified_bound | certified_bound | 8.31374 | 607.3426840100608 |
| upper3d_roller_phi30 | 1 | p2c-vertex | clarabel-faer | completed | solved | 14 | 1.852 | 0.196 | certified_bound | certified_bound | 93.3954 | 8.124041651788804 |
| upper3d_roller_phi30 | 1 | p2d-jump-bernstein | clarabel-faer | completed | solved | 18 | 12.69 | 0.282 | certified_bound | certified_bound | 71.4128 | 18.644965926547428 |
| upper3d_roller_phi30 | 2 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 31 | 43.113 | 0.331 | certified_bound | certified_bound | 9.27967 | 4791.265328494687 |
| upper3d_roller_phi30 | 2 | p2c-vertex | clarabel-faer | completed | solved | 14 | 4.339 | 0.22 | certified_bound | certified_bound | 82.4031 | 9.899500244739187 |
| upper3d_roller_phi30 | 2 | p2d-jump-bernstein | clarabel-faer | completed | solved | 21 | 39.351 | 0.603 | certified_bound | certified_bound | 63.554 | 26.290148818558105 |
| upper3d_roller_phi30 | 3 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 21 | 108.56 | 1.082 | certified_bound | certified_bound | 16.2367 | 3889.159699279321 |
| upper3d_roller_phi30 | 3 | p2c-vertex | clarabel-faer | completed | solved | 19 | 16.688 | 0.445 | certified_bound | certified_bound | 57.8532 | 21.213203441689362 |
| upper3d_roller_phi30 | 3 | p2d-jump-bernstein | clarabel-faer | completed | solved | 32 | 232.905 | 2.171 | certified_bound | certified_bound | 47.7454 | 61.114779103204526 |
| upper3d_roller_phi30 | 4 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | almost_solved | 29 | 112.626 | 1.078 | estimate | certified_bound | 9.52204 | 3575.8089377162423 |
| upper3d_roller_phi30 | 4 | p2d-jump-bernstein | clarabel-faer | completed | solved | 23 | 130.351 | 1.577 | certified_bound | certified_bound | 53.6169 | 33.56521568832453 |
| upper3d_roller_phi30 | 5 | p1d-vertex | clarabel-faer.nodyn | completed | numerical_error | 19 | 2604.257 | 24.364 | no_value | no_value | None | None |
| upper3d_roller_phi30 | 5 | p1d-vertex | clarabel-faer.nodyn_relgap1e-3 | completed | numerical_error | 19 | 2590.424 | 24.402 | no_value | no_value | None | None |
| upper3d_roller_phi30 | 5 | p1d-vertex | clarabel-faer.relgap1e-3 | completed | numerical_error | 15 | 1970.083 | 24.674 | no_value | no_value | None | None |
| upper3d_roller_phi30 | 5 | p1d-vertex | clarabel-faer | completed | numerical_error | 15 | 1970.551 | 24.589 | no_value | no_value | None | None |
| upper3d_roller_phi30 | 5 | p2d-jump-bernstein | clarabel-faer | completed | solved | 50 | 10089.519 | 38.74 | capacity_refusal | capacity_refusal | None | None |
