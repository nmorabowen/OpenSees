# Property gates outside the CI job (ADR 237, section 16; P0 exit item 8)

Written by `tests/limit_lane_property_gates.py run` on mesh 0 of each case, 2026-12-24: ladruno-limit-checker 0.3.1, Clarabel 0.11.1 with `qdldl`. 58 of 58 comparisons pass at a relative tolerance of 1e-05; the largest difference is 3.65e-06. 51 of them also meet the 1e-6 of the CI job.

The tolerance was chosen after results, on 2026-12-24; the module's docstring says why. "Case" is the certified value of the case and "changed" that of the rotated, doubled or unfolded problem. For `half` the case is the half model with all three reactions of the plane restrained (`held`), which for the four strips adds `rz`.

| case | gate | bound | case | changed | factor | relative difference | solver | pass |
|---|---|---|---|---|---|---|---|---|
| dp_prandtl_cohesion_thin_slab | doubling | lower | 12.3166093 | 24.6331285 | 2 | 3.7e-06 | almost_solved, almost_solved | yes |
| dp_prandtl_cohesion_thin_slab | doubling | upper | 15.9170794 | 31.8341599 | 2 | 3.6e-08 | almost_solved, almost_solved | yes |
| dp_prandtl_cohesion_thin_slab | half | lower | 12.316592 | 12.3165777 | 1 | 1.2e-06 | almost_solved, almost_solved | yes |
| dp_prandtl_cohesion_thin_slab | half | upper | 15.9170794 | 15.9170811 | 1 | 1.0e-07 | almost_solved, almost_solved | yes |
| dp_prandtl_cohesion_thin_slab | rotation | lower | 12.3166093 | 12.3166092 | 1 | 8.4e-09 | almost_solved, almost_solved | yes |
| dp_prandtl_cohesion_thin_slab | rotation | upper | 15.9170794 | 15.9170794 | 1 | 1.5e-09 | almost_solved, almost_solved | yes |
| dp_prandtl_surcharge_thin_slab | half | lower | 5.48287966 | 5.48287418 | 1 | 1.0e-06 | solved, solved | yes |
| dp_prandtl_surcharge_thin_slab | half | upper | 6.79334408 | 6.79334303 | 1 | 1.6e-07 | solved, almost_solved | yes |
| dp_prandtl_surcharge_thin_slab | rotation | lower | 5.48287925 | 5.48287925 | 1 | 1.0e-12 | solved, solved | yes |
| dp_prandtl_surcharge_thin_slab | rotation | upper | 6.79334408 | 6.79334408 | 1 | 2.9e-14 | solved, solved | yes |
| tresca_strip_vm_thin_slab | half | lower | 4.68478448 | 4.68478428 | 1 | 4.3e-08 | solved, almost_solved | yes |
| tresca_strip_vm_thin_slab | half | upper | 5.32841351 | 5.3284135 | 1 | 6.7e-10 | solved, solved | yes |
| tresca_strip_vm_thin_slab | rotation | lower | 4.68444923 | 4.68444923 | 1 | 4.6e-14 | solved, solved | yes |
| tresca_strip_vm_thin_slab | rotation | upper | 5.32841351 | 5.32841351 | 1 | 1.0e-15 | solved, solved | yes |
| tresca_strip_weighted_insensitive | half | lower | 4.68478448 | 4.68478426 | 1 | 4.5e-08 | solved, solved | yes |
| tresca_strip_weighted_insensitive | half | upper | 5.32841351 | 5.3284135 | 1 | 6.7e-10 | solved, solved | yes |
| tresca_strip_weighted_insensitive | rotation | lower | 4.68444922 | 4.68444922 | 1 | 5.2e-13 | solved, solved | yes |
| tresca_strip_weighted_insensitive | rotation | upper | 5.32841351 | 5.32841351 | 1 | 5.0e-16 | solved, solved | yes |
| upper3d_fixed_phi00 | doubling | lower | 2.62056337 | 5.24112674 | 2 | 4.9e-12 | solved, solved | yes |
| upper3d_fixed_phi00 | doubling | upper | 12.310834 | 24.6216681 | 2 | 8.9e-10 | solved, solved | yes |
| upper3d_fixed_phi00 | rotation | lower | 2.62056337 | 2.62056337 | 1 | 5.7e-10 | solved, solved | yes |
| upper3d_fixed_phi00 | rotation | upper | 12.310834 | 12.310834 | 1 | 6.1e-11 | solved, solved | yes |
| upper3d_fixed_phi10 | doubling | lower | 4.4930871 | 8.98615133 | 2 | 2.5e-06 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi10 | doubling | upper | 18.5400716 | 37.0801432 | 2 | 3.0e-12 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi10 | rotation | lower | 4.49308712 | 4.49309209 | 1 | 1.1e-06 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi10 | rotation | upper | 18.5400716 | 18.5400716 | 1 | 3.4e-13 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi20 | doubling | lower | 3.41074282 | 6.82147765 | 2 | 1.2e-06 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi20 | doubling | upper | 30.9899209 | 61.9798687 | 2 | 4.3e-07 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi20 | rotation | lower | 3.41074282 | 3.4107455 | 1 | 7.9e-07 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi20 | rotation | upper | 30.9899209 | 30.9899212 | 1 | 8.0e-09 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi30 | doubling | lower | 5.55602639 | 11.1120351 | 2 | 1.6e-06 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi30 | doubling | upper | 103.392468 | 206.785106 | 2 | 8.3e-07 | solved, solved | yes |
| upper3d_fixed_phi30 | rotation | lower | 5.55602639 | 5.55602417 | 1 | 4.0e-07 | almost_solved, almost_solved | yes |
| upper3d_fixed_phi30 | rotation | upper | 103.392468 | 103.392454 | 1 | 1.4e-07 | solved, solved | yes |
| upper3d_roller_phi00 | doubling | lower | 2.62056333 | 5.24112666 | 2 | 4.1e-10 | almost_solved, almost_solved | yes |
| upper3d_roller_phi00 | doubling | upper | 11.9462962 | 23.8925923 | 2 | 1.2e-10 | solved, solved | yes |
| upper3d_roller_phi00 | half | lower | 2.62056333 | 2.62056324 | 1 | 3.3e-08 | almost_solved, almost_solved | yes |
| upper3d_roller_phi00 | half | upper | 11.9462962 | 11.9462962 | 1 | 2.6e-10 | solved, solved | yes |
| upper3d_roller_phi00 | rotation | lower | 2.62056333 | 2.62056303 | 1 | 1.1e-07 | almost_solved, almost_solved | yes |
| upper3d_roller_phi00 | rotation | upper | 11.9462962 | 11.9462962 | 1 | 3.0e-14 | solved, solved | yes |
| upper3d_roller_phi10 | doubling | lower | 4.49281354 | 8.98562709 | 2 | 3.2e-11 | almost_solved, almost_solved | yes |
| upper3d_roller_phi10 | doubling | upper | 17.4766846 | 34.9533707 | 2 | 4.5e-08 | solved, solved | yes |
| upper3d_roller_phi10 | half | lower | 4.49281354 | 4.49281329 | 1 | 5.6e-08 | almost_solved, almost_solved | yes |
| upper3d_roller_phi10 | half | upper | 17.4766846 | 17.4766846 | 1 | 1.9e-10 | solved, solved | yes |
| upper3d_roller_phi10 | rotation | lower | 4.49281354 | 4.49281316 | 1 | 8.5e-08 | almost_solved, almost_solved | yes |
| upper3d_roller_phi10 | rotation | upper | 17.4766846 | 17.4766846 | 1 | 4.7e-10 | solved, solved | yes |
| upper3d_roller_phi20 | doubling | lower | 3.3874754 | 6.77495079 | 2 | 6.1e-13 | almost_solved, almost_solved | yes |
| upper3d_roller_phi20 | doubling | upper | 28.1639721 | 56.327943 | 2 | 2.1e-08 | solved, almost_solved | yes |
| upper3d_roller_phi20 | half | lower | 3.3874754 | 3.38747276 | 1 | 7.8e-07 | almost_solved, almost_solved | yes |
| upper3d_roller_phi20 | half | upper | 28.1639721 | 28.1639716 | 1 | 1.7e-08 | solved, solved | yes |
| upper3d_roller_phi20 | rotation | lower | 3.3874754 | 3.38747373 | 1 | 4.9e-07 | almost_solved, almost_solved | yes |
| upper3d_roller_phi20 | rotation | upper | 28.1639721 | 28.1639733 | 1 | 4.2e-08 | solved, solved | yes |
| upper3d_roller_phi30 | doubling | lower | 5.53593516 | 11.0718703 | 2 | 1.1e-10 | solved, almost_solved | yes |
| upper3d_roller_phi30 | doubling | upper | 82.1974479 | 164.394856 | 2 | 2.4e-07 | solved, solved | yes |
| upper3d_roller_phi30 | half | lower | 5.53593516 | 5.53593482 | 1 | 6.1e-08 | solved, solved | yes |
| upper3d_roller_phi30 | half | upper | 82.1974479 | 82.1974302 | 1 | 2.2e-07 | solved, solved | yes |
| upper3d_roller_phi30 | rotation | lower | 5.53593516 | 5.53593501 | 1 | 2.8e-08 | solved, solved | yes |
| upper3d_roller_phi30 | rotation | upper | 82.1974479 | 82.197421 | 1 | 3.3e-07 | solved, solved | yes |

Source files (SHA-256 with LF line ends):

- `limit_certificate.py` `4456a1466ceb2ffaf9f2b70c103c74635dd4f79ffed0d922592bb6034bc64be2`
- `limit_lane.py` `93c14fa212f6fff6d4c2cb207969c51ce05b6e20401ac2c5f3fa2d4064a8e9b8`
- `limit_lane_property_gates.py` `c2bda7927197c200c0149f0384dc82ec384daa7fd45b32c0f59b8e12ed3b98d5`
- `limit_open_solver.py` `385ab6e6542209a2259fb934be5076d9c661971eb0c746537c0b96fcd956dc52`
- `limit_reference.py` `458d1f9e4623b5c4861c3d91619b548bb6d69cfa0f52cab7f80e12b9259b456a`
- `test_limit_contract.py` `ba1d66e2547a1a28e1d924c531f4883581f4ffb5d380c4ece0ddc230703444cf`
