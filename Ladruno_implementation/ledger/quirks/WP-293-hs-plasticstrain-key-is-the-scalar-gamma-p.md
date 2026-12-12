---
wp: WP-293
title: "LadrunoHS `plasticStrain` (and `plasticShearStrain`, `gamma_p`, `gammap`) returns the scalar hardening parameter gamma_p, one value, not a plastic strain tensor; the tensor is `plasticStrainTensor`"
date: 2026-12-11
status: "kept for API stability in WP-293 G17; the tensor is response 20"
pr: "#1280"
---
### `plasticStrain` on LadrunoHS is the scalar gamma_p, not the tensor
- **Bites:** a script or a recorder that asks a LadrunoHS / LadrunoHSSmall point for `plasticStrain` expecting the
  plastic strain tensor (as several OpenSees materials answer it) gets one number per Gauss point: the PLAXIS
  shear-hardening parameter $\gamma^p$ (response id 5, also `plasticShearStrain`, `gamma_p`, `gammap`). A reader
  that sizes its columns from another material, or post-processes it as $\varepsilon^p_{11}$, is wrong silently.
- **How it showed up:** WP-293 G17's probe on b3119501c: `plasticStrain` width 1, bit-equal to `gamma_p` and to
  `state[3]` on HS and HSsmall; the tensor was not stored at all (16 candidate keys returned `[]`).
- **What is right:** the tensor is `plasticStrainTensor` (aliases `plasticStrains`, `epsP`; id 20, width 6 on every
  view, OpenSees sign, engineering shear like `strain`; labels `epsP11 .. epsP13`). It is the incremental
  $\Delta\varepsilon^p = C_e^{-1}(\sigma_{tr} - \sigma_{n+1})$ summed over the steps, cap and tension included;
  $\gamma^p$ is its principal measure $\varepsilon^p_1 - \varepsilon^p_2 - \varepsilon^p_3$ on shear and failure returns
  only (210 plan, Known Differences, "Plastic strain tensor"). `plasticStrain` keeps the scalar: renaming it would
  break every recorder written since WP-210. Gate: `tests/test_wp293_g17_hs_state_responses.py::test_census_widths_and_aliases`
  (width 1 and bit-equal to `state[3]`, next to the 6-wide tensor).
- **Generalises to:** any response key whose name is a common noun in OpenSees (`plasticStrain`, `damage`,
  `backStress`): check its width and definition in the material's response table before recording it.
