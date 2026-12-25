---
wp: WP-294
title: "updateMaterialStage on a tag with no element in the domain prints 'no effect', raises nothing, and is lost: elements built later on the tag run stage 0"
pr: "#1281"
date: 2026-12-11
status: "open (documented and pinned by WP-294 G20, owner question 2 (a); a repository fallback in MaterialStageParameter is a follow-up decision (#1390), it would change every staged material)"
---
### updateMaterialStage on a tag with no element in the domain prints 'no effect', raises nothing, and is lost
- **Bites:** a staged script that flips a soil tag before any element of it exists: a fill material declared at the top of the script and flipped with the ground, a tag whose elements were all built in a later phase, a loop that flips every tag. Measured (WP-294 G20, LadrunoHS `-stage 0`, no element of the tag in the domain): `updateMaterialStage -material $tag -stage 1` prints "WARNING: MaterialStageParameter::setDomain() - no effect with material tag $tag", returns normally (no OpenSeesPy exception, unlike a refused stage value), and a quad built afterwards on the tag runs stage 0: after a 50 kPa oedometric load it has $\gamma^p$ = 0 and $p_p = p_{min}$ (elastic).
- **Why:** `MaterialStageParameter::setDomain` (`SRC/domain/component/MaterialStageParameter.cpp`) only walks the DOMAIN's elements, calling `setParameter("updateMaterialStage", tag)` until one answers; the material repository (where the tag's prototype lives) is never visited. With no element of the tag, nothing receives the stage, and the warning is the only trace. The LadrunoHS stage registry (`ladrunoHSTagStageMap`) is written only through an instance, so it keeps stage 0.
- **The opposite case works:** once one element of the tag has seen the flip, removing every element of the tag keeps stage 1 for the next one: the tag's prototype in the repository holds a reference, so the registry entry is not erased (C6a: a new element hardens, $\gamma^p$ = 3.0e-3, $p_p$ = 35.0 kPa after 50 kPa).
- **Workaround:** flip a tag only after at least one of its elements is in the domain; a fill that only exists in a later phase goes on its own stress-free tag created at stage 1 (the default), which needs no flip. Gate: `tests/test_wp294_g20_hs_activation_removal.py::test_update_material_stage_without_elements_is_lost` (a pin: it fails, on purpose, if the flip starts to reach the repository).
- **Rule:** check the console for "no effect with material tag" after every `updateMaterialStage`; it is not an error code.
