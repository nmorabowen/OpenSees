---
wp: WP-1648
pr: "TBD"
title: "Lumped mass scaling: the added node mass over restore, mass and new nodes"
date: 2026-12-28
status: "draft"
section: "table"
---
| **The added mass of the lumped mass scaling (#1648)**. `CentralDifferenceSMS` and `ExplicitBathe -sms` (`ExplicitBatheSMS`, `ExplicitBatheLNVDSMS`) keep for each direction of each node the mass that they found and the one that they wrote, in one object (`Ladruno::AddedNodeMass`). The first one is copied back only where the direction has the second one (the same number, to 1e-20); any other mass stays and is the bare mass of the next set-up. So `restore`, `mass`, `updateParameter` of a node mass, `recorder Collapse -mass`, a `LadrunoRigidBody` and a node that is made again leave no negative, missing or doubled mass, and 200 set-ups leave the bare mass exactly. `save` writes the bare masses, and a restore that keeps the analysis puts the added part back, also on another bare mass. `wipeAnalysis` ends the mass scaling, lumped or consistent, also of an integrator that `analysis Static` left without an analysis. In OpenSeesMP every rank does this for its own nodes. No other change for the consistent variants, and none for the file format or for a run without lumped mass scaling (same bits in results and files). Limits: see the quirk | Integrator, database | 33007, 33009, 33011 | `SRC/analysis/integrator/LadrunoAddedNodeMass.h`, `CentralDifferenceSMS.{h,cpp}`, `ExplicitBathe.{h,cpp}`, `LadrunoMassScaling.h`, `LadrunoMassScalingEnergy.{h,cpp}`, `SRC/element/ladrunoRigidBody/LadrunoRigidBody.cpp`, `SRC/database/FE_Datastore.cpp`, `SRC/recorder/RemoveRecorder.cpp`, `SRC/interpreter/OpenSeesCommands.cpp`, `SRC/tcl/commands.cpp`, `tests/test_ladruno_sms_node_mass.py`, `tests/test_ladruno_restore_mp.py` | draft | TBD |
