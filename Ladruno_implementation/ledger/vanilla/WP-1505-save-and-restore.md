---
wp: WP-1505
title: "Save and restore: files that are whole, lists with every save, an analysis that learns of a restore"
date: 2026-12-27
table: "main"
files: ["`SRC/database/FileDatastore.cpp`", "`SRC/database/FileDatastore.h`", "`SRC/database/FE_Datastore.cpp`", "`SRC/database/FE_Datastore.h`", "`SRC/database/TclDatabaseCommands.cpp`", "`SRC/domain/domain/Domain.cpp`", "`SRC/domain/domain/Domain.h`", "`SRC/domain/component/Parameter.cpp`", "`SRC/domain/pattern/LoadPattern.cpp`", "`SRC/domain/pattern/PathSeries.cpp`", "`SRC/domain/node/Node.cpp`", "`SRC/analysis/analysis/StaticAnalysis.cpp`", "`SRC/analysis/analysis/StaticAnalysis.h`", "`SRC/analysis/analysis/DirectIntegrationAnalysis.cpp`", "`SRC/analysis/analysis/DirectIntegrationAnalysis.h`", "`SRC/analysis/algorithm/equiSolnAlgo/EquiSolnAlgo.h`", "`SRC/analysis/algorithm/equiSolnAlgo/ModifiedNewton.h`", "`SRC/analysis/algorithm/equiSolnAlgo/ExpressNewton.h`", "`SRC/analysis/integrator/Integrator.h`", "`SRC/analysis/integrator/TRBDF2.h`", "`SRC/analysis/integrator/TRBDF3.h`", "`SRC/analysis/integrator/Houbolt.h`", "`SRC/analysis/integrator/BackwardEuler.h`", "`SRC/analysis/integrator/AlphaOS_TP.cpp`", "`SRC/analysis/integrator/AlphaOSGeneralized_TP.cpp`", "`SRC/analysis/integrator/HHT_TP.cpp`", "`SRC/analysis/integrator/HHTGeneralized_TP.cpp`", "`SRC/analysis/integrator/HHTGeneralizedExplicit_TP.cpp`", "`SRC/analysis/integrator/HHTHSFixedNumIter_TP.cpp`", "`SRC/analysis/integrator/HHTHSIncrLimit_TP.cpp`", "`SRC/analysis/integrator/HHTHSIncrReduct_TP.cpp`", "`SRC/coordTransformation/LinearCrdTransf2d.cpp`", "`SRC/coordTransformation/PDeltaCrdTransf2d.cpp`", "`SRC/coordTransformation/CorotCrdTransf3d.cpp`", "`SRC/coordTransformation/CorotCrdTransf3d.h`", "`SRC/coordTransformation/CorotCrdTransfWarping2d.cpp`", "`SRC/coordTransformation/CorotCrdTransfWarping3d.cpp`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/interpreter/OpenSeesMiscCommands.cpp`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/element/truss/Truss.cpp`", "`SRC/element/truss/TrussSection.cpp`", "`SRC/element/truss/InertiaTruss.cpp`", "`SRC/material/uniaxial/HystereticMaterial.cpp`", "`SRC/material/uniaxial/HystereticSMMaterial.cpp`"]
---
| `SRC/database/FileDatastore.cpp` | #1505, #1577: every read, write, open and close is checked and an error names the file; `openFile` takes the place of six copies of the search and keeps an index of the tags; a read makes no file; the mark `<db>.save.<n>`; the length and the header of a file are checked; new `restoreState`. The first copy of a record counts, as before. When file 0, which holds the last tag given, is gone or cut, `lastTagLost` takes the tag from the headers of all files. Record files keep their format. Marked `// Ladruno #1505`, `#1577`. | |
| `SRC/database/FileDatastore.h` | The members for it. Positions are 64 bit: an `int` ends at 2 GB. | |
| `SRC/database/FE_Datastore.cpp` | #1505, #1577: a save fails when the record of the last database tag fails; a restore never sets the last tag back, or two objects get one tag; it calls `lastTagLost` when the tag cannot be read. | |
| `SRC/database/FE_Datastore.h` | `tagInUse`, `virtual void lastTagLost()` (empty), `getDomain`, and `sameAsStored`: are the live components the ones of a stored list? | |
| `SRC/database/TclDatabaseCommands.cpp` | #1540: `restore` calls `ladrunoTclAfterRestore`, also when it failed. | |
| `SRC/domain/domain/Domain.cpp` | #1541: in a database the lists of the components go with every save, under its number and the negative database tag; slot 0 of the header is `-1 - stamp` then, and a header of an older build is read as before. In place only when the stamp is the saved one and the live components are those of the list. #1252: a datastore gets 0 Parameters, and none is read from one. `sendSelf` refuses a model that is a part of a save. #1540: `ladrunoRestored`, and `ladrunoStateTags`: the numbers of all saves that hold the present state. The stream between processes does not change. | |
| `SRC/domain/domain/Domain.h` | The members and `ladrunoTakeRestored`, `ladrunoTakeBegun` (had the restore that failed begun to receive the model?), `ladrunoPatternRebuilt`, `ladrunoRestoreFailed`, `ladrunoStateChanged`. | |
| `SRC/domain/component/Parameter.cpp` | #1630: two constructors set the value to 0. A Parameter on a name that its element does not know answered what the memory held. | |
| `SRC/domain/pattern/LoadPattern.cpp` | #1541, #1544: the same for the lists of loads and SPs; a pattern that makes its SPs anew tells the Domain (#1540). The record under `(dbTag, 0)`, which nobody read, is gone. | |
| `SRC/domain/pattern/PathSeries.cpp` | #1541, #1577: the path goes with every save, not with the first one only. | |
| `SRC/domain/node/Node.cpp` | #1541: velocity, acceleration, mass, load and increments that the save does not hold go to zero. #1505: three failed receives return -1; they returned the 0 of the receive before. | |
| `SRC/analysis/analysis/StaticAnalysis.cpp` | #1540: `ladrunoDomainRestored`: drops the model of the analysis after a restore that made the objects anew; a WARNING for the path-following integrators. `ladrunoSetUpAgain`: for OpenSeesMP, a new set-up at the next step on every rank. | |
| `SRC/analysis/analysis/StaticAnalysis.h` | Their declarations. | |
| `SRC/analysis/analysis/DirectIntegrationAnalysis.cpp` | #1540: the same; also after a restore in place it sets itself up again at the next step, because the integrator holds the last response. `ladrunoSetUpAgain` as above. A WARNING for `CentralDifferenceNoDamping`, once in a restore, from the one or the other. | |
| `SRC/analysis/analysis/DirectIntegrationAnalysis.h` | Their declarations. | |
| `SRC/analysis/algorithm/equiSolnAlgo/EquiSolnAlgo.h` | #1540: `virtual void ladrunoDomainRestored()`, empty. | |
| `SRC/analysis/algorithm/equiSolnAlgo/ModifiedNewton.h` | #1540: `-factoronce` makes its factor again after a restore: the set-up empties the matrix. | |
| `SRC/analysis/algorithm/equiSolnAlgo/ExpressNewton.h` | The same. | |
| `SRC/analysis/integrator/Integrator.h` | #1540: `virtual void ladrunoDomainRestored()` sets a flag that the `_TP` integrators read. | |
| `SRC/analysis/integrator/TRBDF2.h` | #1540: `dt = 0` after a restore: the next step is a first one. | |
| `SRC/analysis/integrator/TRBDF3.h` | The same. | |
| `SRC/analysis/integrator/Houbolt.h` | The same. | |
| `SRC/analysis/integrator/BackwardEuler.h` | The same. | |
| `SRC/analysis/integrator/AlphaOS_TP.cpp` | #1540: after a restore `domainChanged()` copies the committed state to the state at t, which only `commit()` filled. Without a restore nothing changes. | |
| `SRC/analysis/integrator/AlphaOSGeneralized_TP.cpp` | The same. | |
| `SRC/analysis/integrator/HHT_TP.cpp` | The same. | |
| `SRC/analysis/integrator/HHTGeneralized_TP.cpp` | The same. | |
| `SRC/analysis/integrator/HHTGeneralizedExplicit_TP.cpp` | The same. | |
| `SRC/analysis/integrator/HHTHSFixedNumIter_TP.cpp` | The same. | |
| `SRC/analysis/integrator/HHTHSIncrLimit_TP.cpp` | The same. | |
| `SRC/analysis/integrator/HHTHSIncrReduct_TP.cpp` | The same. | |
| `SRC/coordTransformation/LinearCrdTransf2d.cpp` | #1541: `recvSelf` read two of the three initial displacements of node I. Upstream has it still. | |
| `SRC/coordTransformation/PDeltaCrdTransf2d.cpp` | The same. | |
| `SRC/coordTransformation/CorotCrdTransf3d.cpp` | #1541: `initialize()` keeps the triads of the nodes that came through `recvSelf()`; it wrote the undeformed ones over them. Upstream has it still. | |
| `SRC/coordTransformation/CorotCrdTransf3d.h` | The flag for it. | |
| `SRC/coordTransformation/CorotCrdTransfWarping2d.cpp` | #1541: sent and received under `getDbTag()`, not `getTag()`, which the copies of all elements share; the initial displacements of node J are read from their own place. | |
| `SRC/coordTransformation/CorotCrdTransfWarping3d.cpp` | `getDbTag()`, as above. | |
| `SRC/interpreter/OpenSeesCommands.cpp` | #1540: `restore` calls `ladrunoAfterRestore`; `printA`, `printB`, `ladrunoTrialResidualNorm` refuse until the analysis has been set up again. | |
| `SRC/interpreter/OpenSeesMiscCommands.cpp` | #1540: `setNodeDisp`, `setNodeVel`, `setNodeAccel` with `-commit` call `Domain::ladrunoStateChanged`. | |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | #1540: `setNodePressure` calls it too: it commits the velocity of the pressure node. | |
| `SRC/tcl/commands.cpp` | The same as in the first two for classic Tcl: `restore`, `printA`, `printB`, `ladrunoTrialResidualNorm`, `setNodeDisp`, `setNodeVel`, `setNodeAccel`. #1630: `getParamValue` tests the pointer and has a buffer for any double. | |
| `SRC/element/truss/Truss.cpp` | #1505: `sendSelf` writes 0.0 into the slots of the initial displacement when there is none; the static record had those of the last element. Same format. Upstream has it still. | |
| `SRC/element/truss/TrussSection.cpp` | The same. | |
| `SRC/element/truss/InertiaTruss.cpp` | The same. | |
| `SRC/material/uniaxial/HystereticMaterial.cpp` | #1505: `recvSelf` computes `energyA`, which is not in the record, in an object that has none; it held what was in the memory. Upstream has it still. | |
| `SRC/material/uniaxial/HystereticSMMaterial.cpp` | #1505: `recvSelf` sets the members that follow from the record (`KeP`, `KeN`, `damfc1Mag`, `ductBothSides`, the ductility used, and in a new object the reference envelope and the peak of the damage as without damage). With `-damage` a restore is still not exact: that needs another record. | |
