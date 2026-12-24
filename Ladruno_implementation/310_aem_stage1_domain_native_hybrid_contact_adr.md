---
title: "ADR 310 — AEM Stage 1: Domain-native explicit Mode A, 3D SO(3) inertia, block-block contact, and hybrid FE+AEM"
project: Ladruno
author: gemini
date: 2026-12-16
revision: "v6 — adds D7 (Round 20 P4a coupled tension-shear fracture softening with -gf and -gfII)"
status: accepted (S1-1 in progress; C1–C2 settled for S1-2a; C3 settled for S1-3/S1-4)
sources:
  - Ladruno_implementation/55_ladruno_contact_runtime_discovery_adr.md (ADR 55)
  - Ladruno_implementation/58_ladruno_rigid_body_adr.md (ADR 58)
  - Ladruno_implementation/aem_contracts_v1_minor4.md (Contract 2 minor 4)
---

# ADR 310 — AEM Stage 1: Domain-Native Explicit Mode A, 3D SO(3) Inertia, Block Contact, and Hybrid FE+AEM

> **Owner decisions (2026-12-15, binding):**
> 1. AEM's long-term home is **Domain-native** (blocks are Domain `Node`s, interfaces and contact are Domain `Element`/`FE_Element`s, the OpenSees `Analysis` owns every DOF). Mode F (`LadrunoAEMPattern` / `LadrunoAEMPattern3D`) stays **frozen** as the pure-AEM parity oracle and fast path — zero new features.
> 2. **Contact between Domain-hosted blocks** is the main new build and this ADR's centerpiece.
> 3. **First hybrid FE+AEM deliverable:** rigid weld via shipped RBE2 (`LadrunoKinematicCoupling`, ADR 29); second Stage 1 step: compliant FE-face ↔ block interface (`LadrunoAEMFEInterface2D/3D`).
> 4. **Contract 2 minor 4** is merged (`OpenSees` #1306 `d86043714`, `apeGmsh` #3373 `544e423ee`). Stage 1 emits into the existing minor-4 schema (`ON_AEM_BLOCKS`, `ON_AEM_INTERFACES`, `ON_AEM_REBARS`, `ON_AEM_CONTACTS`, `ON_ELEMENTS/ACTIVE`, `ON_DOMAIN/energyBalance`) with **no schema bump**.

---

## 1. Context & Verified Seams (on `ladruno` @ `d86043714`)

| Seam | Verified file:line | Current state | Stage 1 requirement |
|---|---|---|---|
| **Mode-A interfaces** | `SRC/element/ladrunoAEM/LadrunoAEMInterface{2D,3D}.{h,cpp}` | Connects two 3-DOF (2D) or 6-DOF (3D) `Node`s; `getMass()` returns 0; previously tested only under `LoadControl`, `DisplacementControl`, `Newmark`. | Qualify under `CentralDifferenceLadruno`; override `getExplicitCriticalTimeStep()`; notify contact domain on separation; read authoritative 3D versor when a `LadrunoRigidBody` owns the block; opt into `ladrunoSnapshot`. |
| **Explicit CFL** | `SRC/analysis/integrator/CriticalTimeStep.h:153-160`; `CriticalTimeStep.cpp:399-425` | `elementCriticalDt()` gives precedence to positive `Element::getExplicitCriticalTimeStep()` before `elementLambdaMax()`. Because `LadrunoAEMInterface::getMass() == 0`, `elementLambdaMax()` skips AEM interfaces; `LadrunoContactFE` is an `FE_Element` invisible to `computeCriticalTimeStep`. | Override `getExplicitCriticalTimeStep()` on `LadrunoAEMInterface2D/3D` using nodal mass divided by **total stiffness-element degree** (Q1), AND fold `LadrunoContactDomain::aemContactCriticalTimeStep()` into `computeCriticalTimeStep`. |
| **Explicit integrator** | `SRC/analysis/integrator/CentralDifferenceLadruno.{h,cpp}` | Leap-frog with `system Diagonal`, `algorithm Linear`, constant-mass tangent cache (`massTangentValid`), and `refineAccel()` hook. | Add narrow `CentralDifferenceLadruno`-only rigid-body rotational hook reading assembled SOE RHS **before** the diagonal solve (B2, Q3). Refuse `LadrunoRigidBody` under `ExplicitBathe` in v1 (Q3). |
| **3D rigid body** | `SRC/element/ladrunoRigidBody/LadrunoRigidBody.h:36-76` | Zero-stiffness `Element` (`ELE_TAG 33015`, ADR 58 D1(b)); P1 freezes $R = I$; P2 SO(3) not yet built. | Implement ADR 58 P2 body-frame SO(3) integrator (`q_`, `omegaBody_`, `J0[3]`) with **0-slave `-blockNode` mode** (sole owner of block mass; writes physical `J_min = min(J0)` rotational diagonal, not dummy `1`; restart-safe mass check — B3, C1, C2) and N-slave mode. Permanently retires Round 14 Y1. |
| **Contact engine & re-emit** | `SRC/domain/contact/LadrunoContactDomain.h:58-160,600-611`; `SRC/domain/domain/Domain.cpp:2373-2374`; `SRC/analysis/handler/LadrunoContactHandler.cpp:1461-2856`; `SRC/analysis/handler/LadrunoContactFE.h:82-160` | `Domain` owns one `LadrunoContactDomain` (survives `domainChanged`, receives `commit()`/`revertToLastCommit()` after nodes & elements, rides `Domain::sendSelf()`). `Domain::commit()` polls `needsResort(this)` → `domainChange()` → `LadrunoContactHandler` re-emits stateless `LadrunoContactFE` views. `LadrunoRecorder.cpp:748-755` folds topology-preserving re-emits into the **same `MODEL_STAGE`**. | Add rigid-block collision lane (`AEM_BLOCK_2D` / `AEM_BLOCK_3D`) inside `LadrunoContactDomain` + `LadrunoContactHandler` + `LadrunoContactFE`, wrapping Mode F's header-only kernels (`LadrunoAEMContact{2D,3D}Kernel.h`), with sorted manifolds, pre-created slots in `handle()`, fixed-block exclusion + active-overlap-only implicit refusal (C3), and one shared contact-work accumulator. |
| **RBE2 rigid weld** | `SRC/element/ladrunoKinematicCoupling/LadrunoKinematicCoupling.h:39-57` | `ELE_TAG 33012`; supports ragged mixed-DOF slave sets (2D ndf-2 → ndf-3 master, 3D ndf-3 → ndf-6 master), `-bipenalty`, and `LadrunoUndampedElement`. | First Stage 1 hybrid FE+AEM coupling (Owner Decision 4), verified in implicit, explicit, and implicit→explicit staged decks. |
| **Output & energy** | `SRC/recorder/Ladruno_AEMResults.{h,cpp}`; `SRC/recorder/EnergyBalanceRecorder.h:50-113` | Minor-4 `LadrunoRecorder` writes `ON_AEM_BLOCKS`, `ON_AEM_INTERFACES`, `ON_AEM_REBARS`, `ON_ELEMENTS/ACTIVE`, `ON_DOMAIN/energyBalance`; `ON_AEM_CONTACTS` is already schema-defined and read/rendered by `apeGmsh` + `apeGmshViewer`. | Feed sorted `committedManifolds_` from `LadrunoContactDomain` into `Ladruno_AEMResults` (`ON_AEM_CONTACTS` CSR + `ACTIVE_CONTACTS`), read the single contact-work accumulator in both `EnergyBalanceRecorder` and `Ladruno_AEMResults` (Q2), and source rotational KE/DW on rigid-body nodes solely from `LadrunoRigidBody` (C1). |

---

## 2. Architecture Decisions

### D1 — Explicit CFL on `LadrunoAEMInterface2D/3D` & Contact-Stiffness Bound (Round 17 Q1)

`LadrunoAEMInterface{2D,3D}` returns `0` from `getMass()` because rigid-block mass and rotational inertia live on the two block `Node`s.

**Decision:**
1. **Per-interface CFL override:** Override `double getExplicitCriticalTimeStep(void) override` on both `LadrunoAEMInterface2D` and `LadrunoAEMInterface3D` (via shared header-only `SRC/element/ladrunoAEM/LadrunoAEMExplicitCFL.h`):
   - If `!valid_ || !this->isActive() || iface_.separated`, return `-1.0`.
   - Read nodal diagonal masses $M^{(0)}, M^{(1)}$ from `theNodes_[0]->getMass()` and `theNodes_[1]->getMass()`, **plus** any lumped element-carried diagonal mass $M^{\mathrm{elem}}_{n,d}$ contributed onto shared block nodes by active non-AEM elements (e.g. `Truss`, beam, shell, or continuum elements attached directly to a block node, Round 20 P1). If $M^{\mathrm{node}} + M^{\mathrm{elem}}$ is zero on all DOFs of both nodes, return `-1.0`.
   - **Total stiffness-element degree, O(N_elem) pass-level map, exact mass-budget conservation & rigid-body refusal (Round 17 Q1 condition 1, Round 19 P1, Round 20 P1, Round 21 R21-1/R21-2/R21-5):** Divide each node's total diagonal mass $M^{\mathrm{node}}_{n,d} + M^{\mathrm{elem}}_{n,d}$ across all $\deg_{\mathrm{stiff}}(n)$ active elements that contribute stiffness on node $n$ (including all active `LadrunoAEMInterface{2D,3D}`, `LadrunoKinematicCoupling`, FE elements sharing the node, and compliant `LadrunoAEMFEInterface{2D,3D}` from S1-4; excluding zero-stiffness `LadrunoRigidBody`):
     - **Unified mass budget, zero-mass DOF drop & zero-mass MP-slave refusal (Round 21 R21-1/R21-2, Round 22 R22-1 & m2, Round 23 R23-1):** Whenever Mode-A AEM interfaces exist in the domain, on any node/DOF $(n,d)$ touched by an AEM interface or by any massless stiffness element ($\deg_{\mathrm{aem}}(n) > 0$ or $\deg_{\mathrm{withMass}}(n,d) < \deg_{\mathrm{stiff}}(n)$), **every** incident stiffness element — both AEM interfaces and non-AEM elements (whether mass-carrying or massless) — receives the exact uniform share $\widetilde{m}_{e,n,d} = (M^{\mathrm{node}}_{n,d} + M^{\mathrm{elem}}_{n,d}) / \deg_{\mathrm{stiff}}(n)$. On FE-only DOFs where every incident stiffness element carries positive own mass ($\deg_{\mathrm{aem}}(n) = 0$ and $\deg_{\mathrm{withMass}}(n,d) = \deg_{\mathrm{stiff}}(n)$), each element keeps its own mass plus its nodal share $\widetilde{m}_{e,n,d} = m^{\mathrm{elem}}_{e,n,d} + M^{\mathrm{node}}_{n,d}/\deg_{\mathrm{stiff}}(n)$ (preserving graded pure-FE regions bit-identically when $M^{\mathrm{node}}=0$). In both cases $\sum_{e\ni n}\widetilde{m}_{e,n,d} = M^{\mathrm{node}}_{n,d} + M^{\mathrm{elem}}_{n,d} = M^{\mathrm{tot}}_{n,d}$ identically, and every stiffness element receives positive mass on every mass-bearing DOF (so massless stiff bars on nodal mass are never invisible). In the non-AEM element pencil (`CriticalTimeStep` and both SMS builders), **every DOF whose budgeted mass is still zero is dropped** rather than statically condensed — for PSD element stiffness $K$, the kept principal subblock never under-estimates the condensed stiffness ($K_{mm} \succeq K_{mm} - K_{m0}K_{00}^{+}K_{0m}$), which is safe for free DOFs and fixed/prescribed DOFs (`fix`, load-pattern `sp`) while the `Domain::getSPs()` mask is retained for fixed DOFs that carry mass (`R22-1`). Dropping a zero-mass DOF is **not** safe for MP-constrained slaves (`equalDOF`, `rigidLink`, `rigidDiaphragm`), because a tied slave moves with its master and loads the master's unbudgeted inertia; therefore `CriticalTimeStep` and both mass-scaling builders **refuse loudly** (`ERROR`, `dt_cr = -1`, `domainChanged()`/`newStep()` returning `-1`, synchronized across MPI ranks) whenever any active stiffness element in an AEM model has a zero-mass DOF that is an MP slave (`R23-1`). Self-reporting non-AEM elements carrying mass on shared AEM nodes are scaled by $\sqrt{1/\deg_{\mathrm{stiff}}(n)}$.
     - **Conservatism of equal shares (Round 22 m2):** Equal $1/\deg_{\mathrm{stiff}}(n)$ shares are unconditionally safe, but can be **very conservative** when a node connects elements of widely differing stiffness or when many soft elements dilute the mass share of a stiff neighbour. Across 300 random 1D mixed AEM/truss models (`cfl_random_and_tied.py`), the measured $\Delta t_{\mathrm{cr}} / \Delta t_{\mathrm{exact}}$ median is **0.74** and the lowest observed ratio is **0.019** (never exceeding 1). A user who sees an unexpectedly small explicit step on a heterogeneous hybrid mesh should check the governing element tag in the `criticalTimeStep()` report: equal-share mass dilution is the expected cause, and selective mass scaling (`CentralDifferenceSMS`) or a dedicated stiffness-weighted mass budget is the remedy when a single stiff neighbour dominates.
     - **Selective mass scaling parity (Round 21 R21-2):** Both `buildMassScaling` (lumped) and `buildMassScalingConsistent` (Olovsson) apply the exact same mass budget $\widetilde{m}_{e,n,d}$ before pricing $\Delta t_e$ AND size their added mass from $\widetilde{m}_{e,n,d}$ ($(s_e - 1)\widetilde{m}_e$ for lumped; $\overline{\mathbf{M}}_e(\widetilde{m}_e)$ for consistent), so the assembled scaled pencil satisfies $\Delta t_{\mathrm{exact}}(\mathbf{M}_{\mathrm{scaled}}) \ge \Delta t_{\mathrm{target}}$ whenever all sub-target elements are scalable.
     - **Slave-mode `LadrunoRigidBody` refusal (Round 21 R21-5):** Because pre-S1-2a slave-mode `LadrunoRigidBody` moves block mass to a private internal CoM node and zeros slave nodal mass, `CriticalTimeStep`, both SMS builders, `CentralDifferenceLadruno`, `ExplicitBathe`, and standalone `eleResponse("dtcr")` **refuse loudly** (error diagnostic, `dt_cr = -1`, `domainChanged()` returns `-1`) whenever any active Mode-A AEM interface touches a slave node of an active `LadrunoRigidBody`. S1-2a's `-blockNode` mode (D2 below) closes this by placing physical mass and $J_{\min}$ directly on the block node.
     - During full CFL / mass-scaling passes (`CriticalTimeStep::computeCriticalTimeStep`, `buildMassScaling`, `buildMassScalingConsistent`), the caller snapshots the element pointer list once and builds `NodeMassDegreeInfo` (`degStiff`, `degAem`, `degWithMass[6]`, `elemMass[6]`, `isRigidBodySlave`) in a **single $O(N_{\mathrm{elem}})$ pass** (zero cost when no AEM interfaces exist; zero `getMass()` calls on pure-AEM models), then queries each interface in $O(1)$ via `computeExplicitCriticalTimeStepWithDegreeMap(infoByNode)` — keeping `initialize()` and `-recompute N` linear in model size without mutating `Domain::hasDomainChangedFlag` or adding static mutable state.
     - Standalone one-off queries (`Element::getExplicitCriticalTimeStep()` / `eleResponse(..., "dtcr")`) perform a live $O(N_{\mathrm{elem}})$ walk (including non-AEM element diagonal mass) so `ladrunoActivate("off")` takes effect immediately; consequently, recording `"dtcr"` on many interfaces every step costs one element walk per queried interface per step.
   - Solve the exact $p \times p$ ($p \le 6$ in 2D, $p \le 12$ in 3D) positive-mass symmetrized similarity-scaled generalized eigenproblem $A = M_+^{-1/2} K_{s,++} M_+^{-1/2}$ via cyclic Jacobi iterations for both `Ki_` and `K_` (taking $\lambda_{\max} = \max(\lambda_{\max}(K_i), \lambda_{\max}(K_t))$ so neither softening nor $K_G$ stiffening can violate CFL).
   - **Undamped vs Rayleigh-damped reporting (Round 19 m1):** `computeInterfaceCriticalTimeStepFromDegrees` returns both the true undamped bound $\Delta t_{\mathrm{undamped}} = 2/\omega_{\max}$ and the exact central-difference Rayleigh-damped bound $\Delta t_{\mathrm{damped}} = (2/\omega_{\max})(\sqrt{1+\xi^2} - \xi)$ with $\xi = \frac{1}{2}(\alpha_M / \omega_{\max} + (\beta_K + \beta_{K0} + \beta_{Kc}) \omega_{\max})$. `computeCriticalTimeStep()` folds `undampedDt` into `r.undamped_dt` and `dampedDt` into `r.damped_dt` separately so integrator CFL diagnostics and the $\beta_K$-trap warning see the true undamped vs damped ratio; standalone `getExplicitCriticalTimeStep()` / `"dtcr"` returns `dampedDt`.
2. **Contact-stiffness CFL bound (Round 17 Q1 condition 2, lands in S1-3):** Because `LadrunoContactFE` is an `FE_Element` invisible to `computeCriticalTimeStep`, and separated interfaces return `-1.0`, `LadrunoContactDomain::aemContactCriticalTimeStep(Domain*)` computes $\Delta t_{\mathrm{contact}} = \min_b 2/\sqrt{\lambda_{\max,\mathrm{contact}}(b)}$ over all active registered blocks using each block's mass/inertia, lever arm, and maximum contact stiffness (`nf * E_contact` / `groundE`, `reboundN` unloading factor, `viscRatio`). `computeCriticalTimeStep()` folds it into `undamped_dt` and `damped_dt` via `std::min`.
3. **S1-1 Acceptance Gate (Round 17 Q1):** Verify $\Delta t_{\mathrm{ModeA}} \le 2/\omega_{\max}$ against an explicit **assembled-pencil eigensolve** $(K_{\mathrm{asm}}, M_{\mathrm{asm}})$ on multi-block pure-AEM (2D and 3D) and hybrid FE+RBE2+AEM grids, and report the ratio $\Delta t_{\mathrm{ModeA}} / \Delta t_{\mathrm{ModeF}}$ as an informative diagnostic.

---

### D2 — 3D Rotating Inertia, Single Mass Owner & Single Authoritative Versor (Round 17 B2/B3/Q3, Round 18 C1/C2)

Under `CentralDifferenceLadruno` + `system Diagonal`, a 3D 6-DOF `Node` stores a constant diagonal rotational mass. For tumbling anisotropic blocks ($I_{xx} \neq I_{yy} \neq I_{zz}$), spatial inertia $\mathbf{I}_{\mathrm{sp}}(t) = \mathbf{R}(t)\mathbf{J}_0\mathbf{R}(t)^T$ is dense and time-varying and Euler's gyroscopic torque $\boldsymbol{\omega}\times(\mathbf{I}_{\mathrm{sp}}\boldsymbol{\omega})$ is nonzero.

**Decision:**
1. **Single owner of block mass, physical rotational diagonal, and restart-safe check (Round 17 B3, Round 18 C1 & C2):**
   - Extend `LadrunoRigidBody` (`ELE_TAG 33015`) with a **0-slave standalone block-node mode**:
     `element('LadrunoRigidBody', tag, '-blockNode', nodeTag, '-mass', m, '-inertia', Jx, Jy, Jz, ['-principalQuat', qw, qx, qy, qz])`.
   - **Physical rotational mass on the Node (C1):** `LadrunoRigidBody` MUST **NOT** write dummy `1`s onto the node's rotational mass diagonal (which would make CFL unconservative for sub-unit $J < 1$ such as a `0.1 m` concrete cube with $J \approx 0.004\,\mathrm{kg\cdot m^2}$, corrupt nodal $\alpha_M$ damping in `Node.cpp:1096-1098`, and corrupt `EnergyBalanceRecorder` `KE_nod`). Instead, `-blockNode` writes `diag(m, m, m, J_min, J_min, J_min)` where $J_{\min} = \min(J_x, J_y, J_z) > 0$. Because $J_{\min} \le \lambda_{\min}(\mathbf{R}\mathbf{J}_0\mathbf{R}^T)$ for every rotation $\mathbf{R} \in \mathrm{SO}(3)$, any CFL query reading `node->getMass()` stays **strictly conservative** at all orientations and scales!
   - **$\alpha_M$ Rayleigh damping & rotational energy isolation on rigid-body nodes (C1):**
     - `Node::getRayleighDampingForces` (`Node.cpp:1096-1098`) adds $-\alpha_M \mathbf{M}_{\mathrm{node}}\mathbf{v}$ directly into the unbalance `B` for every node with `alphaM != 0`. On a `-blockNode` node, writing $J_{\min}$ would apply an isotropic $-\alpha_M J_{\min} \boldsymbol{\omega}$ torque instead of the physical $-\alpha_M (\mathbf{R}\mathbf{J}_0\mathbf{R}^T)\boldsymbol{\omega}$.
     - **v1 Rule (exact and clean):** When `Node` has a registered `LadrunoRigidBody` (`findRigidBodyForNode(dom, tag) != nullptr`), the rotational $\alpha_M$ damping torque is applied **physically in the body frame** inside the D2.2 Lie-Verlet step as $\mathbf{M}_{b,\mathrm{damp}} = -\alpha_M \mathbf{J}_0 \boldsymbol{\omega}_b$ (and the node's own rotational `getDamp()` / `getRayleighDampingForces()` rotational rows are zeroed/skipped on registered rigid-body nodes so `B` carries no spurious $J_{\min}$ rotational damping!).
     - In **both** `EnergyBalanceRecorder` and `Ladruno_AEMResults`, for any node with a registered `LadrunoRigidBody`, the node's rotational `KE_nod` and rotational `DW_nod` terms are **skipped**, and exact rotational kinetic energy $\frac{1}{2}\boldsymbol{\omega}_b^T \mathbf{J}_0 \boldsymbol{\omega}_b$ and rotational $\alpha_M$ damping work $\int \alpha_M \boldsymbol{\omega}_b^T \mathbf{J}_0 \boldsymbol{\omega}_b\,dt$ come **exclusively** from `LadrunoRigidBody` (zero double-counting; closes `|RES|/E_ref < 1e-4` with $\alpha_M > 0$).
   - **Restart-safe single-owner mass check (C2):** `Node::sendSelf` serializes `Node`'s mass (`Node.cpp:1628`), so on `database File` restore or any repeated `setDomain()`, the restored node already carries the mass that `-blockNode` wrote. Therefore `LadrunoRigidBody` stores `bool massWrittenBySelf_` and `double writtenMassDiag_[6]` (serialized in its own `sendSelf`/`recvSelf`). At `setDomain()`:
     - If `node->getMass()` is all zero: write `diag(m, m, m, J_min, J_min, J_min)` and record `massWrittenBySelf_ = true`.
     - If `node->getMass()` is nonzero AND `massWrittenBySelf_` is true AND `node->getMass()` matches `diag(writtenMassDiag_)` bit-for-bit: accept cleanly (restore / second `setDomain`).
     - Otherwise: **refuse loudly** with an explicit error naming the node tag and instructing the user/emitter to omit `mass` on rigid-body block nodes.
   - **Companion `apeGmsh` emitter slice (S1-2b):** `apeGmsh`'s emitter stops emitting `ops.mass(...)` for 3D AEM block nodes that receive `LadrunoRigidBody -blockNode`.
   - Existing N-slave rocking-footing mode (`slaveNodes...`) retains its private internal 6-DOF CoM `Node` and shares the exact same P2 SO(3) integrator, updating slave `MP_Constraint` transport blocks with exact finite rotation $\mathbf{u}_i = \mathbf{u}_R + (\mathbf{R} - \mathbf{I})\mathbf{d}_i$ (ADR 58 §3).
2. **Reading assembled spatial moment BEFORE the diagonal solve (Round 17 B2 & Q3):**
   - `CentralDifferenceLadruno` MUST **NOT** reconstruct $\mathbf{M}_{\mathrm{sp}}$ from $\mathbf{J}_0 \odot \mathbf{a}_{\mathrm{rot,naive}}$ after the diagonal solve.
   - Instead, inside `CentralDifferenceLadruno::newStep()` (and the first-step starter), gated by a cached `bool hasRigidBodies` flag refreshed in `domainChanged()` (O(1) false for all non-rigid-body decks ⇒ **byte-identical**):
     1. **Before `theSOE->solve()`:** read the assembled unbalance directly from `const Vector &B = theSOE->getB()` at each active `LadrunoRigidBody`'s 3 rotational equation IDs `(eqRx, eqRy, eqRz)`.
     2. Transform $\mathbf{M}_b = \mathbf{R}_n^T \mathbf{M}_{\mathrm{sp}}$ (applying `qPrincipal_` if present), add exact body-frame rotational $\alpha_M$ damping $-\alpha_M \mathbf{J}_0 \boldsymbol{\omega}_b$ when $\alpha_M > 0$ (C1), and advance $(\mathbf{q}_n, \boldsymbol{\omega}_{b,n}) \to (\mathbf{q}_{n+1}, \boldsymbol{\omega}_{b,n+1})$ via the **5-stage McLachlan–Reich Lie-Verlet splitting on $T^*\mathrm{SO}(3)$** with constant diagonal principal inertia $\mathbf{J}_0$ (reusing `SRC/matrix/Versor.h` + `GroupSO3.h`).
     3. Run `theSOE->solve()` for all translational and non-rigid-body DOFs normally.
     4. Overwrite the rigid-body rotational slots in the trial displacement/velocity/acceleration vectors with exact incremental spatial rotation $\Delta\boldsymbol{\theta}_{\mathrm{sp}} = \mathrm{LogSO3}(\mathbf{q}_{n+1}\mathbf{q}_n^{-1})$ and spatial angular velocity $\boldsymbol{\omega}_{\mathrm{sp}} = \mathbf{R}_{n+1}\boldsymbol{\omega}_{b,n+1}$.
   - **Integrator scope (Q3):** **`CentralDifferenceLadruno` ONLY** in v1. **`ExplicitBathe` refuses loudly** at `domainChanged()` if any active `LadrunoRigidBody` is present. Under implicit integrators (`LoadControl`, `Newmark`), `LadrunoRigidBody` advances `qTrial_ = ExpSO3(dTheta_sp) * qCommit_` in `update()` and commits in `commitState()`.
3. **Registry home & permanent Y1 resolution (Round 18 Minor #1):**
   - **`Domain` owns a derived, non-serialized lookup map** `std::unordered_map<int, LadrunoRigidBody*> rigidBodyByNode_` (queried via `Domain::findRigidBodyForNode(int nodeTag) const`). It is cleared and rebuilt lazily on `Domain::domainChange()` (or whenever `hasDomainChanged()` advances) by scanning active `ELE_TAG_LadrunoRigidBody` elements — **never serialized** in `Domain::sendSelf`/`recvSelf` (purely derived from the element set).
   - When `dom->findRigidBodyForNode(nodeTag)` is non-null, both `LadrunoAEMInterface3D` and `Ladruno_AEMResults` read the single authoritative `Versor` and `omegaBody` directly from `LadrunoRigidBody`. When null (implicit/static Mode A without `LadrunoRigidBody`), both fall back to the shipped Y1 lowest-tag active interface rule.
4. **Serialization & Snapshot opt-in:**
   - Implement `LadrunoRigidBody::sendSelf/recvSelf` for `qCommit_`, `omegaBodyCommit_`, `J0`, `qPrincipal_`, `mUser`, `-blockNode` tag, `massWrittenBySelf_`, `writtenMassDiag_`, and rotational damping work.
   - Implement `ladrunoSnapshot` state-slot opt-in strictly inside `LadrunoRigidBody.{h,cpp}` once `#1303`/`#1304` merge (zero edits to `LadrunoSnapshot.h`).
5. **S1-2a Acceptance Gates (B2, C1, C2, Q3):**
   - **Dzhanibekov** tumbling inside `CentralDifferenceLadruno` ($\Delta L < 10^{-10}$, $\Delta\mathrm{KE} < 10^{-5}$, repeated flips), **including a test where a 3D FE element shares the block node (B2)**;
   - **Free-tumbling block with $\alpha_M > 0$** closes `|RES|/E_ref < 1e-4` (C1);
   - **Sub-unit-$J$ block** (e.g. `0.1 m` cube, $J \approx 0.004$) satisfies `dt <= 2/omega_max` from assembled eigensolve (C1);
   - **Both C2 directions:** user `mass` + `-blockNode` is refused loudly, AND `database File` restore is accepted and continues bit-exact;
   - `ExplicitBathe` refuses active `LadrunoRigidBody` loudly (Q3).

---

### D3 — Domain-Native Block-Block & Block-Ground Contact (`LadrunoContactDomain` + `LadrunoContactFE`)

Rigid-block contact lives as a dedicated lane on `LadrunoContactDomain` / `LadrunoContactHandler` / `LadrunoContactFE`, wrapping Mode F's header-only, OpenSees-free kernels (`LadrunoAEMContact2DKernel.h`, `LadrunoAEMContact3DKernel.h`).

#### 3.1 Data ownership, single work accumulator & deterministic serialization

`LadrunoContactDomain` owns a nullable `std::unique_ptr<LadrunoAEMContactState> aemContact_` (zero cost when absent — byte-identical to non-AEM models):
- **Registered block proxies:** `std::map<int, BlockProxy2D/3D>` ordered by Domain `Node` tag `<i4`, populated via `-aemModel <stem>.aem.h5` or `aemContact('block', nodeTag, ...)`.
- **Bonded-pair exclusion & separation handoff:**
  - Initial `handle()` scans active unseparated `LadrunoAEMInterface{2D,3D}` elements to populate `bondedPairs_`.
  - In `LadrunoAEMInterface{2D,3D}::commitState()` (which `Domain::commit()` runs **before** `theContactDomain->commit()` and `needsResort()`, verified at `Domain.cpp:2373-2374`), a newly separated interface calls `dom->getContactDomain()->markAemPairSeparated(nodeI, nodeJ, currentOverlap)`, removing `(nodeI, nodeJ)` from `bondedPairs_`, arming the face-pair crush offset, and setting `resortDirty_ = true`.
  - Inactive blocks (deactivated via `deactivateElements`) are skipped by the broad phase.
- **Fixed-block exclusion (Round 18 C3):**
  - Blocks whose translational DOFs are all fixed by `SP_Constraint`s are **excluded from ground candidates**, and pairs where **both** blocks have all translational DOFs fixed are excluded from block-block candidates.
- **Persistent slot history — pre-created in `handle()`, NEVER inserted during `getResidual()`:**
  - Candidate pair/ground feature slots (`ContactSlotState` / `ContactSlotState3D`) are pre-allocated in `slotStatesCommit_` / `slotStatesTrial_` during `handle()` for every emitted candidate pair. `LadrunoContactFE::getResidual()` only mutates pre-existing entries (zero map insertions during assembly).
  - `Domain::commit()` copies `slotStatesTrial_ -> slotStatesCommit_`, commits the single contact-work accumulator, and builds `committedManifolds_`, **explicitly sorted by `(tagI, tagJ, featureKey)`** before `LadrunoRecorder` reads it.
  - `Domain::revertToLastCommit()` restores `slotStatesTrial_ = slotStatesCommit_` and reverts the trial contact-work accumulator.
  - `LadrunoContactDomain::sendSelf()` / `recvSelf()` sorts all slot keys `(tagI, tagJ, featureKey)` before packing so restart bytes are bit-deterministic across MSVC and glibc.
  - Snapshot opt-ins implemented strictly inside `LadrunoContactDomain.{h,cpp}` and `LadrunoAEMInterface{2D,3D}.{h,cpp}` once `#1303`/`#1304` merge.
- **Single contact-work accumulator (Round 17 Q2):**
  - `aemContact_` maintains **one** committed/trial scalar `contactWorkCommit_` / `contactWorkTrial_`, read by **both** `EnergyBalanceRecorder` (folded into `IE` in v1 6-column `ON_DOMAIN/energyBalance`, broken out as `E_contact` in ADR-69 `-v2`) and `Ladruno_AEMResults`.

#### 3.2 Broad phase (`AemBroadPhase` seam), Verlet-skin re-emit & escalation policy (Round 17 Q4, Round 18 Minor #2)

- Wrap Mode F's uniform spatial hash behind an internal `AemBroadPhase` interface (`build(aabbs)`, `queryPairs(outPairs)`, `queryGround(outBlocks)`) so Stage 2/3 can swap in a dynamic BVH without touching `LadrunoContactFE` or the CLI.
- `handle()` inflates current-config block AABBs by Verlet skin $r_{\mathrm{skin}} = \alpha_{\mathrm{skin}} L_{\mathrm{char}}$ (default $\alpha_{\mathrm{skin}} = 0.25$) and stores anchor poses.
- `needsResort(Domain*)` returns `true` when any active block's corner displacement from its anchor exceeds $0.5\,r_{\mathrm{skin}}$, when a bonded interface separates, or when block active-set membership changes.
- **Re-emit cost measurement & escalation policy (Round 18 Minor #2):** Because `domainChange()` re-handles, renumbers, and resizes the SOE, S1-3 measures and reports on the **22-block 2D RC portal collapse**:
  - **Target budget:** $\le 15$ re-emits per 1,000 steps and $\le 15\%$ of total analysis wall time at default `skinFrac = 0.25`.
  - **If exceeded on measurement:** (1) first tune `skinFrac` (e.g. `0.35–0.50`) and re-measure; (2) if re-emit wall-time share still exceeds `15%`, record the exact measured numbers in the S1-3 PR description and either accept with explicit owner sign-off (keeping S1-3 unblocked) or spin off a dedicated incremental-adapter-pool optimization slice without delaying Stage 1.
- **Stage survival:** `LadrunoRecorder.cpp:748-755` recognizes unchanged Domain node/element topology and keeps the **same `MODEL_STAGE`** open across all contact re-emits.

#### 3.3 Narrow-phase adapter & Implicit → Explicit Switch Rule (Round 18 C3)

- `LadrunoContactFE` gains modes `AEM_BLOCK_2D` (1-node ground: 3 DOFs; 2-node pair: 6 DOFs) and `AEM_BLOCK_3D` (1-node ground: 6 DOFs; 2-node pair: 12 DOFs), calling the shared narrow-phase functions extracted from `LadrunoAEMContact{2D,3D}Kernel.h`.
- **Implicit → Explicit lifecycle (C3):**
  1. `aemContact('init', ...)` is legal at any time (including before an implicit static gravity stage).
  2. Fully fixed base blocks are excluded from ground candidates, and fixed-fixed pairs are excluded from block-block candidates (3.1 above).
  3. During an **implicit** analysis stage (`CentralDifferenceLadruno` not active):
     - Candidate `AEM_BLOCK` pairs that have **zero narrow-phase overlap** (no active contact force) stay silent (return zero residual and zero tangent — no false refusal on grounded frames during gravity prestress!).
     - Only an **active narrow-phase overlap** (nonzero penetration / contact force) while an implicit integrator is active is **refused loudly** (with a clear diagnostic: AEM block contact is explicit-only in v1; switch to `CentralDifferenceLadruno` before contact engagement).
  4. When the deck transitions (`wipeAnalysis` → `integrator CentralDifferenceLadruno` → `analysis Transient`), `domainChanged()` activates full explicit block-contact force assembly automatically.
  5. **Explicit-only v1:** `addKtToTang` returns 0 (matching `LadrunoContactFE` explicit `SOFT=1/2`).

#### 3.4 Contract 2 minor-4 `ON_AEM_CONTACTS` output

- Whenever `dom->getContactDomain()` has an active `aemContact_`, `Ladruno_AEMResults` creates `RESULTS/ON_AEM_CONTACTS/{STEP, TIME, OFFSETS, POINTS, FORCE, PAIR_IDS}` and populates both `ON_AEM_CONTACTS` and `ON_AEM_BLOCKS/ACTIVE_CONTACTS` from the sorted `committedManifolds_` (Domain `Node` tags in `PAIR_IDS`, `-1` for ground — conforming to `C2-AEM-CONTACTS`, already read by `apeGmsh` and rendered by `apeGmshViewer` `#springs`).

#### 3.5 CLI Surface

Registered in `LadrunoCommandTable.h` (both Python `ops.aemContact(...)` and classic Tcl `aemContact ...`):
- `aemContact('init', '-ndm', 2|3, '-nf', nf, '-sf', sf, ['-ground', coord, E, mu, reboundN, ['-axis', 'x'|'y'|'z']], ['-visc', viscRatio], ['-skinFrac', 0.25], ['-aemModel', path])`
- `aemContact('block', nodeTag, ...)`
- `aemContact('info', 'numActiveContacts'|'contactWork'|'numReemits')`

---

### D4 — Hybrid FE+AEM Coupling (Rigid Weld First, Compliant Interface Second)

Per **Owner Decision 4 (2026-12-15)**:
1. **Stage 1a (Penalty weld via shipped RBE2):** Couple FE boundary nodes (2D ndf-2 or 3D ndf-3/6) to boundary AEM block centroid `Node`s (ndf-3/6) using shipped `LadrunoKinematicCoupling` (`ELE_TAG 33012`, ragged mixed-DOF ready, `-enforce penalty -bipenalty` explicit-safe penalty weld) or `LadrunoProjectionHandler` (ADR 30). Place the weld in a zone expected to remain elastic until Stage 1b lands. Emit one mixed minor-4 `.ladruno` stage via `LadrunoRecorder`.
2. **Stage 1b (Compliant FE-face ↔ block interface):** `LadrunoAEMFEInterface2D/3D` connecting 1 block centroid node + $n_f$ FE face nodes (`Line2` / `Tri3` / `Quad4`), sharing `LadrunoAEMKernel{2D,3D}.h` springs interpolated via FE face shape functions $N_a(\xi_k)\mathbf{u}_a$, allowing fracture/separation directly at the FE–AEM boundary.

---

### D5 — Shared 2D/3D Concrete Matrix Spring Law (Round 20 P2 + P3, R25-3; PR #1428)

Both Domain-native Mode A (`LadrunoAEMInterface{2D,3D}`) and frozen Mode F (`LadrunoAEMPattern{,3D}`) share the header-only concrete matrix spring law in `LadrunoAEMKernel{2D,3D}.h`:

1. **Compression curve starts at $E$ with continuous zero-jump unloading (P3):**
   - On the ascending branch ($0 \le e \le \varepsilon_{c0}$), the old fixed-slope ($2 f_c / \varepsilon_{c0}$) Hognestad parabola is replaced by the **Sargin / EN 1992-1-1 §3.1.5** rational curve with $k = E\,\varepsilon_{c0}/f_c$:
     $$\sigma(r) = f_c\,\frac{k r - r^2}{1 + (k - 2) r}, \qquad r = \frac{e}{\varepsilon_{c0}},$$
     giving exact initial tangent $E_t(0) = E$, exact peak $( \varepsilon_{c0}, f_c )$ with $E_t(\varepsilon_{c0}) = 0$, strict concavity ($0 \le E_t \le E$, so explicit CFL bounds computed from $E$ are never exceeded), and exact reduction to Hognestad when $k = 2$. At the linear limit $k = 1$, $\sigma = \min(E e, f_c)$.
   - Compressive plastic strain is capped at $\varepsilon_{p,c} \le \varepsilon_{\max,c} - \sigma_{\mathrm{peak}} / E$, and unloading is anchored at $(\varepsilon_{\max,c}, \sigma_{\mathrm{peak}})$ with slope $\le E$, eliminating unloading-reversal stress jumps on both ascending and softening branches.
2. **Closed cracks remember slip (P2):**
   - Cracked-closed concrete springs track committed plastic shear slip $\gamma_p$ in 2D (`MatrixSpringState::gam_p`) and $(\gamma_{p1}, \gamma_{p2})$ in 3D (`Spring3DState::gam_p1`, `gam_p2`), serialized in `LadrunoAEMInterface{2D,3D}::sendSelf/recvSelf`.
   - Total-strain shear capping is replaced by an **incremental elastic-plastic Coulomb return map** (1D in 2D; 2D isotropic radial return `evalRadialFrictionReturn3D` in 3D) evaluated solely from committed slip (idempotent across Newton iterations).
   - While a crack is open ($\sigma \ge 0$) or sliding at zero normal cap, trial slip tracks the current shear strain freely so subsequent crack closure resumes from zero elastic shear without snapping.
3. **Parameter-consistency refusal across `-concrete` and Contract 1 files (P3 + R25-3):**
   - Concrete interfaces with $E\,\varepsilon_{c0} < f_c$ cannot reach peak $f_c$ at $\varepsilon_{c0}$ without exceeding initial slope $E$ or jumping at the peak.
   - One shared helper (`LadrunoAEM::checkConcreteCompressionModulus(E, fc, eps_c0)` in `SRC/element/ladrunoAEM/LadrunoAEMConcreteValidation.h`) is called by every concrete entry route: `LadrunoAEMInterface2D`, `LadrunoAEMInterface3D`, Mode-F `aem interface` (2D and 3D), and Contract 1 `aem model -file` (`LadrunoAEMIO.cpp`, emitting a `C1-IFACE` error; mirrored in `tests/aem_contracts.py::validate_aem_model` for 2D and 3D files).
   - Concrete interfaces at the exact limit $E\,\varepsilon_{c0} = f_c$ (within $10^{-9}$ relative tolerance) and elastic interfaces (`MAT_KIND == 0`, no `-concrete`) remain accepted.
4. **Collapse results change:**
   - Because closed cracks now dissipate physical Coulomb slip work and compression unloading no longer jumps, nonlinear collapse trajectories change relative to pre-P2/P3 runs. On the 22-block 2D RC portal golden run (`tests/golden/aem2d_portal_collapse.{npz,json}`), separated interfaces move from `4` to `3`, peak SAT block overlap drops from `11.23 mm` to `3.40 mm`, and stiffness-proportional `dampingWork` drops from `> 1,000 J` to `~171 J` (spurious unloading-jump $\dot{f}_{\mathrm{int}}$ spikes eliminated); on the 3D space-frame collapse (`test_ladrunoAEM_3d_mode_f.py`), measured peak secondary roll of the monitored tip block `(5, 3, 4)` is `~0.032 rad` (the prior `0.05 rad` assertion was the test limit, not a measured pre-P2/P3 roll, and was adjusted to `> 0.025 rad`) while full pitch (`> 0.5 rad`) and energy closure (`< 1e-4`) are preserved.

---

### D6 — Shear-Modulus Scaling: `-shearLocking` (#1429) and Per-Face `-gridShear` (Round 20 P5)

1. **`-shearLocking` scales $G$ inside the shear law (Issue #1429):**
   - Previously, `LadrunoAEMKernel2D.h` applied `shear_cf = min(1, 1 / (G L^2 / (E b^2) + 0.5))` to shear force and tangent *after* `evalMatrixSpring` enforced the Mohr-Coulomb and friction limits. For $L/b = 2$ ($c_f \approx 0.476$), a closed crack slid at $0.476\,\mu N$ instead of $\mu N$ and uncracked shear cracked at force $c_f \tau_0 A$.
   - The factor is now applied to the shear modulus inside `evalMatrixSpring`: $G_{\mathrm{eff}} = c_f G$, and the same $G_{\mathrm{eff}}$ governs force, consistent tangent, recoverable elastic shear energy ($\frac{1}{2} V \tau^2 / G_{\mathrm{eff}}$), and explicit CFL (`Ki_`, `K_`, `estimateCriticalDt`).
   - **Cohesive strength change under `-shearLocking`:** closed cracks now slide at exact $\mu N$ (with elastic stick stiffness $c_f G A / L$), and uncracked concrete interfaces under `-shearLocking` now preserve their full cohesive shear strength $\tau_0$ (and $\tau_0 + \mu(-\sigma)$ in compression), reached at shear strain $\tau_0 / (c_f G)$ instead of cracking early at force $c_f \tau_0 A$.
2. **Per-face `-gridShear` ($2G$) switch for multi-layer rigid-block grids (Round 20 P5):**
   - Because rigid blocks in a multi-layer sheared grid rotate by $\gamma/2$, each bonded face experiences only $\gamma/2$, so reproducing continuum shear traction $\tau = G\gamma$ requires face shear stiffness $2G A / L$ (whereas a single row of blocks has no crossing faces forcing block spin and keeps $G$).
   - Add per-face opt-in switch **`-gridShear`**, **off by default** in the kernel, which sets spring shear-modulus factor `shear_cf = 2.0` ($G_{\mathrm{eff}} = 2G$) while keeping `mat_.G` as the original $G$:
     - Mode-A elements: `LadrunoAEMInterface2D` and `LadrunoAEMInterface3D` (`-gridShear`);
     - Mode-F commands: `aem interface ... -gridShear` (2D and 3D);
     - Contract 1 model file (`<stem>.aem.h5`, `LadrunoAEMIO.cpp` & `tests/aem_contracts.py`): `INTERFACES/FLAGS` bit 2 (value `4`, allowed mask `0x7`).
   - **Mutual exclusion:** combining `-gridShear` with `-shearLocking` (or setting both bit 0 and bit 2 in Contract 1 `INTERFACES/FLAGS`) is refused loudly across all entry routes (`C1-IFACE` for files).
   - **Restart safety:** `LadrunoAEMInterface{2D,3D}::sendSelf/recvSelf` (ID size 12) serialize the original unscaled `mat_.G` and the `gridShear_` boolean separately so save/restore round-trips never double $G$ twice. A database saved by an earlier build (ID size 11) cannot be restored by this build (ID size 12); `recvSelf` fails with an error rather than silently misreading state.
   - **Effects:** friction limit remains exact $\mu N$ (stick stiffness $2G A / L$), cohesive strength remains $\tau_0$, elastic energy uses $1/(2G)$, and explicit `dt_cr` reflects $2G$: up to $\sim 29\%$ shorter on undamped square grids ($1 - 1/\sqrt{2}$), and up to $50\%$ shorter when stiffness-proportional damping is active (e.g., $36\%$ shorter on the golden 2D portal with `-stiffDamp 2e-5`); always query `criticalTimeStep` rather than rescaling an undamped estimate. Existing decks with neither `-gridShear` nor `-shearLocking` are byte-unchanged; 2D decks with `-shearLocking` change as described in item 1 above.

---

### D7 — Coupled Tension–Shear Fracture Softening (`-gf`, `-gfII`; Round 20 P4a)

1. **Scope and bit-exact preservation:**
   - Applies to concrete matrix springs with both `-concrete` and `-gf` when $\tau_0 > 0$ and $G_s > 0$ (`MAT_CONCRETE` with `Gf > 0` in 2D; `MAT3D_CONCRETE` with `Gf > 0` in 3D, where $\mathbf{T}$, $\mathbf{s}$, and $\boldsymbol{\tau}$ are 2-vectors in the face plane).
   - `-concrete` without `-gf`, `-gf` without `-concrete` (`MAT_GF_ONLY` / `MAT3D_GF_TENSILE` / `MAT3D_GF_ONLY`), and $\tau_0 = 0$ or $G_s = 0$ are **unchanged by a single bit**.
   - Existing Sargin compression, unloading, separation (`w_sep`/`eps_sep`), crushing cut, and post-cut contact remain unchanged. Open vs closed is decided by the kernel's $\sigma$, not by $d_n$; a crushed spring with $\sigma = 0$ at negative strain is on the open side with $a = 0$.
2. **Constitutive law & consistent tangent (`p4a_law.py` parity):**
   - Each spring stores two additional state variables $(z, x)$ alongside slip $\mathbf{s}$ (`gam_p` / `gam_p1, gam_p2`): $z$ is the largest $r$ reached ($z = 0$ means a whole spring), $h = e^{-x}$ is the share of cohesion $c_0 = \max(0, 1 - \mathrm{res})\tau_0$ left, and $g = h/z$, with $K_n = E/L$, $K_s = G_s/L$ ($G_s = c_f G$ after `-gridShear` or `-shearLocking`), $\eta_s = G_{f\mathrm{II}} K_s/(f_t \tau_0) - \tfrac{1}{2}$, and $w = G_{f\mathrm{II}}/f_t - c_0/(2 K_s)$.
   - **Open ($\sigma \ge 0$):** $r = a/f_t + b/\tau_0$ with $a = \max(0, \sigma_{\mathrm{el}})$ and $b = \|\mathbf{T}\|$. Whole spring cracks when $r > 1$ ($z = 1, x = 0$). Whenever $r > z$: $x \leftarrow x + (r - z)/\eta$ and $z \leftarrow r$ using $\eta = (G_f a^2 + G_{f\mathrm{II}} b^2)r/(f_t\sqrt{a^2 + b^2}(a^2/K_n + b^2/K_s)) - \tfrac{1}{2}$ from the present $(a, b)$; $\sigma = g a$, $\boldsymbol{\tau} = g \mathbf{T}$.
   - **Closed ($\sigma < 0$):** whole spring cracks when $b > \tau_0 + \mu|\sigma|$ ($z = 1, x = 0$). $\mathrm{limit} = \mathrm{res}\,\tau_0 + c_0 h + \mu|\sigma|$ (also valid for $\mathrm{res} > 1$). When $b > \mathrm{limit}$: $\Delta x = (b - \mathrm{limit})/(K_s w)$, $x \leftarrow x + \Delta x$, $z \leftarrow z + \eta_s \Delta x$, and $\boldsymbol{\tau}$ returns to the new limit along $\mathbf{T}$; $\mathbf{s} = \mathbf{d}_s - \boldsymbol{\tau}/K_s$.
   - **Closing (cracked, committed $\sigma \ge 0 \to$ trial $\sigma < 0$):** before the closed branch, charges cohesion $\Delta x = (1 - g) q^2 z/(z + \eta_s)$ with $q = \min(1, b/(\tau_0 z))$, shifts $\mathbf{T} \leftarrow g\mathbf{T}$ with the old $g$ so $\boldsymbol{\tau}$ does not jump, and advances $x \leftarrow x + \Delta x$, $z \leftarrow z + \eta_s \Delta x$.
   - **Opening (whole or cracked, committed $\sigma < 0 \to$ trial $\sigma \ge 0$):** before the open branch, runs the closed branch at $\sigma = 0$; if cracked and $h > 10^{-6}$, charges $\Delta x = (1 - g) q^2 z/(g(z + \eta_s))$ and advances $x \leftarrow x + \Delta x$, $z \leftarrow z + \eta_s \Delta x$.
   - **Consistent tangent:** propagates exact gradients of $(z, x, \mathbf{T})$ over $(d_n, \mathbf{d}_s)$ through every branch (matching `p4a_law.py`'s `info['K']` and central finite differences on every branch including crack, close, and open steps).
   - **State consumers:** recoverable elastic energy (`interfaceElasticEnergy{,3D}`) uses today's formula for whole/closed springs, divided by $g$ when cracked-open (and $0$ when $g = 0$); springs count as cracked from onset ($z > 0$); `STATE_CODE` marks a closed spring as sliding (`2`) only at the new limit with the saved $x$. Uncracked `criticalTimeStep` is unchanged; a single face's own `dtcr` response can drop temporarily for a few steps while it cracks (e.g., to $0.48\times$ its uncracked value at $L = 0.3\text{ m}$ in pure shear), which is on the safe side.
3. **Optional `-gfII <GfII>` and Contract 1 `INTERFACES/GF_II`:**
   - Added `-gfII <GfII>` to `LadrunoAEMInterface2D`, `LadrunoAEMInterface3D`, and both Mode-F `aem interface` commands (2D and 3D). Defaults to $G_f$; refused if not finite positive or if either `-concrete` or `-gf` is absent.
   - Contract 1 (`<stem>.aem.h5`, `LadrunoAEMIO.cpp` & `tests/aem_contracts.py`): optional 1-D `<f8` dataset `INTERFACES/GF_II` of shape `(ni,)` paired with `INTERFACES/FLAGS` bit 3 (value `8`, allowed mask `0xF`). Older readers refuse unknown flag bits rather than ignoring `GF_II`. Setting bit 3 without `GF_II`, providing `GF_II` with no bit-3 face, setting bit 3 on a non-concrete or zero-$G_f$ face, or storing a non-finite/non-positive flagged value are all refused (`C1-IFACE`).
4. **Build-time block-size guard (`longest()`):**
   - Every build route (`LadrunoAEMInterface2D`, `LadrunoAEMInterface3D`, Mode-F 2D/3D `aem interface`, and Contract 1 `aem model -file`) refuses springs whose length $L$ meets or exceeds the minimum snap-back-free length over the full tension–shear envelope (`LadrunoAEM::p4aLongestSpringLength`, mirroring `p4a_law.py::longest()`), with a $10^{-9}$ rounding margin ($L < L_{\max}(1 - 10^{-9})$), evaluated with $G_s$ after `-gridShear` or `-shearLocking` (when $\tau_0 = 0$ or $G_s = 0$, only the Mode-I tension limit $2 E G_f / f_t^2$ applies; non-finite/non-positive inputs name the offending parameter). The error message reports $L_{\max}$ and the matching remedies: smaller blocks or larger `-gf` when tension rules; smaller blocks, lower `tau0`, or larger `-gfII` when shear rules; and `-gridShear` (in a grid) or larger `-gfII` when `-shearLocking` lowers $G_s$ on a short face relative to $L$.
5. **Serialization & changes for existing decks:**
   - `LadrunoAEMInterface{2D,3D}::sendSelf/recvSelf` bump `ID` size from `12` to `13` (format version `3`) and serialize `GfII`, `z`, and `x` (`11` state doubles per spring in 2D, `14` in 3D) so restarts mid-softening continue identically.
   - **What changes for existing decks:**
     1. With `-gf` (and $\tau_0 > 0, G_s > 0$), concrete shear cracks now soften and dissipate $G_f$ (or $G_{f\mathrm{II}}$) instead of losing all shear cohesion at onset; pure tension differs only by floating-point rounding.
     2. Long concrete springs with `-gf` that passed the old Mode-I bound $L < 2 E G_f / f_t^2$ may now be refused by the stricter coupled tension–shear bound (e.g. $L < 2 G_s G_{f\mathrm{II}} / (f_t \tau_0)$ in pure shear); remedy with smaller blocks, lower `tau0`, or `-gfII`.
     3. Under `-shearLocking` with `-gf`, the shear-locking factor $c_f$ drops with $(L/b)^2$ on short faces of irregular meshes (e.g., Voronoi walls), tightening $L_{\max}$ via $G_s = c_f G$ where smaller blocks do not cure a small $b/L$ ratio; remedy with `-gridShear` instead of `-shearLocking` in a grid, or a larger `-gfII`.
     4. Input hygiene across all 5 routes: negative or non-finite concrete parameters (notably `mu` and `resShear`) are refused; Mode-F 3D now aligns with the other 4 routes by refusing `-concrete` with $f_t = 0$ plus `-gf` (naming `ft`) and refusing `-gfTensile` mixed with `-concrete`, `-gf`, or `-gfII`.
     5. Databases saved by earlier builds (ID size 11 or 12) cannot be restored and fail with an explicit error rather than silently misreading state.

---

### D8 — Principal-Tension Crack Onset Using Neighbour Block Stress (`-principal`; Round 20 P4b)

1. **Scope, syntax, and default-off parity & cost:**
   - Opt-in per-face switch **`-principal`**, **off by default** in both the kernel and `apeGmsh`. The P4a law stays in its own unmodified function (`evalMatrixSpringP4a` / `evalSpring3DP4a`) and dispatches once to a `NOINLINE` P4b function when `mat.principal` is set; 2D per-spring $k$ lives in `Interface2DData::{springK,springKTrial}` (allocated only when `-principal` is set) so `MatrixSpringState` keeps its 80-byte layout.
   - **Measured default-off parity and cost (compared against pre-P4b `ladruno`):**
     - *Bit-exactness:* `0` differing bits across `1,000,000` random 2D steps and `1,000,000` random 3D steps (force, state, and tangent), `0` differing bits across `34,800` doubles (`600 x 58`) of a 3D static Mode-A cyclic run, and `0` differing bits across 2D/3D Mode-A, Mode-F, and database round-trip checks.
     - *Spring-law cost (61 interleaved pinned-core trials, `OMP_NUM_THREADS=1`, cycles/spring):* 2D whole `-9.6%` median (Q1 `-10.1%`, Q3 `-8.3%`), 2D cracked `-2.8%` median (Q1 `-3.2%`, Q3 `-2.3%`), 3D whole `+2.6%` median (Q1 `+2.3%`, Q3 `+3.1%`), 3D cracked `+0.5%` median (Q1 `-0.4%`, Q3 `+1.4%`).
     - *Commit-hook cost:* `preCommit` (3 comparisons) + `postCommit` (1 comparison) are a 4-comparison inline no-op while the model does not change and has no `-principal` face. On a 7,080-element Mode-A explicit run (100 steps, no `-principal`), median wall time is `0.6134 s` vs `0.6108 s` (`1.0043x`; min `0.5546 s` vs `0.5393 s`, `1.0283x`).
   - Syntax:
     - Mode A: `element LadrunoAEMInterface2D|3D ... -concrete ... -gf ... [-gfII GfII] -principal Vi Vj` (`Vi`, `Vj` are the two blocks' whole volumes in $\mathrm{m}^3$ — in 2D, area $\times$ thickness, not area).
     - Mode F: `aem interface ... -concrete ... -gf ... [-gfII GfII] -principal` (no volume arguments; Mode F knows block volumes).
     - Contract 1 model file (`<stem>.aem.h5`): `INTERFACES/FLAGS` bit 4 (value `16`, allowed mask `0x1F`).
2. **Constitutive law, exact tangent, and length bound (`p4b_law.py` parity):**
   - Replaces the face-by-face onset envelope with the principal-tension criterion $\sigma_p > f_t$ guarded against cracking faces parallel to the pull ($\sigma \ge \sigma_2 - 0.05 f_t$ in 2D; $(\mathbf{n}\cdot\mathbf{p})^2 \ge \tfrac{1}{3} - 0.01$ in 3D via Newton on $\lambda$ with $|t_i| < 10^{-9} f_t$ zeroed first, evaluated only when at least one onset trigger fires), alongside the Mohr–Coulomb shear envelope $\|\mathbf{T}\| > \tau_0 - \mu\sigma$ and pure normal tension $\sigma > f_t$.
   - Each spring stores its frozen onset factor $k$ (`double k` in `Interface2DData::springK` in 2D; symmetric $2\times 2$ `(k11, k22, k12)` in `Spring3DState` in 3D; $k = 0$ keeps P4a's surface), reduced if needed so committed shear lies on the onset surface, and softens with P4a's $(z, x)$ rules where `res` is a share of the crack's own cohesion $c$ rather than $\tau_0$. Exact consistent tangent is obtained by propagating gradients through every branch.
   - Build-time snap-back guard (`LadrunoAEM::p4aLongestSpringLength(..., principal=true, mu)`): checks all inputs finite before `std::min` and chooses its path by comparing $\mu f_t$ with $\tau_0$ directly.
   - `STATE_CODE`: cracked `-principal` faces skip the $\varepsilon_{\max,t} < f_t/E$ shear-slip check and report `2` only while sliding at the current limit (`1` for diagonal tension cracks). Recoverable elastic energy and uncracked `criticalTimeStep` keep their P4a definitions.
3. **Neighbour block stress $\sigma_2$ formation and support rules:**
   - **Mode A (`LadrunoAEMBlockStress`, `SRC/domain/aem/`):** splits into `preCommit` at the top of `Domain::commit()` (before the node and element commit loops, so a refused volume leaves the step uncommitted) and `postCommit` after the element loop and refusal check (before contact, recorders, and `commitTag++`). Sums $\sum (A\,\mathbf{t})\otimes\mathbf{r}/V$ in each block's own body frame over all valid active AEM faces (reading `trial` tractions so separated faces carrying compression are included; elastic and non-`-principal` faces count; rebars stay out). Projects onto each `-principal` face's undeformed tangents (`sigma2` in 2D; symmetric `[S11, S22, S12]` in 3D) as the plain mean over usable neighbour blocks (`0` if none), writing `sigma2` to every valid `-principal` face (active or inactive) while counting notes over active faces only.
   - **Held directions & usability:** translational DOFs restrained by Domain or load-pattern `SP_Constraint`s, coupled by `MP_Constraint`s or `EQ_Constraint`s (both sides), or touched by any active non-AEM element with $\ge 2$ nodes (rotational restraints and 1-node elements do not count). A block is unusable when the held subspace overlaps the face tangent(s) above $10^{-6}$ (so a 3D flat wall with `uz` fixed loses only the $zz$ component).
   - **Mode F:** accumulates inside the face loop (before `revertInterfaceTrial` in `relax -noDamage`) and writes $\sigma_2$ after contact; the contact engines mark every block that received any non-zero contact force from any ground or block-block contact point in that step (even when multiple contacts cancel to a zero resultant), making that block unusable in all directions.
   - **Element response & `Print`:** `sigma2` response exists ONLY on `-principal` faces (`1` double in 2D, `3` doubles `[S11, S22, S12]` in 3D, Pa, tension positive; `0` before first commit and after `reset`; continues updating after cracking/separation and while inactive).
4. **Refusals, commit-time volume checks, one-time notes, and serialization:**
   - Refuses `-principal` without both `-concrete` and `-gf`, with `-gfTensile`, with $\tau_0 = 0$ or $G = 0$, with $\tau_0 < \mu f_t (1 - 10^{-12})$ (via one shared helper `LadrunoAEM::checkPrincipalTau0Floor` across all 6 C++ routes and `tests/aem_contracts.py`), with missing/non-finite/non-positive volumes, over the `longest()` limit, or in **any MPI build** (`OpenSeesSP`, `OpenSeesMP`, `openseesmp.pyd`, via `ladruno_parallelBuild()` across parsers, `loadModelFile`, and `recvSelf`).
   - **Commit-time volume checks (checked once per block at the first commit that sees it, before nodes/elements commit; removing or deactivating faces later never fails a run or prints a new note):**
     - Two `-principal` faces typing different volumes for the same block ($> 10^{-6}$ relative): refused (naming node and elements).
     - With $V = \sum A h / d$ ($d \in \{2, 3\}$) and $\mathbf{r}$ from node to face centre, a block *looks closed* when $|\sum A\mathbf{n}| \le 10^{-6}\sum A$ and $\max_{a,b} |\sum A n_a r_b - V\delta_{ab}| \le 10^{-6} V$.
     - Looks closed and `typed < V (1 - 1e-6)`: refused (naming node, element, and both numbers).
     - Looks closed and `typed > V (1 + 1e-6)`: one-time note per model (block count, first node, both numbers, `"volume"`, and `"in 2D the volume is area x thickness"` in 2D).
     - Does not look closed and `typed < V (1 - 1e-6)`: one-time note per model.
     - Otherwise silent.
   - Emits one-time per-model notes (reset by `wipe`) with active-face counts for: $G_{f\mathrm{II}} \le G_f$ (`-gfII`), $\tau_0 < \sqrt{1+\mu^2}\,f_t$ (`tau0`), and whole faces with no usable neighbour block (`sigma2`).
   - `sendSelf`/`recvSelf` bump `ID` size `13 -> 14` (format version `3 -> 4`) to store `principal`, `volI`/`volJ`, `sigma2`, and per-spring `k` (`12` state doubles/spring in 2D, `17` in 3D). Databases saved by earlier builds fail with an explicit error. Note that the first Newton iteration after a `restore` starts from the restored state's tangent and can differ from an uninterrupted static run (P4a does this as well), so softening static runs may continue on other last digits.
5. **Guidance for users:**
   - **Apply loads in several steps:** $\sigma_2 = 0$ on the first step before the first commit; applying a full load in one static step evaluates the face without lateral stress.
   - **Surface loads:** nodal loads standing for a surface pressure are missing from the block stress sum; apply surface loads to an extra row of blocks joined by elastic faces.
   - **Keep $\tau_0$ high enough:** under compression $p$, principal tension governs only when $\tau_0 \ge \sqrt{1+\mu^2}(f_t + p/2) - \mu p/2$; low $\tau_0$ triggers Mohr–Coulomb shear before $\sigma_p = f_t$.
   - **`-gfII` matters more than `-principal` (in the Python panels, for aligned blocks):** with default $G_{f\mathrm{II}} = G_f$, `-principal` cracks horizontal faces in aligned grids early and lets them slide too cheaply; setting a higher `-gfII` (e.g. $3\text{–}10\,G_f$) has a larger effect on panel peak and lattice orientation spread than `-principal` itself.

---

## 3. Phased Implementation Plan (One PR per Slice)

| Slice / Repo | Scope | Acceptance Gate (Zone-A Ubuntu + Windows) |
|---|---|---|
| **S1-1 (`OpenSees`, base `ladruno`)** | Land ADR 310 (`Ladruno_implementation/310_aem_stage1_domain_native_hybrid_contact_adr.md`), `LadrunoAEMInterface2D/3D::getExplicitCriticalTimeStep()` (O(N_elem) pass-level total stiffness-element degree per Q1 / Round 19 P1, true undamped vs damped split per m1), explicit Mode-A 2D qualification under `CentralDifferenceLadruno`, energy-ledger parity with Mode F, RBE2 penalty-weld 2D hybrid FE+AEM deck writing one mixed minor-4 stage. | $\Delta t_{\mathrm{ModeA}} \le 2/\omega_{\max}$ against assembled-pencil eigensolve on multi-block pure-AEM (2D & 3D) and hybrid FE+RBE2+AEM grids (report ratio to Mode F); 100×100 block grid `initialize()` scaling gate (O(N_elem)); 2D explicit Mode A matches frozen Mode F on cracking/rebar cantilever (`< 1e-3` disp, `|RES|/E_ref < 1e-4`); mixed FE+RBE2 penalty-weld+AEM stage passes `validate_aem_results`. |
| **S1-2a (`OpenSees`, base `ladruno`)** | ADR 58 P2 body-frame Lie-Verlet SO(3) in `LadrunoRigidBody` (`-blockNode` sole mass owner writing physical `J_min` rotational mass, restart-safe ownership check per B3/C1/C2 + N-slave mode), `Domain::findRigidBodyForNode` derived registry, `CentralDifferenceLadruno` pre-solve SOE RHS moment hook (B2; `ExplicitBathe` refused per Q3), exact body-frame rotational $\alpha_M$ & rotational KE/DW isolation (C1), authoritative `Versor` read by `LadrunoAEMInterface3D` & `Ladruno_AEMResults` (retires Y1), `sendSelf/recvSelf`, `ladrunoSnapshot` opt-in. | **Dzhanibekov** tumbling inside `CentralDifferenceLadruno` ($\Delta L < 10^{-10}$, $\Delta\mathrm{KE} < 10^{-5}$, repeated flips) **including FE-sharing-block-node test (B2)**; free-tumbling block with $\alpha_M > 0$ closes `|RES|/E_ref < 1e-4` (C1); sub-unit-$J$ block satisfies `dt <= 2/omega_max` (C1); user `mass` refused AND `database File` restore bit-exact (C2); `ExplicitBathe` refused (Q3); Housner rocking kinematics. |
| **S1-2b (`apeGmsh`, base `main`)** | Update `apeGmsh` AEM emitter to emit `LadrunoRigidBody -blockNode` for 3D explicit blocks and omit `ops.mass(...)` on those block nodes (B3). | Unit & fork-integration tests verify zero double-mass on emitted 3D Mode-A explicit decks. |
| **S1-3 (`OpenSees`, base `ladruno`)** | `LadrunoContactDomain::aemContact_` (`AemBroadPhase` interface + spatial hash, Verlet-skin `needsResort`, fixed-block exclusion per C3, pre-created slots in `handle()`, sorted manifolds & serialization, single contact-work accumulator per Q2, contact CFL bound per Q1), `LadrunoContactHandler` + `LadrunoContactFE` (`AEM_BLOCK_2D/3D`), separation crush-offset handoff, `Ladruno_AEMResults` `ON_AEM_CONTACTS` writer, `EnergyBalanceRecorder` v1 `IE` + `-v2` `E_contact`, `ladrunoSnapshot` opt-in. | **Parity with frozen Mode F:** 2D drop-and-rebound ($r = 1/\sqrt{n}$), **22-block 2D RC portal collapse** (`n_sep == 3` post-P2+P3 golden, SAT `< 15 mm`, `|RES|/E_ref < 1e-4`, report re-emits/1k & wall share vs 15 / 15% target), 3D cube drop + 4-point SAT manifold, 3D space-frame collapse; single `.ladruno` stage across re-emits; `ON_AEM_CONTACTS` passes `validate_aem_results`; contact CFL stays finite after full separation. |
| **S1-4 (`OpenSees` + `apeGmsh`)** | End-to-end 2D & 3D **implicit gravity → explicit collapse** hybrid FE+AEM decks (including 22-block grounded portal implicit gravity → explicit collapse per C3, plus explicit test of active-overlap refusal under implicit) writing one mixed minor-4 stage + vendored fixture verification in `apeGmshViewer`; followed by compliant `LadrunoAEMFEInterface2D/3D` element (Owner Decision 4 step 2). | Grounded portal runs implicit gravity without refusal then collapses explicitly; active-overlap implicit refusal verified; hybrid collapse closes energy `< 1e-4`, passes `validate_aem_results`, and renders FE + AEM + contacts in `apeGmshViewer`. |

---

## 4. Non-Goals & Guardrails

- **Mode F stays frozen:** Zero new features in `LadrunoAEMPattern` / `LadrunoAEMPattern3D` / `AEMWriter`. Only pure helper extraction from `LadrunoAEMContact{2D,3D}Kernel.h` preserving all existing Mode-F tests.
- **No edits to `LadrunoSnapshot.h` / `LadrunoStateSlots.h`** (parallel snapshot worktree owns those; Stage 1 classes opt in strictly inside their own `.h/.cpp` files once `#1303`/`#1304` merge).
- **No Stage 2 conversion or ADR 236 history work** until ADR 236 is reopened with concrete-damage history (Owner Decision 3).
- **No Contract 2 minor bump:** All Stage 1 outputs fit cleanly in the merged Contract 2 minor 4 schema.
