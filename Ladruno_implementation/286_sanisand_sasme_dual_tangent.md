# WP-286 — SAS-ME (IntScheme 129) dual tangent

**Status:** in review. **Ledger:** `ledger/implementations/WP-286-sasme-dual-tangent.md`,
`ledger/quirks/WP-286-sasme-tolr-asymmetric-mode-and-fd-oracle.md`. **User doc:** the SAS-ME
note in `86_ladruno_sanisand_apegmsh_emitter_guide.md` (the `-dualTangent` section).

## Decision

`LadrunoSANISAND ... 129 2 ... -dualTangent on` hands Newton the derivative of the executed
SAS-ME update. That covers the whole substep chain (accepted and rejected substeps, the
step-size controller) with every decision frozen as it ran: predictor path, intersection,
drift correction, alpha_in re-seats, H floor, re-seat hysteresis, soft cap and projection.
TanType 2 stays the switch. The flag is opt-in, and a SAS-ME deck without it is unchanged.

## Design

1. **The production update is untouched.** `on` runs the same double SAS-ME and then records
   its inputs. The tangent comes from a `Dual<6>` replay of a templated transcription
   (`LadrunoSANISANDSasMEKernel.h`). The replay must reproduce the recorded result in every
   value lane, bit for bit; if it does not, the point keeps the continuum tangent and the miss
   is counted. This makes `off` bit-identical by construction, and a drift between the
   transcription and `LadrunoSANISANDSasME.cpp` shows up as a counted mismatch, not as a wrong
   tangent.
2. **Lazy, as WP-279.** The replay runs at the first tangent read, so explicit analyses and
   `ModifiedNewton -initial` pay only for the record.
3. **The controller is differentiated.** The accepted step sizes depend on the strain through
   the error estimate. Freezing them gives a different function, up to 0.3 relative off the
   FD of the update.
4. **Fallbacks** keep the continuum tangent and are counted in `dualTangentStats`: refused
   updates, the substep cap, the separated (tension-cutoff) branch, a replay mismatch, and
   the conditioning cap `3·||Ce||`. An update that ends on the elastic predictor gets the
   derivative of the elastic path (slot 19). That path is differentiable, so it is not a
   fallback.

## What the evidence says about the footing plateau

On one undrained SSPbrickUP at TolR 1e-6, the continuum tangent converges linearly (order 1)
and the dual quadratically (order 2). At the adopted **TolR 1e-4**, neither converges the
first undrained push step: the increment norm stalls near 1e-4 and wanders. TolR 1e-5
converges the same step with both tangents. At 1e-4 the SAS-ME map itself has a direction
whose slope is ~1e10 instead of ~1e4 (the asymmetric lateral mode at axisymmetric states,
see the quirk), so no tangent can make Newton converge there. The plateau is integration
noise. **Run SAS-ME at TolR ≤ 1e-5, and then `-dualTangent on`.**
