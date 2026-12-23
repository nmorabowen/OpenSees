---
wp: WP-317
title: "Bilin, ModIMKPeakOriented and Hysteretic keep a valid reload point after any reversal"
pr: "#PRNUM"
date: 2026-12-23
files: ["`SRC/material/uniaxial/Bilin.cpp`", "`SRC/material/uniaxial/Bilin.h`", "`SRC/material/uniaxial/ModIMKPeakOriented.cpp`", "`SRC/material/uniaxial/HystereticMaterial.cpp`"]
---
| `SRC/material/uniaxial/Bilin.cpp` | `// Ladruno WP-317`: the flag for "no reload point ahead" (`iNoFpos/iNoFneg`) is set and cleared where the geometry says so, and its zero crossing (`dNewLoadPos/Neg`) is computed at every corner that uses it, not only on a step that starts with the flag set. The reload point is also looked for from zero force and right after the force changed sign (`CTangent==ekunload`, `fP==0`). A step across zero also clears `LP/LN`. A reload point at rotation 0 becomes ±1e-9, because 0 means "none yet". The residual holds only once the elastic line is that strong, no gap is left between the hardening line's end and `cpPos/cpNeg`, and a reversal on the cap line unloads elastically to zero instead of in one step. No new state. Upstream `OpenSees/OpenSees` has the same fault. | #PRNUM |
| `SRC/material/uniaxial/Bilin.h` | `// Ladruno WP-317`: declares the private helpers `zeroPos`, `zeroNeg`, `noReloadPos` and `noReloadNeg`, which read the state and change none of it. | #PRNUM |
| `SRC/material/uniaxial/ModIMKPeakOriented.cpp` | `// Ladruno WP-317`: a reversal at exactly zero force takes the zero crossing where it turned, a crossing still ahead of a force that already passed zero is recomputed, and `ekunload` never goes below 0 (the hinge collapses at the force it had). Upstream has the same fault. | #PRNUM |
| `SRC/material/uniaxial/HystereticMaterial.cpp` | `// Ladruno WP-317`: with `damfc2 > 0`, a negative energy no longer gives a negative damage, which moved the reload point back inside the strains already reached. Upstream has the same fault. | #PRNUM |
