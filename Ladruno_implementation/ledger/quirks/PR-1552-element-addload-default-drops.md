---
wp: PR-1552
title: "Element::addLoad returns 0 and drops the load without a message"
date: 2026-12-25
---
### `Element::addLoad` returns 0 and drops the load without a message

- **Bites:** an element with no `addLoad` of its own (`gradientInelasticBeamColumn`, `BeamGT`) loses every `eleLoad`
  while `analyze` returns 0.
- **Status (2026-12-25):** `LadrunoMembrane` refuses them as frames (#1546); `eleLoad` does not.
