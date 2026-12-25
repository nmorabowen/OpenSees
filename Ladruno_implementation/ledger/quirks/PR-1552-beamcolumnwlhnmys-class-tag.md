---
wp: PR-1552
title: "BeamColumnwLHNMYS is built with the class tag of ElasticBeam2d"
date: 2026-12-25
---
### `BeamColumnwLHNMYS` is built with the class tag of `ElasticBeam2d`

- **Bites:** a check by class tag cannot tell them apart. It drops `Beam2dPartialUniformLoad` (its `addLoad` returns
  -1), while `ElasticBeam2d` carries it.
