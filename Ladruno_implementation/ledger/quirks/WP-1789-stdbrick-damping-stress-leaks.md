---
wp: WP-1789
title: "A stdBrick without a damping object takes the damping stress of the last stdBrick that has one"
date: 2027-01-01
pr: "#1815"
status: "open"
---
### `stdBrick` with `-damp` on some elements only: the others are damped too

- **Bites:** a model, or a process that builds one model after another, with a damping object on some `stdBrick` and none on
  others (`-damp`, or `region ... -damp`). The bricks without it move differently, and every `analyze` returns 0.
- **Measured:** two separate unit cubes, one with `damping Uniform`. The peak of the other one goes from 0.0531 to 0.0421,
  21 % lower. It depends on the order of the elements. `bbarBrick` beside the same damped brick does not change.
- **Why:** in `Brick::formResidAndTangent` the vector `dampingStress` is static. It is filled only when the Gauss point has
  a damping object, and added to the residual always.
- **Until it is repaired:** put the damping object on every `stdBrick` or on none, and one model in a process. A test that
  strains a damped `stdBrick` finishes with one at rest, which clears the vector (`tests/test_wp1789_brick_options.py`).
