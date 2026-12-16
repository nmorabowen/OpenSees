---
title: "WP-307 — recorder ladruno: threaded collect walk"
project: Ladruno
tags:
  - recorder
  - performance
  - threading
---

# WP-307 — recorder ladruno: threaded collect walk

## Why

WP-251 (#1146) took the two big recorder costs off the solver thread: HDF5
shuffle+deflate (~60 % of recorder time) and the reaction sweep (~28 %). What is
left is the collect walk, `ElementResultSource::evaluate`: one
`Response::getResponse()` per element per recorded result, serial. It was ~7 % of
the recorder before WP-251 (10 ms/step of 145 for all six results, 8192
stdBricks), and with the other two gone it is now the largest piece of the
remaining ~19 ms/step at 8 threads. WP-251 left it out on purpose: many
`getResponse` bodies fill class-static buffers, so it needs a per-class audit.

## Shape (follows WP-196, the EnergyBalance element sweep)

`ElementResultSource::evaluate` already writes row `i` of the buffer from element
`i` of its bucket, and a bucket holds one element class. Rows are disjoint, so
the threaded form needs no reduction and is bit-identical by construction:

1. **Gate** (serial, once per bucket change): `ladruno_loopThreads() > 1`, a new
   `LADRUNO_LOOP_RECORD` mask bit, `Domain::ladrunoThreadedUpdateAllowed()`, no
   deep profiler, and at least two safe rows.
2. **Per-row opt-in**: the row's `Response` is an `ElementResponse` (the element
   answers it itself) AND its element answers the new
   `Element::ladrunoThreadSafeResponse()`. Responses an element forwards to a
   material or section (`MaterialResponse`, `SectionResponse`, …) stay serial in
   the first slice: their `getResponse` paths go through material code nobody
   has audited for this.
3. **Run**: maximal runs of safe rows go through `ladruno_parallelFor`; every
   other row runs alone on the solver thread in its place, as WP-196 does.
4. **Diagnostics**: the size-mismatch warning moves out of the parallel region
   (per-row flag, reported after the loop), per Element.h contract item 4
   (no `opserr` from a worker).

## The opt-in

`virtual bool Element::ladrunoThreadSafeResponse() const` — **default `false`**.
Unlike `ladrunoThreadSafeReaction`, it does not default to the form answer:
`getResponse` reaches code the form audit never covered (`getStrain`, damping
forces, energies, `setResponse`-time `Information` layouts, per-class "basisInfo"
probes). An element answers true only after its whole `getResponse` call graph
meets Element.h items 1–5 for every response id it hands out as an
`ElementResponse`.

First candidates (form-safe already, census of plain function-scope statics in
`getResponse`):

| class | plain statics in getResponse | note |
|---|---|---|
| stdBrick (`Brick`) | 0 (`stresses` made thread_local by WP-192) | the benchmark class |
| LadrunoBrick | 4 (`stresses`, `ehg`, `hv`, `lch`) | needs thread_local |
| ASDShellQ4 | 0 | |
| ForceBeamColumn2d/3d, LadrunoDisp/ForceBeamColumn2d/3d, LadrunoIMKBeam(2d) | 0 | sections reached through `getResponse` need checking |
| ZeroLength, LadrunoCPML, LadrunoMPMPoint | 0 | |

The census only covers the element bodies. The audit item per class is the
materials they call on the response path (`getStrain`, `getStress` outside the
form path, `getResponse` of forwarded ids).

## Slices

- **S1** — gate + `ladrunoThreadSafeResponse` + threaded `evaluate`, stdBrick
  opted in; test: threaded vs serial byte-equal datasets for every stdBrick
  response the recorder offers; `ladrunoThreads 1` path unchanged. Bench on the
  WP-251 deck.
- **S2** — the remaining form-safe classes, one audit each; LadrunoBrick's
  statics to `thread_local`.
- **S3** — a quirk rule (slug `response-static`): a class answering
  `ladrunoThreadSafeResponse` true must have no plain function-scope `static`
  in `getResponse`.
- Later, measured first: node results (`Ladruno_NodeResults`) are already
  cheap; forwarded material responses need a Material-side opt-in.

## Verification

Bit-identical datasets threaded vs serial (decoded arrays and stored chunk
bytes, as WP-251's tests do), every response id of each opted-in class, run
under `ladrunoThreads 1/4/8`; the existing recorder suites; the WP-251 bench for
the ms/step number.
