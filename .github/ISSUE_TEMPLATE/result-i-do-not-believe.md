---
name: A result I do not believe
about: SRTC disagrees with a code you trust, or with measurement
title: ""
labels: physics
---

<!-- This is the most useful kind of issue. Thank you. -->

## What SRTC gave, and what you expected

| | value |
|---|---|
| SRTC | |
| Reference (name + version) | |
| Ratio | |

## The detector convention on both sides

<!-- Point detector with a thin-detector response, or a finite volume? This is
     worth up to 2.5x in a dose ratio, so a comparison without it cannot be
     interpreted. docs/VALIDATION.md explains why. -->

## The exact command and input

```
```

<!-- Attach or paste the deck/config. -->

## Which physics library

```
# output of:
./target/release/srtc data status --data-dir <your library>
```

<!-- If this says the provider is `xs_sample_seed`, that is the answer: those are
     engineering fixtures, not nuclear data. Run ./scripts/fetch_physics_data.sh -->

## Anything else

<!-- Solver (1D forward / 3D forward / 3D adjoint), geometry convention
     (straight_ahead vs spherical_4pi — worth 2.5-3.6x for electrons), histories,
     seed. -->
