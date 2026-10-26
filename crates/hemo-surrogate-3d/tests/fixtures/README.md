# Preprocessing fixture

`preprocessing-grid.json` is a procedural 7×7×7 grid with six tetrahedra per
cell, explicitly labelled inlet/wall/outlet vertices, and frozen reference
features, sample indices, clusters and ordered edges. It contains no clinical
input or trained weights. SHA-256:
`b1133ef8b3b10ed1a3cd62f6d511515cdc7a4595dd0beda98f64c9731b146d89`.

The source operators are the pinned SEGNN repository at
`9fe4e852fb1ae174b4a9861a42a6291ec569710f`, PyTorch 2.6.0+cpu and
`torch-cluster` 1.6.3+pt26cpu from the project-local reference environment.
Sampling uses `random_start=False` at each level. No model inference occurs.

The provenance field records the original local generator path. Its committed
counterpart reproduces the entire file byte for byte, including that field:

```sh
data/surrogate-3d-validation/environment/reference/bin/python scripts/export_segnn_grid_fixture.py \
  --upstream data/surrogate-3d-validation/upstream/segnn-hemodynamics \
  --output data/surrogate-preprocess-validation/grid-new.json
```

The standard Rust test reads this frozen file and requires exact equality for
all graph tensors. Python and external assets are not required by that test.
# MeshGraphNet fixture

`meshgraphnet.json` is produced by `scripts/meshgraphnet_reference.py --fixture`.
It contains deterministic authored, untrained coefficients and every independent
PyTorch stage on a procedural three-dimensional grid plus an isolated node.
Two directed edge sets preserve duplicates and self edges. Four output channels
have no physical interpretation. It is an operator regression fixture, not a
cardiovascular training or scientific accuracy dataset. See `docs/meshgraphnet.md`.
