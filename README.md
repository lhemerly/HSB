# HSB · Heart Shaped Box

**An agent-first research harness for cardiac modeling and virtual repair.** HSB gives an assistant local MCP tools to reconstruct anatomy from DICOM, refine it through Blender, check geometry, and compare simulated interventions. A clinician can direct the workflow in medical language; the assistant operates the tools and returns the evidence for review.

The Rust workspace serves a local [Model Context Protocol](https://modelcontextprotocol.io/specification/2025-06-18/basic/transports#stdio) endpoint (`hemo-mcp`). It provides Blender-compatible geometry, tetrahedral meshes, cardiovascular mechanics, and research simulation tools. The workflow is designed to keep the geometry and its provenance separate from the physics model.

> **Research use only:** Outputs carry explicit `research_only: true` and `clinical_validation: false` provenance metadata. Patient predictive accuracy and clinical use are not validated.

## Watch the real-CT workflow

[![Play the 42-second HSB real-CT showcase](docs/media/hsb-real-ct-cover.jpg)](https://raw.githubusercontent.com/lhemerly/HSB/main/docs/media/hsb-real-ct-showcase.mp4)

[Watch or download the 42-second film](docs/media/hsb-real-ct-showcase.mp4) · [Demo scope and source data](docs/hsb-showcase.md)

The showcase follows one original contrast-enhanced CT series from the full voxel anatomy through smoothing, an in-place 3D patch, and matched pre- and post-patch simulations. Pressure, gradients, and velocity appear inside the 3D cutaway. The wide view shows the four chambers and the pulmonary anatomy; computed flow covers the pulmonary trunk and both branches.

## 1. Architecture

- **Pure-Rust, MCP-only entrypoint (`hemo-mcp`):** Single local stdio JSON-RPC server for bounded DICOM ingestion, registered-label previews, and cardiac mechanics. Raw-image segmentation requires an explicitly configured offline worker and preinstalled model.
- **Core workspace crates:**
  - `hemo-core`: SI dimensional types (`uom`), errors, and hemodynamic/constitutive primitives.
  - `hemo-geom`: Half-edge triangle meshes, spatial BVH (`SurfaceIndex`), tetrahedral meshes, geodesics, and cardiac geometry/fiber modeling.
  - `hemo-io`: Bounded in-memory geometry & simulation I/O (`.glb`/glTF 2.0, `.obj`, `.stl`, `.ply`, `.vtp`, `.vtu`, TetGen `.smesh`, clinical JSON/CSV).
  - `hemo-fields`, `hemo-twin-state`, `hemo-lifecycle`, `hemo-service`: Twin state assembly, intervention orchestration, durable checkpoints/outbox, and shared service DTOs.
  - `hemo-mcp`: Local stdio MCP server owning `HEMO_DATA_DIRECTORY`.
  - `hemo-sim` and physics/solver crates (`hemo-mechanics`, `hemo-solver-0d`, `hemo-solver-1d`, `hemo-solver-3d`, `hemo-coupling`, `hemo-electrophysiology`, `hemo-intervene`, `hemo-dataset`, `hemo-research`): Bounded external `tetgen` / `svMultiPhysics` wrappers and supporting physics/research libraries.
- **Safety & lint invariants:** Rust 2024 edition (`rust-version = "1.88"`), `#![forbid(unsafe_code)]` workspace-wide, `clippy::dbg_macro = "deny"`, `clippy::todo = "deny"`, strict SI units via `uom`, and deterministic `sha256:...` content-hashed revisions.

## 2. Build & Verify

Prerequisites:
- Rust **1.88 or newer** with Cargo, `clippy`, and `rustfmt`.
- Linux host with `util-linux` (`prlimit`, `setpriv`) when running external `tetgen` or `svMultiPhysics` binaries.

Build the MCP server and simulation runner:

```bash
cargo build --release --locked -p hemo-mcp -p hemo-sim
./target/release/hemo-mcp --version
./target/release/hemo-mcp --help
./target/release/hemo-mcp --print-catalog > /tmp/heart-mcp-tools.json
```

Run the workspace verification suite:

```bash
cargo test --workspace --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo fmt --all -- --check
```

## 3. Configure & Run `hemo-mcp`

An MCP client launches `hemo-mcp --stdio` and owns `stdin`/`stdout` (newline-delimited JSON-RPC on `stdout`; diagnostics on `stderr`). Metadata flags (`--help`, `--version`, `--print-catalog`) exit without opening storage or reading configuration.

| Environment Variable | Purpose |
| --- | --- |
| `HEMO_OWNER_ID` | **Required.** Stable owner UUID for storage ownership. |
| `HEMO_DATA_DIRECTORY` | Single storage root (defaults to `data/mcp-service`). Holds `dataset/`, `outbox/`, `checkpoints/`, `comparison-pairs/`, `comparison-studies/`, and cardiac model/volume/simulation revisions. |
| `HEMO_COMPARISON_RECOVERY` | Optional (`1` to enable managed repair comparisons and recovery). |
| `HEMO_STUDY_RECOVERY` | Optional (`1` alongside `HEMO_COMPARISON_RECOVERY=1` for managed sensitivity studies). |
| `HEMO_TETGEN_BIN` | Optional path to host `tetgen` binary for 3D tetrahedral volume meshing. |
| `HEMO_SVMULTIPHYSICS_BIN` | Optional path to host `svMultiPhysics` binary for 3D solid mechanics. |
| `HEMO_SVMP_RUNTIME_PREFIX` | Optional runtime prefix for `svMultiPhysics`. |
| `HEMO_SVMP_LIBRARY_DIRS` | Optional runtime library search path(s) for `svMultiPhysics`. |

Run **one `hemo-mcp` process per storage root**; stores hold exclusive leases. See [examples/mcp/client.json](examples/mcp/client.json) for a client configuration template:

```json
{
  "mcpServers": {
    "heart": {
      "command": "/absolute/path/to/heart/target/release/hemo-mcp",
      "args": ["--stdio"],
      "env": {
        "HEMO_OWNER_ID": "00000000-0000-4000-8000-000000000001",
        "HEMO_DATA_DIRECTORY": "/absolute/private/path/to/heart-mcp"
      }
    }
  }
}
```

Creating a retained twin requires acknowledging the retention disclosure (`hemo://data-policy`, `policy_ack: "individual-cases-v1"`). See [docs/mcp.md](docs/mcp.md) and [docs/mcp-tools.json](docs/mcp-tools.json) for the full MCP tool and resource contracts.

## 4. Blender Heart Geometry Contract v1 & 3D Simulation Roadmap

HSB standardizes 3D cardiac anatomy around Blender-authored surface meshes without voxel labelmaps:

- **Formats & Units:** Binary glTF 2.0 (`.glb`) primary and Wavefront `.obj` fallback, strictly in **SI metres** (`1.0` = `1 m`; cardiac bounding box `0.04 m`–`0.25 m`). `.glb` imports deterministically convert glTF right-handed Y-up coordinates into HSB’s canonical Z-up frame and invert on export for round-tripping.
- **Semantic Surface Tags:** Mapped from Blender Material Slots (or Object/Node/Group names):
  - **Required:** `epi`, `lv_endo`, `base`
  - **Optional:** `rv_endo`, `scar`, `aorta`, `la`, `ra`, `mitral_ring`, `aortic_ring`
- **Validation Gate:** Enforces watertightness (`0` open boundary edges, single connected myocardial shell), manifoldness (`0` non-manifold edges/vertices), consistent outward normals, zero self-intersections, triangle quality suitable for TetGen, and anatomical cavity enclosure, returning structured Blender repair hints on failure.
- **3D Workflow Roadmap (`hemo-mcp` + `hemo-sim`):**
  1. Surface ingestion, inspection, meshing-readiness checks, and normalized `.glb` export (`import_heart_model`, `inspect_heart_model`, `check_meshing_readiness`, `export_heart_model`).
  2. Bounded tetrahedral volume meshing via `hemo-sim` + `tetgen` (`mesh_heart_volume`).
  3. Owned pure-Rust Laplace–Dirichlet rule-based cardiac fiber generation (`generate_cardiac_fibers`).
  4. Bounded 3D solid mechanics via `svMultiPhysics` (`run_mechanics_simulation`) and deformed `.vtu`-to-`.glb` frame export (`export_simulation_frame_glb`).

## 5. Further Documentation

- [MCP adapter contract](docs/mcp.md) and [tool catalog](docs/mcp-tools.json)
- [Native solid solver notes](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-solid.md), [anatomy meshing](docs/anatomy-meshing.md), and [anatomy solid setup](docs/anatomy-solid.md)
- [Project vision](HEART_VISION.md) and [specification adjustment](HEART_SPEC_ADJUSTMENT.md)
- [Implementation status](docs/implementation-status.md) and [delivery assessment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/delivery-plan.md)

[Research archive](docs/research-archive.md) · [Current implementation status](docs/implementation-status.md)
