# HEART — Pure-Rust MCP Cardiovascular Physics & Digital-Twin Engine

HEART is a pure-Rust cardiovascular physics, cardiac geometry, and digital-twin compute engine served exclusively as a local Model Context Protocol ([MCP `2025-06-18`](https://modelcontextprotocol.io/specification/2025-06-18/basic/transports#stdio)) stdio server (`hemo-mcp`). It models 0D/1D hemodynamics, vascular interventions, Blender-compatible 3D cardiac surface geometry, tetrahedral meshing, rule-based cardiac fibers, and 3D solid mechanics through a single local storage root (`HEMO_DATA_DIRECTORY`).

> **Research use only:** Outputs carry explicit `research_only: true` and `clinical_validation: false` provenance metadata. Patient predictive accuracy and clinical use are not validated.

## Agent workflow: scan → model → virtual intervention

| 1. Reconstruct from DICOM | 2. Refine the model in Blender | 3. Plan a virtual patch |
| :---: | :---: | :---: |
| ![Axial slices from the public CTACardio DICOM series](docs/media/dicom-input.gif) | ![Rotating Blender render of the reconstructed heart](docs/media/blender-heart.gif) | ![Three-step virtual patch schematic on a synthetic septum](docs/media/virtual-patch.gif) |
| Heart builds a preview and reports missing or invalid geometry. | The agent iterates via Blender MCP and imports the corrected mesh for validation. | The agent can prepare a baseline and a modified mesh for a research comparison. |

The scan and Blender render use the same public [3D Slicer CTACardio sample](https://slicer.readthedocs.io/en/latest/user_guide/modules/sampledata.html), converted to DICOM and shown under the [3D Slicer license](https://github.com/Slicer/Slicer/blob/main/License.txt). The virtual patch is a separate synthetic illustration. Native mechanics was verified on a synthetic ventricle. See the [research workflow](docs/dicom-blender-research.md) for the validation and replay steps.

## 1. Architecture

- **Pure-Rust, MCP-only entrypoint (`hemo-mcp`):** Single local stdio JSON-RPC server for bounded DICOM ingestion, registered-label previews, and cardiac mechanics. Raw-image segmentation requires an explicitly configured offline worker and preinstalled model.
- **Core workspace crates:**
  - `hemo-core`: SI dimensional types (`uom`), errors, and hemodynamic/constitutive primitives.
  - `hemo-geom`: Half-edge triangle meshes, spatial BVH (`SurfaceIndex`), tetrahedral meshes, geodesics, and cardiac geometry/fiber modeling.
  - `hemo-io`: Bounded in-memory geometry & simulation I/O (`.glb`/glTF 2.0, `.obj`, `.stl`, `.ply`, `.vtp`, `.vtu`, TetGen `.smesh`, clinical JSON/CSV).
  - `hemo-fields`, `hemo-twin-state`, `hemo-lifecycle`, `hemo-service`: Twin state assembly, intervention orchestration, durable checkpoints/outbox, and shared service DTOs.
  - `hemo-mcp`: Local stdio MCP server owning `HEMO_DATA_DIRECTORY`.
  - `hemo-sim` and physics/solver crates (`hemo-mechanics`, `hemo-solver-0d`, `hemo-solver-1d`, `hemo-solver-3d`, `hemo-coupling`, `hemo-electrophysiology`, `hemo-intervene`, `hemo-dataset`, `hemo-research`, `hemo-surrogate-3d`): Bounded external `tetgen` / `svMultiPhysics` wrappers and supporting physics/research libraries.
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

HEART standardizes 3D cardiac anatomy around Blender-authored surface meshes without voxel labelmaps:

- **Formats & Units:** Binary glTF 2.0 (`.glb`) primary and Wavefront `.obj` fallback, strictly in **SI metres** (`1.0` = `1 m`; cardiac bounding box `0.04 m`–`0.25 m`). `.glb` imports deterministically convert glTF right-handed Y-up coordinates into HEART's canonical Z-up frame and invert on export for round-tripping.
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
- [Native solid solver notes](docs/native-solid.md), [anatomy meshing](docs/anatomy-meshing.md), and [anatomy solid setup](docs/anatomy-solid.md)
- [Project vision](HEART_VISION.md) and [specification adjustment](HEART_SPEC_ADJUSTMENT.md)
- [Implementation status](docs/implementation-status.md) and [delivery assessment](docs/delivery-plan.md)
