# Modular Cardiovascular Digital Twin Engine (Rust/GPU)
## System Architecture & Technical Specification

---

### Executive Overview

This document specifies a high-performance, modular, zero-data-retention cardiovascular digital twin platform implemented in native **Rust**. The engine ingests patient anatomical and hemodynamic data, builds an in-memory multiscale digital twin, supports real-time virtual mesh interventions (such as stenting, bypass, and angioplasty), executes physics-informed hemodynamic simulations on consumer-grade GPUs, and exposes an agentic tool interface (via Model Context Protocol and REST/WebSocket) with zero persistent storage.

---

## 1. Prior Art & Architectural Foundations ("Standing on the Shoulders of Giants")

Rather than writing low-level computational fluid dynamics from scratch, the architecture borrows proven numerical formulations, geometric algorithms, and surrogate representations from leading open-source and commercial systems:

| System / Project | Domain & Origin | Strengths to Adopt / Port | Architectural Adaptations in Rust |
|---|---|---|---|
| **SimVascular / svZeroD** | Stanford / UC Berkeley (C++) | 0D lumped parameter circuits; automated RCR boundary calibration; modular node-branch topology. | Port 0D differential-algebraic equation (DAE) solver to pure Rust (`hemo-solver-0d`) with SIMD and Rayon parallelism. |
| **VMTK** (Vascular Modeling Toolkit) | Orobix / Mario Negri (C++/Python) | Voronoi-diagram centerline extraction; geometric lumen cross-sections; branch splitting. | Re-implement Voronoi/Delaunay centerline tracing and surface clipping algorithms using `parry3d` and `spade`. |
| **SDF Virtual Stenting** | Academic SOTA (arXiv:2605.22009) | Analytical Signed Distance Fields (SDFs) with smooth-minimum blending along centerlines to compute direct displacement fields. | Implement as native GPU compute shaders (`wgpu`) in `hemo-intervene`, achieving sub-10 ms mesh deformation without non-linear structural FEA. |
| **NVIDIA Modulus (`bloodflow_1d_mgn`)** | NVIDIA Research (PyTorch) | MeshGraphNet surrogate for 1D/3D pulse waves and wall shear stress prediction. | Port the GNN inference graph to native Rust using `candle` or `burn` with a `wgpu` or TensorRT/LibTorch backend (`hemo-surrogate-3d`). |
| **HeartFlow FFRct** | HeartFlow (Commercial) | Non-invasive FFR extraction by coupling systemic 0D microcirculation with segmented 3D geometries. | Emulate coupling paradigm: 3D/surrogate segment embedded in a closed-loop 0D/1D systemic circuit. |
| **Boolmesh / CSG** | Open-Source Rust | Fast, robust triangle-mesh boolean operations (union, intersection, subtraction). | Base layer for virtual bypass grafting and surgical resection (`hemo-geom`). |

---

## 2. Global System Architecture

The system is organized as a Cargo workspace partitioned into decoupled crates. The application runs strictly as an **ephemeral in-memory service**: all memory is assigned a bounded Time-To-Live (TTL) and zeroized upon session termination.

```
                           +----------------------------------------+
                           |   AI Agent / Clinical Client Layer    |
                           +----------------------------------------+
                                       |                 |
                   Model Context Protocol (MCP)   REST / WebSocket (OpenAPI 3.1)
                                       |                 |
+------------------------------------------------------------------------------------+
|                               hemo-api (Axum / Tonic)                              |
|   - Zero-Data Retention Session Manager (`DashMap` + `zeroize` + Secure TTL)       |
|   - Streaming Chunk Parsers (In-Memory DICOM / STL / VTP / Waveforms)              |
+------------------------------------------------------------------------------------+
       |                           |                                  |
+--------------+        +--------------------+              +--------------------+
|   hemo-io    |        |     hemo-geom      |              |   hemo-intervene   |
| - DICOM/VTP  |        | - Centerlines      |              | - SDF Stenting     |
| - Streaming  |------->| - Surface Meshes   |------------->| - Balloon Angiop.  |
| - Deserializer|       | - Voronoi Graph    |              | - Bypass Anastomosis|
+--------------+        +--------------------+              +--------------------+
                                   |                                  |
                                   v                                  v
+------------------------------------------------------------------------------------+
|                                hemo-twin-state                                     |
|   - Unified Twin Graph (Centerlines + Boundary Conditions + Meshes + Surrogates)    |
+------------------------------------------------------------------------------------+
       |                                   |                          |
+--------------------+        +--------------------+        +--------------------+
|   hemo-solver-0d   |        |   hemo-solver-1d   |        | hemo-surrogate-3d  |
| - Multichannel DAE |        | - Non-linear wave  |        | - MeshGraphNet /   |
| - Windkessel RCR   |<------>| - DG / FV solver   |<------>|   Neural Operator  |
| - Rayon Threadpool |        | - CPU/GPU Pipeline |        | - WGPU / Candle    |
+--------------------+        +--------------------+        +--------------------+
```

---

## 3. Modular Crate Decomposition

### 3.1. `hemo-core`
Fundamental physical and clinical types:
* SI unit dimensions enforcing dimensional analysis at compile time (using generic type-level units or `uom`).
* Hemodynamic tensors: Cauchy stress tensor, Wall Shear Stress vector $\boldsymbol{\tau}_w$, Time-Averaged WSS (TAWSS), Oscillatory Shear Index (OSI).
* State representation of blood: Viscosity models (Newtonian, Carreau-Yasuda: $\mu(\dot{\gamma}) = \mu_\infty + (\mu_0 - \mu_\infty)[1 + (\lambda \dot{\gamma})^a]^{\frac{n-1}{a}}$).

### 3.2. `hemo-io`
* Ephemeral ingestion parsers operating entirely on raw byte buffers (`&[u8]`):
  * Medical imaging: DICOM image-stack parser (streaming metadata + voxel volume).
  * Geometric meshes: Binary/ASCII `.vtp` (VTK XML PolyData), `.stl`, `.ply`, and modern `.gltf` / `.glb`.
  * Hemodynamic signals: Doppler inflow waveforms, invasive catheter arterial line traces, arm-cuff pressures ($P_{sys}, P_{dia}, HR$).
* No disk caching: buffers are read from transient HTTPS payloads directly into non-pageable memory.

### 3.3. `hemo-geom`
* Spatial and topological graph representation:
  * Half-edge data structure for 2-manifold surface meshes.
  * Spatial accelerating structures: Bounding Volume Hierarchy (`bvh`) and k-d trees for point queries.
  * Vascular Centerline Extraction: Voronoi diagram computation over surface points; radius $R(s)$ and Frenet-Serret frame calculation along centerline coordinate $s$.

### 3.4. `hemo-intervene`
Dedicated geometric intervention engine. Operates non-destructively on the 3D twin:
* **Virtual Stenting / Balloon Angioplasty (SDF Deformation):**
  * Represents the surgical tool as a continuous pipe surface built from piecewise-linear capsule signed distance fields along the vessel centerline:
    $$\phi_{\text{capsule}}(\mathbf{p}) = \|\mathbf{p} - (\mathbf{a} + h(\mathbf{b} - \mathbf{a}))\| - r$$
    where $h = \text{clamp}\left(\frac{(\mathbf{p} - \mathbf{a}) \cdot (\mathbf{b} - \mathbf{a})}{\|\mathbf{b} - \mathbf{a}\|^2}, 0, 1\right)$.
  * Capsules are merged via smooth minimum:
    $$\text{smin}(\alpha, \beta) = \beta - k \cdot g\left(\frac{\beta - \alpha}{k}\right)$$
  * Displacements are calculated along the analytical gradient $\nabla \phi(\mathbf{p})$ and dispatched across all surface mesh vertices in parallel using a `wgpu` compute pass.
* **Virtual Bypass Grafting (Anastomosis):**
  * Generates parametric tubular NURBS/spline geometry between selected centerline coordinates $(s_1, s_2)$.
  * Executes boolean CSG union (`boolmesh`) between host vessel and graft tube, followed by local Laplacian mesh smoothing around the junction perimeter.
* **Virtual Embolization / Resection:**
  * Mesh clipping at specified cut planes followed by hole-capping via constrained Delaunay triangulation.

### 3.5. `hemo-solver-0d`
* Closed-loop systemic circulation solver:
  * Models heart chambers with time-varying elastance $E(t)$, cardiac valves as non-ideal diodes with backflow resistance, and systemic/pulmonary branches as 3-element Windkessel ($R_p - C - R_d$) circuits.
  * Solves the coupled system of ordinary differential equations (ODEs):
    $$\frac{dP_c}{dt} = \frac{Q_{in} - Q_{out}}{C}$$
    $$P_{in} - P_{out} = R_p Q_{in} + R_d Q_{out}$$
  * Employs adaptive 4th-order Runge-Kutta (RK4) or implicit backward differentiation formulas (BDF) running concurrently over multiple parameter sets via `rayon`.

### 3.6. `hemo-solver-1d`
* One-dimensional cross-section-averaged Navier-Stokes wave solver for major arterial networks:
  $$\frac{\partial A}{\partial t} + \frac{\partial Q}{\partial z} = 0$$
  $$\frac{\partial Q}{\partial t} + \frac{\partial}{\partial z}\left(\alpha \frac{Q^2}{A}\right) + \frac{A}{\rho}\frac{\partial P}{\partial z} + K_r \frac{Q}{A} = 0$$
* Discretized using Discontinuous Galerkin (DG) or MacCormack schemes; captures pulse wave velocities ($PWV = \sqrt{\frac{A}{\rho}\frac{\partial P}{\partial A}}$) and reflected dicrotic waves.

### 3.7. `hemo-surrogate-3d`
* GPU surrogate engine for 3D hemodynamics:
  * Bypasses slow hours-long 3D Navier-Stokes CFD by running pre-trained Graph Neural Networks (MeshGraphNet architecture) or Neural Operators.
  * Built using `candle` (Hugging Face's pure Rust ML framework) with direct CUDA/Metal backends, or ONNX Runtime bindings (`ort`) targeting local GPU compute.
  * Evaluates 3D velocity vectors $\mathbf{u}(x,y,z,t)$ and pressure $P(x,y,z,t)$ in milliseconds per cardiac phase directly on surface and volumetric meshes.

### 3.8. `hemo-api`
* Stateless REST, WebSocket, and **Model Context Protocol (MCP)** interface for autonomous AI agents and visualization frontends.

---

## 4. Digital Twin Data Specification & Ephemeral Lifecycle

### 4.1. Clinical Ingestion Inputs

To build the twin, the API expects a multipart payload containing:

```
+--------------------------------------------------------------------------+
|                        Patient Input Bundle                              |
+--------------------------------------------------------------------------+
| 1. Anatomy (Either A or B):                                              |
|    A. High-resolution CTA/MRA DICOM Series (Multi-frame or slice bundle) |
|    B. Pre-segmented Surface Mesh (.vtp, .stl, or .gltf)                 |
|                                                                          |
| 2. Non-Invasive Hemodynamic Metrics:                                     |
|    - Systolic & Diastolic Blood Pressure (mmHg): e.g., 120 / 80          |
|    - Heart Rate (bpm): e.g., 72                                         |
|                                                                          |
| 3. Functional Inflow Boundary Conditions (Optional / Best Effort):       |
|    - Echocardiogram Doppler Velocity Profile: time-series v(t) [m/s]     |
|    - Left Ventricular Ejection Fraction (LVEF %): e.g., 55%              |
+--------------------------------------------------------------------------+
```

### 4.2. In-Memory Digital Twin State Representation

The twin state is represented as a pure in-memory topological graph:

```rust
pub struct DigitalTwin {
    pub id: Uuid,
    pub created_at: Instant,
    pub expires_at: Instant,
    pub anatomy: VascularAnatomy,
    pub systemic_circuit: LumpedSystemicCircuit,
    pub simulation_state: SimulationState,
}

pub struct VascularAnatomy {
    pub surface_mesh: HalfEdgeMesh,
    pub centerlines: CenterlineGraph,
    pub regions_of_interest: Vec<VascularROI>,
}

pub struct CenterlineGraph {
    pub nodes: Vec<CenterlineNode>, // 3D coordinates, radius, cross-sectional area
    pub edges: Vec<VesselSegment>,   // Connectivity, tangent, curvature, branch ID
    pub bifurcations: Vec<BifurcationJunction>,
}

pub struct SimulationState {
    pub current_cycle: usize,
    pub spatial_fields: SpatialFieldTensors, // GPU buffer references: WSS, Pressure, Velocity
    pub terminal_boundary_conditions: HashMap<OutletId, WindkesselRCR>,
}
```

### 4.3. Zero-Data Retention (ZDR) Architecture

To comply with HIPAA, GDPR, and clinical data isolation mandates:

1. **No Disk Spooling:** Incoming request streams are read directly into memory (`bytes::Bytes`). If payload size exceeds maximum configured threshold (e.g., 500 MB), the connection is dropped immediately.
2. **Volatile Registry (`DashMap` with Automatic TTL Eviction):**
   ```rust
   pub struct EphemeralTwinStore {
       twins: Arc<DashMap<Uuid, Arc<RwLock<DigitalTwin>>>>,
       ttl: Duration, // e.g., 15 minutes of inactivity
   }
   ```
3. **Cryptographic Erasure / Zeroization:** When a twin is destroyed (explicitly via API or implicitly via TTL expiration), its buffers are wiped using the `zeroize` crate before memory deallocation:
   ```rust
   impl Drop for DigitalTwin {
       fn drop(&mut self) {
           self.anatomy.surface_mesh.zeroize();
           self.simulation_state.spatial_fields.zeroize();
           tracing::info!(twin_id = %self.id, "Twin scrubbed from memory.");
       }
   }
   ```

---

## 5. Mesh Intervention Engine (`hemo-intervene`)

The engine allows AI agents and downstream clients to perform surgical or transcatheter operations on the twin without starting the modeling process from scratch.

### 5.1. Intervention Primitives

```
+-----------------------------------------------------------------------------+
|                           Intervention Actions                              |
+-----------------------------------------------------------------------------+
| 1. STENT_DEPLOYMENT                                                         |
|    - Centerline segment: [s_start, s_end]                                   |
|    - Target expanded caliber: radius r_target                               |
|    - Wall compliance modification: E_wall -> E_stent                        |
|                                                                             |
| 2. BALLOON_ANGIOPLASTY                                                      |
|    - Centerline coordinate: s_center, balloon length L                      |
|    - Expansion pressure / nominal radius: r_balloon                         |
|    - Plastic deformation parameter: permanent wall expansion factor         |
|                                                                             |
| 3. BYPASS_GRAFT                                                             |
|    - Proximal landing site: (Branch_A, s_proximal)                          |
|    - Distal landing site: (Branch_B, s_distal)                              |
|    - Graft type: Saphenous vein vs. LIMA (sets wall stiffness & lumen area) |
|                                                                             |
| 4. TRANSCATHETER_OCCLUSION / COILING                                        |
|    - Target branch or aneurysm neck ID                                      |
|    - Resistance multiplier: R -> infinity (complete flow blockage)          |
+-----------------------------------------------------------------------------+
```

### 5.2. GPU Compute Kernel: Analytical SDF Stenting

For stenting and angioplasty, deformation is calculated in parallel across all vertices in `wgpu`:

```rust
// WGSL Shader: virtual_stent_deform.wgsl
@group(0) @binding(0) var<storage, read> original_vertices: array<vec3<f32>>;
@group(0) @binding(1) var<storage, read_write> deformed_vertices: array<vec3<f32>>;
@group(0) @binding(2) var<storage, read> capsule_segments: array<CapsuleSegment>;
@group(0) @binding(3) var<uniform> params: StentParams;

fn smin(a: f32, b: f32, k: f32) -> f32 {
    let h = clamp(0.5 + 0.5 * (b - a) / k, 0.0, 1.0);
    return mix(b, a, h) - k * h * (1.0 - h);
}

@compute @workgroup_size(256)
fn main(@builtin(global_invocation_id) global_id: vec3<u32>) {
    let idx = global_id.x;
    if (idx >= arrayLength(&original_vertices)) { return; }

    let p = original_vertices[idx];
    var min_dist = 1e10;
    var grad = vec3<f32>(0.0);

    // Evaluate smooth signed distance to multi-capsule stent backbone
    for (var i = 0u; i < params.num_capsules; i++) {
        let seg = capsule_segments[i];
        let d = capsule_sdf(p, seg.a, seg.b, params.current_radius);
        min_dist = smin(min_dist, d, params.smooth_factor);
    }

    // If vertex falls within expansion boundary, project outward along gradient
    if (min_dist < 0.0) {
        let normal = compute_sdf_gradient(p, params.current_radius);
        deformed_vertices[idx] = p - normal * min_dist;
    } else {
        deformed_vertices[idx] = p;
    }
}
```

---

## 6. Simulation Pipeline & Multiscale Coupling

```
+--------------------------------------------------------------------+
|                         Multiscale Loop                            |
+--------------------------------------------------------------------+
|                                                                    |
|  [0D Lumped Systemic Loop]                                        |
|       |                                                            |
|       | Flow Rate Q_in(t)                                          |
|       v                                                            |
|  [1D Arterial Wave Network]                                        |
|       |                                                            |
|       | Local Boundary Waveforms: P_inlet(t), Q_outlets(t)         |
|       v                                                            |
|  [3D GNN / Operator Surrogate] <---> [Deformed Interactive Mesh]   |
|       |                                                            |
|       | Velocity u(x,y,z), Pressure P(x,y,z), WSS tau(x,y,z)       |
|       v                                                            |
|  [Biomarker Extraction]                                            |
|       - FFR = P_distal / P_aortic                                  |
|       - Oscillatory Shear Index (OSI)                              |
+--------------------------------------------------------------------+
```

### 6.1. Boundary Condition Calibration Algorithm
Before execution, terminal boundary conditions are automatically calculated from patient arm-cuff pressures ($P_{sys}, P_{dia}$) and cardiac output ($CO$):
1. **Mean Arterial Pressure (MAP):**
   $$\text{MAP} \approx P_{dia} + \frac{1}{3}(P_{sys} - P_{dia})$$
2. **Total Peripheral Resistance ($R_T$):**
   $$R_T = \frac{\text{MAP} - P_{venous}}{CO}$$
3. **Total Arterial Compliance ($C_T$):**
   $$C_T = \frac{SV}{P_{sys} - P_{dia}}$$
   where $SV = \frac{CO}{HR}$ is stroke volume.
4. **Branch Apportioning (Murray's Law):** Terminal resistance $R_i$ for each outlet $i$ scales inversely with the cube of its lumen radius:
   $$R_i \propto r_i^{-3}$$

---

## 7. AI-Agent Interface & Tool Declarations (MCP & REST)

The engine exposes a **Model Context Protocol (MCP)** server over stdio or SSE/HTTP, turning the simulation into a direct toolset for LLM agents.

### 7.1. MCP Toolset Declarations

```json
[
  {
    "name": "create_twin_from_mesh",
    "description": "Initializes an ephemeral in-memory cardiovascular twin from a surface mesh and blood pressure readings. Returns a temporary twin_id with a 15-minute lease.",
    "inputSchema": {
      "type": "object",
      "properties": {
        "mesh_format": { "type": "string", "enum": ["vtp", "stl", "gltf"] },
        "mesh_base64": { "type": "string", "description": "Base64-encoded raw geometry bytes." },
        "systolic_bp_mmhg": { "type": "number", "default": 120.0 },
        "diastolic_bp_mmhg": { "type": "number", "default": 80.0 },
        "heart_rate_bpm": { "type": "number", "default": 70.0 }
      },
      "required": ["mesh_format", "mesh_base64"]
    }
  },
  {
    "name": "apply_intervention",
    "description": "Applies a virtual surgical or transcatheter intervention to the twin's geometry, mutating the mesh and recomputing the local centerline network.",
    "inputSchema": {
      "type": "object",
      "properties": {
        "twin_id": { "type": "string", "format": "uuid" },
        "intervention_type": { "type": "string", "enum": ["stent", "angioplasty", "bypass_graft", "occlude"] },
        "parameters": {
          "type": "object",
          "properties": {
            "centerline_branch_id": { "type": "integer" },
            "start_s": { "type": "number", "description": "Normalized arc-length coordinate [0.0 - 1.0]" },
            "end_s": { "type": "number", "description": "Normalized arc-length coordinate [0.0 - 1.0]" },
            "target_radius_mm": { "type": "number" },
            "stiffness_multiplier": { "type": "number", "default": 3.0 }
          },
          "required": ["centerline_branch_id", "start_s", "end_s", "target_radius_mm"]
        }
      },
      "required": ["twin_id", "intervention_type", "parameters"]
    }
  },
  {
    "name": "run_simulation",
    "description": "Executes multiscale hemodynamic simulation across the twin state. Computes time-resolved pressure, velocity, and wall shear stress.",
    "inputSchema": {
      "type": "object",
      "properties": {
        "twin_id": { "type": "string", "format": "uuid" },
        "cardiac_cycles": { "type": "integer", "default": 3 },
        "compute_3d_fields": { "type": "boolean", "default": true }
      },
      "required": ["twin_id"]
    }
  },
  {
    "name": "query_clinical_metrics",
    "description": "Extracts clinical decision indicators (FFR, local pressure drop, peak wall shear stress, recirculating vortex zones) across specified vessel segments.",
    "inputSchema": {
      "type": "object",
      "properties": {
        "twin_id": { "type": "string", "format": "uuid" },
        "metric_types": {
          "type": "array",
          "items": { "type": "string", "enum": ["ffr", "wss_peak", "wss_average", "pressure_drop"] }
        },
        "target_locations": {
          "type": "array",
          "items": { "type": "string", "description": "Anatomical labels (e.g., 'LAD_distal', 'RCA_proximal', 'aortic_root')" }
        }
      },
      "required": ["twin_id", "metric_types"]
    }
  },
  {
    "name": "export_visualization_payload",
    "description": "Generates a compressed, visualization-ready glTF or VTP buffer with vertex scalar fields (pressure, WSS) baked into vertex attributes for 3D rendering.",
    "inputSchema": {
      "type": "object",
      "properties": {
        "twin_id": { "type": "string", "format": "uuid" },
        "output_format": { "type": "string", "enum": ["gltf", "vtp"] },
        "include_fields": { "type": "array", "items": { "type": "string" } }
      },
      "required": ["twin_id", "output_format"]
    }
  },
  {
    "name": "destroy_twin",
    "description": "Immediately destroys the twin and zeroizes all related memory buffers.",
    "inputSchema": {
      "type": "object",
      "properties": {
        "twin_id": { "type": "string", "format": "uuid" }
      },
      "required": ["twin_id"]
    }
  }
]
```

### 7.2. REST / WebSocket Endpoints

For non-MCP streaming clients:
* `POST /v1/twins`: Creates a new digital twin session.
* `POST /v1/twins/{twin_id}/intervene`: Submits an intervention batch.
* `POST /v1/twins/{twin_id}/simulate`: Triggers the GPU surrogate solver.
* `GET /v1/twins/{twin_id}/stream`: WebSocket endpoint streaming real-time pressure-flow waveforms at 60 Hz.
* `GET /v1/twins/{twin_id}/geometry`: Streams the altered 3D mesh with attached scalar fields in binary glTF format (`model/gltf-binary`).
* `DELETE /v1/twins/{twin_id}`: Explicit teardown and zeroization.

---

## 8. Technology Stack & Rust Crate Dependencies

| Subsystem | Crates / Dependencies | Justification |
|---|---|---|
| **Async Web & Network** | `axum`, `tokio`, `tower-http` | Industry standard for high-throughput, low-latency asynchronous Rust microservices. |
| **GPU Compute & Surrogates** | `wgpu`, `burn` or `candle-core`, `bytemuck` | `wgpu` provides cross-platform WebGPU/Vulkan/Metal compute shaders without proprietary CUDA locks; `candle`/`burn` runs deep neural operators natively. |
| **Mesh Geometry & BVH** | `parry3d`, `bvh`, `truck-modeling`, `spade` | Fast spatial queries, Delaunay triangulation, ray-casting, and CAD B-rep geometry kernels. |
| **Linear Algebra & ODEs** | `nalgebra`, `faer`, `rayon` | High-performance SIMD-accelerated matrix operations and multicore parallelism. |
| **Mesh Booleans (CSG)** | `boolmesh` / custom plane slicers | Robust union and difference operations for surgical bypasses. |
| **Agent Tool Protocol** | `rmcp` (or custom JSON-RPC schema) | Direct compliance with Anthropic / OpenAI Model Context Protocol. |
| **Memory Security** | `zeroize`, `dashmap`, `secrecy` | Guaranteed memory wiping on deallocation for clinical privacy. |

---

## 9. Implementation Roadmap

```
Phase 1: Zero-Retention Skeleton & Geometry Core (Weeks 1-4)
 ├── In-memory session manager with DashMap and zeroize scrubbers.
 ├── IO parsers for VTP, glTF, and raw DICOM buffers.
 └── Centerline extraction and Voronoi graph algorithms in pure Rust.

Phase 2: Multiscale Physics Solvers (Weeks 5-8)
 ├── 0D closed-loop Windkessel circuit solver with Rayon parallel batching.
 ├── 1D non-linear wave propagation solver for arterial pulse dynamics.
 └── Non-invasive boundary condition calibration module (cuff -> RCR parameters).

Phase 3: GPU Virtual Interventions Engine (Weeks 9-12)
 ├── WGPU compute pipeline for analytical capsule-based SDF stenting.
 ├── Mesh deformation and smoothing compute passes.
 └── CSG mesh union for bypass grafting.

Phase 4: 3D Neural Surrogate Integration (Weeks 13-16)
 ├── Port MeshGraphNet inference to Candle / ONNX-wgpu runtime.
 ├── Integration of real-time 3D velocity and WSS prediction under modified meshes.
 └── Derivation of Fractional Flow Reserve (FFR) and Oscillatory Shear Index (OSI).

Phase 5: Agent Interface & Client Integration (Weeks 17-20)
 ├── Model Context Protocol (MCP) server implementation with full JSON schemas.
 ├── Binary glTF exporter baking WSS/pressure scalars into vertex attributes.
 └── End-to-end integration testing: Load scan -> Stent LAD -> Predict post-op FFR.
```