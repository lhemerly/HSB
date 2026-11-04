# HEART backend

HEART is a Rust backend for uploading CT/MRI exams, reconstructing cardiac
anatomy, accepting corrected labels, preparing meshes and running supported
research simulations. It serves an HTTP API, an optional local MCP server, and downloadable masks,
surfaces and simulation results. Visualization and interactive editing belong to a separate
client project.

This guide deploys the current backend from source. This is a **research release**;
patient predictive accuracy and medical use are not validated. See the
[implementation checklist and evidence](docs/implementation-status.md) for feature
status and the [delivery plan](docs/delivery-plan.md) for remaining work.

## 1. Build the backend

The supported deployment path is Linux. Native jobs require Linux process controls;
other operating systems and broader binary portability are unverified.

Install these prerequisites using your host's package manager:

- Git, a C/C++ build toolchain and Rust **1.88 or newer** with Cargo.
- `curl` and OpenSSL for the setup and verification commands below.
- util-linux, including `prlimit` and `setpriv`, for external model/meshing/solver jobs.
- Python **3.11** and a virtual environment only for the optional reconstruction workers.

```bash
git clone --branch main https://github.com/lhemerly/heart.git
cd heart
cargo build --release --locked -p hemo-api -p hemo-sim -p hemo-mcp
./target/release/hemo-api --version
./target/release/hemo-api --help
```

`hemo-api` is the HTTP server. `hemo-mcp` is the optional local MCP server.
`hemo-sim` is the runner used by meshing and native mechanics jobs. Building them does not install model weights, TetGen or
svMultiPhysics. The core Rust API does not need Python at runtime.
The [local Linux preview](docs/linux-preview.md) is an alternative research
artifact; its versioned contents and platform limitations are recorded separately.

## 2. Configure identity and persistent storage

From the repository root, create a private environment file once:

```bash
umask 077
mkdir -p data/service
chmod 700 data/service
if [ ! -e .env ]; then
  {
    printf 'HEMO_API_TOKEN=%s\n' "$(openssl rand -hex 32)"
    printf 'HEMO_OWNER_ID=%s\n' "$(cat /proc/sys/kernel/random/uuid)"
    printf '%s\n' 'HEMO_BIND_ADDRESS=127.0.0.1:3000' 'HEMO_DATA_DIRECTORY=data/service'
  } > .env
fi
```

`.env` and `data/` are ignored by Git. Keep the owner UUID stable across restarts;
changing it changes which records the token can access. Preserve this file in
private deployment configuration. The standalone host provisions **one owner**;
custom multi-owner authentication is available through the Rust library.

| Variable | Purpose |
| --- | --- |
| `HEMO_API_TOKEN` | Required private bearer token, at least 32 characters. |
| `HEMO_OWNER_ID` | Required stable owner UUID. |
| `HEMO_BIND_ADDRESS` | Listener address; default `127.0.0.1:3000`. |
| `HEMO_DATA_DIRECTORY` | Durable storage root; default `data/service`, relative to the process working directory. Use an absolute path for a service. |
| `HEMO_EXAM_RECONSTRUCTION_CONFIG` | Optional CT worker JSON. |
| `HEMO_EXAM_MR_RECONSTRUCTION_CONFIG` | Optional short-axis cine MRI worker JSON. |
| `HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG` | Optional 3D whole-heart MRI worker JSON. |
| `HEMO_EXAM_MESH_CONFIG` | Optional trusted `hemo-sim`/TetGen JSON. |
| `HEMO_EXAM_NATIVE_CONFIG` | Optional trusted `hemo-sim`/svMultiPhysics JSON. |

The storage root contains `exams`, `dataset`, `outbox` and `checkpoints`.
Run **one server per storage root**; stores hold exclusive leases. Keep it on a
durable private volume with sufficient space for original images and generated
artifacts. Exams remain until owner deletion. Storage encryption and backups are
provided by your deployment; the application does not implement automatic expiry
or encryption at rest.

## 3. Enable the features you need

Without external runtimes, the server supports DICOM upload/discovery, intensity
volume export, aligned anatomy import, correction storage and retrieval of retained
results. Automatic reconstruction, new mesh generation and native model jobs each
require their own configured runtime.

| Feature | Install and configure | Capability to check |
| --- | --- | --- |
| CT reconstruction, five cardiac regions | [CT worker setup and pinned weights](docs/exam-reconstruction-api.md#configure-the-model-worker) | `exams.automatic_ct_reconstruction` |
| Short-axis cine MRI, ventricular regions | [MRI runtime example](integrations/nnunet_acdc/runtime.example.json) and [model installation](docs/exam-reconstruction-api.md#configure-the-model-worker) | `exams.automatic_mr_cine_reconstruction` |
| 3D whole-heart MRI, seven regions | [LinFlo-Net installation](integrations/linflonet/README.md) and [runtime example](integrations/linflonet/runtime.example.json) | `exams.automatic_mr_whole_heart_reconstruction` |
| Tetrahedral meshing | [TetGen host setup](docs/exam-meshing-api.md#host-setup) | `exams.native_meshing_jobs` |
| Static, passive transient and prescribed active mechanics | [svMultiPhysics host setup](docs/exam-solid-api.md#trusted-host-setup) | `exams.native_static_solid_jobs` |

For CT, install the pinned worker environment separately, install the exact
weights described in the linked setup, and create a runtime JSON such as:

```json
{
  "python": "/opt/heart-models/ct-venv/bin/python",
  "worker": "/opt/heart/integrations/totalsegmentator/predict_heart.py",
  "weights": "/opt/heart-models/ct-weights",
  "device": "cpu",
  "threads": 4
}
```

For example, build the environment from the repository's pinned requirements:

```bash
python3.11 -m venv /path/to/ct-venv
/path/to/ct-venv/bin/python -m pip install -r integrations/totalsegmentator/requirements.txt
```

Use the actual absolute installation paths in the JSON. Keep the virtual
environment's interpreter path. Put this line in `.env`, adjusted for your file:

```dotenv
HEMO_EXAM_RECONSTRUCTION_CONFIG=/absolute/path/to/ct-runtime.json
```

Use the two MRI examples for their required profiles and checksum manifests.
Model files are installed in advance; inference does not download them.
Respect the individual model/weight terms, including the cine MRI model's
noncommercial restriction. Start with `device: "cpu"`; GPU execution remains
unverified here and requesting an unavailable GPU fails explicitly.

For meshing, the complete runtime shape is:

```json
{
  "runner": "/opt/heart/bin/hemo-sim",
  "mesher": "/opt/tetgen/bin/tetgen"
}
```

Set `HEMO_EXAM_MESH_CONFIG` to that JSON. Native simulation additionally requires
`HEMO_EXAM_NATIVE_CONFIG`, a matching solver build record and its runtime libraries;
follow the [native setup](docs/exam-solid-api.md#trusted-host-setup). Configurations
are trusted server files, never uploaded executables. Referenced files must be
readable/executable by the service account. Restart after configuration changes.

## 4. Start and verify

From the repository root, load the environment and start the server:

```bash
set -a
. ./.env
set +a
./target/release/hemo-api
```

In another terminal:

```bash
export HEART_API_URL=http://127.0.0.1:3000
curl --fail "$HEART_API_URL/v1/capabilities"
curl --fail "$HEART_API_URL/v1/openapi.json" --output /tmp/heart-openapi.json
curl --fail "$HEART_API_URL/v1/exam-policy"
```

These three endpoints are public. A successful capability response verifies
reachability and reports enabled profiles; it does not run a model or solver.
Check that the flags for your installed features are `true`. Unconfigured
workers report disabled and their job creation routes return 503.
`/v1/capabilities` is the deployment smoke check; there is no dedicated `/health`
endpoint. The [OpenAPI contract](docs/openapi.md) describes the request shapes.

To verify an authenticated request, load the same private `.env` in that terminal:

```bash
set -a
. ./.env
set +a
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" "$HEART_API_URL/v1/exams"
```

An unused storage root returns an empty study list. Keep the credential on the
trusted server/client boundary; do not embed this shared owner token in a public
browser bundle.

## 5. Upload an exam and request reconstruction

Read `/v1/exam-policy` first. The current acknowledgment is `private-exams-v5`.
Upload supported DICOM instances as repeated `dicom` fields; ZIP archives are
not accepted. For a classic single-frame series, include every required slice.

```bash
export EXAM_FILE=/absolute/path/to/image.dcm
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  -H 'X-Hemo-Exam-Policy-Ack: private-exams-v5' \
  -F 'options={"kind":"provided_exam"};type=application/json' \
  -F "dicom=@$EXAM_FILE;type=application/dicom" \
  "$HEART_API_URL/v1/exams"
```

Copy `exam_id` and the desired `series_id` from the response. After setting
`EXAM_ID` and `SERIES_ID` to those values, request CT reconstruction:

```bash
curl --fail -H "Authorization: Bearer $HEMO_API_TOKEN" \
  -H 'X-Hemo-Exam-Policy-Ack: private-exams-v5' \
  -H 'Content-Type: application/json' \
  --data "{\"series_id\":\"$SERIES_ID\",\"profile\":\"ct_whole_heart\"}" \
  "$HEART_API_URL/v1/exams/$EXAM_ID/reconstructions"
```

Creation returns 202 and a `Location`/reconstruction ID. Poll that owned resource
until `ready`, `failed` or `cancelled`; download only artifacts listed by the
response. `labels.nrrd` and per-region `label-44-surface.vtp` style outputs feed
the separate visualizer. MRI uses its explicit acquisition/profile contract.

Continue with these workflow guides:

1. [Exam upload, phase selection and volume export](docs/exam-api.md).
2. [Reconstruction, immutable corrected labels and region selection](docs/exam-reconstruction-api.md).
3. [Anatomy review](docs/exam-anatomy-api.md), then [volume meshing](docs/exam-meshing-api.md).
4. [Model setup, native jobs and result downloads](docs/exam-solid-api.md).

A reconstruction needs review before simulation. Material, supports, pressure,
fibers and timing remain explicit model inputs. A run marked
`completed_unvalidated` has completed numerical/output checks; patient and
clinical validation remain separate. Current native mechanics supports
[passive inertia](docs/native-transient-solid.md), [prescribed fiber ramps](docs/native-active-solid.md)
and [prescribed stress cycles](docs/native-active-cycle.md).
For a static view of an actual source slice alongside returned 3D surfaces, use
the optional [DICOM/heart preview renderer](docs/reconstruction-preview.md).

## 6. MCP server option

An MCP client can launch the Rust `hemo-mcp` binary over
[stdio](https://modelcontextprotocol.io/specification/2025-06-18/basic/transports#stdio).
Use this option for agent access to the existing twin, intervention, circulation
simulation and synthetic research tools. The server currently exposes **28 tools**
and negotiates MCP `2025-06-18`. DICOM upload, cardiac reconstruction, exam meshing
and image-derived native simulation jobs remain on the HTTP API; this MCP option
covers the tool catalog, rather than all OpenAPI operations.

The build in step 1 includes the binary. Inspect it without opening storage:

```bash
./target/release/hemo-mcp --help
./target/release/hemo-mcp --version
./target/release/hemo-mcp --print-catalog > /tmp/heart-mcp-tools.json
```

Add an entry to a compatible client's MCP server configuration. A copyable
[client configuration example](examples/mcp/client.json) is included:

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

Replace both paths and choose a stable owner UUID. The client account must be
able to execute the binary and create/write the private storage root. Keep that
root separate from `hemo-api` and every other concurrently launched MCP process;
the stores use exclusive leases. HTTP and MCP processes do not share live twins
or exam state. Set `HEMO_COMPARISON_RECOVERY=1` in the client environment for managed
comparisons; also set `HEMO_STUDY_RECOVERY=1` for managed studies.

The client launches the process and owns stdin/stdout. A standalone systemd
service with closed stdin is unsuitable for this transport: EOF ends the
connection. There is no `/mcp` HTTP endpoint or remote HTTP/SSE transport in this
version. The process-launch boundary provides access control, so no
`HEMO_API_TOKEN` is required. Keep diagnostic output on stderr and JSON-RPC on
stdout.

To verify the connection, have the client initialize, discover tools, and read
`hemo://capabilities` and `hemo://data-policy`. Compare discovery with the
[checked-in tool catalog](docs/mcp-tools.json) or the CLI export above.
Creating a twin requires `policy_ack: "individual-cases-v1"`; closure can retain
a generalized scientific case under that disclosure. See the
[MCP tool and retention contract](docs/mcp.md) before using patient-derived data.

## 7. Run the HTTP backend as a service

For a persistent systemd installation, create a dedicated `heart` service account,
install the binaries under `/opt/heart/bin`, and give that account a private
`/var/lib/heart` storage directory. Place the environment in
`/etc/heart/backend.env` with mode `0600`, owned by root. Set
`HEMO_DATA_DIRECTORY=/var/lib/heart` there and use absolute runtime/config paths.
The system manager reads the environment file before dropping to the service user.
Keep the source adapters installed at their configured paths when enabling models.

For a fresh installation on a Linux host with `useradd` and systemd:

```bash
sudo useradd --system --user-group --home-dir /var/lib/heart --shell /usr/sbin/nologin heart
sudo install -d -m 0755 /opt/heart/bin
sudo install -m 0755 target/release/hemo-api target/release/hemo-sim target/release/hemo-mcp /opt/heart/bin/
sudo install -d -o heart -g heart -m 0700 /var/lib/heart
sudo install -d -o root -g heart -m 0750 /etc/heart
sudo install -m 0600 .env /etc/heart/backend.env
sudoedit /etc/heart/backend.env
```

In the editor, change the data path to `/var/lib/heart` and adjust enabled runtime
paths. This example starts a new empty store. To migrate existing data, first stop
its server, copy the complete storage root, preserve the owner UUID, and give the
service account ownership of the copied files. Install model adapters and their
environments at the paths in your runtime JSONs before enabling those profiles.

Create `/etc/systemd/system/heart-backend.service`:

```ini
[Unit]
Description=HEART research backend
After=network.target

[Service]
Type=simple
User=heart
Group=heart
WorkingDirectory=/var/lib/heart
EnvironmentFile=/etc/heart/backend.env
ExecStart=/opt/heart/bin/hemo-api
UMask=0077
Restart=on-failure
RestartSec=5
KillMode=mixed
TimeoutStopSec=infinity

[Install]
WantedBy=multi-user.target
```

```bash
sudo systemctl daemon-reload
sudo systemctl enable --now heart-backend
sudo systemctl status heart-backend
sudo journalctl -u heart-backend -n 50 --no-pager
```

Keep the backend bound to loopback behind your HTTPS reverse proxy or a private
network boundary. Preserve `Authorization` and the `X-Hemo-*-Policy-Ack` headers,
allow multipart requests up to the application's 500 MB upload limit, and pass
WebSocket upgrades if using the streaming API. The host has no CORS configuration;
serve the separate client and `/v1/` through a common origin or supply a trusted
proxy policy. TLS and identity provisioning belong to the deployment boundary.

## Operation and troubleshooting

- **Startup exits:** check required environment variables, owner UUID, configured
  paths/permissions, free disk space and another process holding the storage lease.
  The host deliberately prints a generic startup error without private values.
- **401:** load the same token provisioned for the running server. **404:** check
  the exam/resource ID and owner; foreign and absent resources both return 404.
- **503 on job creation:** inspect capabilities and runtime setup. Work saturation
  can also return 503; inspect the error code and reconcile job state before retrying.
- **Reconstruction or native job fails:** poll the job and retrieve its listed
  diagnostics, such as `model.log`, `driver.log` or `solver.log`. A 202 response
  acknowledges a job rather than its success. A ready reconstruction can still
  contain absent or rejected regions.
- **Restart/update:** stop gracefully with SIGINT/SIGTERM or `systemctl stop`,
  then back up the complete storage root and private configuration before replacing
  binaries. Keep runtime dependencies/configuration in sync with the new version.
  Completed artifacts survive restart; interrupted jobs become failed/interrupted
  and are not automatically resumed. Shutdown can wait for workers and durable
  finalization, which is why the service has no fixed stop timeout.

Default exam limits include eight retained exams, 4,096 DICOM instances and
500 MB per upload. External model and solver processes have separate CPU, memory,
time and artifact budgets; see their linked guides before sizing the host.
Fixed geometry-count caps have been removed; host resource budgets still apply.

The release build, CLI metadata/OpenAPI agreement and documentation command syntax
are checked. A fresh listening-server smoke test remains unverified in this
execution environment because loopback socket binding returns `Operation not permitted`.
Run the reachability and authenticated checks above on the deployment host.

For feature checklists, numerical results and remaining full-heart/medical work,
read [implementation status](docs/implementation-status.md), [delivery assessment](docs/delivery-plan.md)
and the [project vision](HEART_VISION.md). This README is the deployment entry point.
