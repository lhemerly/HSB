# CT-derived atrial mechanics control

A public CT-derived left-atrial component executes through the Rust `solid-3d`
runner and the source-pinned, unmodified svMultiPhysics backend. Independent
discrete force, reaction, energy/work, constraint, strain and positive-element
checks pass using the unchanged anatomy-solid audit protocol. This accepts an
explicitly isolated **linear geometry/solver control**. It does not reproduce the
publisher's nonlinear four-chamber inflation, calibrate patient tissue, establish
anatomical validity or complete the exam-upload journey.

## Source and assumptions

The input is `CTW6MAJL.zip` from Solís-Lemus et al.'s
[50-case clinical-CT-derived cohort, version 2](https://zenodo.org/records/19351401)
([paper](https://doi.org/10.1371/journal.pcbi.1014325)), licensed CC BY 4.0.
The archive has 252,624,665 bytes, publisher MD5
`8e9e937cfd2059ddfd482f7d0c6e64e1` and SHA-256
`64ec70dd26b1c31dac10c8af2e04b6206e13c607593124e1357cd8a6db947f24`.
All 61 ZIP members pass CRC checks. Raw geometry and fields stay in private
validation storage; committed receipts contain hashes and aggregate observations.

The complete source mesh has 372,657 vertices and 1,881,076 tetrahedra. Its
published mechanics run uses CARPentry on 512 processes. That mesh exceeds the
current local static-solid input budget, and its nonlinear constitutive laws,
spring supports and dynamic settings differ from our static linear API model.
The archive does not contain the original CT DICOM exam.

The development recipe selects every source tetrahedron tagged `LA = 3`, without
remeshing, smoothing, snapping or dropping cells within that tag. It retains
36,214 vertices and 153,052 tetrahedra. VTU arrays `source_vertex_id` and
`source_cell_id` preserve zero-based CARP identities. CARP points are converted
from micrometres to metres as specified by the
[native file-format documentation](https://grav.medunigraz.at/en/getting-started/file-formats/input-file-formats).
Original coordinate axes are retained; this is not asserted patient LPS.

The deliberately different research model uses:

- Fixed zero displacement on all 11,895 faces shared with removed tissue,
  replacing the omitted anatomical coupling with explicit supports.
- A 1 Pa inward pressure on the 18,133 faces common to the published LA
  endocardium and the selected tissue boundary.
- Traction-free conditions on the other 12,344 exterior faces.
- Arbitrary isotropic linear material: E = 100,000 Pa, nu = 0.3; no fibres,
  calibrated tissue, inertia, activation or blood-flow coupling.

The four-chamber reference fields remain separate. The archived `x.dynpt` header
declares `unites:mm`, while its initial coordinate values match the micrometre
`.pts` file to its text rounding. A future reference importer must resolve and
record this discrepancy explicitly; this recipe does not read that field.

## Explicit solid face-complex contract

The original manifold case is retained as a failed admission: four boundary
edges each have four exterior triangles. No native solve was launched for it.
The published atrial myocardial grouping (tags 3, 4 and 26) likewise has 26
such edges; switching to that grouping does not resolve admission.

The separately selected `heart-native-solid-face-complex-v1` schema admits an
oriented tetrahedral face complex for local static-solid research. It keeps
finite-coordinate, unique-vertex, nondegenerate-element, opposing shared-face,
maximum-two-cells-per-face, unused-vertex, size and boundary-load checks.
It preserves all shared degrees of freedom and changes no source topology.
It additionally requires supports removing all six rigid modes in **every
face-connected body**. A point or edge attachment cannot satisfy this check
for an otherwise unsupported body. The hinge rejection test covers that case.

The execution receipt, displacement JSON and offline report identify this
contract and its irregular boundary edges. Local stress near singularities is
unvalidated; contact and nonadjacent intersections are not certified. This is
not fluid-boundary or independently reviewed anatomy admission. The existing
`heart-native-solid-case-v1`, labelmap/anatomy API and exam model preparation
keep their manifold requirements and do not select this contract automatically.

## Reproduce

Download the exact archive linked above and verify its publisher checksum. The
recipe verifies its pinned SHA-256, bounds the archive and source arrays, reads
only the specified CARP members and requires a new output directory. It is a
NumPy development tool; native execution remains Rust plus svMultiPhysics.

```sh
cargo build --release -p hemo-sim --locked
python3 scripts/prepare_cemrg_la_control.py \
  --archive /private/CTW6MAJL.zip --solid-face-complex \
  --output /private/new-cemrg-la-case

target/release/hemo-sim solid-3d \
  --case /private/new-cemrg-la-case/case.json \
  --solver /private/svmultiphysics/bin/svmultiphysics \
  --build-record /private/svmultiphysics/build.json \
  --runtime-prefix /private/openmpi \
  --library-dir /private/openmpi/lib --library-dir /private/vtk/lib \
  --output /private/new-cemrg-la-run

python3 scripts/audit_anatomy_solid.py \
  --run /private/new-cemrg-la-run \
  --protocol docs/evidence/anatomy-solid-balance-protocol.json \
  --output /private/new-cemrg-la-balance.json
```

Use the separately installed backend and matching runtime/build record described
in [native solid mechanics](native-solid.md). The default one-rank profile retains
90 CPU/120 wall seconds and 8 GiB address space. Both native results, exact case,
source mesh, diagnostics and offline deformation report are retained. The two
pseudo-steps are not physiological elapsed time.

The [aggregate evidence](evidence/cemrg-la-control.json) links the exact run,
unchanged [balance audit](evidence/cemrg-la-control-balance.json), source identities
and verification. The control has approximately 1.708 micrometres maximum
displacement and 0.0001863 maximum strain Frobenius norm for the declared 1 Pa
load. Neither value is a patient prediction. Report script/data checks pass;
real-browser visual acceptance remains open.

Next work must still connect a supported same-subject exam and reviewed anatomy
to useful model preparation and browser-verified results, then add richer cardiac
physics and validate intended medical applications independently.
