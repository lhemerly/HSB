# Source tetrahedral versus sampled voxel port connectivity

The source mesh's 3,831,813 tetrahedra form **one face-connected component**
containing all 26 labeled source ports. This is a combinatorial result: two
cells are connected when they share a complete face with the same three vertex
IDs. It does not establish that the mesh has no nonadjacent geometric overlap,
that a particular branch is accurately resolved, or that any port is suitable
for a physical boundary condition.

The [fixed comparison](tetrahedral-port-connectivity-plan.md) uses the same
archived public development mesh, face labels and four voxel grids as the prior
[voxel connectivity study](voxel-port-connectivity.md). The source-unit
conversion remains an unverified assumption, and source waveform timestamps and
cycle closure remain unresolved. Both the source and grids were observed before
this comparison; this is not an independent held-out case.

Every pair of the 26 source labels is attached to the single source component,
so there are 325 source-connected label pairs. The conservative voxel graph
retains the following component relationships:

| Grid | Source-connected pairs whose labels are both represented | Pairs connected in the voxel graph | Pairs with an absent voxel label | Both present but on different voxel components |
| ---: | ---: | ---: | ---: | ---: |
| 48³ | 36 | 1 | 289 | 35 |
| 72³ | 55 | 1 | 270 | 54 |
| 96³ | 153 | 6 | 172 | 147 |
| 144³ | 300 | 190 | 25 | 110 |

At 144³, source labels 13, 17, 21, 22 and 24 each touch small components
separate from the largest clear-link voxel component; label 19 has no resolved
voxel boundary link. All six labels belong to the same source tetrahedral
component as the other ports. Thus the conservative sampled graph does not
preserve the source component's port relationships. Excluded uncertain links
and center sampling both affect that graph; this observation alone does not
identify which mechanism caused each missing path or prove anatomical
separation. A path through clear sampled links is also not a certificate of
adequate physical resolution.

`hemo_geom::tetra_port_graph` analyzes an already-admitted tetrahedral mesh and
boundary labels, returning cell components, port membership and an actual
shared-face spanning forest. It rejects missing or unspecified labels,
undeclared or duplicate port IDs, invalid limits and cancellation. Face-record
sorting is bounded but non-interruptible. The mesh remains unchanged; its
existing admission checks are a prerequisite rather than a substitute for
geometric intersection or CFD quality checks.

The [independent audit](evidence/tetra-port-connectivity-audit.json) verified
all 3,831,812 witness edges against the independently prepared tetrahedra,
checked that each pair shares exactly three vertices, and checked that the
edges form an acyclic spanning tree of the reported component. It compared all
221,382 labeled boundary faces and owners and verified the source mesh cells
match up to within-cell vertex permutation. Because the audited forest covers
every cell in one component, a separate search for edges crossing components is
unnecessary for this particular result. Voxel pair counts use the separately
audited saved voxel component memberships, whose original intersection audit
sampled rather than exhaustively verified source triangle intersections.

The [source report](evidence/tetra-port-connectivity-report.json) contains
per-port face counts; the [run record](evidence/tetra-port-connectivity-run.json)
binds selected sources, exact input and output hashes, resource use and the
executable. The native CPU source run took 4.37 s and 853,988 KiB peak RSS; the
independent audit took 6.16 s and 213,636 KiB. The full cell mappings, witness
edges, executable, inputs and audit source remain local in
`data/coronary-healthy-validation/tetra-port-connectivity-v1` and
`tetra-port-connectivity-audit-v1`; selected source hashes do not cover the full
dependency closure. No data or code from this study has been uploaded.

The synthetic tests cover shared and disjoint cell components, split and absent
port labels, invalid inputs, resource limits and cancellation. Focused tests
and strict geometry Clippy pass on Rust 1.88 and 1.95; the research example
passes strict Clippy on Rust 1.88. Reproduction requires the exact earlier
archived public mesh, face-label file and voxel audit; the runner refuses to
overwrite its fixed output directory:

```sh
cargo +1.88.0 build --release -p hemo-fields --example tetra_port_connectivity --locked --offline
python scripts/run_tetra_port_connectivity.py
OPENBLAS_NUM_THREADS=1 timeout 180s python scripts/audit_tetra_port_connectivity.py
cargo +1.88.0 test -p hemo-geom --test tetra_port_graph --locked --offline
```

Connectivity-preserving geometry treatment, physical port boundaries, accurate
3D pressure, anatomical validation, FSI and clinical validity remain open. The
prior Beltrami pressure-refinement failure is unchanged.
