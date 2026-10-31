# Pinned pipe reference node map

The pinned svMultiPhysics `result_005.vtu` has been mapped to the original
nodes retained at the start of each converted tetrahedral mesh. The mapping
handles the fluid and solid domains separately: their reference meshes have
336 coincident interface coordinates but distinct point indices. It checks
one-to-one float32 coordinate matches and the complete unordered hexahedral
cell connectivity in each domain. The [independent audit](evidence/svmultiphysics-pipe-reference-nodes-audit.json)
also verifies every exported velocity, pressure and displacement value;
seven deliberately corrupted mappings, fields or hashes were rejected. Preparation and
audit share the same VTU decoder; the audit rechecks the domain mapping and
connectivity separately. Both require the pinned source and converted mesh hashes.

The [compressed mapping](evidence/svmultiphysics-pipe-reference-nodes.json.gz)
contains the original node order, reference indices, coordinates and field
arrays for 1,869 fluid and 672 solid points. The predeclared
[mapping plan](svmultiphysics-reference-node-map-plan.md) records its checks.
The source reference is at five steps of `1e-4` in its unspecified time units.
This preparation does not compare Heart against the reference, establish
physical units, or make a coupled FSI accuracy claim. In particular, Heart's
one-step fixed-wall fluid probe is not a matched-time comparison.
The [guarded comparison tool](svmultiphysics-pipe-comparison.md) has only been
tested on fabricated fields; it awaits a compatible accepted Heart trace.

To regenerate after fetching and tetrahedralizing the pinned case:

```sh
python3 scripts/prepare_svmultiphysics_pipe_reference_nodes.py /tmp/heart-sv-pipe-source /tmp/heart-sv-pipe-tetra /tmp/heart-pipe-reference-nodes.json
python3 scripts/audit_svmultiphysics_pipe_reference_nodes.py /tmp/heart-sv-pipe-source /tmp/heart-sv-pipe-tetra /tmp/heart-pipe-reference-nodes.json /tmp/heart-pipe-reference-nodes-audit.json
```

Output paths must not already exist.
