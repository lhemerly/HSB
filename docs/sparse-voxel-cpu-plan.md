# Compact-fluid voxel CPU adapter: fixed implementation and verification plan

The existing dense voxel solver admits at most 131,072 total Cartesian cells,
well below the observed 192³ mask's 7,077,888 cells. Its fluid subset contains
197,376 cells. Add a separate experimental CPU adapter storing only fluid-cell
D3Q19 populations and a precomputed pull-source index per fluid cell and
population. Preserve the existing dense solver and its limits. The compact
adapter must implement the same periodic outer wrapping, fluid-solid bounce,
reciprocal optional internal link barriers, acceleration, rounded f32 weights,
legacy and opt-in collision correction, acceptance checks and transactional
trial/commit semantics. It must not add open anatomical ports or change the
solver's default behavior.

Use existing SI `Config` values but explicitly validate a separate bounded
compact-domain contract: Cartesian dimensions 3..512, at most 10 million
bounding cells and 500,000 fluid cells, at most 500 million fluid-cell updates
per trial and 8,192 steps. Check positive finite physical parameters, identical
relaxation, acceleration and physical-time rules, dense mask, barrier
reciprocity and checked indexing. Bound all allocations and support cancellation
without mutating the committed state. An explicit compact population restore
is validated but does not authenticate provenance. Report dense-to-compact
construction cost separately from trial cost; do not claim GPU acceleration.

Before using the anatomical mask, compare compact versus dense CPU results on
synthetic cases at identical settings for both collision modes: all fluid,
nonuniform solid masks with periodic wrapping, reciprocal internal barriers,
zero and nonzero body force, plus split trials, failure and cancellation.
For every fluid population require bit-for-bit equality after one and multiple
steps. Compare mass and physical fields using the same definitions, and verify
that invalid topology, resource limits and nonfinite data are rejected.
Independently reconstruct compact pull-source indices from the masks and
barriers and verify every source entry for the selected cases.

Then apply the accepted implementation to the saved 192³ development mask
with only source-boundary-hit/uncertain fluid links blocked symmetrically,
using exactly the archived link records and hashes. Reconstruct and verify all
barriers and all compact source entries independently from these records. Run
2 CPU steps from zero centered populations in both collision modes with an
explicit fixed physical configuration, and require finite fields, a successful
commit under the predeclared Mach <=0.15 and relative net mass drift <=1e-4,
plus exact split-trial equivalence. This is a closed static-mask software and
resource feasibility test, not a physiological flow solution, performance
benchmark over a cardiac cycle, anatomical port condition, pressure validation,
GPU implementation, patient or clinical validation. Retain failures unchanged.

Per-process limits are 180 seconds, 2 GiB peak RSS and 6 GiB address space;
per-file output <=100 MiB and campaign <=1800 s with total output <=1 GiB.
Record complete output hashes, CPU time, process memory and source snapshots;
keep all data local. If the 192³ run fails, report the failure and do not loosen
acceptance criteria after observing it.
