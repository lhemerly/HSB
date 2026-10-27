# Reusable aligned pressure-channel CPU adapter

Fix this plan before implementation. Replace neither the archived examples nor
their results. Add a reusable CPU research component for the same centered
D3Q19, stationary halfway y-walls, periodic z and aligned x pressure-plane
algorithm. It supports a fully fluid rectangular lattice only, no body force,
anatomical mask, arbitrary port orientation or FSI. Declare x/y/z indexing,
SI lattice conversion and the pressure reference: zero gauge pressure maps to
the configured reference density, with `p=(h/dt)^2(rho-rho_ref)/3`. Inlet and
outlet samples are independent global gauge pressures at each step's end; their
plane separation is `(nx-1)h`. Reject targets outside a density ratio of
`[0.9,1.1]` and invalid physical parameters.

Own immutable committed centered populations, configuration and physical step
count; support explicitly validated restoration and initialization from SI
fields. Trial from a borrowed state uses an explicit bounded pressure schedule,
independent buffers and a pure cancellation observation. Report completed steps
and failing cell where available on failure. Cancellation, failed solves and
rejected commit cannot mutate the committed state. Reject nonfinite or
nonpositive populations, excessive input Mach, unsupported forcing or boundary
mode, shape/step/work overflow and nonfinite physical time before allocation.
Every trial exposes per-step outward-positive mass transfers through the lattice
link planes immediately inside the boundary nodes, nominal volume transfers
obtained with the fixed reference density, and collision mass change. The
interior mass ledger must explicitly include storage and collision change.
Commit requires caller-specified Mach and relative mass-balance residual limits;
it must not apply the periodic solver's zero mass-drift rule to an open domain.
Serialization format, GPU adapter, arbitrary masks, flux interpolation, power,
multiphysics coupling and clinical interpretation remain out of scope.

Replay the exact archived 8³, 16³ and 32³ constant-pressure CPU cases and all
20 archived time-varying CPU snapshot cases, using their saved initial arrays
and pressure schedules. Require identical saved final f32 populations, pressure
schedules and step counts; any unexpected difference fails rather than being
excused. Reconstruct outward mass and storage residual independently from the
saved initial/final states and accumulated transfer/collision diagnostics, with
relative error <=1e-8. Repeat the archived nonuniform one-step case against its
independent f64 reference with population error <=2e-7. Test unequal pressure
targets, invalid values, dimension/resource bounds, cancellation, rejection,
independent clones, restore and split-step equivalence, pressure/velocity units,
closed-form ledger signs and time semantics. Preserve all prior failed and
passing benchmarks and their hashes. Bound each process to 120 s, RSS 2 GiB,
campaign 1800 s and output 1 GiB; run focused tests and Clippy on Rust 1.88 and
1.99. No GPU adapter validation, upload or clinical acceptance is implied.
