# Opt-in Rust periodic pressure diagnostic

`hemo-solver-3d` now exposes a CPU f64 periodic pressure reconstruction behind
the `spectral-pressure` feature. It returns a filtered, divergence-free velocity
and a separate zero-mean incompressible pressure; it does not replace the
lattice equation-of-state pressure. The implementation uses pinned
[RustFFT 6.4.1](https://docs.rs/crate/rustfft/6.4.1), with its default SIMD
features disabled. The default solver feature graph does not include RustFFT.

`recover_periodic_pressure` accepts an x-fastest `(z,y,x)` cubic field of SI
cell-centered velocities, box length and density. `State::diagnostic_periodic_pressure`
is a pure query over an existing D3Q19 state and rejects wall-bounded and
noncubic configurations. Inputs are limited to `MAX_CELLS` (currently at most
50³ for a cubic field). The operation validates inputs and numerical
intermediates and checks cancellation during the FFTs. The state method checks
cancellation before and after its bounded field extraction; that extraction
itself is not interruptible.

The returned diagnostics include projected spectral divergence, a Poisson
residual, the velocity change caused by projection/filtering, and imaginary
roundoff. Pressure has a zero spatial mean and cannot supply an absolute
pressure gauge. The method assumes a periodic constant-density incompressible
approximation and cannot represent anatomical pressure boundaries or retain
compressible/acoustic pressure components.

The [fixed parity plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/periodic-pressure-rust-plan.md) compares the Rust
output with the previously audited Python output for ten saved Beltrami and
20 saved mixed-flow CPU/Vulkan velocity fields. The largest normalized pressure
and velocity differences were `3.98e-15` and `5.04e-16`, respectively, below
the declared `1e-9` limits. This is **implementation parity**; the Python
outputs are not independent clinical accuracy evidence. Analytical tests cover
Taylor–Green and Beltrami fields, odd and even grids, filtering, cancellation,
invalid inputs, a state query after an actual lattice trial, and input/state
immutability. A separate [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-pressure-rust-audit.json)
reconstructs the comparisons and checks selected fields with direct Fourier
transforms.

A later [translating ABC challenge](translated-abc-pressure.md) ran the diagnostic after new CPU and hardware Vulkan lattice trials and passed its predeclared synthetic gates. Its distinct lattice-pressure sensitivity remained visible.

A later [translation-invariance correction](periodic-pressure-translation.md) avoids cancellation from a uniform background velocity and has separate analytical, direct-DFT and saved-field checks.

The [original Beltrami and mixed-flow failures](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-pressure-failed-gates-recheck.json)
were reaudited and remain failures. The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-pressure-rust-checks.json)
contains commands, selected source hashes, feature-isolation verification,
and Rust 1.88/default tests and strict Clippy with the feature disabled and
enabled. It does not claim a new hardware-GPU run or hash the full transitive
dependency closure.

In this one local single-threaded parity run, the slowest 48³ reconstruction
reported `38.8 ms` inside the Rust query; its subprocess took up to `646 ms`
including raw file input, output and filesystem synchronization. Peak child
RSS across the campaign was approximately `52 MiB`. These are individual
local measurements, not a performance distribution or a GPU speed claim. Full
raw outputs and logs remain in the local ignored
`data/direct-flow-validation/periodic-pressure-rust-v1` directory.

The API is an experimental periodic diagnostic, not accepted general 3D flow,
fluid–structure interaction, patient-specific pressure or clinical validation.
