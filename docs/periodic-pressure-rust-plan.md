# Bounded Rust periodic pressure reconstruction

Implement the previously audited velocity-to-pressure calculation as an
explicitly opt-in CPU research API in `hemo-solver-3d`, not as a replacement
for lattice density pressure and not as a clinical or anatomical solver.
Use a pinned optional RustFFT dependency, three-dimensional f64 FFTs, a
periodic cubic cell-centered SI velocity field, explicit positive density and
box length, Helmholtz projection, strict two-thirds mode filtering and the
same mean-free incompressible momentum-flux Poisson equation as the Python
prototype. Return the projected velocity, mean-free pressure and diagnostics
for spectral divergence, Poisson residual, velocity change and imaginary
roundoff. Use `MAX_CELLS` and checked dimensions, reject nonfinite or invalid
inputs and intermediate overflow, and poll cooperative cancellation during
transforms. Default builds must not activate the optional dependency.

Add an explicitly named method on the existing D3Q19 state that obtains its
own SI fields and applies this operation only for cubic, fully periodic
configurations. Reject wall-bounded/noncubic cases. The method is a pure query:
it does not mutate state, change accepted physics, replace fields, infer
boundaries or claim that weakly compressible pressure equals incompressible
pressure. Supply a direct field API for separately sourced periodic data.
Return failure instead of a plausible result on cancellation or invalid input.

Before interpreting accuracy, test constant/zero flow, exact analytic
Taylor–Green and Beltrami pressure, odd and even grids, filtering, periodic
state admission, cancellation, overflow, bad dimensions and input values.
Run a separate Rust executable against all ten archived Beltrami and all 20
archived mixed CPU/Vulkan velocity files from the previous Python diagnostics,
checking input and expected-output hashes. Compare each Rust pressure to the
frozen Python result using the corresponding analytical or spectral-reference
pressure norm, and each projected velocity using the corresponding reference
velocity norm. Require both maximum normalized differences <=1e-9; report
Poisson residual, divergence, pressure mean and resource use. The Python result
is an implementation-parity reference, not independent clinical accuracy.
Reproduce original failed-gate evidence without changing it. Run focused 3D
solver tests and strict Clippy with the feature disabled and enabled on Rust
1.88 and the installed default; pin sources, lockfile, commands and logs.
Record all errors and failures; do not relax these gates after observing results.
