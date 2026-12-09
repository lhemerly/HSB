# Pressure-reanchored relaxed initialization

A one-shot projection that restores the original seed's local density and
momentum after adaptive relaxation substantially reduced pressure error in the
previously observed translating and zero-drift ABC cases. The candidate
**failed the fixed comparison overall**: its fine-grid pressure remained worse
than the matched equilibrium control on both CPU and hardware Vulkan.

The [predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reanchored-relaxed-initializer-plan.md) restores
moments of the stored original populations using exact rational D3Q19 weights,
then rounds once to f32. It applies no fitted pressure scale or analytical
pressure input. The result retains the portion of the relaxed population
structure not removed by that projection. It is distinct from the earlier
repeatedly constrained initializer, which failed its own Beltrami pressure
check; neither result changes that frozen failure.

At 48³, CPU errors against the analytical fields were:

| Field and seed | Velocity error | Lattice-pressure error |
| --- | ---: | ---: |
| Translating, equilibrium control | 0.189% | 0.500% |
| Translating, unanchored relaxed | 0.052% | 6.184% |
| Translating, reanchored | 0.051% | **0.543%** |
| Zero drift, equilibrium control | 0.189% | 0.497% |
| Zero drift, unanchored relaxed | 0.052% | 4.428% |
| Zero drift, reanchored | 0.052% | **0.539%** |

Velocity errors use the analytical fluctuating-velocity norm; pressure is
mean-free lattice equation-of-state pressure. The reanchored candidate passes
the fixed velocity and pressure refinement, individual fine-accuracy,
timestep-sensitivity, mass, Mach and CPU/Vulkan parity checks for the declared
cases. It fails the separate fine-pressure-no-worse-than-equilibrium requirement
in both fields and on both backends. The numerical difference is small, but the
threshold was fixed before the run and has not been changed. This outcome is
not a claim of general initializer acceptance.

All eight projected seeds passed the fixed positivity and moment checks. The
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reanchored-relaxed-audit.json) reproduced
all projected f32 bytes and checked f64 populations, initial moments, final
fields, analytical errors and the frozen comparison outputs. Maximum f64
projection discrepancy was `2.23e-16`; maximum local moment discrepancy was
`7.78e-16` before rounding and `2.61e-8` afterward. The output differs from the
original equilibrium seed in non-moment population degrees of freedom; it does
not preserve every individual higher-order moment unchanged. Input tests reject
truncated, oversized, nonfinite and nonpositive populations and verify source
files remain unchanged. Reads are bounded by the declared grid size.

The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reanchored-relaxed-results.json) retains the
eight seed preparations, 16 CPU/Vulkan runs, prior-run bindings, gates,
resource limits and hashes. After adding bounded input reads and finite-moment
checks, all 80 saved numerical arrays reproduced the earlier attempt bit for
bit. The final campaign took 10.03 s; the 48³ projection process took about
0.11 s, **in addition to** the previously measured 17.38 s translating or
13.03 s zero-drift adaptive initialization. The 48³ translating CPU solver
process took 3.56 s, and the Radeon RX 6600 XT Vulkan process 0.318 s with
25,657,752 bytes of explicit GPU buffers. These are separate single-run
measurements, not an end-to-end GPU speedup. Peak sampled device-wide VRAM was
about 779 MiB and can include other workloads or miss short peaks. Raw prior
seeds, candidate outputs, executables and both attempts remain local under
`data/direct-flow-validation/pressure-reanchored-relaxed-*`; selected source
hashes do not cover the full dependency closure.

The example and focused solver tests pass Rust 1.88 and 1.95 checks and strict
Clippy; the Rust 1.88 workspace check passes. These already observed periodic
fields are not independent anatomical validation. The original direct-solver
Beltrami failure, general pressure and boundary accuracy, FSI, patient and
clinical validation remain open; this candidate is not adopted.
