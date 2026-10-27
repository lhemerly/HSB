# Pressure-channel initialization and coupling follow-up

Predeclare this follow-up after the archived coupling campaign failed to
initialize its 16³/1452-step case. Preserve that failure and all thresholds.
The frozen seed's boundary pressure error is approximately +17.34 µPa, close
to the pressure equivalent of the f32 D3Q19 weight-sum offset; this is a
measured initialization issue, not an established explanation of any later
coupling behavior. No claim is made about the original Beltrami failure.

Correct `PressureChannelState::initialize` for its documented density-ratio
contract: build its existing f32 equilibrium, evaluate the represented density
using the same f64 sum of centered populations plus stored f32 weights as its
field observation, and add the remaining density discrepancy to the zero-velocity
rest population. This does not change momentum, the pressure gauge, or the
collision/boundary algorithms; f32 rounding still limits accuracy. Validate
positive finite populations through the existing constructor. Test zero and
nonzero velocities, reference density, both sides of unity, and a representative
high pressure-scale configuration. Confirm pressure and velocity against the
requested fields and retain invalid-input checks. Frozen archived population
replays continue using `from_shifted` and remain unchanged.

Run the same five synthetic coupled cases, reference, material parameters,
physical initial pressures and zero initial velocity as the original plan, but
create their initial states with the corrected public initializer. Before each
run record the requested and observed initial fields and require pressure
roundtrip <= 1e-5 Pa and physical velocity <= 1e-12 m/s on all nodes. Preserve
the initial populations and all original step, conservation, resource,
refinement and sensitivity checks unchanged. Save input/source/binary hashes,
the reference hash, histories and failed runs. Compare the four previously
completed cases with the archived results, and report the new fifth case and
the predeclared joint refinement and timestep-sensitivity gates separately.
The previous failure must remain reported even if this follow-up passes.

Independently audit the archived reference by comparison with a separately
computed matrix-exponential solution of the same finite-mode linear system;
check all coupled samples, not only final values. Audit the numerical ledgers
from saved data rather than relying only on the campaign verdict. The case is
idealized, CPU-only and not general 3D/0D/1D validation. Defer clinical use,
moving interfaces and public or patient data.
