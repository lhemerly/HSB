# Adaptive periodic initializer on the archived translating ABC field

Test the unchanged density-relaxed adaptive initializer on the already
observed translating unequal-amplitude ABC field from the prior pressure
challenge. This field includes a nonzero uniform drift and was not part of the
initializer's previous Beltrami/mixed comparisons; its prior solver results are
already known, so this is not an independent held-out physical case. Use the
exact frozen initial f32 populations at 12³/41, 24³/164, 48³/653 and
24³/328, 24³/656, T=0.04 s, H=0.004 m, rho=1060 kg/m³ and mu=0.004 Pa s.
Use archived input hashes and analytical translating ABC velocity and mean-free
pressure without fitting. Compare equilibrium and adaptive-relaxed seeds using
legacy centered voxel collision on CPU and hardware Vulkan; do not combine the
unvalidated correction or overwrite previous data.

For every seed run the original initializer's one-iteration preflight, verify it
against the independent f64 stream/collision/projection implementation to
1e-12 absolute, then run the adaptive criterion from its unchanged plan (two
consecutive 32-step checkpoint ratios <=1e-5, otherwise fixed fallback at
2*N*N). Independently check saved checkpoint ratios and stopping decision,
finite positive populations, relative mean mass <=1e-12, velocity preservation
before rounding <=1e-12 and after <=2e-7 in lattice units. A rejected seed
must not run as an accepted solver candidate.

Report velocity relative error normalized by the analytical **fluctuating**
velocity norm (after subtracting the constant drift) to avoid obscuring error
with the uniform background. For each variant/backend, require finite positive
populations and density, Mach <=0.15, relative mass drift <=0.002, 48³ velocity
error <=0.01, lattice-pressure error <=0.05 and centered-difference divergence
<=0.05; velocity and lattice-pressure error must decrease at 12→24→48. On N=24
require the 2×→4× velocity and pressure changes, normalized by the respective
reference norms, to be <=0.02 and <=0.05 respectively, and no larger than the
nominal→2× change. Changing steps also changes relaxation, so this is not a
temporal order claim. Require the relaxed candidate's 48³ pressure error to be
no worse than its matched equilibrium control. For every paired case require
CPU/Vulkan identical seed bytes, velocity difference <=0.005 of the fluctuating
velocity norm and <=1e-4 m/s componentwise, and pressure difference <=0.01 of
the analytical pressure norm. The control may pass or fail; report each gate.

Before trials, independently verify the analytical field's curl, divergence,
momentum identities and pressure against the prior source/contract hashes.
Afterward reconstruct all fields and seed moments from saved populations,
check hashes, convergence ratios and analytical metrics; retain any failed or
partial runs. Each process is capped at 120 s and 2 GiB RSS; GPU buffers <=128
MiB and sampled device-wide headroom >=1 GiB. Campaign <=1800 s and output
<=1 GiB. Record CPU initialization time separately from solver/device time.
This remains a periodic synthetic test; it does not resolve the original
Beltrami or prior mixed-field failed gates, validate patient anatomy, general
boundaries, pressure ports, FSI or clinical use. No upload is performed.
