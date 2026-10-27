# N=16 pressure-fraction bound sensitivity

The N=16 timestep sensitivity persists in the matched f64 replay. Test how
much it depends on the fractional pressure extrapolation by holding the
previously observed shifted-angle geometry, masks, node choices, physical
parameters, initial states, cap pressures and step counts fixed. Compare the
archived floor-0.25 path with two new matched controls: effective fraction
max(true_alpha,0.5) (at most 2x pressure extrapolation), and effective fraction
1.0 (the previously implemented uniform ghost pressure). N=16 uses 363, 726,
and 1452 steps for 1x, 2x and 4x respectively, on CPU and Vulkan. A uniform
1x case already exists and must reproduce its saved topology and population
arrays bit for bit on each backend. This is a diagnostic of pressure-boundary
choice, not a new independent holdout or general validity claim.

Before observation apply the prior fixed-grid sensitivity gate independently to
each policy and backend: 1x-to-2x and 2x-to-4x central-region velocity L2
differences <=2% of the analytical velocity norm, and the latter difference
no larger than the former. Report analytical pressure/velocity/flow errors
and mean-free pressure changes without adding new accuracy thresholds; report
how many fractions are clamped at each floor. Require Mach <=0.15, storage-aware
mass residual <=1e-8, and unchanged CPU/Vulkan population, velocity, pressure
and per-step ledger gates. Preserve the original failed floor-0.25 study; no
new policy will be adopted or use the anatomical source mapper based on these
observations.

Independently reconstruct the same shifted geometry and node choices, exact
true/effective fractions, topology, seed, fractional f64 first step, second-step
ledger and final fields; verify all three archived baseline states and their
run/audit hashes. Record CPU/Vulkan parity, all gate outcomes, source snapshots,
resource use and failures. Use <=180 s and 2 GiB RSS/process, <=128 MiB GPU
buffers, >=1 GiB VRAM headroom, <=100 MiB/file, <=1 GiB output and <=1800 s
campaign. N=16 only; timestep changes also change BGK relaxation and this is
not a measured pure temporal order or an anatomical or clinical validation.
