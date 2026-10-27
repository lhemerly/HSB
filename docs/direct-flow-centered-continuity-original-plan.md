# Centered flow with continuity-adjusted initial states

Fix this plan after the centered Vulkan grid comparison and before these runs.
The previous unadjusted original Beltrami initialization remains nonmonotone
even with the f64 discrete reference. Earlier exploratory CPU results suggested
that the continuity adjustment can change that behavior; those results selected
this case and are not independent acceptance evidence.

Use the original N=8,16,32 periodic Beltrami states at 0.05 s and N=16 with
twice and four times the nominal step counts. Starting from each exact archived
f32 initial population array, add the fixed continuity-only increment defined
in the [earlier experiment](direct-flow-initialization-experiment-plan.md). For
nominal N=8,16,32 require byte equality with that experiment's saved corrected
inputs. For N=16 at 2x and 4x calculate the same formula from the corresponding
archived seed, without tuning. These states have a small explicit compressible
velocity perturbation and differ from the original benchmark's initial state.

Run the unchanged centered CPU, centered hardware Vulkan and rounded-weight f64
reference executables from the completed centered grid campaign. Preserve input
hashes, outputs, device, process time, RSS and sampled device-wide VRAM. Apply
the same finite, density, Mach, mass and resource limits as the
[centered Vulkan plan](direct-flow-centered-vulkan-plan.md), and the same
per-case CPU/GPU/f64 pressure and velocity precision/parity gates. Evaluate
velocity error, gauge-free pressure error, discrete divergence, spatial
refinement and fixed-grid velocity sensitivity against the original frozen
Beltrami limits; report pressure sensitivity separately.

Independently reconstruct the inputs, outputs and metrics, check exact nominal
input matches and source/executable hashes. Report all successes and failures.
Even if every numerical check passes, this is an exploratory comparison on
already-observed cases with altered initial conditions; it does not change the
outcome of the original frozen benchmark or establish general 3D, anatomical,
coupled or clinical acceptance. No patient data or upload is involved.
