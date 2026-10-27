# Compact-fluid Vulkan adapter: fixed implementation and verification plan

Add an explicit hardware-Vulkan backend for the experimental compact-fluid
D3Q19 CPU state. It must use the exact same validated compact pull-source map,
periodic and reflected links, optional reciprocal barriers, force, collision
modes, work limits, committed-state immutability and trial/commit acceptance.
There is no software-device fallback, anatomical inlet/outlet or moving wall.
A trial uses distinct state buffers, checks diagnostics after chunks of at most
64 steps, checks device loss, bounds all explicit GPU buffers to 128 MiB, and
reports uncommitted progress on cancellation or failure. Cancellation may wait
for a submitted chunk. Preserve the existing dense and sparse CPU behavior.

Verify on actual hardware against compact CPU and, where size permits, the
existing dense CPU/Vulkan paths. Synthetic fixtures must include all-fluid and
nonuniform solid masks, periodic wrapping, reciprocal barriers, zero and nonzero
force, both collision modes, nonuniform populations, one and multiple steps,
split trials, rejection, cancellation, resource bounds, concurrent-use/device
failure handling and committed-state preservation. For each compared output
require maximum absolute population difference <=1e-7, maximum physical
velocity component difference <=1e-7 m/s and maximum pressure difference
<=0.1 Pa. These are absolute software-parity gates, not an independent physical
accuracy claim. Keep all failures and do not loosen thresholds post hoc.

On the already observed 192³ public development mask, use the saved 59
reciprocal blocked links and run both collision modes at zero-start with an
explicit constant x-acceleration of 0.001 m/s² for 8 steps. Compare CPU and
hardware Vulkan at identical settings against the above population/field gates,
require finite values, Mach <=0.15 and relative net mass drift <=1e-4, and
require each backend's 3+5-step split to reproduce its 8-step populations bit
for bit. This exercises nonzero flow but does not represent a measured patient
or validate an anatomical boundary. Preserve exact inputs, outputs, logs,
versions, CPU and GPU timings, explicit allocated buffers, process RSS, sampled
device-wide VRAM, hashes and independent checks. Source units, timestamps and
port sampling remain unverified. No real-time or 85 ms claim follows from this
short case.

Audit all compact source indices and barrier bits against the already audited
mask, reconstruct GPU/CPU fields from saved populations independently, and
recompute every numerical gate. For the fixed synthetic preflight, compare the
first step to an independently computed f64 stream/collision reference. Enforce
per-process <=180 s, <=2 GiB process RSS, <=128 MiB explicit GPU buffers,
>=1 GiB device-wide VRAM headroom, <=100 MiB per output file, <=1 GiB total
output and <=1800 s campaign time. Record hardware identity and absent timestamp
queries. Device-wide samples can include other workloads and miss short peaks;
retain failures and leave data local. This is not general 3D, FSI, anatomical
or clinical validation.
