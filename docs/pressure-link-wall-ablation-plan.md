# Wall-interpolation ablation for the link closure

Use the four verified, regenerated CPU development fixtures and the unchanged
link-closure code. In one controlled arm replace the interpolated reflected
population on each wall-first link by the existing local opposite post-collision
population (halfway bounceback). Retain link-wise cap treatment, both rest
adjustments, timesteps, topology, source pressures, reference and all validity
stops. The wall-rest correction remains active, but its source is zero for the
halfway arm because this is the original reflected stencil.

Run the unchanged and ablated arms on N=8 1x and N=16 1x/2x/4x, from identical
initial data. Check the unchanged arm's metrics against the published audit.
For both arms record completion, positivity/Mach stops, transverse, velocity,
pressure, per-port flow, ledger and N=16 timestep sensitivity. Do not loosen
any threshold or promote either arm. Each run is bounded to 180 seconds; retain
source snapshots, input identities, reports, compressed terminal states and
logs. The test uses one BLAS thread.

This changes the effective position of the wall as well as the interpolation
rule. It can establish sensitivity to this combined change on these reused
synthetic cases; it cannot attribute the error uniquely to wall interpolation,
prove boundary accuracy or establish anatomical, GPU or clinical validity.
