# Read-only voxel pressure and lattice-link transfer observations

This plan is fixed before implementation and verification. Add pure, read-only
observations to the reusable voxel research adapter; do not connect it to 0D/1D
circulation or treat a periodic section as an anatomical boundary port.

Expose cell-centered equation-of-state pressure with an explicit gauge: either
zero mean over fluid cells or zero at a caller-supplied positive reference
density in kg/m³. Use `p = (h/dt)^2 (rho-rho_reference)/3`, f64 reconstruction,
SI units, and `None` for solid cells. Report the actual reference density and
reject nonfinite gauges, conversion scales or results. This is lattice relative
pressure, not an independently prescribed or validated physical boundary
pressure. Switching gauges changes pressure by a spatial constant only.

For an axis and the index of the cell layer immediately before a periodic grid
plane, expose the mass moved across the plane by the **next lattice streaming
operation**. Sum each post-collision population on a fluid-to-fluid link that
crosses the plane, with a positive sign along the chosen positive axis and a
negative sign for the opposite direction. Diagonal links must reach the actual
transversely shifted neighbor; fluid-to-solid reflections do not cross. Treat the
last-to-first layer as a periodic plane. Allow either orientation, report link
and blocked-link counts, physical time, kg transferred per step, kg/s, and a
nominal m³/s obtained only by dividing by the fixed reference density. Individual
populations can be negative, so directional sums are algebraic quantities. This
is not a measured anatomical port flow, pressure power, energy balance, or a
complete compressible volume flux.

Predeclared checks use saved irregular 3D-mask, Taylor–Green and circular-tube
states, each followed by one CPU and one hardware-Vulkan trial from identical
input. Compare every plane and gauge to independently reconstructed f64
populations and scalar link enumeration. Require pressure differences <=
`1e-9 Pa + 1e-10*max(|p_reference|)` and transfer differences <=
`1e-20 kg + 1e-10*max(|transfer_reference|)`. Opposite normals must reverse
transfer, and invalid indices and gauges must reject without mutation. For
every axis check a non-wrapping slab: change in slab mass equals the two
boundary transfers plus the independently computed local collision mass
change, within `1e-12 kg + 1e-10*slab_mass`. The collision term is reported
explicitly; rounded weights and f32 arithmetic mean it must not be silently
assumed to be zero. Verify solid-link exclusion and periodic wrap with a mask
that varies in x, y and z. Preserve observations on both pre-trial and trial
states, source and data hashes, resource measurements and failures.

Use the existing 120 s/run, 2 GiB RSS, 128 MiB explicit GPU buffers, 1 GiB
sampled device-wide VRAM headroom, 1800 s campaign and 1 GiB output budgets.
These tests are numerical bookkeeping checks only. They do not establish the
accuracy of the original failed Beltrami case, an accepted pressure boundary,
port coupling, pressure-flow power, clinical validity or general CFD. Synthetic
data only; no upload or publication.
