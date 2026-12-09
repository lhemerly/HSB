# Translating ABC synthetic pressure challenge

A [predeclared](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/translated-abc-pressure-plan.md) analytical, unequal-amplitude,
translating three-component Beltrami flow passed all ten CPU and hardware Vulkan
run gates for the opt-in periodic Rust pressure diagnostic. This is another
synthetic case in the Beltrami family; it is not independent anatomical or
clinical validation. The diagnostic runs on the CPU in f64 after the lattice
state is read back. It does not replace the lattice equation-of-state pressure.

The relative L2 errors against the analytical final fields were:

| Backend | Grid | Velocity | Derived pressure | Lattice pressure |
| --- | --- | ---: | ---: | ---: |
| CPU | 12³ | 0.02410 | 0.05976 | 0.07813 |
| CPU | 24³ | 0.005980 | 0.014998 | 0.02205 |
| CPU | 48³ | 0.001474 | 0.003709 | 0.01825 |
| Vulkan | 12³ | 0.02410 | 0.05975 | 0.07822 |
| Vulkan | 24³ | 0.005976 | 0.014989 | 0.02214 |
| Vulkan | 48³ | 0.001484 | 0.003733 | 0.01818 |

At 24³, the derived-pressure differences normalized by analytical pressure
were 0.000511 and 0.0000876 on CPU and 0.000497 and 0.000135 on Vulkan
for nominal-to-2× and 2×-to-4× time-step counts, respectively. The comparable
lattice-pressure differences were 0.0327 and 0.1265 on CPU and 0.0327 and
0.1267 on Vulkan. The latter were reported, not gated, and show why the
separate derived field cannot be presented as a fix for lattice pressure.
CPU/Vulkan inputs matched bit-for-bit; the largest velocity and derived-pressure
pair differences were 0.0000951 and 0.0000449, respectively. Maximum Mach was
0.0676, mass drift 0.0000187, projected divergence 2.56e-19, Poisson residual
1.01e-13 and projection change 0.000169 across the runs.

The 48³ CPU run took 2.685 s wall time and its CPU diagnostic took 0.041 s.
The 48³ Radeon RX 6600 XT Vulkan run took 0.296 s wall time, including device
setup, solve, readback and a 0.039 s CPU diagnostic. These are single local
measurements, not general performance claims. Maximum measured process RSS was
128.8 MiB; minimum sampled device-wide VRAM headroom was 7.23 GiB. The entire
campaign took 4.80 s.

The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/translated-abc-pressure-results.json) retain all gates,
run commands, source hashes, resources, and saved artifact hashes; the raw
artifacts and executable are under `data/direct-flow-validation/translated-abc-pressure-v2`.
The first snapshot attempt stopped before any simulation due to an absolute-path
copy error and remains at `translated-abc-pressure-v1`. The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/translated-abc-pressure-audit-v2.json)
reconstructs density and velocity from saved populations, checks analytical
errors and matched backend differences, verifies source and artifact hashes, and
checks 12³ fields against direct DFT. Direct pressure differences normalized by
the analytical norm were below 6.5e-15. The result snapshot contains the source
used by the run; afterward the example's `println!` format was changed solely
to satisfy strict Clippy, a drift verified explicitly by the audit. Snapshot
hashes cover selected sources, not the full dependency closure.

The earlier original Beltrami and mixed-flow failed gates remain failures.
This test has periodic boundaries and a known analytical flow; it establishes
neither pressure boundary handling nor general 3D solver, coupling, FSI,
anatomical or clinical acceptance.
