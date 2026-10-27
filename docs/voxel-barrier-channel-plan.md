# Internal barrier channel: fixed analytical benchmark

Test the opt-in D3Q19 fluid-fluid midpoint barriers as planar stationary walls
in an incompressible synthetic body-force-driven channel. A periodic lattice
of 4 × 2N × 4 cells contains two identical fluid layers, each N cells high.
Block every link crossing between layers at y=N-1/N and across the periodic
boundary y=2N-1/0, including D3Q19 diagonals. All cells are fluid; x and z
remain periodic. Barriers must be reciprocal and both y-plane transfer
observations must report zero. This is a body-force analogue of a pressure
gradient, not a prescribed pressure inlet or anatomical boundary.

Use H=1 m per layer, rho=1 kg/m³, viscosity=0.1 Pa·s, body acceleration
0.001 m/s², zero initial velocity and uniform density. Fix N=4, 8, 16;
spacing h=H/N; dt=h² seconds, T=12 s, and steps=12N². Independently compare
velocity at every cell center to the exact transient no-slip solution of
u_t=nu*u_yy+a, initially zero, with u(0,t)=u(H,t)=0. Compute 100 odd Fourier
terms in f64. Evaluate relative L2 velocity and cross-sectional flow error,
transverse velocity and layer symmetry. Add N=16, dt=h²/2, steps=24N² as a
fixed-grid timestep/relaxation check. Use CPU and hardware Vulkan with the
same inputs, and save all final centered populations and reconstructed fields.

Predeclared gates on both backends: all runs stable and committed; relative L2
velocity and flow errors on N=16 <= 2%; profile errors strictly decrease for
N=4,8,16; total mass drift <= 1e-4; both wall-plane transfers identically zero;
maximum cross-channel transverse velocity <= 1e-5 m/s; symmetry between layer
velocities <= 1e-5 m/s. On each paired run, CPU/Vulkan profile difference <=
1% of the analytical L2 norm and max population difference <= 1e-5; fixed-grid
CPU and Vulkan fine/half-dt velocity differences <= 2% of reference norm.
Do not relax gates after results. Run each process with 180 s and 6 GiB address
space budgets and 100 MiB per-file output; record failures. Report process wall
and peak RSS, GPU allocated buffers, setup/solve/readback/device timing, driver,
and actual test steps. No general 3D pressure, cut-cell wall, physiology or
clinical acceptance is implied.

Before execution validate a small synthetic grid's exact barrier bit patterns,
all periodic and diagonal crossings, observed zero transfer, and error against
an independent analytical implementation. Independently audit every saved
population, field, mass, barrier symmetry, velocity profile, error and gate from
frozen output, using separate Python f64 moment and Fourier computations.
Capture source snapshots, binary and input/output SHA-256 and two-toolchain
checks. Do not modify previous baseline or open reserved patient cases.
