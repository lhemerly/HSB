# Translating unequal-amplitude Beltrami pressure challenge

Test the opt-in periodic Rust pressure diagnostic on a newly specified
analytical three-dimensional flow, not on the fields used to build it. This is
a synthetic member of the Beltrami family, not independent anatomy or clinical
validation. The original Beltrami and mixed-flow failed gates remain unchanged.

Use a periodic cube of side `H=0.004 m`, density `1060 kg/m³`, dynamic viscosity
`0.004 Pa s`, wave number `k=2*pi/H`, drift `U=(0.003,-0.002,0.001) m/s`,
and unequal amplitudes `(a,b,c)=(0.003,0.004,0.005) m/s`. At time `t`, with
`(X,Y,Z)=k*((x,y,z)-U*t)`, define

```text
B = exp(-nu*k²*t) * (a*sin(Z)+c*cos(Y), b*sin(X)+a*cos(Z), c*sin(Y)+b*cos(X))
u = U+B
p = -rho/2 * (|B|² - mean(|B|²))
```

The Beltrami field is solenoidal, has curl `k*B` and Laplacian `-k²*B`;
translation gives `partial_t B = -U·grad B - nu*k²*B`. Thus its nonlinear
momentum equation is balanced by the stated pressure. Independently verify
these identities on sampled points and verify the pressure diagnostic against
the analytical field before considering lattice runs.

Run the existing D3Q19 CPU and actual hardware Vulkan paths, followed by the
Rust f64 CPU diagnostic on the accepted lattice state, at `T=0.04 s` and grids
12³, 24³, 48³. Use `steps=ceil(T*nu/(h²/30))` and at N=24 also 2×/4× steps.
Initialize the lattice density from the analytical mean-free pressure through
the standard lattice equation of state, with the exact velocity above. Save
initial populations, initial and final SI fields, final populations, projected
velocity and derived pressure. Record lattice pressure from final density
separately. No reference field is supplied to the pressure diagnostic after
initialization.

Predeclared gates: all 10 runs complete with positive density and finite populations, velocities
and pressures, lattice Mach <=0.15, relative mass drift <=0.002, process <=120 s and <=2 GiB peak RSS,
GPU allocated buffers <=128 MiB and >=1 GiB observed device-wide headroom.
For both CPU and Vulkan, velocity and derived-pressure errors relative to the
analytical final fields must decrease on each grid refinement; at 48³ velocity
error <=0.01 and derived pressure error <=0.05. At 24³ the derived-pressure
nominal-to-2× and 2×-to-4× output differences normalized by analytical
pressure must have the second <=0.02 and <= the first. Check each diagnostic's
Poisson residual and normalized projected divergence <=1e-10 and projection
change <=0.01. CPU/Vulkan initial populations must match bit-for-bit, final
velocity relative difference <=0.005 and derived-pressure difference <=0.005
of the analytical pressure norm for every matched run. Record, but do not
gate or replace, lattice equation-of-state pressure errors and sensitivity.

Independently audit raw input/output hashes, analytical fields, state moments,
metric calculations and direct-DFT pressure reconstruction on the 12³ runs.
Retain failed/partial runs, resource records, commands, source and binary hashes.
No solver pressure acceptance or pressure-boundary capability is implied.
