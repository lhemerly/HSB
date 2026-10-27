# Reversed-flow, asymmetric-reservoir holdout

Fix this synthetic holdout before implementation and observation. It is a new
case, not independent patient data. The prior corrected-mode trial reused
observed symmetric cases and passed its pressure trend narrowly; retain the
prior legacy failure and the separate Beltrami failure. Use a 3.6 mm square
channel with reference density 1060 kg/m³, viscosity 0.004 Pa s, duration
0.12 s, initially zero velocity, linear pressure `0.3 + 140*(x−L/2)` Pa, and
positive gauge relative to zero. Thus flow is reversed from the prior cases.
Use vascular reservoir compliances `3.5e-7` and `7.5e-7 m³/Pa`, each unstressed
volume `1e-4 m³`; pressure and volume must agree with the endpoint pressures.
Let L=(N−1)H/N and use corrected collision. Set N=12/123 steps and N=24 at
492, 984 and 1968 steps. This varies timestep and relaxation jointly.

Independently freeze an incompressible 1D transverse-sine-mode channel/two-
reservoir reference before running the lattice. For odd m, use
`u'_m=-nu*(m*pi/H)^2*u_m + 4*(p_left-p_right)/(m*pi*rho*L)`,
`Q=H²*sum(2*u_m/(m*pi))`, and
`(p_left-p_right)'=-(1/C_left+1/C_right)*Q`. Recover each reservoir pressure
from its initial value and integrated flow, using its own compliance. Use 32
and 64 modes at 16,000 maximum RK4 steps, and 64 modes at 32,000. At quarter
phases compare pressure difference and both reservoir pressures at step time,
and flow at mid-step; require mode and timestep differences <=0.001 of the
initial pressure difference or maximum absolute fine-reference phase flow.
Hash inputs, code, outputs and preserve failures before starting the lattice.

At every lattice step retain the original positive-state, Mach <=0.15, pressure
roundtrip <=1e-5 Pa, probe difference <=1e-13 kg, collision-adjusted channel
mass <=1e-8, and global mass <=1e-9 relative to initial mass. Also require
absolute cumulative collision <=1e-8 of initial channel mass; report actual
uncorrected total mass drift. Compare both reservoir pressures, their difference
and both inward/outward flows to the frozen reference at four phases. Normalize
pressures by the initial pressure-difference magnitude and flows by peak phase
flow. Require N=24/492 maximum error <=0.1 in both pressure and flow, and its
maximum pressure and flow errors strictly less than N=12/123. At N=24 require
2x-to-4x final pressure-difference and outlet-flow changes <=0.02 of the same
normalizations and no greater than nominal-to-2x changes. Report sign of flow
and require both reference and the last lattice inlet/outlet flows reverse
relative to the previous positive-flow case. Save seed, source, binary, reference,
histories, hashes, failures and resource measurements. Require independent
reconstruction of mass/volume/pressure and convergence gates; each process
<=120 s and 2 GiB, campaign <=1800 s and output <=1 GiB. If a gate fails,
retain it and do not change thresholds. No GPU coupling, patient data, or
clinical/general 3D claims.
