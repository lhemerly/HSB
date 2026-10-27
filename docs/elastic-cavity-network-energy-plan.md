# Synthetic cavity/0D/1D energy diagnostic: fixed plan

The coupled cavity/network path lacks a complete energy ledger. Before changing
its numerical method, measure an approximate continuum energy balance using
actual coupled trajectories and an independent arithmetic audit. Use the
synthetic 128-cell case over 0.08 s with the same wall and vessel parameters,
initial pressures [0.069,0.531] Pa and cavity pressure 0.1 Pa. Set maximum
inner network step 0.000125 s, pressure bracket [0,0.5] Pa and pressure search
tolerance 1e-9 Pa; exchange steps are 0.005, 0.0025, 0.00125 and 0.000625 s.
Save all outer endpoint states, all cells, instantaneous vessel port states,
cavity work reports, error details and network counts. Do not change existing
frozen histories.

Independently reconstruct wall energy as `0.5*Cw*pc²`, compartment energy as
`0.5*C0*p0² + 0.5*C1*p1²`, vessel kinetic energy as
`sum(dx*rho*q²/(2*A))` and vessel elastic energy using the exact tube law.
For `x=sqrt(A/A0)-1`, its potential relative to reference area is
`A0*(pref*(2*x+x²)+K*(x²+2*x³/3))` per unit length. The absolute reference
pressure is included. Reconstruct instantaneous resistive power for the direct
0D, cavity and port resistors, and distributed viscous power as
`sum(dx*8*pi*mu*q²/A²)`. For each port separately account for signed outgoing
kinetic-energy flux `0.5*rho*q_out³/A_port²`, with `A_port` recovered from the
tube law. It is a transport term and may be negative, not resistor heat.
Integrate power by trapezoids between recorded outer endpoints. Check all
input shapes, finite values, port pressure/resistance laws, cavity reports,
clock and combined volume; also record exact per-step cavity resistor loss and
wall backward-Euler dissipation separately.

Report `E_final-E_initial + integral(resistive+viscous+port kinetic flux)`
as a signed unresolved residual normalized by the initial stored energy. This
includes unobserved within-step power variation, numerical dissipation,
partitioned exchange defects and quadrature error; it is not a conservation
proof or an established numerical-dissipation term. Require initial positive
energy, net stored-energy decrease, finite nonnegative resistor/viscous powers,
maximum volume discrepancy under 1e-12 m³, and absolute normalized residual
below 0.01 at each resolution. Require the finest residual magnitude to be
less than the coarsest. Record the actual full sequence even if nonmonotone,
and preserve any failed gate. Check power formulas and sign using independent
analytical unit cases, and test that altered port/energy data cannot pass the
audit. No clinical claim, general energy guarantee or 3D FSI is implied.
