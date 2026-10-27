# Scaled synthetic mapped-port follow-up

The first mapped-cube hardware comparison used a 1 m cube, 0.25 m spacing,
0.02 s timestep, density 1,000 kg/m³, viscosity 1 Pa s, and +/-100 Pa port
pressures. Its predeclared absolute transfer-difference limit of 1e-11 kg failed:
at the second step, port 2 differed by 5.43e-10 kg (CPU -0.0666651153 kg,
Vulkan -0.0666651158 kg). Preserve that failed result and its original limits.
The discrepancy is small relative to that transfer but its cause has not been
independently isolated; do not relabel the original gate as passed.

As a separately declared synthetic case, use the same unit-cube topology scaled
to a 0.004 m side, 0.001 m spacing, 0.0088 s timestep, density 1,060 kg/m³,
viscosity 0.004 Pa s, and +/-0.01 Pa port pressures. Preserve the same strict
mapping rule, eight steps, two collision modes, and unchanged predeclared
absolute CPU/GPU parity, mass ledger and resource gates. Independently
reconstruct mapping, link transfers, collision and mass from saved populations.
This is a separate example, not a repair or a numerical explanation of the
failed 1 m case. Do not treat either case as anatomical or clinical validation.
