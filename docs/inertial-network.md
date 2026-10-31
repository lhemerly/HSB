# Inertial cavity with closed 0D/1D circulation

The experimental `elastic_cavity::inertial::network` path connects the dynamic
tetrahedral wall and its lumped compressible chamber to a vascular compartment
in an existing closed `Circulation`. A resistance sets flow between the two;
positive flow enters the cavity. For each pressure candidate, the code advances
the solid from the committed state and a cloned 0D/1D network with a constant
compensating source. A bounded secant solve matches the transfer to the
trapezoidal endpoint pressure difference. Network stages determine the vessel
and compartment exchanges and integrate the source-pressure work.

A joint trial is returned only after pressure, source-volume, combined inventory,
solid and interface-energy checks pass. Network steps and attempts from all
completed candidate advances share a budget. If a network advance itself fails,
the failure reports earlier completed work; the underlying API does not report
work consumed within that failed call. Cancellation, discarded trials and
failed convergence preserve the original solid and circulation. The caller
chooses exchange and network step sizes and may retry from that state.

The interface-energy residual combines solid and chamber energy changes,
stage-integrated network source work and coupling-resistor dissipation. It is
checked against a caller-specified absolute tolerance. The network's separate
vessel-energy result is diagnostic and includes unresolved numerical terms;
this interface check is not a complete global 0D/1D energy-conservation proof.

On the fixed synthetic 16-cell vessel case, 6, 12 and 24 outer steps over
0.012 s passed the declared gates. Against the 24-step same-solver trajectory,
terminal pressure differences normalized by 0.5 Pa were `3.10e-5` and
`6.21e-6`; wall-displacement differences normalized by `1e-6 m` were `9.26e-5`
and `1.86e-5`. These are sensitivity comparisons, not independent 1D accuracy
or an observed convergence order. The largest reconstructed combined-volume
residual was `5.43e-20 m³` and interface-energy residual `1.37e-17 J`; the
largest absolute cell flow was about `9.37e-9 m³/s`. The declared per-step
interface-energy limit was `1e-9 J`, so the observed scale is also reported
to make the margin clear.

An independent arithmetic audit reconstructed the solid update, endpoint
compartment pressures, transfer, storage and interface ledger. It trusts the
recorded stage-integrated source work and does not independently re-solve the
1D vessel trajectory. The [verification record](../../validation/inertial-network-verification-v1/verification.json)
checks selected source and binary hashes, process limits, saved cases and a
repeated audit; those sources do not cover the complete dependency closure.
The [initial preflight failure](../../validation/inertial-network-preflight-invalid-v1.json)
is retained: the first pressure inputs lay outside the vessel's subcritical
range, so the fixed benchmark used the previously admitted synthetic pressures.

The chamber is still a lumped compressible fluid with linearized volume. There
is no resolved 3D fluid momentum, moving-mesh flow, valve mechanics, active
contraction, anatomical calibration or clinical validation. Independent 1D
spatial accuracy, global network energy accounting and general 3D boundary
accuracy remain open.
