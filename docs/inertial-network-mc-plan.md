# Monotonized-central network-flux experiment

The fixed minmod experiment improved midpoint flow but failed both endpoint
spatial-sensitivity differences. Its largest endpoint errors occur at 0.045 s,
shortly before the one-way wave arrival at approximately 0.0460 s. Test the
hypothesis that reducing numerical smearing of smooth monotone slopes improves
that measurement: implement a separate opt-in monotonized-central (MC) slope
limiter with the same conservative Rusanov flux, SSPRK2 stages, synchronous
boundary mass fluxes, reconstructed-state CFL, validity checks and transactional
semantics as the existing minmod method. Keep both prior schemes unchanged,
and bind the chosen scheme in the closed checkpoint layout. Component-wise
limiting does not imply total-variation diminishing behavior for the nonlinear
system or global positivity; reject invalid states.

Before observing this variant, use the same 0.060 s fixture, 24 outer steps,
0.000025 s maximum network substep, 128/256/512 cells, phase times, reference,
scales and scientific gates as the minmod experiment. Include both prior
MacCormack and minmod error tables, original failing verdicts, and 0.045 s
endpoint errors. Require each pressure, port-flow, midpoint-flow and wall error
<=0.05; strictly decreasing port and midpoint maximum errors; both adjacent
port and midpoint phase differences <=0.01 and nonincreasing; the original
pressure, source, inventory, interface-energy and positivity checks; and
midpoint transition. Report any failed gates without adjustment. Test
conservation, smooth-wave refinement, checkpoint/restart and rollback,
reconstruction and invalid inputs. This is an exploratory comparison on a
previously observed synthetic case, not independent model selection, general
nonlinear or clinical validation; use the same 120 s/2 GiB/256 MiB process
limits and preserve all outcomes.
