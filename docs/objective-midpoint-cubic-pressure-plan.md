# Coupled midpoint pressure estimates under a cubic ramp

This prospective synthetic experiment challenges the three-stage pressure
estimate on the existing nonmatching curved-interface Stokes/structure fixture
with a new pressure history. Freeze this plan, test, auditor and source snapshot
before the run. It does not change solver state, select an estimator for
production, or replace the earlier failed gates.

Start from rest and advance to 0.01 s with 4, 8 and 16 equal steps. Prescribe
the same endpoint pressure on both ports, `p(t) = 0.2 * (t/0.01)^3` Pa.
The existing midpoint coupling interpolates the two supplied endpoint
tractions; it does not sample the cubic pressure at the exact midpoint. Retain
the earlier fixed mesh, solver tolerances, displacement and interface limits,
relaxation and 30-iteration bound. Run absolute pressure-iterate limits of
1e-8, 1e-9 and 1e-11 Pa. At the final step of each tightest trajectory,
also run the 1e-8 and 1e-9 trials from the same prior state and discard them.
Record all completed and partial cases, observations, endpoint and directly
observed midpoint pressures, and all existing diagnostics.

For each completed trajectory, compare the final recursive pressure, the
two-stage linear estimate and the three-stage quadratic estimate computed
from the directly recorded stages. Pressure node identities and gauge remain
fixed in this fixture; node coordinates can move with the mesh. For each
estimate and pressure profile, report `||p4-p8||`, `||p8-p16||` and their
ratio; the exploratory refinement indicator requires a nonzero first
difference and ratio at most 0.8. For each adjacent tolerance profile, report
the 16-step difference and compare it with one quarter of the looser profile's
8-to-16-step difference. Also report velocity, displacement and structural
velocity refinement and sensitivity using their unchanged endpoint values.

An independent auditor must check input identities, exact time and pressure
schedule, endpoint/stage reconstruction, finite values, iteration observations,
configured limits, the two estimator formulae, all norms and gate decisions.
A failed solve, missing record, malformed output or failed audit is a failed
experiment; it must not be converted into a pass. Fixed-profile agreement is
not an exact pressure reference. These exploratory indicators concern one
synthetic history and do not establish general moving-mesh or FSI accuracy,
anatomical validity, or clinical use.
