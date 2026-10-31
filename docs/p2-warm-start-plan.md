# P2 sparse-solve warm-start experiment

Full-pipe FSI iterations repeatedly solve closely related fluid systems, but
the current sparse solver starts GMRES from zero on every solve. Add an
explicit, opt-in initial guess for a P2 backward-Euler ALE Stokes solve and
test whether a preceding iterate can reduce sparse iterations. Keep the same
row scaling, constraints, ILU factorization, work budget, true-residual and
fluid acceptance checks. An initial guess is a numerical hint only; reject
wrong lengths and nonfinite values. It must not mutate an old fluid state or
change the accepted solution beyond the configured algebraic tolerance.

First test the sparse solver on a known system with a zero guess, an exact
guess, malformed guesses and cancellation. Then compare cold and warm P2 ALE
Stokes solutions on a bounded pressure-driven mesh, including geometry and
boundary data changes, and verify matching fields and residual gates. Report
the actual iteration counts rather than assuming a speedup. The feature is
experimental; these tests do not establish general performance or FSI accuracy.

After the standalone ALE test, add an opt-in finite-strain matching-interface
FSI variant that reuses the preceding coupling iterate in the next linear
solve. Restrict it to backward-Euler Stokes until other modes are separately
validated. Compare its fields and accepted energy ledger with a cold run on
the existing bounded synthetic fixture, record per-iteration sparse counts,
and reject unsupported midpoint use. It must not change the legacy default
or any FSI acceptance gate. This follow-up was selected after observing the
standalone test result and is not a blinded performance experiment.
