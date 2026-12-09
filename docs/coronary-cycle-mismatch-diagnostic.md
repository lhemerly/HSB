# Coronary cycle-mismatch exploration

The previously observed [cycle-closure failure](coronary-cycle-closure.md) is
not explained by a simple uniform velocity-amplitude change. Across the full
volume, the final velocity L2 norm is 99.84% of the initial norm, but the
weighted cosine similarity is 0.894. Fitting one unconstrained multiplier of
the initial field to the final field gives 0.893 and still leaves a **44.69%**
residual relative to the initial norm. The fit is an explanatory calculation;
it does not modify the data or identify the cause of the mismatch.

To show spatial distribution, the [post-failure plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/coronary-cycle-mismatch-diagnostic-plan.md)
divided the full volume into four equal-volume groups ordered by Euclidean
distance from the inlet centroid. The groups are geometric shells, not
anatomical regions. Their local velocity differences relative to their own
initial norms were 37.5%, 45.0%, 50.8% and 48.9%, respectively. Their shares of
the total squared difference were 14.2%, 30.2%, 28.4% and 27.1%. Thus the
mismatch is not confined to a single one of these broad groups.

The saved 2,048-node sample was also searched over the last 21 frames, spanning
source steps 10920–11020. The best match to the initial sample was still step
11020, with a 23.62% sampled difference relative to the initial sample norm,
or 20.18% relative to the sample's cycle-wide RMS. This was a one-sided,
post-hoc search over previously observed frames; it does not rule out other phase
interpretations, validate timestamps or replace the fixed endpoint gate.

At the same endpoints the inlet-flow difference was zero at saved precision.
The outlet pressure vector changed by 0.339% relative to its initial absolute
norm, or 1.633% after separately removing each frame's outlet mean. Those
boundary observations and the small integrated port-flow differences do not
establish identical full boundary conditions or determine why interior velocity
changed.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-mismatch-audit.json) reconstructs
the field inner products and all four shell contributions directly from
individual tetrahedra instead of the node-weight assembly. It also checks all
21 phase candidates, the boundary calculations, source hashes and the earlier
failed-gate record. Analytical tests cover scaling, orthogonal changes, invalid
norms, quartile partitioning and phase-search bounds. The
[diagnostic record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-cycle-mismatch-diagnostic.json) retains
all measurements, selected hashes and resource use; raw shell membership is in
`data/coronary-healthy-validation/cycle-mismatch-v1`. The initial diagnostic
and audit took 1.35 s and 3.44 s, respectively, and each process reported about
672 MiB peak RSS. Hashes do not cover the complete dependency closure.

The 1% endpoint velocity and mean-free-pressure gates remain failed. This
exploration uses the same development case and observed fields, and cannot
establish the simulation's physical units, absolute timestamps, cause of the
mismatch, patient accuracy or clinical validity. The existing split and sealed
evaluation assets remain unchanged.
