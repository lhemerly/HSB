# Specification coverage and acceptance tracker

The November 2 [delivery assessment](delivery-plan.md) separates current runnable
features from the full specification. The [circulation workbench](circulation-workbench.md)
collects existing native 0D/1D runs and reports into one synthetic experiment set;
it does not add cross-model coupling or medical validation. The detailed research
history below is not a feature-release acceptance claim. A subsequent
[native svMultiPhysics runner](svmultiphysics-native-pipe.md) executes the pinned
five-step external FSI case. The image-based attempt fails, but a subsequent
[source-matched build](svmultiphysics-source-build.md) passes unchanged geometry,
field and output-time gates. This bounded regression is distinct from general
3D acceptance, a matched Heart comparison and medical validation.

A [native static-solid adapter](native-solid.md) now runs supplied tetrahedral
volumes with explicit SI material/load data and fixed boundary directions through
svMultiPhysics. It produces retained outputs and an offline deformation view.
Five affine controls pass independent displacement, reconstructed stress, energy
and force gates. This does not accept general spatial convergence, native full-stress
recovery, dynamics, nonlinear cardiac tissue or anatomical/medical use; browser
visual review also remains open.

The subsequent [image-derived passive finite-strain extension](native-passive-solid.md)
adds explicit neo-Hookean/ST91 material and follower-pressure loading to the same
Rust preparation/API/native path. Twelve homogeneous hydrostatic/uniaxial controls
pass analytical displacement and independent nonlinear equilibrium checks. The
corrected CT myocardium completes a 763,223-tetrahedron solve and 67 downloads
after restart, with independently checked pressure binding, force balance and
positive deformed elements. This accepts a static numerical control under arbitrary
isotropic material and artificial supports, with the imaged geometry asserted
stress-free. Patient prestress, fibers, physiological calibration, anatomical
spatial convergence, dynamics and medical validation remain open. The [v25 archive](linux-preview.md)
includes this extension and passes 12 packaged analytical controls and the
nonlinear CT API/restart protocol; v24 predates it.

The [passive transient source extension](native-transient-solid.md) now adds explicit
reference density, time-step/count and ramp controls to the image-derived API.
It aligns generated pressure sampling with the native generalized-alpha force
stage, requires all-step nonlinear stopping and serves every scheduled D/V/A VTU
with physical-time and kinetic/deformation summaries. Eight independent modal/time
controls and owned synthetic API/restart checks pass. The corrected CT myocardium
also completes six inertial steps on 763,223 tetrahedra, with independent
force/inertia/interface/kinematic checks and all 68 downloads after restart.
Only three native frames are saved; the balance audit reconstructs intermediate
odd-step states. Earlier tiny-load/acceleration failures remain unaccepted.
Anatomical time/space convergence, physiological calibration, activation, valves,
fluid/circulation feedback and medical validation remain open; v25 predates this
source extension.

The native [pressure-cylinder generator and refinement](native-solid-cylinder.md)
adds one non-affine static case: original n=2/4/8 stress acceptance fails, while
the predeclared n=4/8/16 follow-up passes unchanged accuracy/balance limits.
This evidence does not accept general anatomy, nonlinear cardiac tissue,
dynamics or medical applications.

A [native passive NeoHookean LV command](svmultiphysics-lv.md) now reproduces
the fixed five-step upstream benchmark with bundled public data and an offline
deformation view. All eight field/time gates pass with no failed components;
all displayed frames and retained identities are checked independently. This
does not accept full inflation, general nonlinear convergence, anisotropic or
active myocardium, patient-specific anatomy or medical use.

A [one-second native LV experiment command](lv-inflation.md) now varies end
pressure, Young's modulus and time step on that fixed idealized geometry.
Twenty frames and original/effective inputs are retained; native residual and
integrity checks pass. Both temporal studies remain failed, including a 30.5%
velocity difference on the finer pair. This implements experiments without
accepting predictive dynamics or a medical application.

This is an implementation tracker, not a completion certificate. The original scope remains the full supplied specification, with individual scientific case retention replacing ZDR. A checked unit test is evidence only for its stated numerical or software property.

Status: **implemented** = code and focused tests exist; **partial** = some required behavior exists; **pending** = no implementation or insufficient evidence. The complete system is still in progress.

Experimental [electrical activation](electrophysiology.md) now includes a
tetrahedral reaction–diffusion model, synthetic verification and a prescribed
activation-to-tension bridge with opt-in repeat detection. It is not a calibrated ionic or clinical model;
physiological repolarization, independent cardiac benchmarks and patient-specific
electromechanical validation remain open.
The [FDA 3D monodomain exact-solution case](fda-monodomain-3d-plan.md#observed-result)
passes combined-refinement gates using full diffusion tensors and an external
test-harness cell model. A [separated study](fda-monodomain-refinement-plan.md#observed-results)
also passed its selected voltage-rate and temporal-difference gates; limiting
asymptotic convergence order and a physiological ionic model remain open.
A [Beeler–Reuter ventricular cell](beeler-reuter-plan.md) passes a refined
single-pulse comparison with generated CellML equations; its original coarser
Euler step failed the prespecified voltage gate. Its [tissue diffusion path](beeler-reuter-tissue-plan.md)
passes uniform-cell and synthetic wave checks; a separate [spatial study](beeler-reuter-spatial-plan.md)
and its volume-preserving projection follow-up failed their far-face point gates;
a separate finer projected-source study passed its declared checks. An [independent CEPS comparison](ceps-br77-comparison.md)
is a candidate but has not been run; [Heart-side comparison traces](br77-slab-traces-plan.md)
are available and passed a scoped two-time-step comparison on two meshes.
A [pinned CEPS source review](ceps-stimulus-mapping-plan.md) corrected the
candidate stimulation sign and exposed the difference between cell-label
support and volume-projected nodal current; prepared point-class inputs pass
an independent geometric audit. A [candidate run package and probe normalizer](ceps-br77-run-package-plan.md)
have fabricated-data tests, but have not been exercised with CEPS.
Clinical validation also remains open.
The external [svZeroDSolver four-chamber baseline](svzerod-four-chamber-baseline.md)
reproduced its published regression and passed a scoped two-step comparison.
The native cuff-based outlet estimator now has a bounded [input-range analysis](rcr-input-ranges-plan.md);
it is not integrated with patient cases or the REST/MCP interfaces and is not a clinical confidence interval.
Heart's [asymmetric chamber control](asymmetric-chamber-plan.md) now supports
unequal activation durations and has a separate synthetic cross-solver check.
An experimental [0D inertial-flow circuit](inertial-circuit-plan.md) and
[resistive junction](inertial-junction-plan.md) have analytic and synthetic
external controls. A [matched four-chamber numerical comparison](svzerod-four-chamber-matched-plan.md)
passed with a modified common initialization and external integrator setting;
the [published default final-cycle comparison](svzerod-four-chamber-periodic-plan.md)
subsequently passed its finer-grid gates with a warm-started Heart run. The
published grid differed by up to 2.10%, and Heart did not reproduce the
external solver's original 30-cycle startup.
An experimental [local svZeroDSolver research backend](svzerod-research-backend.md)
runs caller-supplied standalone circuits in a resource-bounded subprocess and
records input and output provenance. Two synthetic regression checks pass;
it is not integrated with Heart's service, patient-data lifecycle or coupled
solvers, and caller-declared units are not validated or converted.
The separate [native interface experiment](svzerod-native-interface-plan.md)
built upstream source and reproduced one RCR trial after restoring state,
derivative and input parameters. Two committed windows agree with an analytic
RCR reference. ABI compatibility, production lifecycle and broader rollback remain open.
An opt-in [single-port 1D exchange](svzerod-rcr-transaction-plan.md) now
connects a Heart network to an external RCR worker with bounded trial,
rejection and commit behavior. Two synthetic windows passed interface and
independent balance checks. A short fixed-mesh temporal comparison passed after
correcting a zero-flow roundoff guard; spatial refinement, multicycle and 3D
coupling remain open.
An extended [prescribed-inlet pulse](svzerod-multiport-pulse-plan.md) uses
per-node network volume accounting and a fixed 1D schedule with a two-segment
external flow profile. It passed 800 synthetic windows and an independent
RCR/volume audit after the original linear and adaptive-midpoint configurations
failed. A subsequent [full-pulse study](svzerod-multiport-refinement-plan.md) passed declared common-time difference gates across three coupling time steps and three combined mesh/1D-time levels; each run also passed an independent RCR and volume audit. Isolated spatial accuracy, interior-field convergence and periodic steady state remain open.
A separate [upstream svOneDSolver tube–RCR comparison](svoned-rcr-steady-comparison-plan.md) passed full-profile quasi-steady pressure and flow gates after an initial wall-stiffness mapping error was corrected and retained. Its nonlinear wall law, momentum correction and startup differ; transient and patient-specific agreement remain unproven.
A modified [initially resting tube-pulse comparison](svoned-pulse-comparison-plan.md) passed its original pressure and flow gates on one 200-cell/1600-step control after coarser pressure failures. Finer 3200- and 6400-step stabilized external runs reproducibly terminated with NaN residuals. A [non-stabilized, tighter-tolerance control](svoned-small-step-diagnostic-plan.md) passes selected time-grid and balance gates, while the default-tolerance fine run falsely reports completion; general transient stability and accuracy remain unproven.
A [synthetic pulse space/time comparison](svoned-pulse-space-refinement-plan.md) passes the selected external solver and cross-solver checks but fails Heart pressure-refinement bounds at 100→200 and 200→400 cells, including in [reduced-CFL controls](svoned-pulse-heart-cfl-plan.md). Two [opt-in Heart schemes](svoned-pulse-heart-scheme-plan.md) also fail at least one pressure bound; no default change or general accuracy claim follows.
A [qualified linearized tube/RCR reference](svoned-pulse-linear-reference-plan.md) passes declared inversion checks and sampled comparisons to the retained Heart and upstream pulse outputs; it does not resolve Heart's full-profile refinement failures or establish clinical accuracy.
The [full-profile linearized cell-average follow-up](svoned-pulse-linear-full-profile-plan.md) passes declared reference and sampled solver-accuracy bounds on three grids, but its overall result remains failed because both original Heart pressure-sensitivity gates fail.
A separate [native rollback probe](svoned-native-rollback-plan.md) found that vector-only restoration does not reproduce a two-substep RCR baseline, while a resistance control passed. A one-substep RCR control logged Newton nonconvergence despite a successful return. Full-state recovery and reliable convergence reporting are required before general iterative integration.
A bounded [fresh-process replay experiment](svoned-fresh-replay-plan.md) passed synthetic RCR reject/retry and exact baseline checks by rebuilding native state from accepted inputs for every candidate. It handles only the pinned fixture and detects one known nonconvergence log; general coupling and reliable convergence reporting remain open.
A separate [experimental upstream patch](svoned-rcr-checkpoint-plan.md) restores the two observed RCR convolution fields with the public vector, matches a four-window fresh-run control after repeated rejections, and propagates the tested Newton limit as an error. Its scope is one conservative RCR subdomain; full checkpoint coverage and general convergence reporting remain open.
An experimental [process-isolated transaction worker](svoned-rcr-transactional-plan.md) adds trial/reject/commit around that patched fixture and matches the four-window fresh reference. It remains fixture-specific and is not connected to the coupled services or patient workflows.
A [synthetic compliant reservoir–external 1D coupling](svoned-reservoir-coupling-plan.md) completed 100 windows and endpoint-based volume checks, with the first 32 accepted states matching an unpatched fresh replay. The quasi-rigid fixture failed at startup even after an experimental pressure-expression correction. The coupled case is not periodic, patient-specific or clinically validated.
A [three-grid temporal comparison](svoned-reservoir-temporal-refinement-plan.md) passed its declared shared-time differences and endpoint audits, with 32 unpatched replayed states per grid. A separate tighter valve-tolerance run failed in window two, and startup zero-flow acceptance is tolerance-dependent; no full-cycle tolerance sensitivity has been established.
A later [combined native/interface tolerance control](svoned-reservoir-native-tolerance-plan.md) completed 400 windows and passed its declared comparisons; both tolerances changed, so the original failure and individual tolerance effects remain unresolved.
The subsequent [30-cycle dynamic-state comparison](svzerod-four-chamber-30-cycle-plan.md)
retained the external original initialization and matched derived Heart
dynamic states, but its final published-grid gate failed at 2.1001%; the
initial algebraic fields differed and whole-trajectory agreement is unproven.
A separate [stage-aligned comparison](svzerod-four-chamber-stage-comparison-plan.md)
reduced the original-grid mitral difference in a prospective diagnostic, but
does not reverse the failed endpoint gate or validate the initial mismatch.
A [first-cycle stage diagnostic](svzerod-four-chamber-startup-stage-plan.md)
passed its informed comparison gates, with a maximum field-peak-normalized
stage difference of 0.459%. The largest endpoint difference after the first
four steps was 1.804%; the unequal initial algebraic values and failed
final-cycle endpoint gate remain unresolved.
An exploratory [startup diagnostic](svzerod-four-chamber-startup.md) found
that the external probe's initial endpoint pressures do not match its chamber
laws at the reported volumes. A controlled [initializer replay](svzerod-four-chamber-initializer-replay-plan.md)
reproduced all 48 reported initial fields exactly and linked the discrepancy
to intermediate-stage enforcement and a time reset in this fixture. Matching
complete initial states remains open.
A reusable feature-gated one-way electrical, active finite-strain FSI and
0D/1D circulation trial has passed a synthetic two-step continuation and
rollback checks. It has no electrical checkpoint, owned multi-step runner or
deformation feedback; physiological and clinical validation remain open.

The finite-strain path now has a bounded [hydrostatic initializer](hyperelastic-hydrostatic.md)
for matching and nonmatching interfaces. It has synthetic equilibrium tests
and an independent solid-only reassembly. An accelerated [activated-cycle
run](hyperelastic-active-cycle-plan.md#observed-result) passed scoped discrete audits;
the initializer does not establish clinical accuracy or a stress-free patient
reference geometry.
The subsequent [time-step comparison](hyperelastic-cycle-refinement-plan.md#observed-result)
passed the declared reduction checks while retaining visible solid and wall
velocity sensitivity. Its 3D wall is passive; active myocardial mechanics,
spatial accuracy and external-solver agreement remain open.
Experimental [prescribed-fiber stress](active-fiber-stress.md) supports
cellwise active loads and a consistent static tangent. A separate
[active dynamic state](active-fiber-dynamics.md) accepts time-varying endpoint
tensions and reports approximate active work. A bounded [matching-interface
active FSI step](active-fiber-fsi.md) now supports continuation. A separate
[active circulation trial](active-fiber-circulation.md) passes a two-step
synthetic test, and a bounded multi-step runner matches that manual sequence.
A [synthetic active-wall cycle](active-matching-cycle-plan.md#observed-first-attempt)
failed before its first accepted step at the fluid GMRES iteration limit;
[dense fallback](active-matching-cycle-fallback-plan.md#observed-result) also
failed its residual check before an accepted step. An [instrumented replay](active-cycle-matrix-diagnostic.md)
identified a pressure null mode and incompatible right-hand-side component in
that one-cell system. A separate [two-subdivision run](active-matching-cycle-grid2-plan.md#observed-result)
completed one synthetic active period and passed scoped independent audits.
Refinement, periodicity, interface reassembly, objective interfaces, restart
and physiological validation remain open.

The current finite-strain work includes a [standalone matching-interface FSI
path](hyperelastic-matching-fsi.md), experimental [multisecant](multisecant-fsi.md)
and [filtered-history](filtered-multisecant.md) updates, and a P2 fluid
[warm start](p2-warm-start.md), all checked on bounded synthetic fixtures.
An experimental [matching-interface circulation link](hyperelastic-circulation.md)
adds transactional finite-strain pressure and volume exchange, bounded runs,
continuation and conservatively budgeted owned retries. A [structural checkpoint](hyperelastic-dynamics-checkpoint.md)
supports finite-strain state restart, and [matching-interface circulation checkpoints](hyperelastic-circulation-checkpoint.md)
retain coupled state and retry reservations. [Fixed-reference mortar runs](hyperelastic-mortar-circulation.md) connect
nonmatching finite-strain FSI meshes to circulation, with aggregate work and
retry accounting and checkpoints. [Objective-transfer circulation runs](hyperelastic-objective-run.md) retain
finite-strain interface history and support bounded continuation, retries and
[checkpoints](hyperelastic-circulation-checkpoint.md). A separate [finite-strain
objective midpoint run](hyperelastic-objective-midpoint.md) supports pressure
matching, bounded continuation, retries and checkpoints.
An experimental [cross-step filtered coupling history](filtered-history-reuse.md)
passes a shifted fixed-point check and a bounded matching-interface sequence.
Both arms of a [controlled full-pipe comparison](filtered-history-pipe-plan.md#interrupted-partial-results)
were interrupted after one step each; independent solid, flux, continuity and momentum checks passed for each saved step.
The [continuity-gated nonlinear backflow protocol](backflow-continuity-plan.md)
has passed combined full-mesh preflight and synthetic audit guards. The bounded
run has started, with no accepted coupled step at the last observation.
An [external-suite review](external-fsi-comparison.md) and converted
svMultiPhysics pipe geometry supply a future comparison target. Fixed, Aitken,
and 30-iteration multisecant full-pipe trials did not accept a coupled
step. A later [80-iteration-budget trial](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
accepted one step at iteration 51 and passed an independent solid and interface
audit. [Reference comparison tooling](svmultiphysics-pipe-comparison.md) has
only synthetic guard tests; no upstream solver comparison has been performed.
Physical units, matched solver physics, mesh and time refinement, full cardiac
cycles and clinical validation remain open. A separate [svZeroDSolver R–RCR comparison](svzerod-rcr-comparison.md) reproduced an upstream regression and compared both solvers against an exact solution; it covers a synthetic 0D case only.
The separate [svMultiPhysics pipe runner](svmultiphysics-upstream-reproduction.md)
pins the upstream 3D input, container and field checks; it has not produced an
external solver result in this environment.
A custom [two-chamber valve comparison](svzerod-chamber-valve-plan.md#observed-comparison)
against svZeroDSolver failed its external flow-error gate, although Heart and
the independently refined one-state reference agreed on this synthetic case.
A [stage diagnostic and finer control](svzerod-valve-stage-plan.md#extended-refinement-result)
characterized the default endpoint discrepancy; the finer control passed its
separate declared check without reversing the original failure.

The later five-step pipe experiment passed the first step's solid, interface,
flux and momentum checks. Its solver accepted a second step, but the independent
coupled audit rejected its displacement residual against the predeclared
absolute limit. Flux and a conditional momentum audit using reconstructed mesh
motion passed; see the [sequence evidence](svmultiphysics-pipe-fsi-sequence-plan.md#observed-second-step).
A later [weak continuity check](svmultiphysics-pipe-continuity-plan.md#observed-results)
failed for both archived steps under its separately declared row-wise limits.
The solver accepted third and fourth steps, which also failed the displacement
and weak continuity checks; see the [third-step evidence](svmultiphysics-pipe-fsi-sequence-plan.md#observed-third-step)
and [fourth-step evidence](svmultiphysics-pipe-fsi-sequence-plan.md#observed-fourth-step).
The solver completed step five, which also failed the independent displacement
and continuity checks; the sequence audit stopped at step two. See the
[completion evidence](svmultiphysics-pipe-fsi-sequence-plan.md#observed-fifth-step-and-completion).
The P2 solver now supports an optional [row-wise continuity acceptance](p2-weak-continuity.md)
that rejects nonconforming solves without committing state and preserves its
configuration through FSI rebinding and checkpoints. It is disabled in the
earlier pipe experiments and does not itself improve convergence. A separate
[continuity-gated sequence](pipe-fsi-continuity-plan.md#observed-third-step)
accepted its first three steps, which passed independent displacement, solid,
interface, flux, row-wise continuity and momentum checks. The sequence was interrupted during step four.
[Tighter fixed-wall controls](pipe-continuity-control-plan.md) now pass
continuity, flux and momentum audits with and without the gate, producing
identical fields. This does not resolve the moving-wall FSI failures.
A separate [strict-tolerance configuration](svmultiphysics-pipe-strict-plan.md#observed-first-step)
accepted its first three steps, which passed independent displacement, solid,
interface, flux and momentum checks but each failed the separately declared
row-wise continuity check. The solver subsequently accepted step four; it passed solid, flux and momentum but failed continuity. The sequence was interrupted. The [partial audits](evidence/interrupted-pipe-audits.json) record the results.

Local continuation: the [repair comparison](repair-comparisons.md) adds isolated baseline and candidate 0D/1D runs with matched external terminal identities. Retention admission, separate de-identified scenario projections and a [private pair journal and recovery coordinator](comparison-journal.md) exist; an optional owner-scoped session path adds acknowledgment, cancellation and retention retry; the optional reaper handles bounded recovery retries; both hosts support opt-in startup pair recovery and expose bounded terminal and scenario-frame pages. Uncertainty analysis and independent validation remain pending.

Local continuation: the [link-closure transverse localization](pressure-link-transverse-localization.md)
and [halfway-wall ablation](pressure-link-wall-ablation.md) reproduce the existing
CPU development cases and independently check their diagnostics. The ablation
worsens the fixed accuracy results; it does not close the failed 3D boundary
gate or establish physiological acceptance. Their raw artifacts are local to
this partial source snapshot and are not part of the historical backup.
The [shared-edge cut correction](tetra-cut-shared-edge.md) makes cut positions
independent of local tetrahedron vertex ordering. A subsequent [global planar
conforming cut and P1 field transfer](tetra-conforming-cut.md) pass synthetic
checks, including an independent oblique-cube audit. Bounded anatomical cut
selection is now partially addressed by a [seed-selected connected section](tetra-selected-cut.md)
with synthetic topology and field-transfer checks. Anatomical identification,
the independent public-case audit and clinical validation remain unfinished.

The latest [healthy-case training adapter](healthy-coronary-case.md) connects a
new stratified 2,048-node sample and its 201 frames to a frozen four-case training
cohort. All 25 geometric outlet strata have 36–553 samples, with inclusion-weighted
quadrature. The cohort exposes 253 usable frames and 36 regional selections to
the existing response/loss interfaces. The 380-source record preserves all 373
preceding sources and passes 38 interface, 18 operator, 17 real-case and 11 cohort
checks. No model is fitted or accepted; physical units and clinical/anatomical
validation remain unresolved, and reserved evaluation stays unopened.

The preceding [native geometry module](native-geodesic.md) adds bounded
shortest paths on actual tetrahedral edges, deterministic source ownership,
mesh-Voronoi coarsening and local distance gradients. Its geometry-only healthy
reference export provides per-port distance/direction features without reading
CFD fields or boundary traces. The case adapter above now provides the complete
sampled training input and explicit geometric regional selections.

The preceding [healthy-coronary reference](coronary-healthy-reference.md) completes
all 201 pressure/velocity snapshot preparations and the wall/26-port partition.
The solver boundary supplies exact volume-coordinate and face identity; label
surface discrepancies are recorded without changing the volume geometry.
Six full-volume arrays match native decoding, with 156 port comparisons across
three snapshots and two toolchains. The 369-source record passes 83 codec and
18 identity checks. Model training and physical unit/time provenance remain pending; no model or scientific acceptance decision changes.

The latest model's [training-gated validation](coronary-velocity-gate.md) completes
another fixed 5,000-call exact resume and passes every training gate: worst
regional velocity error reaches 19.502%. The frozen endpoint then fails
validation, with 94.957% global and 155.405% regional velocity error and pressure
errors above their limits. Independent trajectory/state and all-baseline metric
audits pass over 359 pinned sources; all preceding 358 sources remain unchanged.
The model is rejected and reserved evaluation remains unopened.

The preceding [exact optimizer resume](coronary-velocity-resume.md)
completes 5,000 additional calls from the prior saved L-BFGS state. Worst
regional training velocity error falls from 24.190% to 20.107%; one region
still fails the unchanged 20% gate. Pressure stays exact. Six commands pass
with 358 pinned sources and all preceding 356 unchanged. Independent audits
cover 33 case trajectories and reproduce a 500-step cross-run continuation
with exact model and optimizer state. Validation and reserved evaluation stay
closed for this run; the 3D model remains unaccepted.

The preceding [fixed-budget velocity continuation](coronary-velocity-continuation.md)
adds exact, model-bound L-BFGS checkpoints and completes 5,000 further calls.
Worst regional training velocity error falls from 31.088% to 24.190%, but four
regions still fail the 20% gate and average error worsens. Pressure stays exact.
The 356-source check keeps all preceding 353 sources unchanged, audits all 33
reported case trajectories, and reproduces a real 500-step continuation from
saved state exactly. Validation and reserved evaluation remain closed.

The preceding [nonlinear velocity refinement](coronary-velocity-refinement.md)
adds an isolated velocity-response module with an immutable pressure response.
Its fixed 1,000-call fit reduces worst regional training velocity error from
34.127% to 31.088%, but increases average error and still fails acceptance.
Pressure stays exact. All 353 sources are pinned, with the preceding 350
unchanged; 42 checks, 24 numerical derivatives and independent audits of all
33 reported case trajectories pass. Validation and reserved evaluation remain
closed. A separately checked affine diagnostic lowers the limiting region's
numerical fit floor from 30.481% to 28.731%, still above the 20% gate.

The preceding [regional velocity feasibility diagnostic](coronary-velocity-feasibility.md)
fits each failing training region separately with frozen Fourier features and
unchanged pressure. Even fitting 0140/lad1 alone leaves 30.481% velocity error,
with all 1,110 nonzero columns retained, above the 20% gate. Independent solves
and all 45 exported case trajectories pass their audits; all fifteen exports
fail complete accuracy acceptance, and six also fail numerical realization.
The 350-source check preserves all preceding 348 sources. No model is selected
and no validation/evaluation fields are opened. The next fit must change the
nonlinear spatial features or representation, rather than only final weights.

The preceding [frozen-feature residual-head solve](coronary-spatial-heads.md)
fits both spatial decoders by QR/SVD while preserving the entire base and all
nonlinear features. The selected Fourier fit retains all 1,161 affine columns,
but worst regional velocity error remains 34.127%; all candidates fail the
unchanged accuracy gate. Four commands pass over 348 sources, with all preceding
345 unchanged, including independent reversed-order solves and exact replay of
36 candidate case trajectories. Validation and reserved evaluation remain
closed. Average-error optimality does not establish regional feasibility.

The preceding [full-batch spatial refinement](coronary-spatial-refinement.md)
completes 500 L-BFGS calls per arm, with the original base model frozen. Training
objectives improve by 1.62–1.75%, but Fourier worst regional velocity error is
still 34.143% and the plain arm remains at 37.001%. Both fail the unchanged 20%
gate. The record pins 345 sources, all preceding 343 unchanged; 12 optimizer
checks, 59 spatial checks, 18 operator checks and independent audits of 66 case
trajectories pass. Validation and reserved evaluation remain closed. A separate
input-conditioning audit finds only moderate shared-lag condition numbers and
makes no model-accuracy claim.

The preceding [matched spatial-response comparison](coronary-spatial-fit.md) completes
3,000 updates per arm under the frozen preflight protocol. Fourier geometry
features improve the ordinary objective by 21.51% versus the matched plain
control. Global training velocity errors reach 8.877–12.668%, but worst regional
error is still 34.375%, failing the unchanged 20% gate. All 343 sources remain
unchanged; four commands, 59 spatial checks, 18 operator checks and independent
audits of 78 case trajectories pass. Validation and reserved evaluation remain
closed. No scientifically accepted solver or native integration is claimed.

The preceding [affine-head fit](coronary-linear-heads.md) uses frozen learned
features and streaming QR/SVD, improving the ordinary objective by 5.747% but
leaving 41.246% worst regional velocity error. Its independent reversed-order
factorization audit passes. A subsequent [full-batch nonlinear refinement](coronary-feature-refinement.md)
updates the geometry and decoder features over 300 L-BFGS iterations / 622
evaluations. It reaches 11.242–16.203% global velocity error and 40.740% worst
regional error, still rejected. The two records pin 338 then 340 sources, with
all preceding sources unchanged, four successful commands each, exact initial
replay, independent metrics and exported-model audits. Neither opens validation
or evaluation fields; no accepted solver or native integration is claimed.

The preceding [bounded temporal objective](coronary-temporal-objective.md) fits
positive definite training weights from boundary inputs alone. Its matched
2,000-update endpoint worsens worst regional velocity error to 57.187%, versus
41.654% for the frozen control. The default objective is unchanged. Four checks
pass over 335 pinned sources; all preceding 332 sources are unchanged. The
audit covers 42 temporal checks, 18 operator checks, exact identity-control
replay, 63 reported case trajectories and endpoint coefficients/fields. No
validation/evaluation fields are opened or scientific acceptance established.

The preceding [matched regional-weight experiment](coronary-regional-weighting.md)
compares two 2,000-update continuations from the same frozen response model.
The original floor reaches 11.785–16.503% global training velocity error, but
41.654% worst regional error; the lower floor reaches 44.259% regionally.
Both endpoints remain rejected and no validation/evaluation fields are loaded.
All 332 source hashes match the check record; all preceding 329 sources remain
unchanged. Independent weight, metric, coefficient and replay checks pass.
The default floor and scientific acceptance status are unchanged.

The preceding [geometry-conditioned response prototype](coronary-response-operator.md)
separates static spatial kernels from boundary-history contraction. Its shared
model reaches 18.871%, 16.693% and 13.334% global training velocity error after
3,000 full-trajectory updates; regional errors still reach 51.828%, so validation
and reserved evaluation remain closed. The final check record pins 329 sources,
with all preceding 326 unchanged. Corrected independent evaluation passes exact
coefficient/replay checks; the initial floating-layout auditor failure is
preserved. No native integration or scientifically accepted model is claimed.

The preceding [training-only representation diagnostics](coronary-representation.md)
add an isolated temporal response and per-anatomy fitting audit. All preceding
324 sources are unchanged; the new record pins 326 sources and four successful
commands. Additional fixed-length fits reduce training velocity errors to
25.258%, 29.597% and 19.014%, with regional errors still reaching 54.991%.
Independent ridge, fold-isolation, metrics and model replays pass. No new
validation/evaluation fields are opened and no transferable model is accepted.

The [current checkpoint](checkpoint-current.md) provides a concise status and private backup index. The preceding [multiport check record](evidence/multiport-coupling-checks.json) pins 321 sources and records 369 workspace tests on each of Rust 1.99 and 1.88, both lint/format passes, 2,422 independent arithmetic checks and exact original cardiac replay. The preceding [Rust 1.99 compatibility pass](rust199-compatibility.md) records 318 workspace tests on each of Rust 1.99 and Rust 1.88, four hardware regressions, exact physical-field/preprocessing comparisons and three full-size model parity checks. Earlier acceptance records below retain their original source and toolchain scopes.

The [compact native reduction module](mgn-reduction.md) selects a degree-grouped
or identity layout per edge type and separates MLP/reduction batching. Its
[check record](evidence/mgn-reduction-checks.json) pins 324 sources, 37 commands
and 29 surrogate tests on both supported Rust versions. All 208 native stages
remain bit-for-bit identical, and independent PyTorch/CPU/Vulkan checks pass.
The return-edge coronary sample improves from 130.7 to 46.4 ms on the RX 6600 XT;
its learned-model accuracy remains rejected and full-system latency is pending.

The [coronary boundary checkpoint](coronary-boundary-research.md) adds public
geometry/boundary-conditioned training preparation: four admitted volumes,
2,116 native field/port comparisons, 97 audit checks and 70 focused field/IO
tests on each toolchain. The first model fails accuracy gates and two source
meshes are excluded. Five admitted-cohort fits also fail. Per-port geometry
features and a corrected pressure-offset-invariant conditioning contract are
checked; the completed corrected fit has 71.089% global validation velocity
error. Reserved evaluation remains unopened. The
[regional record](evidence/coronary-regions-checks.json) binds its independent audit,
twelve published regions, 36 native array comparisons and 23 analytic/rejection
checks. The [regional report](coronary-regional-research.md) exposes 121.753%
velocity error in the supplied validation right-coronary region.
The [subsequent objective](coronary-region-objective.md) gives regions explicit
training weight and adds regional acceptance gates. Its full fit still fails:
72.194% global and 99.617% regional validation velocity errors. Training-only
weight audits, 16 analytic/guard checks, 54 exact historical frame replays and
19-stage CPU/Vulkan parity on one exported frame pass. Full native preparation,
all-frame/full-volume accuracy and complete circulation coupling remain pending.
The optional [bounded local-return graph](coronary-context.md) adds geometry
context at port anchors. Its 4,000-update controlled fit selects update 2,500,
but has 72.630% global / 93.624% regional velocity error and a worse combined
score than the preceding fit. The default stays send-only. Twenty-three topology,
information-flow and guard checks, 16 objective checks, 72 exact historical
frame replays, independent audit and one-frame 19-stage CPU/Vulkan parity pass.
The [record](evidence/coronary-context-checks.json) pins 317 sources; no Rust or
full-workspace rerun is claimed.
This does not change the incomplete 3D integration or scientific-acceptance
status below.

The [rigid multiport adapter](multiport-coupling.md) adds joint external-node
pressure/flow matching at both existing 0D/1D stages, bounded Newton matching,
closed-port handling, nested domain composition and transactional rejection.
An explicit synthetic resistor drives cardiac load feedback with conserved
volume, and the previous cardiac workflow reproduces exactly. The adapter has
no accepted 3D model or domain-history/compliance integration and is not yet
exposed through twins or APIs.

The [experimental 3D velocity adapter](surrogate-3d.md) adds native Burn CPU and optional Vulkan inference for a pinned released SEGNN checkpoint. It reproduces per-case normalization, fixed affine parameters, vector gates, three graph scales and skip connections. All 11 stages pass CPU/GPU reference parity on a procedural fixture and two released volumetric cases; repeats are exact and a separate rigid-motion check passes. GPU inference on the 139k/160k-vertex cases takes 0.59–0.69 s, with descriptive CFD relative L2 errors of 5.86%/9.38% on reused synthetic data. [Native preprocessing](surrogate-preprocessing.md) now converts a supplied labelled tetrahedral volume into the three-scale graph, with exact Python tensor parity on both released volumes. The new explicit-start sampling profile is recorded separately from the earlier frozen graphs. Source units and scientific deployment suitability remain unresolved; surface-to-volume meshing, anatomical boundary identification, pressure, physically validated model-to-WSS integration, unsteady boundary coupling and twin/API integration are still pending. The original geometric bypass latency acceptance applies only to the bypass operation.

The latest geometry addition is [bounded planar Boolean recovery](boolean-recovery.md): fixed-coordinate diagonal flips, explicit work/deviation budgets and unchanged final embedding validation. Ten of eleven preserved synthetic contact failures now succeed; one remains rejected. Previously valid outputs retain the original path. This improves the partial bypass implementation without establishing general Boolean or patient-specific robustness.

The [Boolean recovery check record](evidence/boolean-recovery-checks.json) pins **218 source/contract/fixture/script files, 20 successful commands and nine release artifacts**. **286 workspace release tests pass on Rust 1.95.0 default features and Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting, generated-contract equality and **three actual RX 6600 XT GPU regressions**. Earlier ordinary, expansion and tagged-bypass anatomy arrays remain exact; previously passing tagged adapter scientific cases also match after excluding random case IDs. Source, log, artifact, final-executable and retained-case hashes are verified.

| Spec requirement | Status | Current evidence / remaining acceptance |
|---|---|---|
| Cargo workspace with isolated standard interfaces (§2–3) | Partial | Fifteen crates with explicit dependency boundaries; remaining integration pending. Core has no higher-level dependency. |
| Compile-time physical dimensions (§3.1) | Implemented | `hemo-core`, compile-fail dimensional test, typed R/C operations. |
| Newtonian/Carreau–Yasuda blood (§3.1) | Implemented | Low/high shear limit tests and finite-input validation. |
| Stress, WSS, TAWSS, OSI (§3.1,6) | Implemented | Analytic traction and nonuniform temporal-integration tests; `hemo-fields` now evaluates P1 gradients/traction on SI tetrahedral fields and integrates face-based temporal metrics with mesh identity checks. Connection to physically validated trained outputs remains pending; see `volume-fields.md`. |
| Buffer-only DICOM stack/multiframe parser (§3.2,4.1) | Partial | Native endian/VR, deflate, RLE and JPEG paths; shared/per-frame geometry, rescale, regular tilt and volume bounds tested. Independent native-pixel parity. A [temporal-position consistency guard](dicom-temporal-guard-plan.md) rejects mismatched classic or enhanced markers; absent markers and other acquisition dimensions still need independent verification. Additional lossless JPEG fixtures, JPEG 2000/JPEG-LS and irregular resampling remain outside current support; see `io-formats.md`. |
| CT/MR volume to segmented vascular surface (§4.1,9) | Partial | Affine scalar-grid view, seeded threshold components and marching-tetrahedra surfaces implemented. Sphere convergence, branching-mask connectivity and synthetic tilted CT → surface → clip → GLB tests pass. A [synthetic CT → 1D integration benchmark](ct-to-1d-phantom-plan.md) reaches the solver, but its higher-threshold refinement gate fails. A [separate grid-offset study](ct-phantom-grid-offset-plan.md) explains the influence of sampling alignment and the quantized reference without resolving the original gate. Real-anatomy/clinical accuracy and automated vessel labeling remain unvalidated. |
| ASCII/binary VTP, STL, PLY, glTF/GLB ingestion (§3.2) | Implemented | `hemo-io` format/encoding tests, concave polygons, sparse/strided glTF accessors, transforms, exact welding and bounded malformed-input checks. External resource loads rejected. See documented exclusions. |
| Doppler, catheter, cuff and optional LVEF ingestion (§3.2,4.1) | Implemented | Strict clinical JSON and waveform CSV, unit conversion, optional LVEF/CO provenance, explicit Doppler profile factor, periodicity tests. REST multipart and MCP inline inputs connect cuff/CO and flow/Doppler inputs to shared twin assembly; LVEF cardiac coupling remains unavailable. |
| Streaming bounded multipart payloads, 500 MB maximum (§3.2,4.3) | Partial | REST bounds the entire multipart body to 500 MB, limits each metadata/signal part, enforces body deadlines and bounds admission through response release. Chunked over-limit and slow-body tests pass. OS page locking and deployment-level connection/TLS controls remain pending. |
| Non-pageable raw buffers (§3.2) | Pending | Must establish actual OS behavior; no claim of memory locking yet. |
| Half-edge two-manifold meshes (§3.3) | Implemented | Closed/open/bowtie/winding/translation tests, plus a separate bounded f64 embedding validator for crossings, overlaps and unindexed contacts. Numerical tolerance and synthetic-corpus limits are documented in `bypass-geometry.md`. |
| BVH and k-d spatial queries (§3.3) | Implemented | BVH closest point/ray/containment tests; immutable balanced k-d nearest/k-nearest/radius queries checked against exhaustive search, including ties, duplicates and result limits. |
| Voronoi/Delaunay automatic vascular centerlines (§3.3,9) | Implemented | Actual 3D Delaunay/Voronoi graph, wall radii, inverse-radius paths, explicit terminal selection, shared branches and bounded resampling. Synthetic cylinder/stenosis/bend/bifurcation tests plus pinned public aortic comparison; see `centerline-validation.md`. Clinical accuracy, automatic anatomical labels and loop-preserving extraction are not established. |
| Explicit centerline graph, radius, arc coordinate, frames (§4.2) | Partial | Branch, arc/frame and finite-polyline BVH tests; a separate [polygonal plane-section measurement](cross-section-area-plan.md) and explicit native area-supply path are implemented. An opt-in [portable measured-area record](reference-area-manifest-plan.md) preserves asserted source context and exact-centerline binding for native replay. Clearance remains the service default; authenticated full-case provenance, segmentation uncertainty, reference-state calibration and clinical validation remain pending. |
| Non-destructive intervention branches/transactions (§3.4,5) | Partial | Immutable root/parent revision lineage and atomic stent/angioplasty/occlusion/bypass/resection batches implemented. Failure rolls back geometry, material annotations, restrictions and history. Tree expansions use full centerline refresh; bypasses preserve explicit loop ancestry and validate final-lumen radii. Expansion after bypass uses topology-guided Voronoi refresh; native resection now preserves tagged lumen and terminal identity through annotation transfer, sealed boundaries, revision selection and retention preflight. REST/MCP resection inputs and current terminal conditions are exposed; [bypass after resection](post-resection-bypass.md) is implemented; [expansion after resection](post-resection-expansion.md) is implemented. |
| Capsule SDF, smooth-min gradient, GPU stenting (§3.4,5.2) | Partial | CPU reference, WGSL kernel, hardware parity and separate kernel/full-operation timing implemented. Dense folded-face regression is rejected. Full <10 ms acceptance and clinical/stent integration remain pending; see `interventions.md`. |
| Angioplasty permanent expansion and stent wall stiffness (§5.1) | Partial | Explicit retained expansion, effective wall patches, physical-anchor remapping, full centerline extraction and typed wall-to-1D-tube conversion implemented. Synthetic circular/Y vessels and hardware revision tests pass. Twin state now rebuilds piecewise networks atomically after a revision and rejects stale worker results. Pressure/plasticity calibration, local refresh optimization and patient-based validation remain pending. |
| Spline/NURBS bypass graft, CSG union, junction smoothing (§3.4,5) | Partial | Isolated cubic spline tube, checked closed-solid CSG, two-junction lumen union, exact port preservation and local Laplacian smoothing are implemented; see `bypass-geometry.md`. Explicit loop insertion, split-branch ancestry and interval/port correspondence are implemented. Material/history transfer, radius validation, native revision/twin integration and retained individual cases are implemented. REST/MCP selection, post-bypass expansion and tagged bypass after resection are implemented; Boolean robustness and patient validation remain pending. |
| Occlusion/coiling resistance and resection/clipping/capping (§3.4,5) | Partial | Immutable plane clipping and constrained Delaunay caps implemented. Revisions compose finite resistance multipliers or explicit `Closed` branch constraints without infinity. Network enforcement now scales distributed viscous resistance or closes a distal port while conserving storage. Known-path graph clipping preserves retained intervals and reports removed ports, cut terminals and every component. Tagged lumen geometry now preserves wall/cap provenance, supports intersecting/repeated cuts and validates terminal/cap, component and cycle correspondence; see `resection-geometry.md`. Native revision, sealed-boundary flow and individual-case retention integration are implemented; see `resection-revisions.md`. REST/MCP resection is implemented; [bypass after resection](post-resection-bypass.md) is implemented; [expansion after resection](post-resection-expansion.md) is implemented. |
| 0D RCR and parameter batching (§3.5) | Implemented | Analytic transient/steady solution and ordered Rayon batch tests. |
| Chamber elastance/nonideal valve circulation (§3.5) | Implemented | Configurable closed graph; synthetic four-chamber systemic/pulmonary loop runs 20 cycles with volume conservation and pulsation checks. Patient-based validation remains unproven. |
| Adaptive RK4 or BDF (§3.5) | Implemented | Adaptive RK4 with error control, rejection and resource-limit tests. BDF is an allowed alternative, not implemented. |
| Nonlinear 1D arterial wave propagation (§3.6) | Partial | MacCormack vessels, static/total-pressure characteristic junctions, cycles, RCR outlets, explicit restrictions and conservative shared-stage integration implemented; analytic, refinement and rollback tests pass. General graph assembly from anatomy is now implemented in twin state. Continuously varying coefficients and patient-specific accuracy remain pending. |
| Reflected/dicrotic waves and arterial networks (§3.6) | Partial | Closed-end reflection and bifurcation impedance/transmission tests pass. Coupled RCR steady/transient, reverse-flow and 0D integrator replay tests pass. Cardiac valve-driven dicrotic acceptance remains pending. |
| Cuff/CO calibration and Murray apportioning (§6.1) | Implemented | Total parallel R, summed C and r³ weight checks. REST and MCP require explicit CO value/provenance and apply calibration during twin assembly; patient calibration accuracy remains unvalidated. |
| 0D ↔ 1D ↔ 3D multiscale loop (§6) | Partial | Terminal RCR ↔ 1D exchange shares conservative stage fluxes and matches independent 0D capacitor replay. The separate `hemo-coupling` crate now connects a four-chamber/vascular 0D graph to 1D arteries with shared fluxes, joint rollback, synthetic feedback and refinement checks. Explicit circuit selection, joint worker state and retained solver provenance are integrated in twin/REST/MCP. The separate [3D boundary observation module](volume-ports.md) now computes signed flow, area-mean pressure and pressure power from supplied SI nodal fields on explicit ports. The [flow prescription module](volume-flow-conditions.md) supplies one-way signed-flow-to-velocity transfer with explicit profile and boundary constraints. A separate rigid multiport adapter matches supplied pressure/flow maps at both stages; synthetic tests verify feedback, conservation and rollback. Patient calibration, an accepted 3D map, stateful domain integration and clinical validation remain pending. |
| Trained MeshGraphNet/neural operator Rust inference (§3.7,9) | Partial | Isolated `hemo-surrogate-3d` ports a released trained SEGNN velocity model using Burn CPU/optional GPU backends. Fixed tensor contract, pinned external checkpoint, source provenance, bounded execution and reference comparisons are described in `surrogate-3d.md`; supplied labelled-volume preprocessing is described in `surrogate-preprocessing.md`. A separate [normalized MeshGraphNet core](meshgraphnet.md) adds arbitrary channel widths and multiple edge types. Its fixtures use untrained coefficients; a trained pressure/velocity/WSS model remains missing. |
| 3D pressure/velocity/WSS in milliseconds (§3.7) | Pending | Experimental velocity-only inference has separate parity, timing and CFD error checks. The SI `hemo-fields` postprocessor derives face-based WSS from supplied physical fields, but the trained model's physical units remain unresolved and pressure/unsteady conditioning are absent. Its supplied synthetic cases are not independent patient validation. No clinical or complete runtime acceptance; see `surrogate-3d.md`. |
| FFR and other segment-specific clinical metrics (§6–7) | Partial | Pressure-ratio and shear primitives exist; MCP returns provenance-bound whole-branch mean pressure drops from committed 1D runs. Hyperemia, anatomical queries and 3D shear extraction remain pending. |
| In-memory twin graph, ROIs, boundaries, GPU state (§4.2) | Partial | `hemo-twin-state` assembles anatomical graphs, owns revisions/ROIs/boundaries, rebuilds network state and commits identity-checked worker results. Cooperative cancellation, stale/wrong-twin rejection and rollback tested. Explicit closed cardiac circuit integration is implemented; automatic patient calibration and GPU spatial fields remain pending. |
| TTL session manager and explicit destruction (§4.3) | Partial | Owned concurrent registry, exact idle expiry, automatic reaper, cancellation leases, explicit close and receipt tombstones implemented. De-identified outbox finalization/recovery tested, including uncertain effects and fairness. Active de-identified checkpoints and process-crash recovery are implemented; complete memory cleanup remains pending. |
| Individual de-identified case projection (user override) | Implemented | `hemo-dataset`: fixed allowlist, rounding, topology relabeling, no raw identifiers/geometry; finalization projects only the current revision and matching completed run. Residual re-identification risk disclosed. |
| Durable retained scientific dataset (user override) | Partial | Atomic immutable repository plus durable de-identified outbox and lifecycle close/recovery implemented. Same-ID retry, stored-byte verification and restart tests pass. Public schema/listing/exact-byte downloads now exist in REST. Active checkpoints, final-outbox precedence and actual host SIGKILL/restart recovery are verified locally. Dataset licensing and hosting remain pending. |
| Durable active scientific checkpoints (user override) | Implemented | Verified sequence/hash receipts, exact-byte retries, exclusive store ownership, admission-gated recovery, corrupt-record rejection and final-outbox cleanup ordering. Both actual hosts recover the same case after SIGKILL; no raw-session restoration or power-loss guarantee. See `checkpoints.md`. |
| Retention disclosure to every API client (user override) | Partial | REST authentication and versioned acknowledgment are checked before polling the body; all responses carry the policy version/link, and creation returns full disclosure. Twin construction also enforces acknowledgment. OpenAPI includes the full disclosure and acknowledgment contract. MCP initialization, policy resource and tool results disclose retention; version acknowledgment precedes base64 decoding, but JSON receipt/parsing necessarily comes first. |
| Public dataset schema, listing, case download and licensing | Partial | Schema 2 includes observation windows and flow location; strict recovery, bounded-memory listing and repository get exist. REST serves schema, paginated listing and immutable downloads. Dataset card/license metadata and hosting remain pending. |
| Six MCP tools and JSON schemas (§7.1) | Partial | Native stdio initialization, version negotiation, schema-derived discovery/results, scoped cancellation, six declared tools, resource/status queries and shutdown retention are implemented. Real 1D/stent/bypass/export workflows use the official SDK; 3D fields, hyperemic FFR/WSS and anatomical targets remain explicit unsupported errors. See `mcp.md`. |
| REST create/intervene/simulate/delete (§7.2) | Partial | `hemo-api` implements authenticated routes, strict bounded multipart/JSON, separate compute/control capacity, 1D simulation and result pagination, geometry exports, cancellation, lifecycle close/retries and local host startup/shutdown. Actual synthetic HTTP workflow verified. Specified GPU 3D inference and deployment validation remain pending. |
| 60 Hz WebSocket pressure/flow stream (§7.2) | Implemented | Actual 1D worker progress, nominal 60 Hz packets, bounded shared history, explicit gaps/provisional/committed provenance, browser one-use tickets, state/expiry/cancellation and bounded sends implemented. Exact frame parity, timer behavior and real TCP backpressure tested; see `streaming.md`. No hard real-time or 3D-field guarantee. |
| OpenAPI 3.1 (§2,7) | Implemented | OpenAPI 3.1.1 is generated from the shared route inventory and strict request/serialized response DTOs. Public contract route reflects host limits and retention policy; standards, reference, snapshot and actual HTTP response checks pass. See `openapi.md`; independent client-generator coverage remains unverified. |
| Binary glTF/VTP fields export and compression (§7.1–2,9) | Implemented | Unit-labelled pressure/velocity/WSS/TAWSS/OSI arrays; GLB, embedded glTF, zlib VTP and optional gzip. Independent glTF/VTK readers verify selected fields; multiblock VTP round trip tested. REST and MCP geometry export are integrated; real simulated 3D fields remain pending. |
| End-to-end scan → LAD stent → post-op FFR (§9) | Partial | Synthetic CT → surface → clip → visualization, segmented Y → stent → refreshed branch graph, and stent → refreshed wall/geometry → piecewise 1D/RCR networks pass as separate synthetic pipelines. LAD identification, integration of trained 3D fields, patient-specific network/hyperemic simulation and end-to-end FFR acceptance remain pending. |
| Consumer GPU support/performance (§1–3,5,9) | Partial | Actual Vulkan compute and timestamp queries verified on AMD RX 6600 XT. Synthetic roughly 100k-vertex/32-capsule benchmark separates GPU execution from validated full-operation costs. Broader hardware coverage and full <10 ms latency remain pending. |

## Bypass revisions after resection

The [integration contract](post-resection-bypass.md) connects tagged graft geometry to immutable revisions and the existing flow/retention transaction. A shared lumen-binding interface checks terminal/cap, graph/shell and cycle/handle correspondence for both resection and bypass. Loops and joins between disconnected remnants retain cap identities, terminal conditions, material/history ancestry and all unrelated components. The existing REST/MCP bypass input now supports this path, with updated generated descriptions.

The [native workflow](evidence/post-resection-bypass-native-workflow.json) and [release HTTP/MCP workflow](evidence/post-resection-bypass-adapter-workflow.json) cover three synthetic cases each. They check geometry, radii, ancestry, closed boundaries, simulation-state invalidation, conservation, individual-case projection, checkpoints and local publication. Both transports produce matching meshes, terminal status, numerical summaries and scientific cases. These selected fixtures do not establish patient accuracy. Some otherwise valid input plans still produce unresolved Boolean output contacts; the existing guard rejects them and preserves the prior revision. General Boolean robustness remains unfinished.

The [check record](evidence/post-resection-bypass-checks.json) records compatibility checks, frozen regressions and artifact provenance. The final check record pins **214 source/contract/fixture/script files, 17 successful commands and six release artifacts**. **281 workspace release tests pass on both Rust 1.95.0 default features and Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting, generated-contract equality and **three actual RX 6600 XT GPU regressions**. Prior native anatomy arrays and resection correspondence diagnostics remain exact; source, log, artifact, retained-case and final-executable hashes are verified. The accepted ordinary bypass timing and individual-case disclosure policy are unchanged. Trained 3D fields, patient-specific validation, external dataset hosting/licensing, full memory cleanup and remaining performance requirements still need work.

## Bypass geometry after resection

The [tagged bypass geometry contract](lumen-bypass.md) adds immutable wall union with bidirectional cap support/area checks, boundary-patch identity and protected smoothing. It supports both a loop inside one retained component and joining two disconnected components while preserving unrelated remnants. Known-path graft attachment now reports whether it joins components and retains existing branch/terminal ancestry. The [synthetic workflow](evidence/lumen-bypass-workflow.json) independently checks all three cases, including nonplanar caps, exact cap vertices/rims, component/cycle counts, containment, wall radii and host paths. An unresolved pinned-backend edge contact remains an explicit rejection with a preserved regression.

The subsequent [bypass after resection](post-resection-bypass.md) integration connects tagged geometry to revisions, flow, retention and REST/MCP. This earlier geometry snapshot alone did not establish those operations. The accepted ordinary bypass timing and individual-case retention policy are unchanged.

The [final check record](evidence/lumen-bypass-checks.json) pins 211 source/contract/fixture/script files, 13 successful commands and three release artifacts. **278 workspace release tests pass on Rust 1.95.0 default features and 278 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting and **three existing RX 6600 XT GPU regressions**. Geometry and CPU intervention dependency boundaries are verified. The previous root/pre-graft/post-bypass expansion/final arrays and all three post-resection expansion surface/graph/tagged-lumen arrays remain identical. Source, log, artifact, final native-executable and frozen-baseline hashes are verified. Solver, twin, retention, service, transport and contract sources remain unchanged from the preceding snapshot.


## Expansion after resection

The [expansion contract](post-resection-expansion.md) documents immutable wall-coordinate updates with exact artificial-cap protection and a separate tagged-lumen centerline refresh interface. Stents and angioplasty now work after repeated or intersecting cuts, including disconnected host/graft remnants. Fresh Delaunay/Voronoi paths preserve branch IDs, terminal identities, fixed endpoint positions and closed cut conditions. Final embedding and whole-segment clearance validation precede the atomic revision/flow/retention commit. [bypass after resection](post-resection-bypass.md) is now implemented.

The [native workflow](evidence/post-resection-native-workflow.json) exercises graft stenting and host angioplasty in three synthetic resection cases, including state invalidation, revision selection, individual-case checkpoints and local publication. Independent arithmetic checks cap coordinates, endpoint/branch/component identity, physical-wall radii, increased clearance, rounded retained data and conservation. The [release adapter workflow](evidence/post-resection-adapter-workflow.json) verifies matching geometry, terminal status, numerical summaries and scientific cases through HTTP and the official MCP SDK. These are reused synthetic integration fixtures; they do not establish patient accuracy or external publication.

The [final check record](evidence/post-resection-checks.json) pins 204 source/contract/fixture/script files, 16 successful commands and four release artifacts. **270 workspace release tests pass on Rust 1.95.0 default features and 270 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting and **three actual RX 6600 XT hardware tests**. The previous native root/pre-graft/post-bypass expansion/final arrays and all three unexpanded resection surface/graph/tagged-lumen arrays remain exact. Dependency boundaries, generated contracts and source/log/artifact/final-executable hashes are verified. The adapter workflows were rerun against final default-build hosts after MSRV testing replaced their executables. At that snapshot, post-resection bypass remained pending; [bypass after resection](post-resection-bypass.md) is now implemented. Trained 3D fields, patient validation and external dataset hosting/licensing remain unfinished.


## Resection adapters and terminal status

The [REST/MCP resection contract](resection-adapters.md) exposes shared validated halfspace parameters, sealed cut ends, repeated cuts, current terminal boundary configuration, revised geometry export and individual-case publication. Unknown fields, malformed vectors, invalid normals/counts and invalid geometry are rejected through the established transactional handlers. Status identifies sealed cuts without exposing private terminal ancestry IDs. Shared capability lists now include the previously omitted bypass and REST coupled solver as well as resection.

The [release workflow](evidence/resection-adapter-workflow.json) uses actual HTTP and the official MCP SDK for repeated distal cuts under a cardiac circuit, two disconnected sealed vessels, and graft-middle removal under the existing prescribed-flow fixture. Both hosts produce identical meshes, branch/terminal status, numerical run summaries and rounded scientific cases. Independent checks cover export topology, halfspaces/caps, sampled pressure/flow means, volume conservation where directly exposed, rollback, receipts and cleanup. These are local synthetic checks, not independent patient validation or external publication.

The [check record](evidence/resection-adapter-checks.json) pins 203 files, 12 successful commands and two release artifacts, including the [post-bypass adapter regression](evidence/bypass-adapters-resection-api.json). **265 workspace release tests pass on Rust 1.95.0 default features and 265 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting, release-generated contract equality and dependency boundaries. Source/log/artifact/current-executable, exported GLB and retained-case hashes were verified. Native anatomy, flow, retention and IO sources are unchanged from the preceding snapshot; prior GPU evidence remains historical. [bypass after resection](post-resection-bypass.md) is now implemented. Trained 3D fields and external dataset hosting/licensing remain unfinished.

## Native resection revisions and flow

The [native resection contract](resection-revisions.md) adds immutable resection actions, persisted wall/cap provenance, interval-based material/history transfer and stable terminal identities. New cuts are sealed at either branch end. Removed originals retain private saved conditions for selecting earlier or sibling revisions; RCR and circuit parameters are restored by identity. Retention preflight and network assembly precede state commit, with stale-job cancellation and region invalidation only on success.

The [release workflow](evidence/resection-revision-workflow.json) checks three synthetic bypass cuts through simulation, revision selection, checkpoints and final local individual-case publication. Independent Python arithmetic checks path and annotation ancestry, terminal conditions, wall radii, volume ledgers, rounded anatomy and sampled hemodynamic means. Disconnected sealed components conserve storage; a coupled configuration losing every circuit port is rejected. The host geometry exactly matches the preceding frozen synthetic bypass. These results do not establish patient accuracy or public dataset hosting.

The [check record](evidence/resection-revision-checks.json) pins 198 files, 15 successful commands and three release artifacts. **261 workspace release tests pass on Rust 1.95.0 default features and 261 on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both, formatting, two actual RX 6600 XT tests and native/HTTP/MCP post-bypass regressions. The prior native root, pre-graft, both expansion stages and final surface/graph arrays remain exact. Source/log/artifact/current-executable, baseline and retained-case hashes were verified. REST/MCP resection is now exposed by the adapter layer above. [Stent/angioplasty after resection](post-resection-expansion.md) is now implemented; [bypass after resection](post-resection-bypass.md) now preserves cap provenance through its CSG interface. The accepted standalone bypass timing and individual-case retention policy are unchanged.

## Resection geometry and boundaries

The [resection geometry contract](resection-geometry.md) documents a tagged lumen representation, clipping face ancestry, physical-wall clearance queries and explicit terminal/cap binding. Connected cut faces can form one nonplanar patch across several planes. Original port identity and physical-wall provenance survive repeated resection. Every boundary patch must match one graph terminal; graph components and cycle ranks must match closed mesh components and handle counts. Ambiguous rims, missing caps/loops, unrepresented components and nested cavities are rejected.

The [release workflow](evidence/resection-geometry-workflow.json) independently checks six synthetic cases, including intersecting cuts, a terminal on their shared ridge and repeated resection. Python verifies face support, patch connectivity/perimeters, cap membership, graph/shell correspondence, retained intervals, wall radii and analytic box volumes. The prior bypass source arrays and retained graph positions/branches are preserved. This establishes geometry integration on synthetic fixtures. The subsequent native revision integration below adds boundary laws and atomic revision/state/retention changes; REST/MCP resection is now exposed by the subsequent adapter layer above.

The [geometry check record](evidence/resection-geometry-checks.json) pins 192 files, 15 successful commands and three release artifacts. **251 full-workspace release tests pass on Rust 1.95.0 with default features, and 251 pass on Rust 1.88.0 CPU-only**, with Clippy warnings denied on both and formatting checked. Both opt-in RX 6600 XT tests and the existing native/HTTP/MCP post-bypass workflows pass. The frozen native workflow's root, pre-graft, expansion-stage and final surface/graph arrays remain identical. Dependency boundaries and source, log, artifact, executable and baseline hashes were verified.

## Resection topology

The [resection topology contract](resection-topology.md) documents an isolated halfspace-clipping module and shared branch-interval ancestry. It retains all components, reserves original branch IDs, reports removed external endpoints separately from new cut terminals and rejects ambiguous contacts or exhausted budgets. Graft insertion keeps its existing type paths through re-exports of the shared correspondence types.

The [release workflow](evidence/resection-topology-workflow.json) composes graph clipping with existing mesh clipping, constrained-Delaunay caps, solid validation and wall-clearance refitting. Three cuts on the frozen synthetic bypass produce distal truncation, two disconnected middle vessels and removal of the graft's middle. Independent Python arithmetic verifies interval coverage, ports, components, cap membership and wall radii. The source mesh/graph exactly match the earlier frozen bypass fixture; this is reused-fixture integration evidence. Cap-to-terminal correspondence is covered by the subsequent geometry layer above. The later native integration above adds atomic revisions, flow boundaries and retention; API resection is covered by the subsequent adapter layer above.

The [check record](evidence/resection-topology-checks.json) pins 185 files and eight successful commands. **70 intervention/twin/lifecycle release tests pass on Rust 1.95.0 with default features, and 70 pass on Rust 1.88.0 CPU-only**, with full-workspace Clippy warnings denied on both, formatting and the composed release workflow. The preceding snapshot's GPU, geometry, solver, revision, lifecycle and adapter implementation files are unchanged. Prior hardware and transport evidence is retained as historical evidence; this addition does not claim new runs of those workflows.

## Post-bypass expansion

The [post-bypass contract](post-bypass-expansion.md) documents topology-guided Voronoi refresh and the native/API integration. New paths use a freshly constructed Delaunay/Voronoi diagram, disjoint nearest-reference-branch regions and fixed physical junction anchors. Branch IDs and endpoint incidence survive stents and angioplasty. Whole-segment clearance, closed-wall embedding, path contacts, sampled two-way correspondence and explicit work limits are checked before the new revision becomes visible. This is guided refresh of known topology, not automatic discovery of unknown vascular connections or unrestricted junction motion.

The [native workflow](evidence/post-bypass-native-workflow.json) applies graft insertion, a graft stent and host angioplasty, then verifies flow, actual-wall radii, updated material/history projection, durable checkpoints and one retained scientific case. The [release adapter workflow](evidence/post-bypass-adapter-workflow.json) checks equivalent graft stents through HTTP and the official MCP SDK, with matching geometry, branch status and scientific values. Native twin tests cover prescribed and closed-cardiac models, rollback on refresh exhaustion, worker cancellation and reset behavior.

Curved hard unions exposed an f32 minimum-ordering ambiguity in the GPU projector. Ambiguous competing directions now request explicit f64 CPU refinement, counted in `cpu_refined_vertices`; ordinary vertices still use GPU results. Hardware checks measure coordinate and radius differences separately from the field-residual criterion. The initial failure and subsequent correction are preserved in the check evidence. The accepted approximately 85 ms bypass insertion baseline is unchanged in scope; this full refresh is a separate operation.

The [post-bypass check record](evidence/post-bypass-checks.json) pins 180 source/contract/fixture/script files, 18 successful commands and seven release artifacts. **239 default workspace tests pass on each of Rust 1.88.0 and 1.95.0**, with Clippy warnings denied on both and formatting checked. **161 CPU-only release tests** and **two actual RX 6600 XT tests** pass, along with bypass-only, HTTP, MCP, streaming and closed-circulation crash/recovery workflows. The curved-graft hardware run refined 429 of 936 moved vertices, with maximum CPU/GPU surface difference 4.873e-10 m and midpoint-radius difference 5.963e-9 m. The unchanged root/pre-graft/initial-bypass arrays match the prior frozen native workflow exactly. All source, log, artifact and current executable hashes were verified; the earlier check records remain intact. These synthetic integration checks do not establish patient accuracy or public hosting.

## Geometric bypass primitive

The [bypass geometry contract](bypass-geometry.md) describes the new isolated spline, CSG and embedding interfaces. The [release record](evidence/bypass-workflow.json) preserves a synthetic host/graft union, all mesh arrays, diagnostics, independent topology/volume/GLB checks and a visual preview. The [geometry checks](evidence/bypass-checks.json) pin that source snapshot. A subsequent graph module adds loop-preserving branch splits, stable ancestry and interval/port correspondence; its [release workflow](evidence/bypass-topology-workflow.json) and [checks](evidence/bypass-topology-checks.json) cover that addition. The subsequent revision layer integrates these mappings with material/history transfer, final-lumen clearance validation, terminal ancestry, native twin flow state and retained scientific cases. REST/MCP selection and topology-guided post-bypass expansion are implemented.

The user accepted the approximately 85 ms synthetic bypass operation on 2026-10-25. The preview rerun measured 86 ms. Bypass optimization is deferred while functional integration proceeds; the original sub-10 ms target has not been demonstrated, and this acceptance does not establish latency for other operations or the complete system.

The geometry pass completed **216 default tests on each of Rust 1.88.0 and 1.95.0**, Clippy with warnings denied on both, formatting, **63 CPU-only geometry/intervention tests** and both opt-in hardware tests on the AMD RX 6600 XT. Release REST, MCP, WebSocket and closed-circulation crash/recovery workflows passed. The check record documents reuse of the intact Rust logs after a preview-only Python change; the revised preview workflow was rerun. These results cover the standalone geometric primitive and existing adapter operations, not an integrated bypass simulation.

The graph addition then passed **25 intervention tests** with default features on Rust 1.95.0 and CPU-only on Rust 1.88.0, full-workspace Clippy on both, formatting and the release geometry/graph workflow. Five new tests cover same/cross-branch attachments, existing junctions and cycles, reversed paths, curved/radius-varying hosts, interval/port transfer, stable IDs, snapping and rejection limits. The independent example has 67 nodes, four branches, one cycle and unchanged terminal nodes; host interpolation agrees within 7e-18 m. The latest geometry timing is 85.4 ms. No production solver/adapter or existing geometry kernel changed in that addition; prior broad regressions remain tied to their preceding snapshot.

## Bypass REST and MCP integration

Both adapters now accept the same strict bypass parameter object through `hemo-service`: current landing branches/arc positions, absolute cubic controls in millimetres, lumen radius and explicit effective wall. The native atomic revision path performs geometry validation, graph splitting, final-wall radius measurement, boundary remapping, network assembly and retention admission. Clients discover the revised branch IDs through status. The [REST](api.md) and [MCP](mcp.md) contracts document shapes, units and failure semantics; post-bypass stent/angioplasty is covered by the topology-guided integration above.

The [release adapter workflow](evidence/bypass-adapter-workflow.json) runs the same synthetic plan through actual loopback HTTP and official MCP SDK calls. It verifies the one-handle GLB surface, original ports, four-branch simulation, strict-field rejection, failure rollback, receipt bytes and agreement of scientific cases after removing the independently generated case IDs. This reuses the same engine and is not an independent physical validation. The case projection remains the existing generalized allowlist; raw geometry, controls and revision identifiers are excluded. No case is published externally.

The [adapter check record](evidence/bypass-adapter-checks.json) pins 177 source/contract/fixture/script files, 14 successful commands and five release artifacts. **235 default workspace tests pass on each of Rust 1.88.0 and 1.95.0**, with full-workspace Clippy warnings denied on both and formatting checked. **48 CPU-only adapter tests** also pass. Existing [HTTP](evidence/api-workflow-bypass-adapter.json), [MCP](evidence/mcp-workflow-bypass-adapter.json), [WebSocket](evidence/stream-workflow-bypass-adapter.json) and [closed-circulation crash recovery](evidence/checkpoint-workflow-bypass-adapter.json) regressions pass. The record preserves an initial failed test run caused by the old empty-bypass positive schema fixture and the corrected final run. All 119 tracked native module files outside the adapters/shared service match the prior revision baseline; its GPU and independent numerical/geometry evidence is reused explicitly, without claiming a new hardware run.

## Bypass revision and retained-case integration

The [revision workflow](evidence/bypass-revision-workflow.json) builds a real bypass in a synthetic stenosed tube through the native lifecycle, then runs the revised 1D network and finalizes one de-identified individual case. It preserves the original ports, creates a four-branch loop, splits the earlier material annotation across three host pieces and assigns the explicit graft wall. Independent checks compare every node radius to triangle-distance arithmetic, verify graph/mesh topology, integrate published observation means and compare exact checkpoint/final/reopened bytes. The [check record](evidence/bypass-revision-checks.json) pins that native-integration source snapshot and commands.

Twin tests exercise both prescribed and closed-cardiac configurations, boundary remapping when selecting earlier/later revisions, fresh numerical state, stale-worker rejection and preservation of live results/regions/jobs on assembly or owner-validation failure. A lifecycle test verifies that 86 prior annotations split into 259 entries after grafting and are rejected before the live revision changes. The source history remains action-oriented; retained entries describe affected pieces on the final graph and are not a procedure count.

The integration passed **231 default workspace tests on each of Rust 1.88.0 and 1.95.0**, full-workspace Clippy with warnings denied on both, formatting, **109 CPU-only geometry/intervention/twin/lifecycle tests**, and both opt-in GPU tests. Release [REST](evidence/api-workflow-bypass-revision.json), [MCP](evidence/mcp-workflow-bypass-revision.json), [WebSocket](evidence/stream-workflow-bypass-revision.json) and [closed-circulation crash/recovery](evidence/checkpoint-workflow-bypass-revision.json) regressions passed against the shared-state changes. These adapter regressions exercise supported stent/simulation paths; they do not imply API bypass availability.

The approximately 85 ms primitive timing remains accepted. A separate release observation measured about 112 ms for revision construction, clearance validation, network rebuild and durable checkpointing. These timings cover different fixtures and operations and are not a benchmark distribution. Patient accuracy, trained 3D inference and public dataset hosting remain unfinished.

## Closed circulation integration

[Explicit circuit configuration](cardiac-integration.md) now connects the 0D/1D model to revision-bound twin workers, REST and MCP. Compartment state and the arterial network share commit, cancellation, reset and work/output limits. Live responses and retained individual cases distinguish `coupled0d1d` from prescribed `wave1d`. Supplied CO remains input provenance in closed mode; no cuff/CO/LVEF-to-heart calibration is implied. All distal API ports currently share one explicit compartment and per-port resistance values.

The earlier cardiac integration pass had **203 default tests passing on each of Rust 1.88.0 and 1.95.0**, Clippy with warnings denied on both, a formatting check, and **94 CPU-only coupling/dataset/adapter tests**. Two hardware tests remain excluded; all 19 geometry/intervention source files match the prior coupling snapshot. The [integration check record](evidence/cardiac-integration-checks.json) and [closed-loop crash workflow](evidence/closed-circulation-workflow.json) carry source/fixture/contract provenance for that earlier integration snapshot. The latter verifies both release hosts, exact retained-case bytes across restart, a generated pulse and independent combined-volume arithmetic. Prior pass counts below remain historical. Patient accuracy, 3D coupling, dataset hosting/licensing, memory cleanup and full-system latency remain unfinished.

## Current acceptance commands

```sh
cargo test --workspace --locked
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo fmt --all -- --check
```

Use the command results from the current checkout; earlier green output does not cover later changes. CI runs these checks on the minimum and stable toolchains. Hosted runs have been observed; their changing status is linked from the [current checkpoint](checkpoint-current.md). Experimental pretrained-model reference parity is documented below. External deployment, public dataset publication and patient validation remain pending.

The earlier cardiac coupling pass had **196 default tests passing on each of Rust 1.88.0 and 1.95.0**, with Clippy warnings denied and formatting checked on both. The CPU-only coupling/dataset/adapter subset passes **87 tests**, and the separate CPU-only intervention suite passes **16**. The [coupling check record](evidence/coupling-checks.json) pins source, logs, production dependency trees and six release workflows. It records a corrected workflow-runner argument and verified reuse of completed checks against unchanged compiled source. GPU hardware tests remain excluded from this pass; geometry/deformation sources are unchanged from the earlier hardware-verified MCP snapshot.

The new [cardiac coupling module](coupling.md) conserves combined compartment/vessel volume using the same physical port flows at both integration stages. Tests verify rejected-stage rollback, both vessel orientations, exact RC decay, fixed-grid time refinement and a four-chamber circulation whose generated output responds to arterial resistance. The [release numerical record](evidence/coupling-workflow.json) contains explicit synthetic inputs, all cell/compartment/port samples, independent arithmetic checks, work/resource observations and measured cycle endpoint changes. These establish the stated numerical properties; patient calibration, 3D exchange and clinical predictive accuracy remained pending; the subsequent twin/API integration is described above.

The [REST](evidence/api-workflow-coupling.json), [MCP](evidence/mcp-workflow-coupling.json), [WebSocket](evidence/stream-workflow-coupling.json), [lifecycle](evidence/session-workflow-coupling.json) and [SIGKILL recovery](evidence/checkpoint-workflow-coupling.json) regressions exercise the existing prescribed-inflow adapter paths after the shared network-kernel change. Their retained individual cases and cleanup are verified. That historical pass did not select the closed cardiac model. The subsequent integration adds explicit circuit selection.

The earlier checkpoint implementation passed **187 default tests on each of Rust 1.88.0 and 1.95.0**, with Clippy warnings denied and formatting checked on both. The CPU-only dataset/state/lifecycle/service/API/MCP subset passes **80 tests**. The [checkpoint check record](evidence/checkpoint-checks.json) pins source, generated contracts, command logs and release workflows. The two opt-in GPU tests were excluded from that pass; its geometry, intervention and numerical solver sources were unchanged from the earlier hardware-verified MCP snapshot.

The [checkpoint contract](checkpoints.md) covers acknowledged active snapshots, pending-write semantics, exclusive ownership and final-outbox precedence. The [actual crash workflow](evidence/checkpoint-workflow.json) kills both release hosts after acknowledged scientific updates, then verifies exact case bytes through two restarts, no duplicate publication, competing-host rejection and preserved malformed-record startup failure. MCP is also killed during a new simulation, retaining its previous completed result. This demonstrates process-crash recovery on one local filesystem, not raw-session resumption or power-loss durability.

The updated [MCP](evidence/mcp-workflow-checkpoints.json), [REST](evidence/api-workflow-checkpoints.json), [WebSocket](evidence/stream-workflow-checkpoints.json) and [lifecycle](evidence/session-workflow-checkpoints.json) workflows verify their actual retained cases and empty checkpoint/outbox records. A real WebSocket failure-injection test additionally verifies a terminal `retention_pending` error after live numerical commit, retrieval of the committed result, checkpoint repair without rerunning it, and successful replacement by a later run. Dataset hosting/licensing, trained 3D inference, complete cardiac multiscale coupling, patient validation and complete memory cleanup remain unfinished.

The earlier MCP integration pass recorded **176 default tests passing on each of Rust 1.88.0 and 1.95.0**, with Clippy warnings denied and formatting checked on both. Both hardware regressions also passed explicitly on the AMD RX 6600 XT, including GPU deformation followed by the changed centerline extractor. The [MCP contract](mcp.md) and [generated tool catalog](mcp-tools.json) describe six native stdio tools, required model choices and unsupported scientific capabilities. Shared `hemo-service` DTOs/construction keep REST and MCP consistent without coupling the transports.

The [MCP integration check record](evidence/mcp-checks.json) pins that source, contracts, fixture, all command logs and workflow artifacts. It also verifies 60 CPU-only adapter tests, no production GPU/validator dependencies in the adapters, and no Tokio/Axum dependency in the shared service. The [official SDK workflow](evidence/mcp-workflow.json) covers 15 MCP tool calls, baseline and stented runs, retained-case receipts, EOF/SIGTERM finalization and the preserved abrupt-start numerical rejection. The [REST regression](evidence/api-workflow-mcp.json) retains 15-call contract/publication coverage; the [stream regression](evidence/stream-workflow-mcp.json) verifies 88 delivered frames plus 4913 explicit gaps against all 5001 canonical frames. The [reused aortic fixture](evidence/centerline-mcp.json) reproduces the earlier exact graph hash and geometric comparison. These are local software/numerical checks, not external publication, independent clinical accuracy or full-system completion.

Earlier OpenAPI module pass: **163 default tests passed on each of Rust 1.88.0 and 1.95.0** (154 integration tests, eight unit tests and one compile-fail dimensional doctest). Clippy passed with warnings denied and formatting passed on both toolchains. The two hardware-specific tests remain ignored in default runs; the numerical/GPU implementation was unchanged in this module. The generated contract covers 16 operations and 40 schemas, with standards/reference/snapshot checks and actual HTTP JSON-response validation. The [OpenAPI check record](evidence/openapi-checks.json) pins source, contract, validation fixture and log hashes; 49 CPU-only adapter tests also passed on Rust 1.88, and the production API tree excludes both `wgpu` and the dev-only `jsonschema` validator. Earlier [streaming checks](evidence/stream-checks.json) (159 tests) and [API checks](evidence/api-checks.json) (145 tests) remain historical source snapshots.

The [REST adapter contract](api.md) describes authentication, pre-body policy acknowledgment, numerical model choices, concurrency and the remaining deployment boundary. Its [synthetic TCP workflow](evidence/api-workflow-openapi.json) exercises 15 HTTP calls, checks the served contract against its exported artifact, and verifies a single immutable retained case, receipt hash, deletion retry, empty outbox and graceful SIGTERM exit. The [OpenAPI-era streaming workflow](evidence/stream-workflow-openapi.json) uses a browser ticket and verifies every delivered sample against the full 5001-frame committed result, exact gap accounting, closure and one retained case with an empty outbox. [Streaming contracts](streaming.md) describe provisional results, bounded buffers and cadence limits. No external service or patient data is involved; the [earlier REST workflow](evidence/api-workflow.json) remains a historical snapshot.

The [lifecycle check record](evidence/lifecycle-checks.json) pins the earlier lifecycle source and log hashes. It predates the API module. The [session workflow](evidence/session-workflow.json) records synthetic simulation, exact idle expiry, a write that takes effect before returning an error, registry/storage reconstruction and same-record recovery. It verifies one local dataset case, identical stored bytes and an empty outbox. [Lifecycle contracts](lifecycle.md) describe privacy boundaries, retry states and the last-durable-snapshot recovery boundary. Earlier twin/network/intervention records remain historical snapshots rather than attestations of later source changes or current performance.

The earlier opt-in pinned VMR aortic fixture completed on the release example; `centerline-validation.md` preserves that run's hashes, geometric comparisons and CPU/resource observations. That original run predates intervention changes; the MCP pass repeated the same fixture as a regression, with its own frozen record. These results cover only their stated software/numerical properties, not clinical prediction accuracy. `vtkio`, used only for independent interoperability tests, brings dev dependencies with future-compatibility notices; they are absent from the production IO dependency path.



The [trained 3D adapter check record](evidence/surrogate3d-checks.json) now pins
231 source files and 22 successful commands. Rust 1.95 default and Rust 1.88 CPU
workspace runs each pass **296 tests**, Clippy and formatting pass, and all four
opt-in hardware tests pass (three existing intervention tests plus the new
large-reduction regression). A CubeCL dispatch-tail defect found by full-case
GPU validation was reproduced and avoided with bounded reductions; both
full-size cases now match the Python checkpoint and repeat identically. The
[SE(3) evidence](evidence/surrogate3d-equivariance.json) additionally checks all
11 stages on a fixed-hierarchy procedural graph. Existing implementation and
API/retention contracts remain unchanged; among the prior snapshot's inputs,
only the lockfile and CI configuration changed. These are operator acceptance
results, not complete scientific or system acceptance.

The [native tetrahedral preprocessing module](surrogate-preprocessing.md) now
builds the trained adapter's complete three-scale graph from supplied labelled
volume elements. Its [check record](evidence/surrogate-preprocess-checks.json)
pins 243 files and 28 successful commands, with **303 workspace release tests
passing on both Rust 1.95 default and Rust 1.88 CPU-only**, Clippy and formatting,
and all four hardware regressions. All 11 preprocessing arrays match Python
exactly for both released volumes; graph repeats are byte-identical and native
CPU/GPU inference passes all 11 stages with identical repeated predictions.
Native preprocessing takes about 3.0–3.8 s; GPU inference takes about 0.59–0.69 s.
The explicit-start profile's descriptive CFD errors are 5.44%/8.99%; these are
separate observations from the earlier frozen graphs, not evidence of improved
accuracy or independent patient validation. This closes supplied labelled-volume
preprocessing, while volume meshing from a surface, anatomical boundary labels,
physical units, pressure/WSS, unsteady conditioning and physiological API
integration remain unfinished.


The [SI volumetric field module](volume-fields.md) connects supplied typed velocity
and pressure fields to P1 gradients, constitutive viscosity, boundary flow,
fluid-on-wall shear and temporal TAWSS/OSI. It borrows an immutable tetrahedral
mesh and requires explicit wall face IDs; temporal integration rejects different
mesh identities. The [check record](evidence/volume-fields-checks.json) pins 251
source/contract/fixture/script files and twelve successful commands. **318 release
tests pass on Rust 1.95 default and Rust 1.88 CPU-only**, Clippy/formatting and all
four GPU regressions pass, and 48 independent NumPy checks verify the authored
SI flow, fluxes, tractions and analytic convergence. A 117,649-vertex / 663,552-cell
synthetic case took 269 ms for geometry and 36.9 ms for field postprocessing.
This adds a physical postprocessing path; it does not resolve the released
surrogate's units, produce pressure or unsteady model outputs, or complete
physiological twin/API integration and clinical acceptance.

The [volume boundary observation check record](evidence/volume-ports-checks.json) pins 255 source files and twelve successful commands. Eighteen focused field tests pass on each of Rust 1.99 and Rust 1.88; full-workspace Clippy/formatting pass, and 64 independent NumPy checks verify face integrals and analytic channel cases. Existing physical-field outputs match the frozen snapshot exactly. This supplies the boundary reduction for future 3D coupling, not a pressure-capable surrogate or a coupled time integrator.

The [flow prescription check record](evidence/volume-flow-checks.json) pins 260 source files and thirteen successful commands. Twenty-six focused field tests pass on each of Rust 1.99 and Rust 1.88, with workspace lint/format checks on both. Independent NumPy arithmetic verifies 45 prescriptions through 188 comparisons, including 42 actual synthetic circulation samples. Previous port and physical-field outputs remain exact within the documented timing exclusions. This is instantaneous boundary kinematics; pressure inference, a 3D solver and conservative coupled time stepping remain unfinished.

## Public pulsatile reference data

A [pinned AneuG-Flow reference](public-pulsatile-reference.md) adds reproducible acquisition and full-array inspection of one synthetic case with 80 snapshots, 441,558 volume sample points and 32,858 wall points. Pressure, velocity, viscosity and gradients are available, with publisher content identities and CC BY-SA 4.0 dataset attribution. No production Rust code changes in this step. Physical timestamps, tensor unit metadata, volume connectivity, pressure/velocity trained weights, variable boundary-condition coverage and independent held-out validation still need resolution. The [inspection](evidence/public-pulsatile-inspection.json) preserves observed numerical discrepancies; it is not a scientific acceptance certificate.

## Normalized MeshGraphNet core

The [separate MGN operator](meshgraphnet.md) implements general encode-process-decode multigraph inference with explicit normalized matrices, configurable channels, named edge sets, residual ordering and bounded CPU/Vulkan execution. Its [check record](evidence/meshgraphnet-checks.json) pins 273 files and 17 successful commands. Twenty-five surrogate tests pass on each of Rust 1.99 and 1.88, with workspace lint/format and GPU crate lint checks. All 22 stages match independent PyTorch equations on small and 68,922-node procedural 3D graphs on CPU and RX 6600 XT Vulkan; repeats are exact. Authored coefficients are untrained and the four output channels have no assigned physical meaning. No pressure-capable trained model, SI conversion, unsteady coupling, patient accuracy or complete-system latency acceptance is claimed.

## Pulsatile training and native ordinal rollout

The [research training/export workflow](pulsatile-training.md) now fits explicit pressure/velocity increments from the pinned AneuG case and checks all source-unit reconstruction and autoregressive steps natively. The [check record](evidence/pulsatile-training-checks.json) pins 276 source files and 26 successful commands, with all preceding 273 sources unchanged. Two selections pass all 15 normalized stages and their complete 15-frame rollouts on CPU and Vulkan, with exact repeated trajectories and admission/overwrite rejection checks. Rust 1.99/1.88 lint and formatting checks pass. Scientific model acceptance fails: the first trained checkpoint performs worse than persistence, and the refined selector chooses the untrained linear-extrapolation initialization. One sampled geometry and reused development frames are not independent patient validation. Trained physiological pressure/velocity inference, verified units/time, full boundary conditioning and conservative 3D coupling remain pending.

The subsequent [geometry-separated experiment](pulsatile-multicase.md) uses four pinned synthetic cases, training on two and freezing validation-selected weights before loading the evaluation case. Update 3,000 of 6,000 improves held-out one-step velocity (2.076% relative L2) and pressure against persistence and linear extrapolation. Its 78-step forecast fails against persistence for both fields: velocity error is 73.487% versus 40.859%. The [software record](evidence/pulsatile-multicase-checks.json) pins 280 sources and 21 successful commands, with all preceding 276 sources unchanged. It verifies training-only statistics, fixed geometry splits, selection chronology, seven artifact/overwrite guards, all 15 normalized stages and full 78-step CPU/Vulkan trajectories on validation and evaluation geometries. Exact native repeats pass; no Rust change or new Cargo test run is claimed. One synthetic held-out geometry is not independent patient validation, and it becomes development data if subsequent changes use this result.

The [direct geometry/index operator](direct-phase-operator.md) removes true CFD fields from the inference input and predicts all 80 snapshots independently. A 176,836-parameter fit selects update 1,500 of 6,000, but fails the validation pressure comparison against training-only nearest-point transfer (118.535 versus 59.551 source-unit RMSE). The fresh `stable_5` case is acquired and byte-verified but remains unopened. An initial metric precision issue is corrected; the deterministic rerun reproduces exactly the same weights and selection loss. The [check record](evidence/phase-operator-checks.json) pins 285 sources and 18 successful commands, with all preceding 280 unchanged. Rust 1.99/1.88 lint/format, all 19 normalized CPU/Vulkan stages, complete 80-snapshot field parity, exact repeats and 17 input/freeze/query-order checks pass. A separate public coronary-reference preflight preserves labelled boundaries, a volume mesh, 20 field-array suffixes and closed-loop solver inputs; field decoding, correspondence and physical unit/time validation remain pending.

## Imported tetrahedral fields and coronary correspondence

The [bounded VTU reader and native physical workflow](vtu-reference.md) now decode
that coronary reference and verify all 106,315 points, 583,400 tetrahedra and
61 selected nodal arrays. The wall and eight ports form an exact, disjoint,
complete 41,974-face exterior partition; source global node and owning element
identities match. A research example passes the fields through the existing
gradient, traction and port APIs under explicit coordinate/velocity/pressure
scales, with 762 independent numerical comparisons across 20 snapshots. The
physical library still depends only on core and geometry. The [regression
record](evidence/vtu-reference-checks.json) pins 292 sources and 18 successful
commands: 351 workspace tests on each of Rust 1.99 and 1.88, formatting/lint,
14 rejection checks, 65 exact binary repeats and full-volume numerical checks.
It covers this addition and the shared VTP codec refactor. The CGS interpretation has supporting source evidence but no
case-file unit metadata; physical timestamps, trained 3D inference, conservative
coupled stepping, general volume generation/labeling and physiological API
integration remain unfinished. No clinical acceptance follows from importing
the publisher's CFD results.

## Conservative face-flow projection

The separate [face-flow module](conservative-flux.md) adds bounded weighted
least-change local conservation on the supplied tetrahedral mesh. It preserves
explicit boundary values, handles disconnected components independently and
returns corrected face flows without changing nodal velocity or interpreting
its multiplier as pressure. Incomplete-Cholesky conjugate gradients replaces
an initial Jacobi attempt that exhausted its work budget. The full coronary
reference converges in 1,132 iterations; maximum cell imbalance is about
9.00e-18 m³/s under declared scales. Its roughly 28-second CPU cost remains
outside real-time phase targets.

The [check record](evidence/conservative-flux-checks.json) pins 296 sources and
14 successful commands. All 33 field tests pass on both Rust toolchains, with
workspace lint/format, 42 independent geometry/conservation/optimality checks,
six rejection guards and exact repeated binaries/reports excluding wall times.
This is a kinematic projection, not momentum, pressure feedback, reconstructed
nodal/WSS fields or conservative coupled 3D time integration. Those requirements,
trained unsteady inference and physiological acceptance remain unfinished.

## Selected conforming cut and scale check

The [seed-selected conforming cut](tetra-selected-cut.md) splits one connected
plane-intersection component and transfers supplied P1 pressure and velocity
to the resulting meshes. A synthetic U-shaped mesh check exercises the cut,
field transfer and cap observations while leaving the other arm uncut. The
independent audit checks topology, parent conservation, boundary provenance,
interpolants and cap observations; six deliberately corrupted small fixtures
were rejected.

The fixed large case contains 3,577,728 input tetrahedra and produced 3,720,992
output tetrahedra. On the local machine the native generation, cut, field
processing and export took 6.19 s and peaked at 1,441,876 KiB RSS; the separate
audit took 18.26 s and peaked at 2,463,380 KiB. Both passed the declared limits.
The [run and artifact verification](../../validation/selected-cut-scale-large-verification-v1.json)
records source and output hashes and resource observations. This is a single
synthetic geometry, not an anatomical or clinical validation, and the saved
source subset is not the complete build dependency closure. Anatomical
localization, real coronary validation, a pressure-capable unsteady 3D solver,
coupled integration and physiological acceptance remain open.

The [cut-label transfer](tetra-cut-labels.md) now carries explicit wall and
port labels through a selected cut, including distinct IDs for the two cap
sides. Synthetic tests exercise two successive cuts and the existing port graph
and field-observation interfaces. This preserves caller classifications; it
does not infer anatomy, supply a flow solution or validate patient data.

The [disk-to-cut workflow](disk-conforming-section.md) now binds a complete
disk scan and source-section observation to the selected conforming cut. It
rejects a disk containing multiple selected section components rather than
silently accepting the seed component alone. A synthetic VTU import test
exercises explicit field and geometry conversions through cap observations;
no real-coronary dataset or clinical validation is claimed.

The experimental [cut-domain voxel pressure bridge](cut-voxel-pressure.md)
connects the labeled cut geometry to the existing compact CPU pressure-node
solver. It withholds a solver domain when port coverage is insufficient, a
boundary link is unresolved, or sampled clear-link fluid is disconnected. A
synthetic cut cube reaches an eight-step CPU solve; ambiguous and disconnected
synthetic cases are withheld. Anatomical pressure boundaries, adequate voxel
resolution and physical accuracy remain open.

An experimental [compact pressure-reservoir coupling](sparse-pressure-reservoir.md)
now advances named pressure ports with compliant 0D reservoirs using a checked
probe/corrector and atomic commit. Synthetic two- and three-port tests cover
storage and rollback; an aligned-channel comparison matches the existing
reservoir path. This is not a validated anatomical or clinical 3D/0D/1D model.

The [compact channel–reservoir reference check](sparse-reservoir-reference.md)
passes the fixed synthetic aligned-channel accuracy, joint-refinement and
timestep-sensitivity gates against an incompressible modal reference. The
pressure-sensitivity margin is narrow, and the same geometry family was
already observed; no general anatomical or clinical validation follows.

The experimental [compact multiscale circulation path](sparse-multiscale-circulation.md)
now connects compact pressure ports to the closed 0D/1D circulation. Synthetic
tests include a cut-to-voxel-to-circulation run and a matched aligned-channel
comparison. A separate three-port case fails the configured collision-source
limit; its uncapped bookkeeping result does not replace that failure.

The [compact multiscale reference check](sparse-multiscale-reference.md) passes
the fixed synthetic aligned-channel 3D/0D/1D gates against the previously
audited linearized wavefront reference. It uses a 16-cell 1D vessel on an
already observed geometry family; nonlinear and anatomical validity remain open.

A [fixed collision-mode comparison](sparse-multiscale-collision-comparison.md)
on that same synthetic fixture independently reconstructs the recorded mass
ledger. The original limit fails in legacy mode and passes four steps with the
existing opt-in rest-mass correction. This is not a physical accuracy result or
a change to the solver default.

The experimental compact circulation now has a [template-bound checkpoint](sparse-multiscale-checkpoint.md)
that preserves its collision accounting window and supports exact restart in a
separate process on the synthetic aligned-channel fixture. Its checksum is not
authentication, and this software check does not resolve the outstanding
anatomical, pressure-accuracy, GPU or clinical validation gaps.

An experimental [periodic incompressible reference solver](periodic-spectral-flow.md)
now advances smooth three-dimensional periodic velocity fields with a
dealiased Fourier projection and integrating-factor RK4. Analytical and
independent synthetic comparisons pass the declared checks. It provides no
walls or circulation coupling and does not resolve the original lattice
pressure-refinement failure.

The compact multiscale CPU path also has an opt-in
[single-solve transaction](sparse-transfer-preview.md), using transfers
previewed from the committed state. It matches the original path on a synthetic
aligned case and has distinct rejection semantics for the discarded probe.
It remains a staggered research coupling, not an implicit or validated
anatomical model.

The [dynamic small-strain solid](dynamic-elasticity.md) now advances a
lumped-mass tetrahedral elastic model with bounded Newmark transactions and
energy accounting. Analytical, independent dense-system and prescribed
surface-load checks pass. This adds a structural time evolution but does not
yet provide moving-fluid feedback or complete fluid–structure coupling.

The experimental [inertial cavity](inertial-cavity.md) adds bounded two-way
feedback between that solid and a sealed, lumped compressible fluid. Its
synthetic oscillator and independent dense-system checks pass. It does not
resolve fluid momentum or supply a moving-mesh CFD interface.

The [inertial cavity and resistive reservoir](inertial-reservoir.md) now
advance a closed lumped-fluid/solid transaction with storage, transfer and
resistor-dissipation accounting. Synthetic continuous-reference and dense
checks pass. The new path does not yet connect to the 1D network or resolve
three-dimensional fluid motion.

An experimental [inertial cavity and 0D/1D network path](inertial-network.md)
now connects the dynamic wall to the existing closed circulation. Synthetic
volume, interface-work and outer-step sensitivity checks pass; the independent
audit does not re-solve the vessel trajectory, and full network energy and
resolved 3D fluid validation remain open.

An [independent linearized vessel reference](inertial-network-reference.md)
now passes its fixed comparison gates for the inertial network on four vessel
grids. The finest flow trend has limited reference-grid margin, and the short
horizon does not contain a wave crossing the vessel. General nonlinear 1D,
3D and clinical accuracy remain unverified.

The [wave-transit inertial-network comparison](inertial-network-wavefront.md)
failed its fixed spatial-sensitivity gates. A separately planned finer-grid and
smaller-substep follow-up also failed its midpoint sensitivity gate, although
its 256-to-512 change was below the limit. Both failures and the qualified
linearized reference are preserved; neither establishes general 1D or 3D
accuracy.

The standalone 1D vessel now checks the predictor-stage CFL limit before
accepting each step and retries when a changing boundary increases wave speed.
Retries are bounded and failures roll back the transaction. Boundary callbacks
must be deterministic and side-effect free because a rejected predictor can
cause a query at an earlier time. This change is separate from the network
wave-transit spatial-sensitivity failures above; it does not resolve them.

An opt-in [limited finite-volume network scheme](inertial-network-limited.md)
now preserves shared boundary fluxes and transactional coupling. On the fixed
wave-transit fixture it greatly reduces midpoint errors but increases endpoint
errors relative to MacCormack, and its endpoint refinement gate fails. The
scheme remains experimental and the default is unchanged.

The separately selectable [monotonized-central network scheme](inertial-network-mc.md)
reduces endpoint error on the 256- and 512-cell wavefront cases, but its fixed
128-to-256 endpoint sensitivity gate fails. Its existing minmod control
replays exactly. The method is experimental, and MacCormack remains default.

The [RT0 face-velocity reconstruction](rt-face-velocity.md) turns balanced
projected tetrahedral face flows into a volume field with continuous normal
traces and explicit cell divergence. It is a low-order kinematic component;
3D momentum, pressure, no-slip, wall shear and moving-wall coupling remain open.

An opt-in [tetrahedral transient Stokes reference](tetra-stokes.md) now solves
bounded CPU velocity–pressure systems with prescribed exterior velocities.
The fixed non-affine manufactured test fails its pressure-refinement gate,
and cell divergence remains nonzero. This is not an accepted 3D flow solver;
convection, open pressure ports, moving walls and clinical validation remain
open.

The opt-in [MINI tetrahedral Stokes method](tetra-stokes-mini.md) retains
velocity bubbles across steps and passes the fixed manufactured-case gates
that the equal-order method failed. An independent uncondensed solve agrees,
including a second step. This is one observed synthetic fixture with weak,
not pointwise, incompressibility; the broader 3D flow requirements remain open.

The opt-in [tetrahedral lagged-convection step](tetra-oseen.md) includes the
previous MINI bubble field and matches an independent uncondensed assembly.
Its fixed manufactured test fails velocity refinement and fine pressure
gates; a volume diagnostic also finds large pressure error. It is not an
accepted general Navier–Stokes solver.

The opt-in [grad-div Oseen experiment](tetra-oseen-grad-div.md) includes the
full bubble-gradient block and independently reproduces its discrete solution,
but fails its fixed pressure and divergence gates. An exact-force
counterfactual changes the large pressure error only slightly; both outcomes
remain limited to the observed synthetic fixture.

The opt-in [sparse tetrahedral backend](tetra-oseen-sparse.md) allows the
same Oseen fixture to be refined beyond the dense vertex limit. It agrees
with dense controls and the volume errors decrease on finer grids, but the
fixed finest-pressure gate fails at 53.5% against a 50% limit. The 3D solver
is not accepted as a general flow or clinical model.

An experimental [mixed traction boundary](tetra-traction.md) now supports
piecewise constant outward natural traction with absolute pressure and solved
mass-balance checks. Synthetic affine and pressure-driven channel checks pass;
the earlier Oseen accuracy failures and the broader 3D requirements remain open.

An experimental [tetrahedral RCR adapter](tetra-rcr.md) advances multiple
traction ports and capacitor states together with checked backward-Euler
exchange. Synthetic conservation, reverse-flow, replay and timestep checks
pass. Its venous reservoirs are external, and closed 0D/1D circulation,
patient validation and the previously failed 3D accuracy gates remain open.

The separate [closed tetrahedral–circuit adapter](tetra-circuit.md) now binds
traction ports to tracked 0D compartments and checks joint volume conservation,
including direction-dependent circuit connections. Synthetic tests cover a
time-varying chamber, flow reversal and timestep refinement. That adapter does
not connect the 1D network; moving walls, patient validation and failed 3D
accuracy gates remain open.

The experimental [tetrahedral 0D–1D–3D adapter](tetra-multiscale.md) now
connects those fluid ports to the existing closed network/circuit state with
bounded pressure matching and joint rollback. Synthetic reversal, source
replay, conservation and timestep checks pass. The 3D source is constant
within each 1D interval; service integration, moving walls, patient validation
and the failed 3D accuracy gates remain open.

An opt-in [nonlinear tetrahedral step](tetra-nonlinear.md) iterates the full
MINI advection field and passes an independent two-step uncondensed equation
audit. Its fixed non-affine comparison still fails the finest pressure gate
at 53.5% against 50%; the coupled multiscale adapter still uses lagged
convection. General 3D and clinical acceptance remain open.

The separate [quadratic-velocity tetrahedral solver](tetra-p2.md) passes the
same predeclared pressure limit on the reused nonlinear manufactured case:
the finest volume pressure error is 0.261%. Independent two-step equation and
quadrature checks pass. The MINI failure remains failed; clinical validation
remains open.

The [P2 mixed-traction path](tetra-p2-traction.md) passes synthetic exact-field
and no-slip duct flow checks, with independent momentum and continuity audits.
Its original duct audit remains failed because the 81/121-term analytical
series comparison missed its tolerance; a longer-series follow-up passes.
Clinical validation remains open.

The experimental [P2 multiscale adapter](tetra-p2-multiscale.md) links the
quadratic fluid state to the closed 0D–1D circulation. Synthetic replay and
conservation checks pass. A high-pressure lagged case exhausts default GMRES
on its second step but completes with a larger restart; the default failure
is retained. General flow and clinical acceptance remain open.

An opt-in [nonlinear P2 multiscale path](tetra-p2-nonlinear-multiscale.md)
re-solves nonlinear fluid and circulation for each pressure candidate, with
bounded work and synthetic replay checks. Its time coupling remains
partitioned; high-flow reliability, moving walls and clinical acceptance
remain open.

The experimental [prescribed tetrahedral ALE path](tetra-ale.md) validates
continuous cell Jacobians and swept volume, maps P2 fields by mesh identity,
and passes synthetic moving-field and independent expanding-domain equation
checks. Two-way mechanics, moving-domain multiscale integration and clinical
validation remain open.

The informed [800-cell synthetic pulse refinement](svoned-pulse-800-refinement-plan.md#observed-results) qualified an extended linear reference and passed its time-step, balance, cross-solver, and reference controls. The Heart 400→800 pressure difference was 0.10519 Pa against a 0.1 Pa limit, so the new study fails and the earlier mesh failures remain open. This is one synthetic case and does not establish anatomical or clinical validity.

An informed [smooth-inlet diagnostic](svoned-pulse-smooth-diagnostic-plan.md#observed-results) passes its own pressure, flow, balance and time-step controls, and its 400→800 pressure difference is 0.01843 Pa. Its largest mesh difference occurs in the first cell. The pressure failures for the triangular inlet remain failed; waveform shape and the prescribed-flow boundary path require further investigation. This synthetic experiment is not clinical validation.

The opt-in [prescribed-flow invariant extrapolation experiment](svoned-pulse-flow-boundary-plan.md#observed-results) reduces the smooth 400→800 difference to 0.001090 Pa and leaves the legacy default unchanged. The three triangular pressure mesh checks still fail, including 0.105912 Pa at 400→800. Both sampled reference and triangle/native profile bounds pass; the feature is experimental and clinical validation remains open.

An experimental [WENO-Z reconstruction](svoned-pulse-wenoz-plan.md#observed-results) passes both informed synthetic pulse studies with extrapolated flow boundaries: triangular adjacent pressure differences are 0.07025, 0.03874 and 0.01853 Pa. Its smooth-pulse differences are larger than the preceding MacCormack/extrapolated-boundary results. The original defaults and their failed gates are retained; robustness on general networks and clinical acceptance remain open.

The [svOneDSolver aortic-bifurcation RCR comparison](svoned-bifurcation-rcr-plan.md#observed-results) reproduces all 13 upstream assertions and Heart passes the declared two-cycle network checks. Its final-cycle 80-cell maximum pressure difference is 400.765 Pa; an algebraic wall-law decomposition quantifies, but does not causally resolve, the difference. Published geometry and outlet parameters match, while full paper equivalence and clinical validity remain open.

The experimental [Olufsen tube-law intervention](svoned-bifurcation-olufsen-plan.md#observed-results) includes matching characteristics, flux, energy and checkpoint identity. Its 80-cell final-cycle maximum pressure difference decreases from 400.765 to 188.066 Pa; the new grid/time and network checks pass. A residual offset remains and does not decrease monotonically; patient and clinical validation remain open.

The informed [bifurcation native refinement study](svoned-bifurcation-advection-plan.md#observed-results) finds that non-stabilized native time refinement reduces the Heart/native final-cycle pressure difference to 14.99 Pa at Heart 160 cells; the last native time-step difference is 11.08 Pa. Three stabilized controls terminate on negative area, and setting the native advective correction to 1.0 does not meet its improvement hypothesis. These results do not establish general or clinical accuracy.

The previously interrupted broad coupling test run remains failed because a trace-path variable was unset and later tests were not reached. Its targeted cubic-pressure rerun subsequently passed with a trace audit on the earlier solver build; the complete broad suite has not been rerun.

The default workspace all-target check now passes after declaring the required features for the SimVascular pipe-interface and tetrahedral backflow examples. The feature-enabled examples were checked separately; the initial failures are retained in the Olufsen intervention record.
