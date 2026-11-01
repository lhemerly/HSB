# Current engineering checkpoint

For the November 1 delivery assessment and next milestones, see
[delivery plan](delivery-plan.md). The [circulation workbench](circulation-workbench.md)
now runs six synthetic stages through existing Rust commands and native
svZeroDSolver/svOneDSolver, with an offline result index and 1D endpoint plots.
All stages completed locally and their numeric artifacts were checked. Browser
interaction, supported binary distribution, patient-specific integration and
clinical validation remain open. The 0D and 1D cases are separate. A subsequent
[native svMultiPhysics image-based pipe run](svmultiphysics-native-pipe.md)
completes all five FSI steps after runtime relocation but fails field/time gates.
The later [source-matched build](svmultiphysics-source-build.md) passes the
unchanged geometry, three-field and output-time checks with linked build/run
records. This accepts one bounded upstream regression; refinement, conservation,
anatomical/full-cycle validation and a matched Heart comparison remain open.

The subsequent [native static-solid feature](native-solid.md) accepts an explicit
tetrahedral mesh, SI elastic properties, zero-displacement face constraints and
normal traction. It retains native results and an offline deformation page.
Five affine traction controls pass unchanged displacement, reconstructed stress,
energy and force gates after correcting native load sign, tolerance and declared
encoding conventions. Earlier attempts remain failed. Browser visual review,
broader convergence, nonlinear tissue, anatomical simulation and medical
validation remain open.

A [pressure-cylinder shape and non-affine refinement](native-solid-cylinder.md)
now extend that native feature. The original n=2/4/8 study fails its stress gate;
a predeclared n=4/8/16 follow-up passes all unchanged displacement, reconstructed
stress, energy and force gates, and a fresh driver run reproduces that result.
The finer mesh has 18,785 vertices and 98,304 tetrahedra. This accepts one
idealized static linear-elastic case, not nonlinear tissue, dynamics, anatomy
or medical use.

The [native passive LV feature](svmultiphysics-lv.md) now executes the pinned
five-step NeoHookean/ST91 startup with bundled public inputs. Exact geometry,
all eight upstream fields (21,630 components) and output time pass unchanged
gates. A separate audit verifies all five displayed frames and build/run
identities. This is one idealized nonlinear regression; accepted full-inflation dynamics,
spatial/time convergence, anisotropic/active tissue, anatomical workflows and
medical validation remain open. Browser appearance is still unverified.

The [one-second LV inflation feature](lv-inflation.md) now exposes bounded
pressure, stiffness and time-step controls with twenty-frame output. All four
100–800-step native runs and the two parameter examples complete their residual,
identity and saved-frame checks. The original and finer temporal studies both
fail their fixed reduction gates; finer-pair velocity difference is 30.5%.
No temporal/physical acceptance is claimed. The runnable research feature and
the unresolved scientific validation remain separate.

The earlier [Research checkpoint update — 2026-10-27](checkpoint-research-update-2026-10-27.md)
and the following research history are retained.
The [earlier engineering checkpoint](checkpoint-2026-10-27.md) is retained.

The cardiovascular digital twin is substantially implemented but incomplete. No
clinical, production or full-system acceptance is claimed. The source and research
artifacts through the earlier checkpoint are backed up in the private [lhemerly/heart](https://github.com/lhemerly/heart)
repository. The [specification tracker](implementation-status.md) retains the
requirement-level evidence and experiment history; the original
[October 25 checkpoint](../CHECKPOINT.md) remains frozen.

The current finite-strain work includes a [standalone matching-interface FSI
path](hyperelastic-matching-fsi.md), experimental [multisecant](multisecant-fsi.md)
and [filtered-history](filtered-multisecant.md) updates, and a P2 fluid
[warm start](p2-warm-start.md), all checked on bounded synthetic fixtures.
An [external-suite review](external-fsi-comparison.md) and converted
svMultiPhysics pipe geometry supply a future comparison target. Fixed, Aitken,
and 30-iteration multisecant full-pipe trials did not accept a coupled
step. A later [80-iteration-budget trial](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
accepted one step at iteration 51 and passed an independent solid and interface
audit. [Reference comparison tooling](svmultiphysics-pipe-comparison.md) has
only synthetic guard tests; no upstream solver comparison has been performed.
Physical units, matched solver physics, mesh and time refinement, full cardiac
cycles and clinical validation remain open.

An experimental [repair comparison](repair-comparisons.md) runs isolated baseline and intervention 0D/1D scenarios from the same configured initial conditions and retains their sampled terminal outcomes. Retention admission, separate de-identified scenario projections and a [private pair journal and recovery coordinator](comparison-journal.md) are implemented; an optional owner-scoped session path retains the pair with explicit acknowledgment and retry, and both REST and MCP hosts expose bounded terminal and scenario-frame pages. The optional reaper retries pending pairs and startup recovery; both hosts can opt into startup pair recovery. Broader numerical and clinical validation remain open.

The experimental [objective midpoint FSI path](objective-midpoint-stage.md)
now advances standalone and bounded multi-step circulation runs while retaining
wall velocity and interface load history. Two-step fixtures and independent
audits exercise these paths. A separate midpoint checkpoint supports restart;
broader convergence and physical validation remain open.

A [fixed-grid midpoint timestep study](objective-midpoint-temporal.md) completed all cases but failed its fluid velocity and pressure refinement gates; structural displacement and velocity passed. The cause remains under investigation.
A [coupling-tolerance follow-up](objective-midpoint-tolerance.md) passes the fluid velocity gate at tighter limits, but pressure refinement and pressure sensitivity still fail.
A [fluid algebraic-tolerance follow-up](objective-midpoint-algebraic.md) finds pressure refinement still fails after tightening the sparse residual target; the matched endpoint is nearly unchanged in this fixture.
A [tighter coupling follow-up](objective-midpoint-tight-coupling.md) passes all refinement gates at both profiles but fails its pressure sensitivity gate, so the study remains failed overall.
An optional FSI pressure-iterate check and [follow-up study](objective-midpoint-pressure-iteration.md) add a convergence guard, but the study still fails its pressure sensitivity gate.

A [pressure-ledger transient diagnostic](pressure-ledger-transient.md) found
substantial accumulated collision and port contributions in the failed N=16
pressure-end controls. A [matched opt-in correction experiment](pressure-ledger-rest-correction.md)
reduced net collision drift but failed its pressure-improvement and timestep
sensitivity gates. A separate [wall-free pressure-ended control](pressure-periodic-plug-control.md)
passed its declared velocity, pressure, flow and timestep checks on CPU and
Vulkan, but differs in geometry and reference. The 3D pressure-channel failures
remain unresolved.

A [matched straight-channel comparison](pressure-matched-walls.md) now passes
the fixed pressure, flow and timestep checks both with and without no-slip
walls. The earlier shifted geometry used different cap and wall phases, so
the passing result does not resolve its failure or establish general boundary
accuracy.

An [aligned cap/wall phase sweep](pressure-cap-wall-phase.md) reproduced the
shifted failure and found that both shifted-wall phase cases failed the
sensitivity gate, while both unshifted-wall phase cases passed. The wall shift
also changes pressure-node topology, so the contribution of end-corner handling
remains unresolved.

A [common-cell field comparison](pressure-wall-phase-field-comparison.md)
separates the shifted analytic reference from changes in the simulated fields.
It locates eight changed streamed links at two wall/end corners per cap phase;
causation and a generally accurate boundary remain unproven.

An [eight-link f64 counterfactual](pressure-corner-link-f64.md) shows that
redirecting those links in one shifted aligned case is sufficient to make its
timestep-sensitivity gate pass. The physical wall-position error, other cap
phases, oblique ports, GPU behavior and anatomical validity remain open.

A [corner admission and archived-topology audit](pressure-corner-admission-audit.md)
shows why a reciprocal barrier cannot simply block the selected links while
retaining their pressure nodes. Saved unshifted CPU/Vulkan topologies match
the f64 lead for x phase 0 and pass post-hoc shifted-reference checks for both
cap phases; the correct shifted-wall geometry rule is still unresolved.

An [exact corner-intersection check](pressure-corner-intersections.md) found
that the eight f64 counterfactual links reach the cap before the wall in the
shifted geometry. Redirecting them to bounceback conflicts with the fixture's
geometric convention and is not a justified boundary fix.

An [experimental wall-aware pressure-ghost velocity](pressure-corner-wall-velocity-f64.md)
preserves those cap-first links and passes fixed numerical gates in three
aligned CPU f64 phase settings. Its subsequent [oblique challenge](pressure-oblique-wall-velocity-f64.md)
failed accuracy checks, developed invalid sampled populations at smaller
timesteps and would select no nodes in the saved N=32 geometry. Shifted-wall velocity
error remains near its 5% limit, and no GPU, anatomical or clinical
validation follows.

An [every-step instability chronology](pressure-oblique-failure-chronology.md)
located earlier Mach-limit crossings and the first nonpositive populations in
those two oblique replays. The involved pressure ghosts share an interior
cell, but the instability's cause remains unproven.

A [paired local growth diagnostic](pressure-oblique-local-growth.md) shows
rapidly increasing candidate–baseline velocity differences around that
shared cell before failure. Its fitted multipliers are descriptive and do not
establish a free-mode eigenvalue or a validated boundary correction.

A [local Jacobian mode analysis](pressure-oblique-linearized-mode.md) verifies amplifying modes for the experimental wall-aware update at both tested oblique timesteps. The modes concentrate near a pressure ghost and its neighboring interior cell. This is a local linearization at a nonstationary base state, not proof of nonlinear causation; the unchanged searches do not establish stability.

A [wall-velocity strength diagnostic](pressure-oblique-blend-diagnostic.md) found that intermediate strengths avoid the early Mach crossings on the two sampled oblique timesteps, but violate the intended wall condition and still fail velocity and pressure accuracy limits. No boundary fix has been accepted.

A [nonequilibrium attenuation diagnostic](pressure-oblique-nonequilibrium.md) preserves the tested wall and pressure checks and avoids two early Mach crossings, but fails the oblique velocity, pressure, flow and timestep gates. No boundary fix has been accepted.

A [manufactured ghost-velocity diagnostic](pressure-oblique-velocity-oracle.md) substantially reduces oblique timestep sensitivity and smaller-step pressure error, but still fails the fixed accuracy stage. The analytical velocity is an unavailable oracle in general flows; no boundary fix has been accepted.

A [local ghost-velocity fit](pressure-oblique-local-fit.md) was rejected under its original six-neighbor rule; a separately tested four-neighbor follow-up failed accuracy and, at the smallest timestep, positivity or Mach checks. No pressure-boundary fix has been accepted.

A [convex tangential interpolation experiment](pressure-oblique-convex-velocity.md) passes the fixed N=16 timestep-sensitivity check on reused oblique cases, but all four candidate cases still fail velocity accuracy and some fail pressure or transverse limits. It remains research-only.

A [wall-anchored convex follow-up](pressure-oblique-wall-anchored-convex.md) also fails the fixed accuracy stage; on these cases velocity and flow errors are higher than for the earlier convex method. No boundary fix has been accepted.

A [geometrically interpolated wall-link experiment](pressure-oblique-interpolated-wall.md) reduces the observed reference errors, but fails the uncorrected mass-conservation and nonincreasing timestep-sensitivity gates. The separately reported wall source closes an accounting identity; it is not physical conservation.

A [local rest-population wall balance](pressure-oblique-wall-rest-balance.md) cancels that numerical wall source in the tested cases and passes their collision-accounted ledger checks, but fails the fixed transverse, pressure and timestep-sensitivity stage. Collision mass remains nonzero, and no boundary fix has been accepted.

A [combined wall and collision balance](pressure-oblique-wall-collision-balance.md) also cancels the measured collision source in those synthetic runs, but the transverse, pressure and timestep-sensitivity gates still fail. The corrections remain experimental.

An [exact cap-fraction experiment](pressure-oblique-exact-cap.md) stops early on Mach or positivity checks in three of four reused oblique cases. The bounded pressure-fraction rule remains unchanged, and the stage remains failed.

A [first-stop localization](pressure-oblique-exact-stop-diagnostic.md) places the 2x nonpositive population at a small-fraction outlet ghost and the two Mach maxima in interior cells. A same-state bounded-ghost substitution removes the former endpoint violation but leaves the interior Mach violations; it is not a trajectory or a boundary fix.

A [link-wise stencil inventory](pressure-oblique-linkwise-feasibility.md) verifies 270 cap-first incoming links in the reused oblique grids. Twelve lack the next inward fluid node, and individual intersections can differ materially within a shared ghost; a corner treatment and per-link geometry remain necessary before testing a link-wise pressure closure.

A [link-wise pressure-closure experiment](pressure-oblique-link-closure.md) reaches the end of all four reused oblique runs and passes the N=16 individual and timestep checks. Its fixed stage fails because N=8 transverse velocity exceeds 1%; the halfway fallback at wall-adjacent links and the method remain unvalidated and research-only.

A [local extension of the missing pressure-link neighbor](pressure-oblique-local-extension.md) also fails: all three N=16 runs stop at the Mach limit, and the completed N=8 case misses pressure and transverse gates. The prior link-wise and exact-fraction failures remain unresolved.

A [same-state corner counterfactual](pressure-oblique-corner-counterfactual.md) finds that applying the earlier halfway rule for one update at each N=16 local-extension stop removes that immediate Mach crossing. It does not establish a stable trajectory or validate either boundary.

A [wall-aware virtual pressure-link sample](pressure-oblique-wall-virtual.md) fails its fixed stage: N=8 exceeds the transverse limit, and two N=16 runs stop on nonpositive populations at a shared pressure/wall-adjacent cell. The construction remains research-only.

A [halfway pressure-link experiment](pressure-oblique-halfway-link.md) completes all four reused oblique runs and passes the N=16 checks, but still fails the N=8 transverse gate. It does not enforce the true cap positions and is not an accepted boundary fix.

A [wall-patch balance diagnostic](pressure-oblique-wall-patch-balance.md) reduces pressure and transverse errors on those cases while balancing each wall in aggregate. It fails the retained per-cell wall-balance check and redistributes numerical mass nonlocally, so it remains research-only.

A [one-hop wall correction](pressure-oblique-wall-edge-balance.md) limits that redistribution to neighboring wall cells and records equal-and-opposite numerical edge transfers. Its field checks pass on the reused cases, but the original per-cell wall gate still fails, and the edge transfers are not derived physical fluxes.

A [coronary outlet-distance analysis](coronary-cycle-outlet-strata.md) finds the failed endpoint velocity mismatch is concentrated in three of 25 geometric strata. These are not verified anatomical subdomains; the full-volume periodicity gates and source-unit/time uncertainties remain unchanged.

A [coronary cut-section preflight](coronary-cut-section-preflight.md) independently reconstructs two candidate path-plane loops on the admitted boundary. It has not constructed closed subdomains or validated anatomical identity or periodic flow.

A [section-field diagnostic](coronary-cut-fields.md) checks the supplied P1 fields on those cuts. Both fail the fixed 1% endpoint velocity and mean-free pressure checks, although their three sampled cut/outlet flow comparisons pass. The original full-volume failure and unit/time uncertainties remain unchanged.

The [native interior-section primitive](native-interior-section.md) integrates supplied P1 fields and compares paired sections on an explicit caller-owned cell selection. Analytical tests pass on both supported Rust toolchains; a [public-case replay](native-coronary-section-replay.md) matches independent integrals under unverified conversion assumptions. Anatomical identity and closed-domain selection remain open.

A [bounded native disk selector](native-section-disk-selection.md) now finds the two public-case section cell sets exactly and reproduces the earlier field observations. It rejects ambiguous disk and plane crossings; anatomical identity, physical units and closed domains remain open.

A [whole-cell exclusion connectivity operation](coronary-cut-connectivity.md) separates the public mesh into the three expected source-port groups after removing the two cut-cell layers. An exhaustive shared-face audit passes, but the jagged removed-cell interfaces are not conforming planar caps or validated anatomical domains.

An in-progress [tetrahedron plane split](tetra-plane-split-plan.md) computes cut
caps, clipped volumes, and linear-field moment weights for an individual cell.
Three analytic tests pass on Rust 1.95 and 1.88. It has not yet been independently
audited on the public coronary mesh or assembled into a conforming mesh.

A [retrospective pressure-error decomposition](pressure-oblique-error-decomposition.md) found that the unchanged N=16 cases accumulate a larger mean-offset share at smaller timesteps, while the manufactured-velocity oracle shows a different mix of residual errors. The fixed pressure gates still fail; this is not a boundary correction.

A [paired mass-ledger accounting](pressure-oblique-oracle-ledger.md) reconstructs the global mean pressure in all eight reused oblique states. The oracle changes both large opposing port exchanges; the accounting does not establish a causal correction.

The five acceptance-controlled 3D solver trials now keep their [acceptance diagnostics](solver-trial-acceptance.md) read-only, so changing a detached report cannot bypass their commit or validation limits.

The rigid multiport matcher now [checks the last allowed Newton update](multiport-final-iteration.md) before reporting iteration exhaustion. Final validation remains bounded by the map-evaluation budget.

The 1D junction and resistive-port solvers now also [check their final allowed root update](one-dimensional-root-iteration.md), retaining their existing pressure, flow and characteristic acceptance checks.

[Retained case reads](dataset-read-validation.md) now validate the strict generalized schema and requested identity before file-backed or HTTP delivery. A [compatibility audit](dataset-read-compatibility.md) passes 70 selected historical synthetic cases; incompatible older records still require an explicit migration, and consent, licensing and public hosting remain unresolved.

On Unix, the shared retained-record reader now rejects final-component symlink and FIFO replacements at open and verifies the opened file. Ancestor replacement and other storage-integrity concerns remain outside that guarantee; see the [reader notes](dataset-read-validation.md).

The [3D staged-state guards](solver-staged-state.md) prevent unaccepted trial clones from advancing across all five solver paths and reject staged dense-to-sparse and sparse-to-pressure conversions. Raw-population import remains caller-provenanced.

The user's decisions are recorded: retain **individual de-identified scientific
cases**, disclose retention through the API, continue with **public model/CFD
assets**, and accept **approximately 85 ms for ordinary geometric bypass for now**.
The timing decision does not relax stent or complete-pipeline targets.

## Implemented

| Area | Current capability |
| --- | --- |
| Architecture | Eighteen isolated Rust crates, typed physical interfaces, pinned dependencies and Rust 1.88 compatibility. Numerical modules are separate from transport and storage. |
| Inputs and geometry | Bounded clinical, supported DICOM and surface/volume-mesh ingestion; seeded segmentation, surface extraction, spatial queries, centerlines, clipping/capping and visualization exports. General anatomical labeling and robust automatic volume generation remain incomplete. |
| Interventions | Immutable stent, angioplasty, occlusion, bypass and resection revisions with rollback, geometry/material/boundary correspondence and stale-worker rejection. Composed workflows are exposed through REST and MCP. |
| Circulation | Native 0D chambers/valves/circuits, 1D arterial networks/junctions/RCR outlets and conservative closed 0D/1D coupling in twin sessions and both adapters. |
| Physical fields and ports | SI tetrahedral gradients, viscosity, signed flow, mean pressure, pressure power, wall traction, TAWSS and OSI from supplied fields. Flow prescription, conservative face-flow projection and caller-supplied rigid multiport matching are implemented. |
| Neural computation | Released steady-velocity SEGNN inference and a separate configurable MeshGraphNet core on CPU/Vulkan, with reference and stage parity. These numerical implementations do not establish accepted pressure-capable unsteady physics. |
| Native geometry descriptors | Bounded tetrahedral-edge graph distances, deterministic multi-source ownership, mesh-Voronoi coarsening and local distance gradients. The reusable interface accepts admitted geometry only. See [native geodesics](native-geodesic.md). |
| Services and retention | Authenticated REST, six native MCP tools, generated contracts, bounded uploads, live pressure/flow streams, cancellation, expiry, durable individual-case checkpoints, crash recovery and immutable case list/download APIs. |
| Public CFD preparation | Four admitted coronary development volumes and a healthy 701,795-vertex / 3,831,813-tetrahedron volume with complete wall/26-port partition and 201 pressure/velocity snapshots. Exact boundary identity and native field/port witnesses are preserved. Source physical units and timestamps remain unverified. |

A [sampled pressure-volume diagnostic](synthetic-pressure-volume.md) is now
available in the 0D solver and paired scenario tool. Its predeclared synthetic
audit passed all 54 chamber/state/scenario combinations against the specified
sampling and saved-reference checks. It reports endpoint mismatch and depends
on the selected pressure datum; it does not establish patient-specific or
clinically validated pumping work.

The [sampled mean-pressure metric](synthetic-mean-pressure.md) adds final-cycle compartment pressure comparisons for synthetic scenarios. An independent reconstruction matches 27 values and 18 differences from previously saved trajectories; the result is not a physiological validation.

An opt-in [synthetic elastic cavity connected to a closed 0D/1D circulation](elastic-cavity-circulation.md) now stages and commits the wall and network together. Its prescribed synthetic volume and pressure checks pass, with prior cavity histories replayed bit for bit. This remains quasi-static and lacks 3D momentum and a complete network energy ledger.
A separate [exchange-step refinement](elastic-cavity-exchange-refinement.md)
passes its synthetic sensitivity gates with the internal network step fixed.
A [vessel-grid sensitivity study](elastic-cavity-vessel-refinement.md) passes its
declared gates, but its adjacent-grid flow differences are nonmonotonic.
A later [linearized independent reference](elastic-cavity-linear-reference.md)
provides an approximate comparison after preserving two failed reference attempts.
A separate [endpoint energy diagnostic](elastic-cavity-network-energy.md)
passes its synthetic residual gates but leaves the discrete network energy
budget unresolved.
An opt-in [stage-integrated pressure-work path](cavity-stage-energy.md) now
accounts for circuit and 0D/1D port work on accepted stages; the full vessel
and coupled energy budget remains open.
A [stage port-kinetic extension](cavity-stage-kinetic.md) adds signed kinetic
transport; internal vessel and numerical energy terms remain unaccounted.
An [accepted-stage vessel diagnostic](cavity-vessel-stage-energy.md) now records
storage, viscous loss and all segment-end work, with a signed unresolved
residual and no general energy-stability claim.
A [discrete residual decomposition](vessel-energy-residual-decomposition.md)
now exposes the cancelling update terms without classifying them as losses.

An exploratory [voxel pressure-port mapping](voxel-pressure-port-mapping.md)
now connects classified source links to compact pressure nodes. Its scaled
synthetic CPU/Vulkan software checks pass, while an earlier 1 m transfer gate
remains failed. For the public 192³ geometry, 21 of 26 ports fall below the
illustrative four-node minimum, so no anatomical pressure domain or flow run
was produced. These newer findings are local work beyond the earlier private
repository checkpoint.

A [surface-projection diagnostic](voxel-port-projection.md) independently
checks the 192³ source faces and mapped node orientations. The 24 smaller source
ports span roughly 1.67–5.65 grid squares in surface area, while the two larger
ports have uneven axis sampling under the current admission rule. This is a
resolution diagnostic, not physical boundary validation. The initial audit's
face-winding error and its corrected rerun are retained.

A fixed [oblique pressure-channel challenge](oblique-pressure-channel.md)
passed its aligned control but **failed** velocity, pressure, port-flow and
refinement gates on the rotated channel on both CPU and Vulkan. The backends'
software parity and mass ledgers passed; the cause of the physical failure has
not been isolated. The anatomical pressure domain remains unavailable.

A separately fixed [periodic oblique-wall control](oblique-wall-isolation.md)
passes its velocity and flow gates when pressure ends are removed. This supports
investigating pressure-end treatment, but differing wall phase, forcing and
topology prevent a definitive cause attribution. Its oblique hydrostatic
pressure discrepancy remains unexplained, and the original oblique pressure
benchmark remains failed.

An experimental [multiple-axis pressure-node follow-up](oblique-multiple-axis-followup.md)
admits more same-port candidates on the frozen oblique channel. It improves
but still fails the fixed velocity, pressure, flow and refinement gates, and
fails the predeclared improvement comparison. The production mapper and
anatomical eligibility are unchanged.

An [experimental diagonal-neighbor pressure path](oblique-diagonal-node.md)
improves the frozen synthetic oblique case: fine-grid pressure and port flow
pass their gates, but velocity error and its refinement trend still fail. The
existing pressure constructor and source mapper stay axis-only; the anatomical
pressure domain remains unavailable.

A manufactured [cap-location diagnostic](oblique-cap-location-oracle.md)
uses the known analytical pressure gradient at ghost centers. It reduces the
finest oblique velocity error only from 6.67% to 6.18%; the velocity and
refinement gates remain failed. The oracle is not a general pressure boundary.

An [experimental bounded fractional pressure path](oblique-fractional-pressure.md)
passes the fixed synthetic oblique-channel gates on the observed grids; 120 of
352 fine-grid nodes use a clipped intersection fraction. The original failed
benchmarks remain unchanged, and independent geometry, clamping sensitivity and
anatomical port validation remain open.

A new [fractional-pressure angle and phase holdout](fractional-pressure-angle-holdout.md)
passes its fine-grid accuracy checks but **fails** the predeclared velocity
refinement gate on both backends. The coarse uniform control is rejected for
exceeding its Mach limit. The earlier observed-grid pass remains scoped to its
original geometry; anatomical pressure simulation remains unavailable.

A [fixed-grid timestep/relaxation follow-up](fractional-angle-timestep.md)
fails its N=16 velocity-sensitivity gates; at N=32, velocity sensitivity passes
but pressure accuracy fails at both smaller steps. The previously rejected
coarse uniform control completes with smaller steps, without changing its
original rejection. The cause of the pressure sensitivity remains unresolved.

An independent [N=16 f64 replay](fractional-angle-f64-diagnostic.md) closely
matches the saved f32 trajectories while reproducing their timestep/relaxation
sensitivity. This rules out f32 evolution alone as a sufficient explanation
for that case, but the remaining cause and N=32 behavior remain unresolved.

A [fraction-bound sensitivity comparison](fractional-bound-sensitivity.md)
finds the N=16 time-step/relaxation failure under floors 0.25 and 0.5 and under
uniform ghost pressure. Thus low-fraction amplification is not necessary to
observe this effect; its remaining cause is unresolved.

A post-hoc [pressure-error decomposition](fractional-pressure-error-decomposition.md)
finds that a growing uniform offset explains much, but not all, of the N=16
pressure error as the step shrinks. Effective-fraction cap interpolation meets
its numerical check, while the true-crossing link proxy can differ materially;
these observations do not establish the cause or validate anatomical ports.

A [pressure-sign reversal diagnostic](fractional-pressure-reversal.md) finds
the N=16 mean pressure offset changes sign but is not fully odd: pressure
symmetry fails at all three time steps while velocity symmetry passes. The
underlying mechanism and anatomical pressure validation remain unresolved.

A [periodic wall control at the holdout angle](angle-wall-timestep-control.md)
passes the N=16 velocity-sensitivity gates without pressure ends, while its
hydrostatic pressure remains discrepant. Forcing and topology differ, so this
supports further pressure-end investigation without proving a root cause.

A [shifted aligned pressure-end control](aligned-pressure-timestep-control.md)
shows much smaller N=16 timestep changes than the oblique case, but still fails
the fixed nonincreasing-difference gate. Individual aligned accuracy checks pass;
the orientation-dependent mechanism remains unresolved.

An optional [paired-change classification](circuit-change-classification.md) now summarizes the signs of scenario-specific differences against a caller-selected tolerance. It suppresses an overall classification for incomplete pairs and does not infer clinical significance or rank repairs.

The stateless [HTTP and MCP sensitivity adapters](circuit-sensitivity-service.md) now run bounded synthetic comparisons and paired analysis together, validating selections before solving and preserving incomplete-result semantics. They are local research interfaces and do not establish clinical validity.

The native 0D comparator also accepts [explicit chamber-elastance actions](circuit-compartment-intervention.md), with scenario-relative parameters, failure isolation and an analytical two-compartment check. A separate [version-2 manifest and service contract](circuit-action-manifest.md) now exposes the action; it is not a clinical repair model.

A [synthetic chamber-action grid](circuit-chamber-action-grid.md) passes fixed standard/refined and independent terminal-cycle checks across two pulmonary-load scenarios. It is an illustrative 0D calculation, not patient validation or an intervention ranking.

## Direct numerical flow research

An isolated D3Q19 lattice-Boltzmann research module now provides CPU and optional hardware Vulkan execution with explicit trial/commit state and cancellation. Fixed synthetic channel and three-dimensional shear benchmarks pass their declared gates on both backends. A separate nonlinear three-component Beltrami case **fails its pressure-refinement gate** on both backends: the middle grid is less accurate than the coarse grid. An independent audit reproduces the failure; a post-hoc pressure trace is suggestive of an acoustic transient but does not establish its cause. This is not acceptance of general 3D flow, clinical accuracy, or 3D/0D/1D coupling. See [direct-flow results](direct-flow-benchmark.md).

A new [translating ABC pressure challenge](translated-abc-pressure.md) passed its synthetic CPU and hardware Vulkan gates using the opt-in CPU f64 periodic pressure diagnostic. It also exposed lattice-pressure time-step sensitivity; the original failed pressure gates remain open.

An initialization investigation subsequently compared four candidate starts and
tested a continuity correction on new grid sizes with CPU and Vulkan. Both the
candidate and its uncorrected control passed that new test; pressure remained
time/relaxation sensitive. The correction is experimental and the original
pressure-refinement failure remains unresolved. The results and their limitations are preserved in this private checkpoint.

An independently audited [discrete acoustic diagnostic](beltrami-discrete-acoustics.md)
predicts the pressure difference caused by the archived initialization change
within 1.77%, 1.98% and 5.28% across the three original grids. This explains
that measured difference only; it does not resolve the original failure.

A [velocity-derived pressure diagnostic](beltrami-velocity-pressure-diagnostic.md)
reanalyses the frozen Beltrami fields and finds different sensitivity from
lattice pressure, with worse derived pressure in some cases. The original
failure remains unresolved. A separate [mixed-flow reanalysis](mixed-velocity-pressure-diagnostic.md)
finds smaller derived-pressure timestep changes against the existing spectral
reference, without changing either failed gate.
An [opt-in Rust periodic pressure diagnostic](periodic-pressure-rust.md) matches
the saved Python calculations; it does not replace lattice pressure. A subsequent [translation-invariance correction](periodic-pressure-translation.md) reduces cancellation when small periodic fluctuations ride on a uniform background; it does not change the failed lattice pressure gates.

A [periodic continuity initializer experiment](periodic-continuity-initializer.md)
derives the correction from incompressible pressure evolution and passes its
declared synthetic formulation checks. On already-observed Taylor–Green grids,
it improves the finest pressure error and worsens the middle-grid error, with
results similar to the previous specialized correction. It is not adopted as a
general initializer and does not resolve the original Beltrami failure.

An independent-reference [mixed-flow test](mixed-flow-benchmark.md) found a
failure of the corrected initializer's pressure time-sensitivity trend on both
CPU and Vulkan; the uncorrected control passed the same fixed checks. The
candidate remains unadopted and the earlier Beltrami failure remains unresolved.

An [f64 follow-up](mixed-pressure-precision.md) shows the corrected mixed-flow
pressure sensitivity trend persists in f64 and the f64 and centered CPU fields
are close. The remaining cause is unresolved; the earlier failures remain.

A [discrete acoustic follow-up](mixed-discrete-acoustics.md) predicts the
archived initialization-induced pressure differences and their contribution to
that trend. It does not establish the cause of the full control error or pass
either failed gate.

A [constrained-population experiment](constrained-lattice-initializer.md)
preserves the original seed moments and improves velocity on the observed
Beltrami grids, but fails pressure refinement on CPU, Vulkan and f64. It remains
an exploratory candidate and does not change the frozen failed benchmark.

A [density-relaxed initialization prototype](density-relaxed-initializer.md)
passes the observed-grid exploratory checks and a separately planned mixed-flow
holdout, where it improves fine-grid velocity and pressure versus a passing
control. Its 48³ CPU initialization took 66.76 s, and the original frozen
Beltrami failure is unchanged. The prototype is not adopted or validated for
general boundaries, anatomy or coupling.

An [adaptive stopping prototype](adaptive-lattice-initializer.md) matched the
fixed initializer on the observed periodic cases and reduced a matched 48³ CPU
initialization from 65.34 s to 4.19 s. It remains experimental, and the original
failed Beltrami gate and general 3D validation gaps remain.

An independent [static passive elasticity component](passive-elasticity.md)
passes synthetic analytical tension and shear checks and both supported Rust
toolchains. It uses fixed reference geometry and does not implement moving-wall
flow, tissue calibration or fluid–structure interaction.
An explicitly mapped [surface-transfer component](interface-transfer.md) now
provides work-conjugate displacement and integrated-force transfer, tested on
nonmatching synthetic samples and against a static elasticity face load. It
does not yet connect moving fluid and solid domains.
The later opt-in [fluid traction bridge](fluid-traction-transfer.md) evaluates
pressure and full viscous traction on selected admitted fluid faces and maps
quadrature forces onto admitted solid faces. Its analytical check covers a
shared planar P1 interface; general nonmatching quadrature and dynamic FSI
remain unverified.
The [coplanar overlap builder](coplanar-interface-overlap.md) subsequently
handles crossing planar triangulations with coverage, overlap and work limits;
it passes synthetic load and power checks on opposite-diagonal patches. Curved
surfaces and moving fluid–structure coupling are still outstanding.
The [moving-volume trial](moving-volume-accounting.md) now verifies prescribed
linear vertex motion, checks interior cell Jacobians and reconciles all swept
boundary volumes with the endpoint volume change on synthetic tetrahedra. It
does not yet advance fluid on the moving domain.
The [cellwise moving-flux and passive-scalar component](moving-cell-transport.md)
adds per-cell geometric checks and a conservative first-order update with
caller-supplied physical face fluxes. It is not a momentum or FSI solver.
The [static elastic cavity benchmark](static-elastic-cavity.md) now closes a
synthetic lumped-pressure/solid-deformation feedback loop using traction,
elasticity and moving-volume components, and matches a constrained-slab
reference. It does not implement time-evolving fluid–structure dynamics.
The [resistive elastic cavity transient](resistive-elastic-cavity.md) adds
transactional backward-Euler lumped inflow, incremental wall geometry and a
bounded work ledger. A synthetic pressure transient shows first-order refinement;
3D fluid momentum and solid inertia remain absent.
The [closed 0D reservoir follow-up](closed-elastic-reservoir.md) adds a second
compliant volume and joint volume/energy checks, with independent transient
refinement. It is still a two-compartment lumped-flow model.
Its [non-affine refinement follow-up](passive-elasticity-refinement.md) failed
the original coarse displacement-order gate and passed a separately planned
finer interval; the original failure remains recorded.

Further local checks show that f64 evolution substantially reduces pressure
time-step sensitivity in the tested periodic cases. A centered-population f32
research prototype matches that f64 reference and has CPU/Vulkan parity on 15
saved periodic cases, including additional grids. With altered continuity-based
initial states it also meets the stated refinement and sensitivity checks on the
original grids; those cases were already observed. It retains rounded-weight
mass drift, lacks independent-case and general-boundary validation, and does not
change the production solver or resolve the original frozen acceptance failure.
The research implementation now also passes a fixed synthetic forced-channel
benchmark with stationary walls on CPU and Vulkan, checked against a separate
f64 reference; this is not validation of anatomical pressure boundaries or FSI.
It also passes a fixed synthetic voxelized circular-tube benchmark on CPU and
Vulkan, with 3.77% fine-grid velocity error and 3.61% flow error. That verifies
one idealized curved wall and does not validate general patient geometry.
A [reusable voxel-flow adapter](voxel-flow-adapter.md) now exposes explicit
fluid/solid masks, CPU/Vulkan trials, commit and cancellation, with the frozen
tube replay and a nonuniform three-dimensional mask check. It is not yet coupled
to circulation and does not provide anatomical boundary or clinical acceptance.
An additional Taylor–Green analytical pressure/velocity test passes on CPU and
Vulkan, while showing a 22.12% coarse-grid pressure error; the separate original
Beltrami pressure-refinement failure is unchanged.
Read-only relative pressure gauges and periodic lattice-link transfer
observations have also been added locally. Independent checks on three saved
synthetic states passed on CPU and hardware Vulkan, including solid obstacles,
periodic wrap and slab mass bookkeeping with collision changes reported. These
measurements do not constitute anatomical ports or 3D/circulation coupling.

An isolated [aligned pressure-plane channel experiment](direct-flow-pressure-boundary.md)
passes its synthetic CPU refinement and storage-aware mass checks. It is not
yet a reusable inlet/outlet adapter or evidence of coupling. Its later
[hardware Vulkan parity test](direct-flow-pressure-boundary-vulkan.md) passed on
the same cases; the original 3D pressure-refinement failure remains unresolved.
A separate [pulsatile pressure test](direct-flow-pulsatile-pressure.md) passed its
fixed CPU/Vulkan fine-grid and flow-reversal checks on the same aligned channel;
its coarse-grid error remains substantial.
A [reusable CPU pressure-channel component](pressure-channel-adapter.md) now
replays the archived steady and pulsatile states exactly and exposes explicit
trial/commit and storage-aware exchanges. A [Vulkan backend](pressure-channel-vulkan-adapter.md)
now supports the same rectangular contract and hardware failure checks. It does not establish a general coupled 3D/circulation solver.

An opt-in [pressure-channel/two-reservoir coupling experiment](pressure-reservoir-coupling-plan.md)
now exchanges mass transactionally on the CPU against a frozen independent
incompressible reference. The 8³, 16³ and 32³ grid cases passed their local
step checks and their errors decreased with joint refinement; the 16³ 2x case
also passed those checks. The 16³ 4x case was rejected before stepping because
its initial channel and reservoir pressures did not match the fixed tolerance.
The overall campaign is therefore **incomplete and failed**, and its planned
timestep-sensitivity gate remains unassessed. Two focused transaction and
rejection tests passed. This is a synthetic staggered research experiment, not
a validated general 3D/0D/1D coupling or a clinical result.

A later [initialization follow-up](pressure-reservoir-initialization-followup.md)
corrects the represented density in the pressure-channel initializer and lets
all five synthetic reservoir cases run. It nevertheless **fails** its fixed
pressure timestep-sensitivity trend; its mass ledgers and reference were
independently audited. The original initialization failure remains recorded.

A [matched f64 diagnostic](pressure-reservoir-precision-diagnostic.md)
reproduces the non-monotonic pressure trend while remaining close to the f32
trajectories, making per-step f32 population arithmetic an unlikely primary
explanation in this case. Rounded inputs and the changing relaxation/discretization
remain possible influences.

A [linear compressible-channel diagnostic](pressure-reservoir-compressibility-diagnostic.md)
failed its first axial-convergence check, then passed a separately specified
finer follow-up. Its predicted pressure shifts oppose the observed lattice
shifts, so that reduced model's compressibility alone does not explain the
trend. The model omits other 3D effects, and the lattice failure remains open.

A [rounded-weight diagnostic](pressure-reservoir-weight-normalization.md)
identified a collision mass source and reduced it substantially by normalizing
weights in a matched f64 experiment. The pressure-sensitivity trend still
fails, and reusable CPU/Vulkan solver changes remain unvalidated.

An opt-in [rest-population collision correction](pressure-channel-conservative-collision.md)
now reduces cumulative collision mass in matched synthetic prescribed-pressure
trials on CPU and hardware Vulkan. Its scoped tests and independent audit pass;
it is not a live coupled validation and the prior pressure failures remain.

A [live corrected-collision reservoir follow-up](pressure-reservoir-conservative-collision.md)
passes its five fixed synthetic CPU cases, including the pressure-sensitivity
trend, while greatly reducing net collision mass. The pressure-trend margin is
small, the cases were already observed, and the original failure is preserved.
General coupling, broader GPU coupling and the separate Beltrami failure remain open.

A separately planned [reversed-flow, asymmetric-reservoir holdout](pressure-reservoir-holdout.md)
passes its four synthetic CPU cases and fixed reference, mass, refinement and
sensitivity checks. It covers one new synthetic parameter family; it does not
resolve the general 3D, broader GPU-coupling or clinical validation gaps.

The [coupling failure contract](pressure-reservoir-failure-contract.md) now
provides progress-aware pure cancellation and the last uncommitted step
diagnostic without exposing a committable partial state. Expanded invalid-input,
overflow, cancellation and rollback tests pass; the frozen holdout rerun matches
every saved step exactly.

A persistent [collision-source budget](pressure-reservoir-collision-budget.md)
can now reject excessive accumulated per-step aggregate numerical mass changes
across split trials and explicit checkpoint restores. The budgeted synthetic
holdout passed and reproduced its prior histories exactly. Per-cell cancellation,
authenticated checkpoint storage and general coupling remain open.

A bounded, versioned [experimental coupling checkpoint](pressure-reservoir-checkpoint.md)
now preserves the channel, reservoirs and collision ledger together. A separate-
process synthetic restart matches the frozen trajectory exactly, and staged
trial states cannot be directly checkpointed. Its digest is not authentication;
the caller owns storage and rollback protection.

An opt-in [hardware Vulkan reservoir-coupling trial](pressure-reservoir-vulkan.md)
now shares the CPU transaction, source budget and rollback rules. Two small
synthetic cases pass CPU/GPU parity and conservation checks; Vulkan was slower
in those measured cases because each step performs two host/device channel
trials. General geometry, performance and clinical acceptance remain open. A separately audited [24³ Vulkan refinement follow-up](pressure-reservoir-vulkan-refinement.md)
passes the frozen synthetic refinement, sensitivity and CPU/GPU parity gates.
Vulkan is slower for the measured cases; the result does not resolve general
geometry, clinical validation or the original failures. This follow-up is local.

An opt-in [CPU channel/0D/1D experiment](pressure-channel-circulation.md)
now connects the pressure channel to two vascular circuit compartments and an
existing 1D network in one rollback-safe transaction. Its synthetic reversed-
flow study and independent ledger audit pass the declared checks; 1D/circuit
timestep differences decrease at a fixed 3D timestep. Independent physical validation and general 3D coupling remain open. A later
Vulkan follow-up is described below.

A separately audited [linear-reference and lattice-refinement follow-up](pressure-channel-circulation-refinement.md)
now passes its fixed synthetic CPU checks across 12³ and 24³ cases. Earlier
finite-volume and uncorrected transform references failed their port-flow gates
and remain recorded. The 16-cell vessel error and reference linearization limit
the result; general and clinical accuracy remain open. This work is local.

A [1D-vessel refinement study](pressure-channel-vessel-refinement.md) failed
its original 64-to-128-cell phase-sensitivity gate. A separately planned
128/256/512-cell follow-up met its own fixed checks, with independently audited
identical 1D substep schedules; the earlier failure remains recorded. This work
is local.

A [hardware Vulkan follow-up](pressure-channel-circulation-vulkan.md) now
passes its predeclared CPU parity, conservation and linear-reference checks on
two synthetic channel/circuit/vessel cases, with an independent audit. Single
Vulkan runs were slower than CPU; this does not establish general 3D or clinical
validation.

A [512-cell exchange-sensitivity study](pressure-channel-circulation-exchange.md)
now passes its fixed CPU/Vulkan sensitivity and conservation checks at three
exchange intervals. Pressure and channel-flow error against its linear reference
increase as the step shrinks, so the result is not a convergence claim. This
follow-up is local.

A follow-up [sampling and initialization diagnostic](pressure-channel-exchange-sampling-diagnostic.md)
found that unequal channel-flow midpoint times materially affect the measured
step-to-step differences, while the initial physical pressure and velocity
moments match across timesteps. The reference-error trend remains unresolved.
This follow-up is local.

A [prescribed-pressure precision replay](pressure-channel-prescribed-precision.md)
reproduces the f32 channel exactly and finds that the flow-error trend persists
in f64 under the saved circuit pressure histories. It does not evolve the
circuit in f64 and leaves the pressure-error cause open. This work is local.

A separate [f64 channel feedback experiment](pressure-channel-circulation-f64.md)
now re-evolves the circuit and 1D vessel with f64 channel transfers. Its
pressure and flow errors still increase with finer exchange intervals; f32
population arithmetic alone is not sufficient to explain the trend in this
case. This work is local.

A [rounded-input isolation study](pressure-channel-circulation-rounding.md)
tested the f64 channel with unrounded pressure conversion, unrounded relaxation
and normalized weights separately. All passed their fixed checks but retained
the increasing pressure and flow reference-error trend. This work is local.

A [matched-length channel refinement](pressure-channel-circulation-spatial.md)
now passes its fixed CPU/Vulkan pressure and flow refinement checks with a
512-cell vessel, using 24×24×24 and 47×48×48 channels at the same physical
length. The timestep also changes, so this is combined space/time evidence,
not an isolated convergence-order or clinical claim. This work is local.

The [CPU boundary-retarget optimization](pressure-channel-cpu-retarget.md)
reuses the validated channel interior rather than recomputing the full second
channel step. Frozen coarse and fine joint trajectories match bit-for-bit;
CPU wall time fell in the recorded paired measurements. A later
[compact Vulkan retarget](pressure-channel-vulkan-retarget.md) runs the
corrected boundary on the GPU without repeating the full channel step; its
frozen CPU/GPU outputs also match bit-for-bit. These changes are local.

A template-bound [joint checkpoint](pressure-channel-circulation-checkpoint.md)
now preserves the channel, circuit, 1D network and collision ledger for that
experimental path. A separate-process synthetic restart exactly matches the
uninterrupted history. Authenticated storage, broader workflow integration and
clinical use remain open. This work is local.

A [host-overhead follow-up](pressure-reservoir-host-overhead.md) avoids redundant
full-field pressure checks and combines population-validation passes while
preserving the tested outputs exactly. Paired synthetic 24³ Vulkan process
wall time fell from 6.80 s to 5.19 s in two samples per version; the CPU was
still faster at 4.42 s. This is local and does not establish general GPU speedup.

A separate [synthetic closed-loop shunt comparison](synthetic-shunt-comparison.md)
now exercises prescribed baseline, increased-resistance and closed-shunt
candidates across three systemic-resistance scenarios. All nine numerical
cases passed their fixed convergence, conservation and terminal-cycle reference
checks. This is an idealized 0D circuit comparison, not a validated septal
repair or a patient result. Its valve-flow sampling sensitivity is documented.
The 0D solver also now exposes independently checked
[integrated connection transfers](circuit-integrated-transfers.md), reducing
the sampled valve-flow balance discrepancy without asserting a clinical or 3D
coupling result.

Local circuit bundles now support [paired scenario sensitivity](circuit-sensitivity.md)
for selected flows, sampled pressures and final volumes. Incomplete numerical
comparisons do not produce scenario envelopes; the results cover only the
supplied scenarios and do not rank or clinically validate interventions.
The 0D solver also provides independently checked [directional transfers](circuit-directional-transfers.md),
which preserve separate forward and reverse connection volumes. An opt-in
[comparison mode](circuit-directional-comparison.md) exposes them locally and
through the bounded HTTP and MCP research interfaces.
The local 0D [energy account](circuit-energy.md) adds idealized storage,
activation and resistive dissipation. Its original unwindowed and 0.2 s-window
long-run checks failed; subsequent 0.05 s and 0.025 s window studies passed their
fixed synthetic gates. These are not 3D, FSI or clinical energy validation.
The solver now also has a [reusable prescribed-candidate comparison](circuit-comparison.md)
with matched scenario inputs, numerical gate outcomes, isolated failures and
retained traces. The nine-case synthetic replay passed. A separate
[local synthetic manifest and replay path](circuit-manifest.md) now records
inputs, outcomes and checksums. A bounded [synthetic HTTP route](circuit-http.md)
now exposes stateless comparisons, as does the [local MCP tool](circuit-mcp.md);
independent physiological validation remains to be built. The 200,000-attempt nominal baseline failed its
work budget; a separately specified 250,000-attempt retry passed the synthetic
checks without changing numerical tolerances.

## Latest evidence and model status

The [healthy-case adapter](healthy-coronary-case.md) now supplies a separate
stratified sample, native geometry features, targets and geometric regional
weights. Its pinned cohort loader prepares four training cases with **253 usable
frames and 36 regional selections**. The [380-source check record](evidence/healthy-coronary-case-checks.json)
preserves all 373 preceding sources and passes authored, independent case and
cohort checks. The original samples/manifests and reserved evaluation remain
unchanged. No new model fit or scientific acceptance is claimed.

The preceding [native check record](evidence/native-geodesic-checks.json) pins **373 source
files** and passes eleven commands. **378 workspace tests pass on each of Rust
1.99 and 1.88**, with formatting and Clippy warnings denied; three explicit
hardware tests are ignored. The [independent geometry audit](evidence/native-geodesic-audit.json)
checks all 27 healthy-volume source queries, every predecessor, local gradients
and quotient topology. All 114 numerical files match exactly across toolchains
and reversed seed ordering. These are numerical/software checks, not clinical
or learned-model accuracy acceptance.

The [healthy reference preparation](coronary-healthy-reference.md) verifies exact
project/result volume correspondence and anchors label surfaces to the exact
solver boundary. Six full-volume field arrays match native decoding. Three
snapshots pass 156 native port comparisons across Rust 1.99 and 1.88. All 201
prepared samples and traces are finite and source-bound; native port witnessing
covers those three snapshots, not every full-volume frame.

The [source-time consistency check](coronary-healthy-time-consistency.md)
finds that the 201 inlet fluxes match the archived periodic input at the
hypothesized suffix-derived phase to 0.084% normalized RMS error, with phase
and timestep negative controls. Physical units, absolute cycle and timestamp
provenance remain unverified; this is not independent case validation.

A subsequent [cycle-closure audit](coronary-cycle-closure.md) found a 45.954% full-volume velocity difference and 1.830% mean-free pressure difference between the proposed period endpoints, failing both fixed 1% checks despite close boundary flow. The cause and actual timestamp provenance remain unresolved.

A [post-failure mismatch diagnostic](coronary-cycle-mismatch-diagnostic.md) finds a 44.69% residual after fitting one velocity scale and differences across all four geometric shells; a one-sided sample phase search does not recover closure. No cause or clinical validity is established.

A separate [periodic-source admission contract](coronary-periodic-reference-contract.md) binds the evidence and rejects this case before target loading; the unchanged generic training loader does not imply periodic eligibility.

The new [geometry-only module and audit](native-geodesic.md) add native port-distance
and gradient witnesses plus a mesh-Voronoi quotient on that volume. The new adapter completes sampled training features and supplies explicit
geometric strata. Anatomical regional validation, sampling convergence and an
accepted model remain unfinished. The existing preparation and training manifests
are preserved.

The latest trained model is **rejected**. It passes all training gates, including
19.502% worst regional velocity error, then fails the frozen development-validation
check: **94.957% global and 155.405% regional velocity error**. Pressure-difference
errors also exceed their limits. See the [training-gated validation](coronary-velocity-gate.md).
Earlier candidate fits, failed preparations and diagnostics remain available;
none is promoted to an accepted solver. Reserved coronary case 0143 and the
sealed AneuG evaluation asset remain unopened.

Earlier GPU evidence includes 208 native CPU/Vulkan stages matching the prior
executable exactly, independent PyTorch parity, and a sampled return-edge graph
median of 46.4 ms after reduction optimization. That is a sampled neural-kernel
measurement; it does not establish full-volume or full-pipeline latency. See
[compact neural reductions](mgn-reduction.md). No new GPU benchmark is claimed
for the geometry-only addition.

A local [directional scenario-sensitivity extension](circuit-directional-sensitivity.md) now compares gross forward and reverse circuit flow separately, with independently reconstructed archived transfers and no ranking or clinical claim.

A local [guarded flow-ratio sensitivity](circuit-flow-ratio-sensitivity.md) compares explicitly chosen net-flow connections, records undefined results and reproduces the existing synthetic shunt ratios. It does not infer anatomy or establish clinical validity.

An opt-in [moving-flux reversal guard](moving-flux-reversal.md) checks quadratic mesh-relative face flux under a caller-declared constant physical flux. A two-cell counterexample and independent audit show why net flux and endpoint signs are insufficient; automatic splitting and dynamic FSI remain open.

A [sign-resolved moving-scalar step](moving-flux-gross-transport.md) now handles reversals under constant prescribed physical face flux, with gross CFL checks and a synthetic temporal-refinement study. It remains first-order transport, not moving-wall fluid momentum or FSI.

A [tetrahedral-to-voxel center map](tetra-voxel-map.md) now connects admitted geometry to the research mask and samples fields. The public development mesh remains fragmented even under D3Q19 connectivity at the tested resolutions; its ports and physical units are not established.

## Still missing

1. **Accepted unsteady 3D physics:** resolve and revalidate the direct solver pressure-refinement failure, extend boundary and geometry coverage, verify units and supported domains, extend
   anatomy coverage and obtain a model that passes independent pressure and
   velocity accuracy gates, and validate behavior on changed anatomy.
2. **Complete circulation integration:** connect an accepted stateful 3D model
   conservatively to 0D/1D circulation, field/shear calculations, twin state and
   API feedback. Current rigid maps and supplied-field calculations cover only
   parts of this workflow.
3. **Patient and clinical validation:** anatomical labeling/targeting, cardiac
   calibration, hyperemic FFR, real-anatomy accuracy and the complete
   preoperative/intervention/postoperative workflow.
4. **Remaining geometry, input and numerical coverage:** general Boolean/contact
   robustness, calibrated pressure/plasticity, independent cross-sectional area
   measurements, broader DICOM/irregular-volume support and broader 1D waveform
   and anatomy acceptance.
5. **Performance and deployment:** remaining stent/full-pipeline targets, local
   refresh and hardware coverage, production TLS/connection/resource controls,
   non-pageable raw buffers and complete raw/GPU/allocator cleanup guarantees.
6. **Public dataset operation:** dataset-card metadata, licensing, public hosting
   and operational publication governance. Individual-case storage exists; no
   public scientific dataset is deployed.

## Private backup

Git preserves source, specification, lockfiles, CI configuration, tests, validation
scripts, documentation and evidence summaries. Private release assets preserve
large reference inputs, trained/rejected weights, intermediate arrays, source
snapshots, exact validation executables, logs and failed attempts. Rebuildable
`target/`, Python environments and caches are excluded; version/dependency records
are retained. External research assets remain private backups under their source
terms. No public redistribution or patient validation is asserted.

The latest [healthy-case release](https://github.com/lhemerly/heart/releases/tag/healthy-coronary-case-2026-10-26)
adds the stratified case, training cohort, native witnesses and independent checks.
The [backup coverage record](evidence/healthy-coronary-case-backup-coverage.json)
reconciles **9,625 validation files (44,820,859,744 bytes)** against **38 private
release manifests**. Local archive-member verification and remote uploaded asset
size/digest verification are separate checks.


The new [direct-flow private release](https://github.com/lhemerly/heart/releases/tag/direct-flow-checkpoint-2026-10-26) preserves the complete synthetic direct-flow validation directory, including failures, source snapshots and exact executables. The earlier 38-release coverage record is historical and does not include these new files. Rebuildable `target/`, environments and caches are not backed up. Restore the new files with `gh release download direct-flow-checkpoint-2026-10-26 --repo lhemerly/heart`, verify `SHA256SUMS`, and extract the `.tar.zst` archive from the repository root.


The [October 27 research checkpoint](https://github.com/lhemerly/heart/releases/tag/checkpoint-research-2026-10-27)
adds new validation files since those earlier releases. Its manifest identifies
files by path and SHA-256, and its `SHA256SUMS` covers the archive and manifest.
For restoration, download earlier release assets as required, then download this
release with `gh release download checkpoint-research-2026-10-27 --repo lhemerly/heart`,
verify `SHA256SUMS`, and extract its archive from the repository root. The Git
commit contains the corresponding source, tests, plans and reports. Rebuildable
`target/`, caches and local Python environments are excluded.

The later [reservoir-coupling checkpoint](https://github.com/lhemerly/heart/releases/tag/reservoir-coupling-checkpoint-2026-10-27) backs up 2,550 subsequent research files (186,188,251 bytes) and their per-file manifest. The [coverage record](evidence/reservoir-checkpoint-backup-coverage.json) describes the comparison against earlier manifests and the verified archive members. Download it after the earlier releases, verify `SHA256SUMS`, and extract from the repository root. The descriptions of work as local in individual historical reports refer to their time of writing. Rebuildable environments, caches, nested Git metadata, and symlinks are excluded.

The [circulation and Vulkan checkpoint](https://github.com/lhemerly/heart/releases/tag/circulation-gpu-checkpoint-2026-10-27)
adds 3,228 new or changed research files, including failed attempts, CPU/GPU
studies, source snapshots, executables and logs. The [coverage record](evidence/circulation-checkpoint-backup-coverage.json)
reconciles current data against local copies of 41 preceding release manifests
and records independent verification of every new archive member. Earlier
archives were not redownloaded for this reconciliation. Restore earlier release
assets as required, then download this supplement, verify `SHA256SUMS`, and
extract the archive from the repository root. Rebuildable `target/`, virtual
environments, caches, nested Git metadata and symlinks are excluded.

## October 27 working checkpoint

The current workspace checkpoint records the user's choice of individual
de-identified scientific cases, continued work with available public assets,
and acceptance of approximately 85 ms for ordinary geometric bypass for now.
These decisions do not establish permission to publish any particular source
asset or waive dataset licensing, de-identification review or hosting work.

The [boundary-link study](tetra-voxel-boundary-links.md) maps voxel links to
labeled source faces, preserving unresolved crossings. No associated pressure
boundary conditions have been implemented. The fine public coronary voxel mask
has 72 D3Q19-connected components, and its openings are currently closed.
The measured source period also fails the frozen velocity and pressure closure
gates, while its physical units and timestamps remain unverified.

At this checkpoint, `cargo +1.88.0 check --workspace --locked --offline`,
`cargo +1.88.0 test -p hemo-geom --test voxel_map --locked --offline` (five tests),
and `cargo +1.88.0 test -p hemo-coupling --features pressure-channel --test
tetra_voxel_map --locked --offline` (one test) pass. This targeted checkpoint
check is not a fresh full-workspace test campaign or clinical acceptance.

The private [current checkpoint release](https://github.com/lhemerly/heart/releases/tag/working-checkpoint-2026-10-27)
supplements the earlier releases with the newly added or changed research data.
Its manifest records file paths and hashes; verify `SHA256SUMS` and extract the
archive from the repository root after restoring the earlier releases. Git holds
the code, documentation, plans and compact evidence. Rebuildable `target/`,
local environments, caches, nested Git metadata and symlinks are excluded.
The [coverage record](evidence/working-checkpoint-backup-coverage.json) reports
4,004 new or changed files, with each archive member independently checked against
its path, size and SHA-256. Reconciliation used local copies of earlier release
manifests; earlier archives were not redownloaded for this checkpoint.

A later [voxel boundary-link study](tetra-voxel-boundary-links.md) maps the
48³ public development mask to source face labels. Seventeen of 26 port labels
have no resolved links at this resolution; seven links have multiple crossings.
This is geometric provenance, not an anatomical flow boundary or validation.
The work after the private checkpoint remains local.

A later [voxel connectivity and resolution study](tetra-voxel-connectivity-refinement.md)
shows that some D3Q19 fluid-to-fluid links touch or cross the original source
boundary, and that 144³ represents 25 of 26 port labels while retaining six
clear-link components. This diagnostic does not alter solver streaming or
supply physical boundary conditions. Its data and code remain local.

An opt-in [stationary fluid-link barrier](voxel-internal-link-barriers.md)
now prevents the identified cross-boundary streaming on a synthetic two-box
case, with CPU/Vulkan parity and bounded mass drift. It is a midpoint-wall
approximation, not an anatomical inlet/outlet or validated flow solution. This
work and its raw validation artifacts remain local.

A [planar internal-barrier channel benchmark](voxel-barrier-channel.md) has a
failed overall result: both CPU and Vulkan half-time-step trials exceed the
fixed mass-drift/commit gate, despite passing spatial velocity refinement and
backend parity. The cause remains unverified and the study is local.

A [matched collision-mass diagnostic and opt-in correction](voxel-barrier-rest-correction.md)
attributes the observed CPU channel drift to collision for that case. The
corrected synthetic channel and a reverse-force holdout pass their fixed checks
on CPU/Vulkan; the original legacy failure remains. The correction is not a
general or clinical acceptance. This work remains local.

A [matched Beltrami follow-up](voxel-correction-beltrami.md) finds that the
opt-in collision correction reduces net mass drift but does not fix the
previously observed three-dimensional pressure-refinement failure. This is a
failed scientific gate on reused synthetic cases, with local evidence.

An [adaptive-initializer translating-flow comparison](adaptive-initializer-translating-abc.md)
finds a new failure of the periodic candidate's lattice-pressure refinement and
fine-accuracy gates, while the equilibrium control passes. Velocity improves,
but pressure worsens on the fine grid. The result remains local and synthetic.

A [zero-drift matched control](adaptive-initializer-drift-isolation.md) leaves
81.7% of the drifting seed's initial pressure-error norm and does not meet the
predeclared drift-effect criterion. Its relaxed flow still fails pressure
refinement and the fine-control comparison. This is local synthetic evidence,
not a general explanation or clinical validation.

A [pressure-reanchored relaxed seed](pressure-reanchored-relaxed-initializer.md)
reduces the observed adaptive initializer's ABC pressure error while preserving
velocity benefit, but fails the fixed fine-grid comparison against equilibrium
on both CPU and Vulkan. It remains local, exploratory and unadopted.

A [pulmonary-load and RV-elastance sensitivity grid](synthetic-shunt-pulmonary-uncertainty.md)
now has 27 synthetic 0D cases passing fixed solver-refinement and independent
terminal-cycle checks. The modeled shunt response varies with the selected
parameters, and some cases have reverse flow. The work and its raw data remain
local; it is not patient-specific or clinical validation.

A [clear-link port-connectivity diagnostic](voxel-port-connectivity.md) now
associates classified source-port links with sampled fluid components. At 144³,
20 of 25 resolved labels touch the largest component, five touch separate
small components, and one of 26 labels is absent. These are geometric
observations, not physical port or anatomical validation. This work remains
local.

A [source tetrahedral port-connectivity comparison](tetrahedral-port-connectivity.md)
confirms that all 26 source labels belong to one face-connected tetrahedral
component. At 144³ the conservative voxel graph retains 190 of the 325
source-connected port pairs; 25 pairs include an absent label and 110 have
both labels on separate sampled components. This is a local topological
comparison, not anatomical or flow validation.

A [192³ voxel follow-up](tetra-voxel-192.md) recovers all 26 source labels in
one conservative clear-link component, retaining all 325 source-connected
port pairs. It still has nine unresolved boundary links, 59 fluid links with
source-boundary hits and ports with very few adjacent centers; the solver does
not yet have anatomical open-port conditions. The result is local, previously
observed development geometry and not flow or clinical validation.

An experimental [compact-fluid CPU voxel adapter](sparse-voxel-cpu.md) now
matches dense synthetic CPU runs bit for bit and completes a two-step static
192³ closed-mask feasibility case within the fixed checks. It does not yet have
a GPU backend or anatomical open ports, and the source case remains unvalidated.
This work and its raw evidence remain local.

A [compact-fluid Vulkan backend](sparse-voxel-vulkan.md) now matches the CPU
and dense synthetic paths within fixed bounds and completes eight forced,
closed-mask steps on the 192³ development geometry on an RX 6600 XT. The test
has no anatomical open ports and does not validate a cardiac-cycle or clinical
simulation; the new work and raw evidence remain local.

An experimental [compact CPU pressure-node boundary](sparse-pressure-boundary.md)
now supports named ports and a storage-aware transfer ledger. It exactly replays
four previously verified aligned-channel cases and passes a synthetic three-port
ledger check. Anatomical port mapping and a GPU pressure-node backend remain
unverified; this work and its raw evidence remain local.

An experimental [compact pressure-node Vulkan backend](sparse-pressure-vulkan.md)
now passes fixed synthetic multiport and archived aligned-channel CPU/GPU
checks with storage-aware port ledgers. Anatomical source-face mapping, moving
walls and independent physiological validation remain open; this work and its
raw evidence remain local.


The [boundary research supplement](https://github.com/lhemerly/heart/releases/tag/boundary-research-checkpoint-2026-10-27) backs up the later data described above. The [coverage record](evidence/boundary-research-backup-coverage.json) records 5,726 new or changed files and independent verification of each archive member. Earlier release archives were not redownloaded for this reconciliation. Restore prior releases first, then download this supplement with `gh release download boundary-research-checkpoint-2026-10-27 --repo lhemerly/heart`, verify `SHA256SUMS`, and extract the archive from the repository root. Historical statements above that describe work as local refer to when those studies were performed. Rebuildable environments, caches, nested Git metadata and symlinks remain excluded.

A [vascular-compliance action and synthetic grid](circuit-vascular-action-grid.md) now pass standard/refined and independent terminal-cycle checks for eight model states. This is local numerical evidence, not patient-specific or clinical validation.
