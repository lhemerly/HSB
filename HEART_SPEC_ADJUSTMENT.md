# Cardiac Multiphysics Specification Adjustment

## Purpose and decision status

Evolve the existing cardiovascular project into a reusable, variable-fidelity cardiac simulation platform. Preserve useful geometry, intervention, circulation, and execution work while removing the assumption that a vascular surrogate pipeline defines the whole product. The platform should compare plausible repairs and, later, support constrained optimization or reinforcement learning across cardiac problems.

This document proposes a specification adjustment. It does not claim that the architecture, numerical solvers, interfaces, or roadmap below already exist. The agreed direction is broad cardiac scope, incremental multiphysics, and serious investigation of consumer-GPU numerical simulation. Module names, numerical formulations, acceptance tolerances, budgets, and implementation sequence within each stage remain design decisions.

The reviewed baseline is commit [`19f603359812c2f663aa66392f2ef6f837b76d1a`](https://github.com/lhemerly/heart/tree/19f603359812c2f663aa66392f2ef6f837b76d1a). This adjustment should accompany the [original specification](https://github.com/lhemerly/heart/blob/19f603359812c2f663aa66392f2ef6f837b76d1a/cardiovascular_digital_twin_system_specification.md), not silently rewrite the historical record.

## Baseline and scope change

The original specification combines zero-dimensional vascular circuits and elastance chambers with diode-like valves, one-dimensional elastic vessels, and a three-dimensional surrogate path. Its analytical signed-distance geometry avoids nonlinear structural finite-element analysis, and its roadmap emphasizes coronary intervention and fractional flow reserve. These choices are useful for that scope; they do not supply general tissue mechanics, fluid-structure interaction, resolved moving valves, electrophysiology, or surgical search.

The repository supports analysis of supplied public CFD fields independently of learned inference; supplied pressure is not inferred pressure. Preserve that separation. Its [rigid multiport adapter](https://github.com/lhemerly/heart/blob/19f603359812c2f663aa66392f2ef6f837b76d1a/docs/multiport-coupling.md) can match supplied static-pressure/flow maps with outward flow signs and zero net flow per query. That does not establish interface energy conservation. Accepted three-dimensional map integration across domain history, compliant storage, twin orchestration, and API wiring remains absent. Neither field analysis nor a training pipeline establishes a validated general-purpose CFD solver.

The [current checkpoint record](https://github.com/lhemerly/heart/blob/19f603359812c2f663aa66392f2ef6f837b76d1a/docs/checkpoint-current.md) reinforces this distinction: a reported regional training result passed its gate at 19.502%, but validation failed with reported global and regional velocity errors of 94.957% and 155.405%, together with pressure failures; the model was rejected. Those results describe that checkpoint and evaluation, not the feasibility of every learned model or numerical method.

### Traceability to the original specification

| Treatment | Existing element | Adjusted requirement |
| --- | --- | --- |
| Preserve | Geometry and intervention representations | Retain reusable case construction and baseline-versus-intervention comparisons. |
| Preserve | Zero-dimensional circulation and elastance chambers | Keep economical systemic boundary conditions and simple chamber options. |
| Extend | One-dimensional elastic vessels | Couple them through explicit, tested exchange contracts to other domains. |
| Extend | APIs and CPU/GPU infrastructure | Support interchangeable numerical, reduced-order, learned, and external solver adapters. |
| Revise | Three-dimensional surrogate as the central path | Benchmark direct numerical physics; retain surrogates only as validated options. |
| Revise | Analytical geometry as a substitute for structural mechanics | Keep geometry tools while adding explicit mechanical models when deformation matters. |
| Add | Tissue, resolved valves, and moving interfaces | Introduce passive mechanics and fluid-structure coupling before richer active models. |
| Extend | Coronary stent and FFR roadmap | Retain it as an application, alongside other cardiac conditions and repair classes. |
| Add | Search across interventions | Begin with prescribed comparisons; introduce bounded optimization only after validation. |

## Proposed architecture

Organize the platform around reproducible cases and replaceable physics components. The following names describe responsibilities, not committed package or API names.

**Case definition** owns geometry, domain labels, materials, physiological parameters, boundary conditions, interventions, measurement targets, and provenance. A run manifest records the exact case revision, solver versions, configuration, random seeds where relevant, and hardware.

**Physics adapters** expose lumped circulation, one-dimensional vessels, three-dimensional blood flow, structural mechanics, and optional activation models. A simple valve relation and a resolved leaflet model can satisfy different needs without pretending to have identical capabilities. External reference solvers may implement adapters; every reference need not be built in-house.

**Coupling orchestration** manages exchange times, subcycling, convergence, interface mapping, event handling, checkpointing, and recovery. **Analysis** consumes either simulated or supplied fields and produces consistently defined observables. **Interventions** generate explicit case changes. **Search** proposes bounded candidates but cannot bypass simulation acceptance or validity checks.

Keep these responsibilities separate enough to test individually. Add a module because a target question needs it, rather than making the first working flow experiment depend on a complete beating-heart model.

## Solver and coupling contracts

Each adapter must declare its supported equations, assumptions, discretization, inputs, outputs, state variables, and validity domain. Use SI units at interchange boundaries, with explicit conversion for presentation. Declare pressure reference, coordinate frame, surface normals, flow sign, material frame, and whether geometry is fixed, current, or a reference configuration. Record constitutive parameters with units and provenance.

Define initialization, advancement, exchange, convergence reporting, state serialization, and rollback semantics before coupling implementations. Keep query operations pure and cloned states independent; rollback cannot undo hidden callback side effects. Distinguish physical time from iteration count. Declare sample locations and interpolation, synchronization times, substeps, and treatment of discontinuities such as valve switching. A failed solve must return a diagnostic state rather than a plausible-looking result marked successful.

A proposed lifecycle contract makes that separation concrete:

```text
initialize(case, run_plan) -> committed_state
trial_step(committed_state, t, dt, exchanges) -> trial_state, fluxes, diagnostics
commit(all_participant_trials) -> committed_state
rollback(checkpoint) -> committed_state
```

`run_plan` declares active modules, exchange schedules, tolerances, and resource limits. Trials must not mutate committed state. The orchestrator commits all participating states atomically only after convergence, conservation, and validity checks pass; otherwise it restores a consistent checkpoint. These are proposed semantics, not an existing API.

Interface contracts must preserve the relevant exchanges:

- Pressure and flow ports specify outward-positive orientation and compatible reference pressures. Check mass balance across the network, including storage and any prescribed sources.
- Fluid-structure interfaces specify traction, displacement, and velocity mappings. Account for moving-domain fluxes and geometric consistency rather than extending the rigid adapter's zero-net-flow rule to deforming storage. Define cut-port fluxes and volume-change accounting consistently.
- Check mechanical power and energy accounting with the appropriate storage, dissipation, and active-work terms. Rigid pressure-flow ports and deforming walls require different bookkeeping; pressure times flow alone is not a complete coupled energy budget.

A first coupling implementation may use partitioned iteration, but the method is not fixed here. Test sensitivity to exchange step size, relaxation, and interface resolution. Strong coupling can be unstable even when individual solvers pass. Require convergence criteria, bounded retries, timestep reduction where supported, and rollback to a consistent checkpoint. Never accept a divergent interface simply because the wall-clock budget expired.

## Fidelity selection and uncertainty

Select the least expensive model justified by the requested observable. A circulation model may answer aggregate pressure-flow questions; a local jet or wall-stress question may need spatial flow or mechanics. State explicitly which omitted effects could change the conclusion.

Every result should identify numerical error evidence, parameter uncertainty, calibration data, validation data, and applicability limits. Separate uncertainty in measurements and anatomy from discretization and model-form error. Perform sensitivity analysis before spending heavily to resolve a process whose inputs remain poorly known. More detailed simulation is not automatically ground truth.

Use higher-cost models and external references to challenge lower-cost approximations, while checking their own convergence and assumptions. Accept a learned or reduced-order accelerator only against held-out cases and stated observables within a demonstrated domain. Detect unsupported inputs and fall back, escalate fidelity, or decline to rank candidates when evidence is insufficient. Training loss or agreement with one reference dataset is not a substitute for independent validation.

## Numerical physics and hardware strategy

Benchmark direct GPU numerical physics before choosing a surrogate-first architecture. Candidate discretizations and libraries should be evaluated for geometry support, boundary conditions, stability, verification, portability, and memory behavior; no specific finite-volume, finite-element, lattice, or learning method is mandated by this document.

Consumer hardware is a design target, not a guarantee. The historically available AMD Radeon RX 6600 XT with 8 GB of memory is a reference configuration to verify, not a mandatory universal minimum. Record the actual operating system, driver, backend, precision, mesh size, and memory headroom. Do not infer AMD support from a CUDA result.

Compare CPU and GPU paths on equivalent equations, resolution, convergence criteria, and accuracy. Include setup, transfers, solver time, peak memory, and failed runs. A CPU baseline may be slower, use more memory, or require a different practical precision; disclose those differences instead of presenting an unfair speed ratio. Evaluate mixed precision through accuracy and stability checks. Do not promise real-time performance.

Large offline reference campaigns, surrogate training, remote hardware, and associated spending remain undecided. First establish the smallest informative benchmark and its measured cost.

## Interventions and eventual search

Represent an intervention as a versioned transformation with explicit parameters, preconditions, affected domains, and a reversible comparison to the baseline. Examples include changing an opening, adding a patch or device, altering a valve configuration, or modifying a material or physiological parameter. Preserve intended topology and domain labels through remeshing, and recheck mesh and boundary validity after each change.

Geometry alone does not model tissue healing, device biology, thrombosis, fatigue, or long-term durability. Include such processes only through separately justified models; otherwise mark them outside the experiment's conclusions.

Start with specified candidate comparisons under consistent external physiological assumptions and uncertainty scenarios, with intentional intervention changes declared. Allow endogenous flows, pressures, and coupled responses to change rather than fixing the outcomes being compared. Later search can use scalar or multi-objective outcomes, but each objective needs units, evaluation windows, and clinically unvalidated status. Define anatomical feasibility, material bounds, device limits, and failure penalties before optimizing. Invalid or out-of-domain runs must not become successful candidates. Re-evaluate promising candidates with independent settings or references to detect simulator exploitation. Reinforcement learning is a possible search technique, not a prerequisite or a clinical decision-maker.

## Evidence driven delivery sequence

Advance according to the physical and validation dependencies of the question. The sequence below is not mandatory for every case: validated rigid-flow or reduced-model repair comparisons can proceed in parallel without waiting for active myocardium or resolved valves. Set observable-specific numerical tolerances and resource budgets before running each benchmark; do not retrofit them to a preferred outcome. No fixed accuracy percentage, throughput, timeline, or hardware fit is promised here.

| Stage | Deliverable | Evidence required to advance |
| --- | --- | --- |
| Analytical verification | Small component tests with known solutions or conserved quantities | Documented units, boundary orientation, convergence, and conservation checks. |
| Rigid three-dimensional flow | A small direct numerical flow benchmark | Spatial and temporal refinement, justified reference comparison, stable runs, measured CPU/GPU resources. |
| Circulation coupling | Rigid flow coupled to zero- and one-dimensional models | Port conservation, transient consistency, exchange-step sensitivity, convergence and rollback tests. |
| Passive fluid-structure interaction | A simple compliant-wall case | Structural verification, interface mapping and power checks, coupled stability and deformation comparisons. |
| Active myocardium and valves | Question-specific contraction and valve modules, introduced separately | Appropriate constitutive and motion evidence, contact or switching checks as applicable, integrated cycle consistency. |
| Repair comparison | Reproducible baseline and candidate interventions | Valid geometry, consistent assumptions, sensitivity analysis, and held-out comparison evidence. |
| Constrained search | A bounded optimization experiment | Explicit feasible actions, invalid-run handling, domain checks, independent re-evaluation of selected candidates. |

The initial numerical milestone should remain small enough to diagnose failures. A short benchmark report should state what passed, what failed, observed resource use, and which next capability the evidence supports. A failed gate redirects the design; it must not be relabeled progress by increasing model complexity.

## Cases validation and governance

Use synthetic cases first. Add public or appropriately consented cases with documented licenses, acquisition context, preprocessing, and parameter provenance. Keep each case's inputs, calibration, outputs, and permissions isolated. Split calibration and held-out validation at an appropriate case or subject level, not merely across correlated samples from the same case. Record exclusions and unsuccessful runs alongside successes.

Patient-specific claims require appropriate measurements, identifiability checks, calibrated uncertainty, and validation for the intended use. Until then, label outputs as research simulations rather than treatment recommendations or patient-specific clinical predictions. Visual plausibility is not validation.

The current checkpoint records retention of individual de-identified scientific cases, disclosed by the API, and intended public scientific dataset publication with licensing and publication governance still unfinished. This policy supersedes the older zero-retention statement. Existing private backups are not permission to retain, upload, or publish patient data. This adjustment changes no retention or publication policy and authorizes no upload or publication. Before patient data are introduced, explicitly reconcile retention with consent, permitted use, access controls, deletion, and audit requirements. Do not inherit research defaults silently into a clinical workflow.

## Decisions still required

Choose the first cardiac question and observable, its synthetic benchmark, the initial numerical formulation, and the reference comparison. Confirm available hardware and backend support. Agree the fidelity escalation rules, error measures, acceptance tolerances, and resource limits before implementation. Decide separately whether offline compute spending is warranted and when electrophysiology, detailed valve contact, or long-term biological effects become necessary.

The next specification deliverable should be an executable benchmark plan with inputs, contracts, test cases, acceptance criteria, and measurement instructions. That plan can guide a small implementation change without committing the project to a complete high-fidelity heart, a particular learning technique, or an unvalidated repair optimizer.

## References

- [Reviewed repository tree](https://github.com/lhemerly/heart/tree/19f603359812c2f663aa66392f2ef6f837b76d1a), the baseline for implementation and documentation observations.
- [Original cardiovascular digital twin specification](https://github.com/lhemerly/heart/blob/19f603359812c2f663aa66392f2ef6f837b76d1a/cardiovascular_digital_twin_system_specification.md), the architecture and roadmap being adjusted.
- [Current checkpoint record at the reviewed commit](https://github.com/lhemerly/heart/blob/19f603359812c2f663aa66392f2ef6f837b76d1a/docs/checkpoint-current.md), the reported training gate and rejected validation result.
