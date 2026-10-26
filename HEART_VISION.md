# Heart Simulation Platform Vision

Build a reusable cardiac multiphysics platform that can explain how a heart and its circulation behave, compare possible repairs, and eventually support constrained searches for better interventions. Start with the simplest model that can answer a useful question. Add anatomical detail, physical coupling, and computational cost when the question requires them.

This is the proposed direction for the project, not a description of capabilities already implemented. The accompanying [specification adjustment](HEART_SPEC_ADJUSTMENT.md) explains how to evolve the existing cardiovascular work without discarding its useful foundations.

## What the platform should make possible

A user should be able to define a cardiac case, establish its baseline behavior, change a plausible intervention, and compare the resulting outcomes under consistent assumptions. Depending on the question, those outcomes might include pressures, flows, shunt fraction, pumping work, wall deformation, tissue stress, or valve behavior.

The scope is broader than a single defect or procedure. Ventricular septal defects can be one application, alongside vascular narrowing, valve disease, chamber dysfunction, and other cardiac problems. Each application should reuse shared geometry, circulation, solver, intervention, and analysis components rather than require a separate simulator.

Blood flow, deformable tissue, vessels, and valves belong in the long-term architecture. Electrical activation may become necessary for questions involving contraction timing or electrophysiology, but it should not be a prerequisite for every hemodynamic experiment. A model that answers a pressure-flow question need not simulate every cellular process.

## Match the model to the question

Use a hierarchy of interchangeable models: lumped circulation, one-dimensional vessels, three-dimensional flow, passive structural mechanics, and progressively richer coupled mechanics. Keep simple chamber and valve models available even after more detailed alternatives exist.

Fidelity is a choice about a particular question, not a universal ladder toward truth. A detailed model with poorly known boundary conditions or tissue properties can be less useful than a calibrated simpler model. Every result should expose its assumptions, numerical checks, validation evidence, uncertainty, and limits of applicability.

Coupling should grow incrementally. Demonstrate reliable flow before adding moving walls; establish passive coupling before active contraction; validate intervention comparisons before using them to train a search policy. Preserve a working lower-cost path at each stage.

## Make practical computation a design goal

Consumer-GPU feasibility is a serious goal. Benchmark direct GPU numerical physics rather than assuming that a learned surrogate or physics-informed neural network is the only affordable route. The historically available AMD Radeon RX 6600 XT with 8 GB of memory is a useful reference target, subject to confirming the current hardware and software stack. It is not a universal minimum requirement or a promise that every model will fit.

Measure accuracy, memory use, stability, and time to solution together. Permit slower CPU execution, external reference solvers, and reduced-order models where they serve the experiment. Learned models are optional accelerators: accept them only within demonstrated validity domains, with uncertainty checks and a reliable fallback. Do not promise real-time simulation or commit to expensive offline training before the tradeoffs and spending limits are agreed.

## Compare repairs before searching for them

Represent interventions explicitly and preserve a reproducible baseline. Geometry changes, material changes, device insertion, and altered physiological parameters are different kinds of actions. A geometric patch does not by itself establish healing, biocompatibility, durability, or clinical benefit.

Begin with controlled comparisons of specified candidate repairs. Later, optimization or reinforcement learning may explore a bounded action space across multiple cardiac applications. Search must respect anatomical and mechanical constraints, detect invalid simulations, and challenge promising candidates with independent validation. An optimizer must not turn a simulator's blind spots into apparently successful repairs.

## Define progress by evidence

The immediate objective is a trustworthy experimental platform, not a clinically qualified digital twin. Use synthetic and analytical cases first, then suitable public or consented datasets with clear provenance. Keep cases isolated, make runs reproducible, and distinguish parameter calibration from held-out evaluation.

The existing repository's geometry, intervention concepts, circulation models, interfaces, and execution infrastructure remain useful. Its current learned-model validation does not establish a general cardiac solver. The next milestone should therefore be a small, verified numerical flow benchmark with measured consumer-hardware performance, followed by coupling only as evidence justifies it.

Success means answering a defined cardiac question with a model whose limitations are visible, then extending that capability without rebuilding the platform around each new diagnosis.

## Source baseline

This direction builds on the [repository at the reviewed commit](https://github.com/lhemerly/heart/tree/19f603359812c2f663aa66392f2ef6f837b76d1a). The [original specification](https://github.com/lhemerly/heart/blob/19f603359812c2f663aa66392f2ef6f837b76d1a/cardiovascular_digital_twin_system_specification.md) remains historical context; the adjustment document records the proposed changes.
