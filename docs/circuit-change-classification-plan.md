# Caller-defined paired-change classification

Extend the local sensitivity selection with an optional `change_tolerance`, a
finite nonnegative scalar in the selected metric's output unit. If present,
classify each finite candidate-minus-baseline difference as above, below, or
within the inclusive tolerance; use null when a run or metric is unavailable.
Provide counts and a uniform-or-mixed summary only when every scenario pair is
available; otherwise leave the classification null and report unavailable
counts. Do not infer benefit, probabilities, clinical significance, default
tolerances, or validity outside the specified scenarios. When the field is
absent, preserve the previous result structure and values.

Exercise boundaries, zero, nonfinite and negative inputs, mixed and uniform
classes, failed runs and undefined ratios. For a real integration check, use
the archived nine-scenario synthetic pulmonary/RV comparison with the existing
explicit pulmonary-to-systemic net-flow ratio and a 0.01 dimensionless
illustrative threshold. Independently recompute each ratio and classification
from the stored report, verify input bundle hashes against the archived run,
and compare the prior and new executables' outputs for the original selection
apart from their executable hashes. This reuses synthetic data; 0.01 is not a
clinical threshold. Preserve the source, executable hashes and compact audit.
