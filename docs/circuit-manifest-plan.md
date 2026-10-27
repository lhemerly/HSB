# Local synthetic 0D comparison manifest: fixed plan

Before implementation, define a bounded, versioned JSON input for synthetic
closed-circuit comparison cases. Record the full ordered scenario graphs,
initial volumes, SI pressure-law and connection parameters, candidate
restrictions, period, output schedule, solver controls and numerical limits.
Require an explicit synthetic case classification and user-supplied source and
revision description. This is not a patient-data intake or public dataset
workflow; the classification is a declaration, not a de-identification test.
Reject unsupported schemas and unknown fields, malformed or oversized inputs,
invalid physical parameters and unbounded comparison plans.

Build a separate local research executable that reads a manifest, invokes the
existing comparison API, and writes into a newly created directory. Save the
exact input bytes, the complete numerical outcomes and raw traces, numerical
rejections and candidate errors, and a run record with executable SHA-256,
software version, OS, architecture, elapsed time and the exact input/report
hashes. A request rejected by the numerical API is recorded as failed; it must
not become a passing comparison. Do not overwrite an existing output directory.
The output has no patient or clinical claims and must not make an automatic
ranking. Record cryptographic checksums for each fixed output file and provide
a verifier that rejects missing, modified or malformed files. Checksums detect
accidental modification; they do not authenticate an author or make untrusted
contents safe. Use fixed filenames, not user-controlled identifiers, for files.

Provide replay to a new directory only after verification and only when the
current executable SHA-256 matches the recorded executable. Preserve replay
provenance and compare report bytes exactly; record a mismatch as failure even
if the solver returned values. A binary match is necessary for this bitwise
check, not a guarantee across all hardware or operating systems. Keep the
case/request data local; do not upload, publish or introduce patient records.

Verify the archived nine-case synthetic shunt comparison with this path using
the fixed 500-cycle, 200-sample, standard solver inputs and original numerical
gates. Independently reconstruct and compare all saved traces and summary
values against the archived comparison using `0.01 ml + 1e-4*max(abs(V))` and
`0.001 ml + 1e-4*max(abs(net transfer))`, plus `1e-12 m³/s` for flow and
`1e-8 Pa` for sampled pressure; confirm all nine statuses and differences.
Check same-executable bitwise replay, all three file hashes, byte-level
corruption rejection, an existing destination, missing files, rejected
candidate and exhausted-work outcomes, malformed and oversized input, strict
schema, and incompatible executable rejection. Preserve failures, commands,
logs, original inputs and binary/source hashes. Apply <=120 s/process, <=2 GiB
RSS, <=1800 s total and <=1 GiB output. Replay is numerical reproducibility of
known synthetic inputs, not independent physiological, anatomical or clinical
validation, and does not resolve the prior 3D pressure failure.
