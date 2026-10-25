//! Scientific operations exposed by both transports. Geometry-dependent action
//! combinations still obey the native revision engine's validation and limits.
pub const SOLVERS: [&str; 2] = ["wave1d", "coupled0d1d"];
pub const INTERVENTIONS: [&str; 5] = [
    "stent",
    "angioplasty",
    "occlude",
    "bypass_graft",
    "resection",
];
