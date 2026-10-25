use hemo_core::{Error, Result};
use hemo_geom::{Point3, Vector3, surface_ops::ClipPlane};
use hemo_intervene::revision::Intervention;
use schemars::JsonSchema;
use serde::Deserialize;

/// One halfspace: retain normal dot (position - point) <= 0.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CutPlaneInput {
    /// Absolute [x,y,z] in the uploaded mesh frame, in millimetres regardless
    /// of geometry_units. Components must be finite and within +/- 1e9 mm.
    pub point_mm: [f64; 3],
    /// Dimensionless direction, normalized during validation. Components must
    /// be finite and within +/- 1e6; magnitude must exceed 1e-30.
    pub normal: [f64; 3],
}
/// Retain the intersection of all halfspaces and every surviving component.
/// New cut ends are sealed. Schema-valid planes may fail geometric checks;
/// anatomy/contact ambiguity, empty results and work limits are not relaxed.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ResectionInput {
    #[schemars(length(min = 1, max = 64))]
    pub planes: Vec<CutPlaneInput>,
}
impl ResectionInput {
    pub fn convert(self) -> Result<Intervention> {
        if self.planes.is_empty() {
            return Err(Error::InvalidInput("resection requires a cut plane"));
        }
        if self.planes.len() > 64 {
            return Err(Error::ResourceLimit("resection plane count"));
        }
        let planes = self
            .planes
            .into_iter()
            .map(|p| {
                if p.point_mm.iter().any(|x| !x.is_finite() || x.abs() > 1e9) {
                    return Err(Error::InvalidInput("invalid resection plane coordinates"));
                }
                ClipPlane::new(Point3::from(p.point_mm) * 0.001, Vector3::from(p.normal))
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Intervention::Resection { planes })
    }
}
