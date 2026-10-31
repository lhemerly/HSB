//! Portable records for the opt-in measured-area network path.
//!
//! Caller assertions are not authenticated. These records can contain sensitive
//! coordinates and text and must be stored under an appropriate data policy.
use crate::assembly::{
    AssembledNetwork, NetworkAnatomy, NetworkConfiguration, ReferenceAreaPlane,
    ReferenceAreaSource, SuppliedReferenceArea, assemble_with_reference_areas,
};
use hemo_core::{Area, Error, Result, uom::si::area::square_meter};
use hemo_geom::{Point3, Vector3, centerline::CenterlineGraph};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

const VERSION: u32 = 1;
const MAX_RECORDS: usize = 100_000;

/// Assertions supplied by the caller; source bytes and permissions are not checked.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MeasurementContext {
    pub source_sha256: String,
    pub segmentation_method: String,
    pub coordinate_frame: String,
    pub acquisition_phase: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlaneRecord {
    pub origin_m: [f64; 3],
    pub unit_normal: [f64; 3],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AreaRecord {
    pub segment_id: u32,
    pub branch_id: u32,
    pub normalized_s: f64,
    pub area_m2: f64,
    pub provenance: String,
    pub plane: Option<PlaneRecord>,
}

/// Area inputs only: not a case definition, run checkpoint or clinical record.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceAreaManifest {
    pub version: u32,
    pub centerline_sha256: String,
    pub context: MeasurementContext,
    pub areas: Vec<AreaRecord>,
}

fn text_valid(value: &str, max: usize) -> bool {
    !value.trim().is_empty() && value.len() <= max && !value.chars().any(char::is_control)
}

fn digest_valid(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// SHA-256 of version tag, ordered nodes (x, y, z, radius as IEEE-754 f64
/// little-endian bits), then ordered branches (u32 ID, u64 node count and u64
/// indices); node and branch counts are u64 little-endian. Ordering and signed
/// zero are significant. This does not hash wall, surface, or run parameters.
pub fn centerline_sha256(graph: &CenterlineGraph) -> String {
    let mut hash = Sha256::new();
    hash.update(b"HEART:centerline:v1\0");
    hash.update((graph.nodes().len() as u64).to_le_bytes());
    for node in graph.nodes() {
        for value in [
            node.position_m.x,
            node.position_m.y,
            node.position_m.z,
            node.radius_m,
        ] {
            hash.update(value.to_bits().to_le_bytes());
        }
    }
    hash.update((graph.branches().len() as u64).to_le_bytes());
    for branch in graph.branches() {
        hash.update(branch.id.to_le_bytes());
        hash.update((branch.nodes.len() as u64).to_le_bytes());
        for &index in &branch.nodes {
            hash.update((index as u64).to_le_bytes());
        }
    }
    format!("{:x}", hash.finalize())
}

impl ReferenceAreaManifest {
    /// Capture a network built entirely through the caller-supplied area path.
    pub fn capture(
        anatomy: &impl NetworkAnatomy,
        network: &AssembledNetwork,
        context: MeasurementContext,
    ) -> Result<Self> {
        if centerline_sha256(anatomy.centerlines()) != network.centerline_sha256 {
            return Err(Error::InvalidInput(
                "reference area manifest centerline mismatch",
            ));
        }
        let mut areas = Vec::with_capacity(network.reference_areas().len());
        for record in network.reference_areas() {
            let ReferenceAreaSource::CallerSupplied { provenance, plane } = &record.source else {
                return Err(Error::InvalidInput(
                    "manifest requires supplied reference areas",
                ));
            };
            areas.push(AreaRecord {
                segment_id: record.segment_id,
                branch_id: record.branch_id,
                normalized_s: record.normalized_s,
                area_m2: record.area.value,
                provenance: provenance.clone(),
                plane: plane.as_ref().map(|p| PlaneRecord {
                    origin_m: [p.origin_m.x, p.origin_m.y, p.origin_m.z],
                    unit_normal: [p.unit_normal.x, p.unit_normal.y, p.unit_normal.z],
                }),
            });
        }
        let result = Self {
            version: VERSION,
            centerline_sha256: network.centerline_sha256.clone(),
            context,
            areas,
        };
        result.validate()?;
        Ok(result)
    }

    /// Validate structural constraints; this does not establish authenticity.
    pub fn validate(&self) -> Result<()> {
        if self.version != VERSION
            || !digest_valid(&self.centerline_sha256)
            || !digest_valid(&self.context.source_sha256)
            || !text_valid(&self.context.segmentation_method, 256)
            || !text_valid(&self.context.coordinate_frame, 128)
            || self
                .context
                .acquisition_phase
                .as_ref()
                .is_some_and(|s| !text_valid(s, 128))
            || self.areas.is_empty()
            || self.areas.len() > MAX_RECORDS
        {
            return Err(Error::InvalidInput("reference area manifest metadata"));
        }
        let mut positions = BTreeMap::new();
        for (index, area) in self.areas.iter().enumerate() {
            if area.segment_id as usize != index
                || !area.normalized_s.is_finite()
                || !(0.0..=1.0).contains(&area.normalized_s)
                || !area.area_m2.is_finite()
                || area.area_m2 <= 0.0
                || !text_valid(&area.provenance, 128)
                || positions
                    .insert((area.branch_id, area.normalized_s.to_bits()), ())
                    .is_some()
            {
                return Err(Error::InvalidInput("reference area manifest entry"));
            }
            if let Some(plane) = &area.plane {
                let normal = Vector3::from(plane.unit_normal);
                if plane
                    .origin_m
                    .iter()
                    .any(|x| !x.is_finite() || x.abs() > 1e6)
                    || plane.unit_normal.iter().any(|x| !x.is_finite())
                    || (normal.norm() - 1.0).abs() > 1e-10
                {
                    return Err(Error::InvalidInput("reference area manifest plane"));
                }
            }
        }
        Ok(())
    }

    /// Rebuild with exactly these areas or return an error without a network.
    pub fn assemble(
        &self,
        anatomy: &impl NetworkAnatomy,
        configuration: &NetworkConfiguration,
    ) -> Result<AssembledNetwork> {
        self.validate()?;
        if centerline_sha256(anatomy.centerlines()) != self.centerline_sha256 {
            return Err(Error::InvalidInput(
                "reference area manifest centerline mismatch",
            ));
        }
        let records: BTreeMap<_, _> = self
            .areas
            .iter()
            .map(|area| ((area.branch_id, area.normalized_s.to_bits()), area))
            .collect();
        let network = assemble_with_reference_areas(anatomy, configuration, &|branch, s| {
            let record = records
                .get(&(branch, s.to_bits()))
                .ok_or(Error::InvalidInput(
                    "reference area manifest segment mismatch",
                ))?;
            Ok(SuppliedReferenceArea {
                area: Area::new::<square_meter>(record.area_m2),
                provenance: record.provenance.clone(),
                plane: record.plane.as_ref().map(|p| ReferenceAreaPlane {
                    origin_m: Point3::from(p.origin_m),
                    unit_normal: Vector3::from(p.unit_normal),
                }),
            })
        })?;
        if network.reference_areas().len() != self.areas.len()
            || network
                .reference_areas()
                .iter()
                .zip(&self.areas)
                .any(|(actual, saved)| {
                    actual.segment_id != saved.segment_id
                        || actual.branch_id != saved.branch_id
                        || actual.normalized_s.to_bits() != saved.normalized_s.to_bits()
                })
        {
            return Err(Error::InvalidInput(
                "reference area manifest segment mismatch",
            ));
        }
        Ok(network)
    }
}
