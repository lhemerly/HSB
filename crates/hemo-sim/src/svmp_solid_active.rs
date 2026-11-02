//! Prescribed fiber activation with explicit source-cell association.
use super::*;
use hemo_io::vtu::{PointArrayRequest, read_tetrahedral_with_cell_arrays};
use std::fmt::Write as _;

pub(super) const SCHEMA: &str = "heart-native-active-transient-solid-case-v1";
pub(super) const PHYSICS: &str = "transient neo-Hookean/ST91 passive matrix plus prescribed ramp or periodic raised-cosine second-Piola fiber stress; explicit LPS fiber directions; positive reference density and stress-free geometry asserted by caller; no electrical/calcium model or fluid coupling";
const NORM_TOLERANCE: f64 = 1e-6;

#[derive(Clone, serde::Deserialize, serde::Serialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub(super) enum Fibers {
    UniformLps { direction: [f64; 3] },
    MeshCellDataLps { array: String },
}

#[derive(Clone, serde::Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct ActiveFiberStress {
    pub peak_second_piola_stress_pa: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ramp_seconds: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cycle_period_seconds: Option<f64>,
    pub fibers: Fibers,
}

pub(super) struct FiberField {
    pub values: Vec<f64>,
    pub binding: Value,
}

impl ActiveFiberStress {
    pub fn validate(&self, dynamics: &svmp_solid_transient::Dynamics) -> Result<()> {
        let end = dynamics.time_step_seconds * f64::from(dynamics.number_of_steps);
        if !self.peak_second_piola_stress_pa.is_finite()
            || !(0.0..=1e10).contains(&self.peak_second_piola_stress_pa)
            || self.peak_second_piola_stress_pa == 0.
        {
            return Err(
                "prescribed active fiber stress requires positive finite peak <=1e10 Pa".into(),
            );
        }
        let duration = match (self.ramp_seconds, self.cycle_period_seconds) {
            (Some(ramp), None) => ramp,
            (None, Some(period)) => period,
            _ => {
                return Err(
                    "declare exactly one active ramp_seconds or cycle_period_seconds".into(),
                );
            }
        };
        if !duration.is_finite()
            || duration <= 0.
            || duration > end
            || !(duration + dynamics.time_step_seconds / 3.).is_finite()
        {
            return Err(
                "active ramp or cycle period must be positive finite and no longer than the run"
                    .into(),
            );
        }
        match &self.fibers {
            Fibers::UniformLps { direction } => {
                unit_error(direction)?;
            }
            Fibers::MeshCellDataLps { array } => {
                if array.is_empty() || array.len() > 256 {
                    return Err("explicit bounded source cell-array name required".into());
                }
            }
        }
        Ok(())
    }
    pub fn field(&self, mesh_bytes: &[u8], cells: usize) -> Result<FiberField> {
        let count = cells
            .checked_mul(3)
            .ok_or("fiber component count overflow")?;
        let values = match &self.fibers {
            Fibers::UniformLps { direction } => {
                unit_error(direction)?;
                (0..cells).flat_map(|_| *direction).collect::<Vec<_>>()
            }
            Fibers::MeshCellDataLps { array } => {
                let data = read_tetrahedral_with_cell_arrays(
                    mesh_bytes,
                    &[],
                    &[PointArrayRequest {
                        name: array,
                        components: 3,
                    }],
                    svmp_solid::vtu_limits(),
                    || false,
                )?;
                if data.cells().len() != cells {
                    return Err("fiber field/source cell count differs".into());
                }
                data.cell_arrays()[0].values().to_vec()
            }
        };
        if values.len() != count {
            return Err("one fiber vector per source tetrahedron required".into());
        }
        let mut maximum_norm_error: f64 = 0.;
        let mut hash = sha2::Sha256::new();
        for v in values.chunks_exact(3) {
            maximum_norm_error = maximum_norm_error.max(unit_error(v)?);
            for value in v {
                hash.update(value.to_le_bytes());
            }
        }
        let binding = json!({"association":"tetrahedral source cell order; no interpolation or registration","basis":"LPS","vectors":cells,"source_mesh_sha256":digest(mesh_bytes),"ordered_f64_le_sha256":format!("{:x}",hash.finalize()),"native_cell_array":"FIB_DIR","source":self.fibers,"normalization_performed":false,"unit_norm_tolerance":NORM_TOLERANCE,"maximum_unit_norm_error":maximum_norm_error});
        Ok(FiberField { values, binding })
    }
    pub fn temporal_series(&self, dynamics: &svmp_solid_transient::Dynamics) -> String {
        let delay = dynamics.time_step_seconds / 3.;
        if let Some(period) = self.cycle_period_seconds {
            // UniformUnsteady accepts time samples, then computes a truncated
            // Fourier series of their piecewise-linear interpolant. Five
            // auxiliary samples and two modes encode exactly A*(1-cos(w*t)).
            // The first harmonic of a four-segment cosine is attenuated by
            // 8/pi^2; compensate it here. These are interpolation coefficients,
            // not physical stress samples (the first/last are negative).
            let a = self.peak_second_piola_stress_pa / 2.;
            let correction = std::f64::consts::PI.powi(2) / 8.;
            let mut series = String::from("5 2\n");
            for (i, cosine) in [1., 0., -1., 0., 1.].into_iter().enumerate() {
                writeln!(
                    series,
                    "{} {}",
                    delay + i as f64 * period / 4.,
                    a * (1. - correction * cosine)
                )
                .unwrap();
            }
            return series;
        }
        format!(
            "2 1\n{delay} 0\n{} {}\n",
            self.ramp_seconds.unwrap() + delay,
            self.peak_second_piola_stress_pa
        )
    }
    pub fn coefficient(&self, time: f64) -> f64 {
        if let Some(period) = self.cycle_period_seconds {
            let phase = std::f64::consts::TAU * time.rem_euclid(period) / period;
            self.peak_second_piola_stress_pa * (1. - phase.cos()) / 2.
        } else {
            self.peak_second_piola_stress_pa * (time / self.ramp_seconds.unwrap()).clamp(0., 1.)
        }
    }
    pub fn configure_xml(&self, xml: String) -> String {
        let ramp = self.cycle_period_seconds.is_none();
        xml.replace("</Add_mesh>","<Fiber_direction_file_path>mesh.vtu</Fiber_direction_file_path></Add_mesh>")
            .replace("<Output type=\"Spatial\">","<Active_stress><Model>UniformUnsteady</Model><UniformUnsteady><Ramp>true</Ramp><Temporal_values_file_path>active-fiber-stress.dat</Temporal_values_file_path></UniformUnsteady></Active_stress><Output type=\"Spatial\"><Fiber_direction>false</Fiber_direction>")
            .replace("<UniformUnsteady><Ramp>true</Ramp>", &format!("<UniformUnsteady><Ramp>{ramp}</Ramp>"))
    }
}
impl FiberField {
    pub fn attach_to_native_mesh(&self, xml: String) -> String {
        let mut array = String::new();
        svmp_solid::array(
            &mut array,
            "Float64",
            "FIB_DIR",
            3,
            self.values.iter().map(ToString::to_string),
        );
        xml.replace("</CellData>", &format!("{array}</CellData>"))
    }
}
fn unit_error(v: &[f64]) -> Result<f64> {
    if v.len() != 3 || v.iter().any(|v| !v.is_finite()) {
        return Err("finite three-component LPS fibers required".into());
    }
    let error = (v[0].hypot(v[1]).hypot(v[2]) - 1.).abs();
    if !error.is_finite() || error > NORM_TOLERANCE {
        return Err(
            "fiber directions must have unit norm within 1e-6; no implicit normalization".into(),
        );
    }
    Ok(error)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cycle_contract_rejects_ambiguous_or_incomplete_waveforms() {
        let d: svmp_solid_transient::Dynamics = serde_json::from_value(json!({"density_kg_m3":1000,"time_step_seconds":0.01,"number_of_steps":100,"output_interval_steps":10,"pressure_ramp_seconds":0.1})).unwrap();
        let mut a: ActiveFiberStress = serde_json::from_value(json!({"peak_second_piola_stress_pa":1000,"cycle_period_seconds":1,"fibers":{"type":"uniform_lps","direction":[1,0,0]}})).unwrap();
        assert!(a.validate(&d).is_ok());
        for (time, expected) in [
            (0., 0.),
            (0.25, 500.),
            (0.5, 1000.),
            (0.75, 500.),
            (1., 0.),
            (1.5, 1000.),
        ] {
            assert!((a.coefficient(time) - expected).abs() < 1e-10);
        }
        a.ramp_seconds = Some(0.1);
        assert!(a.validate(&d).is_err());
        a.ramp_seconds = None;
        a.cycle_period_seconds = Some(1.01);
        assert!(a.validate(&d).is_err());
        a.cycle_period_seconds = Some(0.);
        assert!(a.validate(&d).is_err());
        a.cycle_period_seconds = None;
        assert!(a.validate(&d).is_err());
    }
    #[test]
    fn fiber_values_require_explicit_unit_directions() {
        assert!(unit_error(&[1., 0., 0.]).is_ok());
        assert!(unit_error(&[0., 0., 0.]).is_err());
        assert!(unit_error(&[2., 0., 0.]).is_err());
        assert!(unit_error(&[f64::NAN, 0., 0.]).is_err());
    }
    #[test]
    fn active_case_requires_explicit_dynamics_and_contractile_stress() {
        let bytes = include_bytes!("../../../examples/native-solid/mesh.vtu");
        let mesh = svmp_solid::decode_mesh(bytes, &[])
            .unwrap()
            .into_si(1., svmp_solid::limits(), || false)
            .unwrap()
            .mesh;
        let mut value: Value =
            serde_json::from_slice(include_bytes!("../../../examples/native-solid/case.json"))
                .unwrap();
        value["schema"] = json!(SCHEMA);
        value["dynamics"] = json!({"density_kg_m3":1000,"time_step_seconds":1,"number_of_steps":16,"output_interval_steps":1,"pressure_ramp_seconds":1});
        value["active_fiber_stress"] = json!({"peak_second_piola_stress_pa":10000,"ramp_seconds":1,"fibers":{"type":"uniform_lps","direction":[1,0,0]}});
        value["boundaries"]
            .as_array_mut()
            .unwrap()
            .retain(|b| b["type"] == "zero_displacement");
        assert!(svmp_solid::admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_ok());
        value["schema"] = json!(svmp_solid_transient::SCHEMA);
        assert!(svmp_solid::admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_err());
        value["schema"] = json!(SCHEMA);
        value["active_fiber_stress"]["peak_second_piola_stress_pa"] = json!(0);
        assert!(svmp_solid::admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_err());
        let active:ActiveFiberStress=serde_json::from_value(json!({"peak_second_piola_stress_pa":10000,"ramp_seconds":1,"fibers":{"type":"mesh_cell_data_lps","array":"FIB_DIR"}})).unwrap();
        assert!(active.field(bytes, mesh.cells().len()).is_err());
    }
}
