//! Explicit inertial solid controls; no inferred cardiac timing or density.
use super::*;
use hemo_geom::volume::TetrahedralMesh;

pub(super) const SCHEMA: &str = "heart-native-transient-neo-hookean-solid-case-v1";
pub(super) const PHYSICS: &str = "transient isotropic finite-strain neo-Hookean/ST91 elastodynamics; caller-supplied reference density and stress-free geometry; generalized-alpha spectral radius 0.5; prescribed clamped linear pressure ramp; no activation or fluid coupling";

#[derive(Clone, serde::Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Dynamics {
    pub density_kg_m3: f64,
    pub time_step_seconds: f64,
    pub number_of_steps: u32,
    pub output_interval_steps: u32,
    pub pressure_ramp_seconds: f64,
    #[serde(default = "default_nonlinear_tolerance")]
    pub nonlinear_relative_tolerance: f64,
}
fn default_nonlinear_tolerance() -> f64 {
    1e-10
}
impl Dynamics {
    pub fn validate(&self) -> Result<()> {
        let end = self.time_step_seconds * f64::from(self.number_of_steps);
        if !self.density_kg_m3.is_finite()
            || self.density_kg_m3 <= 0.
            || !self.time_step_seconds.is_finite()
            || self.time_step_seconds <= 0.
            || !end.is_finite()
            || end <= 0.
            || self.output_interval_steps == 0
            || self.number_of_steps > i32::MAX as u32
            || !self
                .number_of_steps
                .is_multiple_of(self.output_interval_steps)
            || !(2..=1024).contains(&(self.number_of_steps / self.output_interval_steps))
            || !self.pressure_ramp_seconds.is_finite()
            || self.pressure_ramp_seconds <= 0.
            || self.pressure_ramp_seconds > end
            || !(self.pressure_ramp_seconds + self.time_step_seconds / 3.).is_finite()
            || !self.nonlinear_relative_tolerance.is_finite()
            || self.nonlinear_relative_tolerance <= 0.
            || self.nonlinear_relative_tolerance > 1e-6
        {
            return Err("transient solids need positive finite density, time step and ramp <= duration, with 2..1024 equally spaced saved frames including the final step".into());
        }
        Ok(())
    }
    pub fn saved_steps(&self) -> Vec<u32> {
        (1..=self.number_of_steps / self.output_interval_steps)
            .map(|i| i * self.output_interval_steps)
            .collect()
    }
    pub fn pressure_series(&self, pressure: f64) -> String {
        // Native Neumann loading samples the endpoint clock; struct evaluates
        // stress and follower geometry at alpha_f = 2/3. Align their stages.
        let delay = self.time_step_seconds / 3.;
        format!(
            "2 1\n{delay} 0\n{} {pressure}\n",
            self.pressure_ramp_seconds + delay
        )
    }
    pub fn configure_xml(&self, xml: String) -> String {
        xml.replace("<Number_of_time_steps>2</Number_of_time_steps>", &format!("<Number_of_time_steps>{}</Number_of_time_steps>", self.number_of_steps))
            .replace("<Tolerance>1e-10</Tolerance>", &format!("<Tolerance>{}</Tolerance>", self.nonlinear_relative_tolerance))
            .replace("<Time_step_size>1</Time_step_size>", &format!("<Time_step_size>{}</Time_step_size>", self.time_step_seconds))
            .replace("<Spectral_radius_of_infinite_time_step>0</Spectral_radius_of_infinite_time_step>", "<Spectral_radius_of_infinite_time_step>0.5</Spectral_radius_of_infinite_time_step>")
            .replace("<Increment_in_saving_VTK_files>1</Increment_in_saving_VTK_files>", &format!("<Increment_in_saving_VTK_files>{}</Increment_in_saving_VTK_files>", self.output_interval_steps))
            .replace("<Increment_in_saving_restart_files>2</Increment_in_saving_restart_files>", &format!("<Increment_in_saving_restart_files>{}</Increment_in_saving_restart_files>", self.number_of_steps))
            .replace("<Density>0</Density>", &format!("<Density>{}</Density>", self.density_kg_m3))
            .replace("<Displacement>true</Displacement>", "<Displacement>true</Displacement><Velocity>true</Velocity><Acceleration>true</Acceleration>")
    }
    pub fn frame(
        &self,
        mesh: &TetrahedralMesh,
        fields: [&[f64]; 3],
        step: u32,
        time: Option<f64>,
    ) -> Result<Value> {
        let expected = self.time_step_seconds * f64::from(step);
        let tolerance =
            8. * f64::EPSILON * f64::from(step) * expected.abs().max(self.time_step_seconds);
        let time = time
            .filter(|t| t.is_finite() && (*t - expected).abs() <= tolerance)
            .ok_or("native transient result time differs from the requested step")?;
        let [u, v, _] = fields;
        let maxima = fields.map(|f| {
            f.chunks_exact(3)
                .map(|p| p[0].hypot(p[1]).hypot(p[2]))
                .fold(0., f64::max)
        });
        let mut minimum = f64::INFINITY;
        let mut maximum = f64::NEG_INFINITY;
        let mut kinetic = 0.;
        let det = |p: [[f64; 3]; 4]| {
            let e = [1, 2, 3].map(|i| [p[i][0] - p[0][0], p[i][1] - p[0][1], p[i][2] - p[0][2]]);
            e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1])
                - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0])
                + e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0])
        };
        for cell in mesh.cells() {
            let p = cell.map(|i| {
                let p = mesh.vertices_m()[i as usize];
                [p.x, p.y, p.z]
            });
            let current = std::array::from_fn(|i| {
                std::array::from_fn(|axis| p[i][axis] + u[3 * cell[i] as usize + axis])
            });
            let reference = det(p);
            let jacobian = det(current) / reference;
            if !jacobian.is_finite() || jacobian <= 0. {
                return Err(
                    "native transient frame contains an inverted or degenerate element".into(),
                );
            }
            minimum = minimum.min(jacobian);
            maximum = maximum.max(jacobian);
            let mut sum = [0.; 3];
            let mut squares = 0.;
            for &i in cell {
                for axis in 0..3 {
                    let value = v[3 * i as usize + axis];
                    sum[axis] += value;
                    squares += value * value;
                }
            }
            kinetic += self.density_kg_m3 * reference.abs() / 240.
                * (squares + sum.iter().map(|x| x * x).sum::<f64>());
        }
        if !kinetic.is_finite() || !maxima.iter().all(|x| x.is_finite()) {
            return Err("nonfinite transient measurement".into());
        }
        Ok(
            json!({"step":step,"time_seconds":time,"maximum_displacement_m":maxima[0],"maximum_velocity_m_s":maxima[1],"maximum_acceleration_m_s2":maxima[2],"minimum_deformed_relative_jacobian":minimum,"maximum_deformed_relative_jacobian":maximum,"reference_consistent_mass_kinetic_energy_j":kinetic,"pressure_ramp_factor":(time/self.pressure_ramp_seconds).min(1.)}),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn incomplete_or_nonphysical_transient_requests_reject() {
        let mut d = Dynamics {
            density_kg_m3: 1000.,
            time_step_seconds: 0.001,
            number_of_steps: 12,
            output_interval_steps: 4,
            pressure_ramp_seconds: 0.008,
            nonlinear_relative_tolerance: 1e-10,
        };
        assert!(d.validate().is_ok());
        assert_eq!(d.saved_steps(), [4, 8, 12]);
        d.output_interval_steps = 5;
        assert!(d.validate().is_err());
        d.output_interval_steps = 4;
        d.density_kg_m3 = 0.;
        assert!(d.validate().is_err());
        d.density_kg_m3 = 1000.;
        d.pressure_ramp_seconds = 0.02;
        assert!(d.validate().is_err());
    }
    #[test]
    fn rigid_velocity_has_exact_mass_energy_and_inverted_frames_reject() {
        use hemo_geom::{Point3, volume::VolumeLimits};
        let mesh = TetrahedralMesh::new(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(0., 0., 1.),
            ],
            vec![[0, 1, 2, 3]],
            VolumeLimits::unbounded(),
            || false,
        )
        .unwrap();
        let d = Dynamics {
            density_kg_m3: 1000.,
            time_step_seconds: 0.001,
            number_of_steps: 4,
            output_interval_steps: 2,
            pressure_ramp_seconds: 0.002,
            nonlinear_relative_tolerance: 1e-10,
        };
        let u = [0.; 12];
        let v = [1., 0., 0., 1., 0., 0., 1., 0., 0., 1., 0., 0.];
        let a = [0.; 12];
        let frame = d.frame(&mesh, [&u, &v, &a], 2, Some(0.002)).unwrap();
        assert!(
            (frame["reference_consistent_mass_kinetic_energy_j"]
                .as_f64()
                .unwrap()
                - 1000. / 12.)
                .abs()
                < 1e-12
        );
        assert!(d.frame(&mesh, [&u, &v, &a], 2, Some(0.003)).is_err());
        let mut inverted = u;
        inverted[3] = -2.;
        assert!(d.frame(&mesh, [&inverted, &v, &a], 2, Some(0.002)).is_err());
    }
}
