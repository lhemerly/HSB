use hemo_core::{Error, Result, error::positive};
use hemo_geom::{Point3, Vector3, centerline::CenterlineGraph};

#[derive(Debug, Clone, Copy)]
pub struct Capsule {
    a: Point3<f64>,
    b: Point3<f64>,
    radius_m: f64,
}
impl Capsule {
    pub fn new(a: Point3<f64>, b: Point3<f64>, radius_m: f64) -> Result<Self> {
        validate_point(a)?;
        validate_point(b)?;
        positive(radius_m, "capsule radius must be positive")?;
        if radius_m > 1.0 || (b - a).norm() < 1e-12 {
            return Err(Error::InvalidInput("capsule radius or segment length"));
        }
        Ok(Self { a, b, radius_m })
    }
    pub fn a(&self) -> Point3<f64> {
        self.a
    }
    pub fn b(&self) -> Point3<f64> {
        self.b
    }
    pub fn radius_m(&self) -> f64 {
        self.radius_m
    }
    fn sample(&self, p: Point3<f64>) -> FieldSample {
        let direction = self.b - self.a;
        let h = ((p - self.a).dot(&direction) / direction.norm_squared()).clamp(0.0, 1.0);
        let offset = p - (self.a + direction * h);
        let length = offset.norm();
        FieldSample {
            distance_m: length - self.radius_m,
            gradient: if length > 1e-30 {
                offset / length
            } else {
                Vector3::zeros()
            },
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FieldSample {
    pub distance_m: f64,
    pub gradient: Vector3<f64>,
}

/// Ordered polynomial smooth union of capsules. The smooth union can expand
/// beyond a capsule's nominal radius; blend is a geometric parameter, not a
/// constitutive wall or pressure model.
#[derive(Debug, Clone)]
pub struct ExpansionField {
    capsules: Vec<Capsule>,
    blend_m: f64,
    lower: Point3<f64>,
    upper: Point3<f64>,
}
impl ExpansionField {
    pub fn new(capsules: Vec<Capsule>, blend_m: f64) -> Result<Self> {
        if capsules.is_empty() {
            return Err(Error::InvalidInput("empty expansion field"));
        }
        if capsules.len() > 4096 {
            return Err(Error::ResourceLimit("expansion capsule count"));
        }
        if !blend_m.is_finite() || !(0.0..=1.0).contains(&blend_m) {
            return Err(Error::InvalidInput("invalid capsule blend"));
        }
        let mut lower = capsules[0].a;
        let mut upper = lower;
        for capsule in &capsules {
            for p in [capsule.a, capsule.b] {
                for axis in 0..3 {
                    lower[axis] = lower[axis].min(p[axis] - capsule.radius_m);
                    upper[axis] = upper[axis].max(p[axis] + capsule.radius_m);
                }
            }
        }
        // Every smooth-min application can lower distance by at most k/4.
        let margin = (capsules.len() - 1) as f64 * blend_m * 0.25;
        lower -= Vector3::repeat(margin);
        upper += Vector3::repeat(margin);
        Ok(Self {
            capsules,
            blend_m,
            lower,
            upper,
        })
    }
    /// Preserve every original polyline corner within the selected arc interval.
    pub fn from_branch(
        graph: &CenterlineGraph,
        branch_id: u32,
        start_s: f64,
        end_s: f64,
        target_radius_m: f64,
        blend_m: f64,
    ) -> Result<Self> {
        if !start_s.is_finite()
            || !end_s.is_finite()
            || start_s < 0.0
            || end_s > 1.0
            || start_s >= end_s
        {
            return Err(Error::InvalidInput("invalid intervention arc interval"));
        }
        let branch = graph
            .branches()
            .iter()
            .find(|b| b.id == branch_id)
            .ok_or(Error::InvalidInput("unknown intervention branch"))?;
        let length = graph.branch_length_m(branch_id)?;
        let mut points = vec![graph.sample(branch_id, start_s)?.position_m];
        let mut arc = 0.0;
        for pair in branch.nodes.windows(2) {
            arc += (graph.nodes()[pair[1]].position_m - graph.nodes()[pair[0]].position_m).norm();
            if arc > start_s * length && arc < end_s * length {
                if points.len() >= 4096 {
                    return Err(Error::ResourceLimit("expansion capsule count"));
                }
                points.push(graph.nodes()[pair[1]].position_m);
            }
        }
        points.push(graph.sample(branch_id, end_s)?.position_m);
        let capsules = points
            .windows(2)
            .map(|p| Capsule::new(p[0], p[1], target_radius_m))
            .collect::<Result<_>>()?;
        Self::new(capsules, blend_m)
    }
    pub fn capsules(&self) -> &[Capsule] {
        &self.capsules
    }
    pub fn blend_m(&self) -> f64 {
        self.blend_m
    }
    pub fn sample(&self, p: Point3<f64>) -> Result<FieldSample> {
        validate_point(p)?;
        Ok(self.sample_unchecked(p))
    }
    pub(crate) fn sample_unchecked(&self, p: Point3<f64>) -> FieldSample {
        let mut result = self.capsules[0].sample(p);
        for capsule in &self.capsules[1..] {
            let b = capsule.sample(p);
            if self.blend_m == 0.0 {
                if b.distance_m < result.distance_m {
                    result = b;
                }
            } else {
                let h =
                    (0.5 + 0.5 * (b.distance_m - result.distance_m) / self.blend_m).clamp(0.0, 1.0);
                result = FieldSample {
                    distance_m: b.distance_m * (1.0 - h) + result.distance_m * h
                        - self.blend_m * h * (1.0 - h),
                    // Derivatives of the blend weight cancel analytically.
                    gradient: result.gradient * h + b.gradient * (1.0 - h),
                };
            }
        }
        result
    }
    pub(crate) fn outside_bounds(&self, p: Point3<f64>) -> bool {
        (0..3).any(|a| p[a] < self.lower[a] || p[a] > self.upper[a])
    }
    #[cfg(feature = "gpu")]
    pub(crate) fn bounds(&self) -> (Point3<f64>, Point3<f64>) {
        (self.lower, self.upper)
    }
}
fn validate_point(p: Point3<f64>) -> Result<()> {
    if p.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
        return Err(Error::InvalidInput("invalid intervention coordinates"));
    }
    Ok(())
}
