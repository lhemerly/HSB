//! Reduced linear compressible channel for synthetic diagnostic comparisons.
use serde_json::json;
use std::{
    fs::{self, File},
    path::Path,
    time::Instant,
};
const H: f64 = 0.004;
const RHO: f64 = 1060.;
const NU: f64 = 0.004 / RHO;
const C: f64 = 5e-7;
struct System {
    j: usize,
    m: usize,
    dx: f64,
    bulk: f64,
    lambda: Vec<f64>,
    a: Vec<f64>,
    b: Vec<f64>,
}
impl System {
    fn deriv(&self, y: &[f64], out: &mut [f64]) {
        let np = self.j + 1;
        let area = H * H;
        out.fill(0.);
        let mut q = vec![0.; self.j];
        for face in 0..self.j {
            for mode in 0..self.m {
                let at = np + face * self.m + mode;
                out[at] = -self.lambda[mode] * y[at]
                    - self.a[mode] * (y[face + 1] - y[face]) / (RHO * self.dx);
                q[face] += area * self.b[mode] * y[at];
            }
        }
        out[0] = -q[0] / C;
        out[self.j] = q[self.j - 1] / C;
        for i in 1..self.j {
            out[i] = -self.bulk * (q[i] - q[i - 1]) / (area * self.dx);
        }
    }
    fn observe(&self, y: &[f64]) -> (f64, f64, f64, f64, f64) {
        let np = self.j + 1;
        let area = H * H;
        let flow = |face: usize| {
            (0..self.m)
                .map(|k| area * self.b[k] * y[np + face * self.m + k])
                .sum::<f64>()
        };
        let volume =
            C * (y[0] + y[self.j]) + area * self.dx / self.bulk * y[1..self.j].iter().sum::<f64>();
        let pressure_energy = C * (y[0] * y[0] + y[self.j] * y[self.j]) / 2.
            + area * self.dx / (2. * self.bulk) * y[1..self.j].iter().map(|x| x * x).sum::<f64>();
        let kinetic = RHO * area * self.dx / 4. * y[np..].iter().map(|x| x * x).sum::<f64>();
        (
            y[0] - y[self.j],
            flow(0),
            flow(self.j - 1),
            volume,
            pressure_energy + kinetic,
        )
    }
}
fn run(
    steps: usize,
    j: usize,
    m: usize,
    substeps: usize,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if ![363, 726, 1452].contains(&steps)
        || ![16, 32, 64, 128, 256].contains(&j)
        || ![16, 32, 64, 128].contains(&m)
        || ![32000, 64000, 128000, 256000].contains(&substeps)
    {
        return Err("unsupported case".into());
    }
    let start = Instant::now();
    let h = H / 16.;
    let dt = 0.2 / steps as f64;
    let length = 15. * h;
    let dx = length / j as f64;
    let bulk = RHO * (h / dt).powi(2) / 3.;
    let modes: Vec<f64> = (0..m)
        .map(|k| (2 * k + 1) as f64 * std::f64::consts::PI)
        .collect();
    let sys = System {
        j,
        m,
        dx,
        bulk,
        lambda: modes.iter().map(|x| NU * (x / H).powi(2)).collect(),
        a: modes.iter().map(|x| 4. / x).collect(),
        b: modes.iter().map(|x| 2. / x).collect(),
    };
    let pin = 50. * length;
    let mut y = vec![0.; j + 1 + j * m];
    for (i, p) in y[..j + 1].iter_mut().enumerate() {
        *p = pin * (1. - 2. * i as f64 / j as f64);
    }
    let initial = sys.observe(&y);
    let volscale = 2. * C * pin + H * H * length * pin / bulk;
    let energy0 = initial.4;
    let phases: Vec<usize> = (1..=4)
        .map(|k| ((steps as f64 * k as f64 / 4.) + 0.5).floor() as usize)
        .collect();
    let mut times: Vec<f64> = phases
        .iter()
        .flat_map(|s| [*s as f64 * dt, (*s as f64 - 0.5) * dt])
        .collect();
    times.sort_by(f64::total_cmp);
    times.dedup_by(|a, b| *a == *b);
    let mut observations = Vec::new();
    let mut now = 0.;
    let mut max_vol = 0f64;
    let mut max_energy = 0f64;
    let mut last_energy = energy0;
    let mut max_increment = 0f64;
    let size = y.len();
    let (mut k1, mut k2, mut k3, mut k4, mut tmp) = (
        vec![0.; size],
        vec![0.; size],
        vec![0.; size],
        vec![0.; size],
        vec![0.; size],
    );
    for target in times {
        let count = ((target - now) / (0.2 / substeps as f64)).ceil() as usize;
        let step = (target - now) / count as f64;
        for _ in 0..count {
            sys.deriv(&y, &mut k1);
            for i in 0..size {
                tmp[i] = y[i] + step * k1[i] / 2.;
            }
            sys.deriv(&tmp, &mut k2);
            for i in 0..size {
                tmp[i] = y[i] + step * k2[i] / 2.;
            }
            sys.deriv(&tmp, &mut k3);
            for i in 0..size {
                tmp[i] = y[i] + step * k3[i];
            }
            sys.deriv(&tmp, &mut k4);
            for i in 0..size {
                y[i] += step * (k1[i] + 2. * k2[i] + 2. * k3[i] + k4[i]) / 6.;
            }
            let obs = sys.observe(&y);
            if !obs.4.is_finite() || y.iter().any(|x| !x.is_finite()) {
                return Err("nonfinite solution".into());
            }
            max_vol = max_vol.max((obs.3 - initial.3).abs() / volscale);
            max_energy = max_energy.max(obs.4 / energy0);
            max_increment = max_increment.max((obs.4 - last_energy) / energy0);
            last_energy = obs.4;
        }
        now = target;
        let obs = sys.observe(&y);
        observations.push(json!({"time_s":target,"pressure_difference_pa":obs.0,"inlet_flow_m3_s":obs.1,"outlet_flow_m3_s":obs.2,"stored_volume_m3":obs.3,"energy_j":obs.4}));
    }
    fs::create_dir(out)?;
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &json!({"schema":"compressible-channel-reference-v1","steps":steps,"j":j,"m":m,"integration_steps":substeps,"length_m":length,"bulk_modulus_pa":bulk,
   "phases":phases,"observations":observations,"maximum_relative_volume_drift":max_vol,"maximum_energy_fraction":max_energy,
   "maximum_energy_increment_fraction":max_increment,"wall_s":start.elapsed().as_secs_f64()}),
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 6 {
        return Err("usage: compressible_reservoir_reference STEPS J M MAX_STEPS OUTPUT".into());
    }
    run(
        a[1].parse()?,
        a[2].parse()?,
        a[3].parse()?,
        a[4].parse()?,
        Path::new(&a[5]),
    )
}
