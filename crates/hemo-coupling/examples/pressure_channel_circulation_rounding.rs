//! Isolated f64 channel/0D/1D feedback diagnostic; not a production backend.
#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;
use hemo_core::{
    Error, Result as CoreResult, Time, Volume, VolumeRate,
    boundary::Resistance,
    uom::si::{time::second, volume::cubic_meter, volume_rate::cubic_meter_per_second},
};
use hemo_coupling::{CircuitBoundary, PortConnection};
use hemo_solver_1d::{
    Boundary, CellState,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, Network, NetworkNode, NetworkOptions, NetworkSegment},
};
use hemo_solver_3d::{DIRECTIONS, OPPOSITE, Q, WEIGHTS};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    sync::OnceLock,
    time::Instant,
};
const N: usize = 24;
const RHO: f64 = 1060.;
static ACTIVE_WEIGHTS: OnceLock<[f64; Q]> = OnceLock::new();
fn weights() -> &'static [f64; Q] {
    ACTIVE_WEIGHTS.get().expect("weights initialized")
}
fn index(x: usize, y: usize, z: usize) -> usize {
    (z * N * N + y * N + x) * Q
}
fn moments(g: &[f64]) -> Result<(f64, [f64; 3]), &'static str> {
    let mut d = weights().iter().sum::<f64>() - 1.;
    let mut m = [0.; 3];
    for q in 0..Q {
        if !g[q].is_finite() || g[q] + weights()[q] <= 0. {
            return Err("invalid population");
        }
        d += g[q];
        for (a, v) in m.iter_mut().enumerate() {
            *v += g[q] * f64::from(DIRECTIONS[q][a]);
        }
    }
    let rho = 1. + d;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let u = m.map(|x| x / rho);
    if u.iter().any(|x| !x.is_finite()) {
        return Err("invalid velocity");
    }
    Ok((d, u))
}
fn eq(q: usize, d: f64, u: [f64; 3]) -> f64 {
    let c = DIRECTIONS[q];
    let cu = (0..3).map(|a| f64::from(c[a]) * u[a]).sum::<f64>();
    let uu = u.iter().map(|x| x * x).sum::<f64>();
    weights()[q] * (d + (1. + d) * (3. * cu + 4.5 * cu * cu - 1.5 * uu))
}
fn mass(g: &[f64], scale: f64) -> f64 {
    let mut sum = 0.;
    for z in 0..N {
        for y in 0..N {
            for x in 1..N - 1 {
                let a = index(x, y, z);
                for q in 0..Q {
                    sum += g[a + q] + weights()[q];
                }
            }
        }
    }
    sum * scale
}
fn save(path: &Path, data: &[f64]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for x in data {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
#[derive(Clone)]
struct Sourced {
    circuit: CircuitBoundary,
    source: [f64; 2],
}
impl BoundaryDynamics for Sourced {
    fn state(&self) -> &[f64] {
        self.circuit.state()
    }
    fn set_state(&mut self, state: &[f64]) -> CoreResult<()> {
        self.circuit.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> CoreResult<Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(
        &self,
        time: f64,
        exchanges: &[BoundaryExchange],
        derivative: &mut [f64],
    ) -> CoreResult<()> {
        self.circuit.rhs(time, exchanges, derivative)?;
        for (value, source) in derivative.iter_mut().zip(self.source) {
            *value += source;
            if !value.is_finite() {
                return Err(Error::Numerical("source overflow"));
            }
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> CoreResult<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}
fn run(
    seed: &Path,
    steps: usize,
    mode: &str,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if !matches!(steps, 492 | 984 | 1968) {
        return Err("unsupported steps".into());
    }
    if !matches!(mode, "baseline" | "pressure" | "relax" | "weights") {
        return Err("unsupported mode".into());
    }
    let mut w = WEIGHTS.map(f64::from);
    if mode == "weights" {
        let sum = w.iter().sum::<f64>();
        for x in &mut w {
            *x /= sum;
        }
    }
    ACTIVE_WEIGHTS
        .set(w)
        .map_err(|_| "weights already initialized")?;
    let begin = Instant::now();
    let h = 0.0036 / N as f64;
    let dt = 0.12 / steps as f64;
    let pscale = RHO * (h / dt).powi(2) / 3.;
    let mass_scale = RHO * h.powi(3);
    let omega_exact = 1. / (0.5 + 3. * (0.004 / RHO) * dt / h.powi(2));
    let omega = if mode == "relax" {
        omega_exact
    } else {
        f64::from(omega_exact as f32)
    };
    let mut bytes = Vec::new();
    File::open(seed)?
        .take((N * N * N * Q * 4 + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != N * N * N * Q * 4 {
        return Err("seed size".into());
    }
    let input: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|x| f32::from_le_bytes(*x))
        .collect();
    let (_, initial) = fixture::parts(
        N,
        steps,
        140.,
        0.12 / 7872.,
        false,
        RHO,
        Some(input.clone()),
    );
    let tube = initial.network().segments()[0].vessel().tube();
    let cells = vec![
        CellState {
            area: tube.reference_area(),
            flow: VolumeRate::new::<cubic_meter_per_second>(0.)
        };
        512
    ];
    let mut network = Network::new(
        vec![NetworkSegment::new(7, 0, 1, tube, cells)?],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )?;
    let resistance = Resistance::from_si(1e6)?;
    let ports = (0..2)
        .map(|i| PortConnection {
            network_node: i,
            compartment: i,
            vessel_to_compartment: resistance,
            compartment_to_vessel: resistance,
        })
        .collect();
    let volumes: Vec<_> = initial
        .volumes_m3()
        .iter()
        .map(|&x| Volume::new::<cubic_meter>(x))
        .collect();
    let circuit = CircuitBoundary::new(
        &network,
        initial.circuit().clone(),
        &volumes,
        ports,
        Time::new::<second>(0.12 / 7872.),
    )?;
    let mut dynamics = Sourced {
        circuit,
        source: [0.; 2],
    };
    let initial_volumes = dynamics.state().to_vec();
    let initial_vessel = network.vessel_volume().value;
    let mut old: Vec<f64> = input.iter().map(|&x| f64::from(x)).collect();
    let mut initial_physical_change = 0f64;
    for (i, value) in old.iter_mut().enumerate() {
        let q = i % Q;
        let physical_before = *value + f64::from(WEIGHTS[q]);
        *value += f64::from(WEIGHTS[q]) - weights()[q];
        initial_physical_change =
            initial_physical_change.max(((*value + weights()[q]) - physical_before).abs());
    }
    let mut next = vec![0.; old.len()];
    let initial_mass = mass(&old, mass_scale);
    let initial_total = initial_mass + RHO * (initial_volumes.iter().sum::<f64>() + initial_vessel);
    let mut records = Vec::with_capacity(steps);
    let mut aggregate_source = 0.;
    let (mut used_steps, mut used_attempts) = (0usize, 0usize);
    fs::create_dir(out)?;
    save(&out.join("initial.f64"), &old)?;
    for step in 0..steps {
        let before = mass(&old, mass_scale);
        let initial_circuit = dynamics.state().iter().sum::<f64>();
        let initial_vessel = network.vessel_volume().value;
        let mut left = 0.;
        let mut right = 0.;
        let mut collision = 0.;
        let mut mach = 0f64;
        for z in 0..N {
            for y in 0..N {
                for x in 1..N - 1 {
                    let at = index(x, y, z);
                    let mut g = [0.; Q];
                    for q in 0..Q {
                        let [cx, cy, cz] = DIRECTIONS[q];
                        let sy = y as i32 - cy;
                        let blocked = sy < 0 || sy >= N as i32;
                        let src = if blocked {
                            at + OPPOSITE[q]
                        } else {
                            index(
                                (x as i32 - cx) as usize,
                                sy as usize,
                                (z as i32 - cz).rem_euclid(N as i32) as usize,
                            ) + q
                        };
                        g[q] = old[src];
                        if !blocked && ((x == 1 && cx == 1) || (x + 2 == N && cx == -1)) {
                            let f = old[src] + weights()[q];
                            if x == 1 {
                                left += f;
                            } else {
                                right += f;
                            }
                        }
                        let dy = y as i32 + cy;
                        if (0..N as i32).contains(&dy)
                            && ((x == 1 && cx == -1) || (x + 2 == N && cx == 1))
                        {
                            let f = old[at + q] + weights()[q];
                            if x == 1 {
                                left -= f;
                            } else {
                                right -= f;
                            }
                        }
                    }
                    let (d, u) = moments(&g)?;
                    let mut correction = 0.;
                    let mut compensation = 0.;
                    for q in 0..Q {
                        next[at + q] = g[q] - omega * (g[q] - eq(q, d, u));
                        let y = (next[at + q] - g[q]) - compensation;
                        let t = correction + y;
                        compensation = (t - correction) - y;
                        correction = t;
                    }
                    next[at] -= correction;
                    for q in 0..Q {
                        collision += next[at + q] - g[q];
                    }
                    let (_, u) = moments(&next[at..at + Q])?;
                    mach = mach.max((3. * u.iter().map(|v| v * v).sum::<f64>()).sqrt());
                }
            }
        }
        let exchange = [-left * mass_scale, -right * mass_scale];
        let collision = collision * mass_scale;
        let time = (step + 1) as f64 * dt;
        let span = time - network.time_seconds();
        if !span.is_finite() || span <= 0. {
            return Err("invalid span".into());
        }
        dynamics.source = exchange.map(|m| m / RHO / span);
        let budget = AdvanceBudget {
            maximum_steps: 1_000_000usize
                .checked_sub(used_steps)
                .ok_or("network steps")?,
            maximum_attempts: 2_000_000usize
                .checked_sub(used_attempts)
                .ok_or("network attempts")?,
        };
        let advance = network.advance_coupled_bounded(
            Time::new::<second>(span),
            &mut dynamics,
            || Ok(()),
            budget,
        )?;
        used_steps += advance.steps;
        used_attempts += advance.attempts;
        let target = dynamics
            .circuit
            .model()
            .pressures_pa(time, dynamics.state())?;
        let pressure = [target[0], target[1]];
        let mut pressure_residual = 0f64;
        for z in 0..N {
            for y in 0..N {
                for (boundary, inner, k) in [(0, 1, 0), (N - 1, N - 2, 1)] {
                    let at = index(inner, y, z);
                    let (d, u) = moments(&next[at..at + Q])?;
                    let dst = index(boundary, y, z);
                    let target = if mode == "pressure" {
                        pressure[k] / pscale
                    } else {
                        f64::from((pressure[k] / pscale) as f32)
                    };
                    for q in 0..Q {
                        next[dst + q] = eq(q, target, u) + next[at + q] - eq(q, d, u);
                    }
                    let (d, u) = moments(&next[dst..dst + Q])?;
                    pressure_residual = pressure_residual.max((d * pscale - pressure[k]).abs());
                    mach = mach.max((3. * u.iter().map(|v| v * v).sum::<f64>()).sqrt());
                }
            }
        }
        let after = mass(&next, mass_scale);
        let final_circuit = dynamics.state().iter().sum::<f64>();
        let final_vessel = network.vessel_volume().value;
        let total_change = (final_circuit + final_vessel) - (initial_circuit + initial_vessel);
        let channel_residual = after - before + exchange[0] + exchange[1] - collision;
        let global = after - before + RHO * total_change - collision;
        let source_residual = total_change - (exchange[0] + exchange[1]) / RHO;
        aggregate_source += collision.abs();
        if !channel_residual.is_finite()
            || channel_residual.abs() / initial_mass > 1e-8
            || !global.is_finite()
            || global.abs() / initial_total > 1e-9
            || mach > 0.15
            || pressure_residual > 1e-5
            || aggregate_source / initial_mass > 1e-8
        {
            return Err(format!("step {} acceptance", step + 1).into());
        }
        let faces = network.boundary_states(|n, t| dynamics.boundary(n, t))?;
        let port_states = [faces[0].start, faces[0].end];
        let vessel = network.segments()[0].vessel();
        let ports:Vec<_>=port_states.iter().enumerate().map(|(i,s)|->Result<_,Box<dyn std::error::Error>>{let pressure_v=vessel.tube().pressure(s.area)?.value;Ok(json!({"node":i,"compartment":i,"vessel_pressure_pa":pressure_v,"compartment_pressure_pa":pressure[i],"outward_flow_m3_s":s.flow.value*if i==0{-1.}else{1.},"blocked":false}))}).collect::<Result<_,_>>()?;
        records.push(json!({"time_s":time,"pressure_pa":pressure,"volume_m3":dynamics.state(),"inlet_outward_mass_kg":exchange[0],"outlet_outward_mass_kg":exchange[1],"inlet_outward_nominal_m3_s":exchange[0]/RHO/dt,"outlet_outward_nominal_m3_s":exchange[1]/RHO/dt,"collision_mass_change_kg":collision,"channel_initial_mass_kg":before,"channel_final_mass_kg":after,"channel_mass_residual_kg":channel_residual,"channel_maximum_mach":mach,"pressure_roundtrip_max_pa":pressure_residual,"global_mass_residual_kg":global,"network_steps":advance.steps,"network_attempts":advance.attempts,"network_substeps_s":advance.accepted_step_durations_seconds,"network_external_volume_in_m3":advance.external_volume_in.value,"network_volume_balance_error_m3":advance.volume_balance_error.value,"circulation_source_residual_m3":source_residual,"initial_circulation_volume_m3":initial_circuit+initial_vessel,"final_circulation_volume_m3":final_circuit+final_vessel,"final_vessel_volume_m3":final_vessel,"final_circuit_volume_m3":final_circuit,"ports":ports}));
        if step == 0 {
            save(&out.join("first.f64"), &next)?;
        }
        std::mem::swap(&mut old, &mut next);
    }
    save(&out.join("final.f64"), &old)?;
    let cells: Vec<_> = network.segments()[0]
        .vessel()
        .cells()
        .map(|c| json!({"area_m2":c.area.value,"flow_m3_s":c.flow.value}))
        .collect();
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &json!({"schema":"pressure-channel-circulation-f64-v1","n":N,"steps":steps,"spacing_m":h,"timestep_s":dt,"density_kg_m3":RHO,"omega":omega,"mode":mode,"weights":weights(),"initial_physical_change":initial_physical_change,"initial_circuit_volume_m3":initial_volumes,"initial_vessel_volume_m3":initial_vessel,"collision_source_reference_mass_kg":initial_mass,"collision_source_accumulated_kg":aggregate_source,"final_cells":cells,"records":records,"wall_s":begin.elapsed().as_secs_f64(),"clinical_acceptance":false}),
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 5 {
        return Err("usage: fixture SEED STEPS MODE OUTPUT".into());
    }
    run(Path::new(&a[1]), a[2].parse()?, &a[3], Path::new(&a[4]))
}
