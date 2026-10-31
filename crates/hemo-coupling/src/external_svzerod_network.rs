//! Experimental single-port 1D network to external RCR exchange.
//! This partitioned method is not an FSI or clinically validated model.
use crate::external_svzerod_rcr::{Endpoint, ExternalRcr};
use hemo_core::{
    Error, Pressure, Result, Time,
    uom::si::{pressure::pascal, time::second},
};
use hemo_solver_1d::{
    Boundary,
    network::{AdvanceBudget, Network, NetworkAdvance, NetworkNode},
};

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub maximum_iterations: usize,
    pub relaxation: f64,
    pub flow_tolerance_m3_s: f64,
    pub exchange_volume_tolerance_m3: f64,
    pub network_balance_tolerance_m3: f64,
    pub network_budget: AdvanceBudget,
}

#[derive(Debug, Clone, Copy)]
pub struct FixedSchedule {
    pub coupling: Limits,
    /// Each partition must complete in exactly one accepted 1D step.
    pub network_subwindows: usize,
}

#[derive(Debug, Clone)]
pub struct Report {
    pub endpoint: Endpoint,
    pub iterations: usize,
    pub network: NetworkAdvance,
    pub exchange_volume_error_m3: f64,
    pub endpoint_flow_error_m3_s: f64,
    pub midpoint_flow_m3_s: Option<f64>,
}

#[derive(Debug, Clone, Copy)]
pub struct IterationObservation {
    pub iteration: usize,
    pub candidate_flow_m3_s: f64,
    pub midpoint_flow_m3_s: Option<f64>,
    pub network_endpoint_flow_m3_s: f64,
    pub network_volume_out_m3: f64,
    pub external_volume_in_m3: f64,
    pub volume_error_m3: f64,
    pub endpoint_flow_error_m3_s: f64,
    pub network_balance_error_m3: f64,
    pub network_steps: usize,
    pub network_attempts: usize,
}

/// Sample the actual network boundary flux, oriented out of the 1D domain.
pub fn terminal_outflow(network: &Network, node: usize, pressure_pa: f64) -> Result<f64> {
    if network
        .nodes()
        .iter()
        .filter(|n| matches!(n, NetworkNode::External))
        .count()
        != 1
    {
        return Err(Error::InvalidInput("single external network port required"));
    }
    terminal_outflow_with_boundaries(network, node, pressure_pa, |_, _| {
        Err(Error::InvalidInput("unexpected external port"))
    })
}

/// Sample one external port while the caller supplies the other external
/// boundaries. The callback must be pure and deterministic for node/time.
pub fn terminal_outflow_with_boundaries(
    network: &Network,
    node: usize,
    pressure_pa: f64,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
) -> Result<f64> {
    if !pressure_pa.is_finite() || !matches!(network.nodes().get(node), Some(NetworkNode::External))
    {
        return Err(Error::InvalidInput("external network port required"));
    }
    let mut matching = network.segments().iter().filter_map(|segment| {
        if segment.start_node() == node {
            Some((segment.id(), true))
        } else if segment.end_node() == node {
            Some((segment.id(), false))
        } else {
            None
        }
    });
    let (id, start) = matching
        .next()
        .ok_or(Error::InvalidInput("unbound external network port"))?;
    if matching.next().is_some() {
        return Err(Error::InvalidInput("multiple external network ports"));
    }
    let states = network.boundary_states(|n, t| {
        if n == node {
            Ok(Boundary::Pressure(Pressure::new::<pascal>(pressure_pa)))
        } else {
            other_boundary(n, t)
        }
    })?;
    let boundary = states
        .iter()
        .find(|state| state.segment_id == id)
        .ok_or(Error::Numerical("external boundary sample"))?;
    let flow = if start {
        -boundary.start.flow.value
    } else {
        boundary.end.flow.value
    };
    if !flow.is_finite() {
        return Err(Error::Numerical("external boundary flow"));
    }
    Ok(flow)
}

/// Advance one pressure/flow window transactionally. A failed or cancelled
/// iteration leaves the network unchanged; a lost commit acknowledgement
/// invalidates the external worker and leaves its outcome unknown.
pub fn advance(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    limits: Limits,
    control: impl Fn() -> Result<()>,
) -> Result<Report> {
    if network
        .nodes()
        .iter()
        .filter(|n| matches!(n, NetworkNode::External))
        .count()
        != 1
    {
        return Err(Error::InvalidInput("single external network port required"));
    }
    advance_with_boundaries(
        network,
        external,
        node,
        dt_seconds,
        limits,
        |_, _| Err(Error::InvalidInput("unexpected external port")),
        control,
    )
}

/// As `advance`, with caller-prescribed boundaries on other External nodes.
/// The callback is replayed across trials and must have no side effects.
pub fn advance_with_boundaries(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    limits: Limits,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
) -> Result<Report> {
    advance_with_boundaries_observed(
        network,
        external,
        node,
        dt_seconds,
        limits,
        other_boundary,
        control,
        |_| Ok(()),
    )
}

/// As `advance_with_boundaries`, exposing each tentative iteration. Observer
/// side effects cannot be rolled back. An observer error rejects the trial.
#[allow(clippy::too_many_arguments)]
pub fn advance_with_boundaries_observed(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    limits: Limits,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
    observe: impl FnMut(IterationObservation) -> Result<()>,
) -> Result<Report> {
    advance_impl(
        network,
        external,
        node,
        dt_seconds,
        limits,
        other_boundary,
        control,
        observe,
        false,
        1,
    )
}

/// Two-segment linear RCR flow with independently iterated midpoint and end.
/// The external worker must have an odd number of samples per window.
pub fn advance_with_midpoint(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    limits: Limits,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
) -> Result<Report> {
    advance_impl(
        network,
        external,
        node,
        dt_seconds,
        limits,
        other_boundary,
        control,
        |_| Ok(()),
        true,
        1,
    )
}

/// Midpoint coupling with per-iteration diagnostics; observer side effects
/// cannot be rolled back, and an observer error rejects the current trial.
#[allow(clippy::too_many_arguments)]
pub fn advance_with_midpoint_observed(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    limits: Limits,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
    observe: impl FnMut(IterationObservation) -> Result<()>,
) -> Result<Report> {
    advance_impl(
        network,
        external,
        node,
        dt_seconds,
        limits,
        other_boundary,
        control,
        observe,
        true,
        1,
    )
}

/// Midpoint flow with a fixed number of individually CFL-checked 1D steps.
pub fn advance_with_midpoint_fixed(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    schedule: FixedSchedule,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
) -> Result<Report> {
    advance_with_midpoint_fixed_observed(
        network,
        external,
        node,
        dt_seconds,
        schedule,
        other_boundary,
        control,
        |_| Ok(()),
    )
}

/// Fixed-schedule midpoint exchange with tentative iteration observations.
/// Observer effects are the caller's responsibility and are not rolled back.
#[allow(clippy::too_many_arguments)]
pub fn advance_with_midpoint_fixed_observed(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    schedule: FixedSchedule,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
    observe: impl FnMut(IterationObservation) -> Result<()>,
) -> Result<Report> {
    if !(2..=64).contains(&schedule.network_subwindows) {
        return Err(Error::InvalidInput("external network fixed schedule"));
    }
    advance_impl(
        network,
        external,
        node,
        dt_seconds,
        schedule.coupling,
        other_boundary,
        control,
        observe,
        true,
        schedule.network_subwindows,
    )
}

#[allow(clippy::too_many_arguments)]
fn advance_fixed_network(
    network: &mut Network,
    node: usize,
    time: f64,
    dt: f64,
    old_pressure: f64,
    new_pressure: f64,
    other: &impl Fn(usize, f64) -> Result<Boundary>,
    control: &impl Fn() -> Result<()>,
    budget: AdvanceBudget,
    subwindows: usize,
) -> Result<NetworkAdvance> {
    let initial_volume = network.stored_volume();
    let mut total = NetworkAdvance {
        accepted_step_durations_seconds: Some(Vec::new()),
        ..Default::default()
    };
    for index in 0..subwindows {
        control()?;
        let target = if index + 1 == subwindows {
            time + dt
        } else {
            time + dt * (index + 1) as f64 / subwindows as f64
        };
        let duration = target - network.time_seconds();
        if !duration.is_finite() || duration <= 0. {
            return Err(Error::Numerical("fixed network subwindow time"));
        }
        let remaining = AdvanceBudget {
            maximum_steps: budget
                .maximum_steps
                .checked_sub(total.steps)
                .ok_or(Error::ResourceLimit("fixed network steps"))?,
            maximum_attempts: budget
                .maximum_attempts
                .checked_sub(total.attempts)
                .ok_or(Error::ResourceLimit("fixed network attempts"))?,
        };
        let part = network.advance_bounded(
            Time::new::<second>(duration),
            |n, t| {
                if n != node {
                    return other(n, t);
                }
                let fraction = ((t - time) / dt).clamp(0., 1.);
                let pressure = old_pressure + fraction * (new_pressure - old_pressure);
                if !pressure.is_finite() {
                    return Err(Error::Numerical("external pressure interpolation"));
                }
                Ok(Boundary::Pressure(Pressure::new::<pascal>(pressure)))
            },
            control,
            remaining,
        )?;
        if part.steps != 1 {
            return Err(Error::Numerical(
                "fixed network subwindow requires smaller step",
            ));
        }
        total.steps += part.steps;
        total.attempts += part.attempts;
        total.external_volume_in += part.external_volume_in;
        total.distal_volume_out += part.distal_volume_out;
        total.maximum_junction_flow_residual_m3_s = total
            .maximum_junction_flow_residual_m3_s
            .max(part.maximum_junction_flow_residual_m3_s);
        total.maximum_junction_head_mismatch_pa = total
            .maximum_junction_head_mismatch_pa
            .max(part.maximum_junction_head_mismatch_pa);
        let incoming = part
            .external_port_volumes
            .ok_or(Error::Numerical("missing external port volume"))?;
        if let Some(ports) = &mut total.external_port_volumes {
            if ports.len() != incoming.len() {
                return Err(Error::Numerical("fixed network port count"));
            }
            for (a, b) in ports.iter_mut().zip(incoming) {
                if a.node != b.node {
                    return Err(Error::Numerical("fixed network port identity"));
                }
                a.volume_in += b.volume_in;
                if !a.volume_in.value.is_finite() {
                    return Err(Error::Numerical("fixed network port overflow"));
                }
            }
        } else {
            total.external_port_volumes = Some(incoming);
        }
        let durations = part
            .accepted_step_durations_seconds
            .ok_or(Error::Numerical("fixed network duration"))?;
        if durations.len() != 1 {
            return Err(Error::Numerical("fixed network duration count"));
        }
        total
            .accepted_step_durations_seconds
            .as_mut()
            .ok_or(Error::Numerical("fixed network duration"))?
            .push(durations[0]);
    }
    total.volume_balance_error =
        network.stored_volume() - initial_volume - total.external_volume_in
            + total.distal_volume_out;
    if !total.volume_balance_error.value.is_finite() {
        return Err(Error::Numerical("fixed network balance overflow"));
    }
    Ok(total)
}

#[allow(clippy::too_many_arguments)]
fn advance_impl(
    network: &mut Network,
    external: &mut ExternalRcr,
    node: usize,
    dt_seconds: f64,
    limits: Limits,
    other_boundary: impl Fn(usize, f64) -> Result<Boundary>,
    control: impl Fn() -> Result<()>,
    mut observe: impl FnMut(IterationObservation) -> Result<()>,
    use_midpoint: bool,
    fixed_subwindows: usize,
) -> Result<Report> {
    if !dt_seconds.is_finite()
        || dt_seconds <= 0.
        || !(1..=32).contains(&limits.maximum_iterations)
        || !limits.relaxation.is_finite()
        || limits.relaxation <= 0.
        || limits.relaxation > 1.
        || !limits.flow_tolerance_m3_s.is_finite()
        || limits.flow_tolerance_m3_s <= 0.
        || !limits.exchange_volume_tolerance_m3.is_finite()
        || limits.exchange_volume_tolerance_m3 <= 0.
        || !limits.network_balance_tolerance_m3.is_finite()
        || limits.network_balance_tolerance_m3 <= 0.
        || limits.network_budget.maximum_steps == 0
        || limits.network_budget.maximum_steps > 100_000
        || limits.network_budget.maximum_attempts == 0
        || limits.network_budget.maximum_attempts > 200_000
    {
        return Err(Error::InvalidInput("external network coupling limits"));
    }
    control()?;
    let old = external.endpoint();
    let time = network.time_seconds();
    let end_time = time + dt_seconds;
    if !end_time.is_finite() || end_time <= time || old.time_seconds != time {
        return Err(Error::InvalidInput("external network clock"));
    }
    let initial_flow =
        terminal_outflow_with_boundaries(network, node, old.pressure_pa, &other_boundary)?;
    if (initial_flow - old.flow_m3_s).abs() > limits.flow_tolerance_m3_s {
        return Err(Error::InvalidInput(
            "external network initial flow mismatch",
        ));
    }
    let mut guess = old.flow_m3_s;
    let mut midpoint_guess = old.flow_m3_s;
    for iteration in 1..=limits.maximum_iterations {
        control()?;
        let trial = if use_midpoint {
            external.trial_with_midpoint(dt_seconds, midpoint_guess, guess)?
        } else {
            external.trial(dt_seconds, guess)?
        };
        let endpoint = trial.endpoint();
        let mut candidate = network.clone();
        let network_report = if fixed_subwindows > 1 {
            advance_fixed_network(
                &mut candidate,
                node,
                time,
                dt_seconds,
                old.pressure_pa,
                endpoint.pressure_pa,
                &other_boundary,
                &control,
                limits.network_budget,
                fixed_subwindows,
            )?
        } else {
            candidate.advance_bounded(
                Time::new::<second>(dt_seconds),
                |n, t| {
                    if n != node {
                        return other_boundary(n, t);
                    }
                    let fraction = ((t - time) / dt_seconds).clamp(0., 1.);
                    let pressure =
                        old.pressure_pa + fraction * (endpoint.pressure_pa - old.pressure_pa);
                    if !pressure.is_finite() {
                        return Err(Error::Numerical("external pressure interpolation"));
                    }
                    Ok(Boundary::Pressure(Pressure::new::<pascal>(pressure)))
                },
                &control,
                limits.network_budget,
            )?
        };
        let port = network_report
            .external_port_volumes
            .as_ref()
            .and_then(|ports| ports.iter().find(|p| p.node == node))
            .ok_or(Error::Numerical("missing external port volume"))?;
        let volume_out = -port.volume_in.value;
        let volume_rcr = if use_midpoint {
            0.25 * (old.flow_m3_s + 2. * midpoint_guess + endpoint.flow_m3_s) * dt_seconds
        } else {
            0.5 * (old.flow_m3_s + endpoint.flow_m3_s) * dt_seconds
        };
        let volume_error = volume_out - volume_rcr;
        let end_flow = terminal_outflow_with_boundaries(
            &candidate,
            node,
            endpoint.pressure_pa,
            &other_boundary,
        )?;
        let endpoint_error = end_flow - endpoint.flow_m3_s;
        if !volume_error.is_finite()
            || !endpoint_error.is_finite()
            || !network_report.volume_balance_error.value.is_finite()
        {
            return Err(Error::Numerical("external exchange overflow"));
        }
        observe(IterationObservation {
            iteration,
            candidate_flow_m3_s: endpoint.flow_m3_s,
            midpoint_flow_m3_s: use_midpoint.then_some(midpoint_guess),
            network_endpoint_flow_m3_s: end_flow,
            network_volume_out_m3: volume_out,
            external_volume_in_m3: volume_rcr,
            volume_error_m3: volume_error,
            endpoint_flow_error_m3_s: endpoint_error,
            network_balance_error_m3: network_report.volume_balance_error.value,
            network_steps: network_report.steps,
            network_attempts: network_report.attempts,
        })?;
        if volume_error.abs() <= limits.exchange_volume_tolerance_m3
            && endpoint_error.abs() <= limits.flow_tolerance_m3_s
            && network_report.volume_balance_error.value.abs()
                <= limits.network_balance_tolerance_m3
        {
            control()?;
            let committed = trial.commit()?;
            *network = candidate;
            return Ok(Report {
                endpoint: committed,
                iterations: iteration,
                network: network_report,
                exchange_volume_error_m3: volume_error,
                endpoint_flow_error_m3_s: endpoint_error,
                midpoint_flow_m3_s: use_midpoint.then_some(midpoint_guess),
            });
        }
        let target = if use_midpoint {
            end_flow
        } else {
            2. * volume_out / dt_seconds - old.flow_m3_s
        };
        let next = guess + limits.relaxation * (target - guess);
        let target_mid = (4. * volume_out / dt_seconds - old.flow_m3_s - endpoint.flow_m3_s) / 2.;
        let next_mid = midpoint_guess + limits.relaxation * (target_mid - midpoint_guess);
        if !next.is_finite() || (use_midpoint && !next_mid.is_finite()) {
            return Err(Error::Numerical("external coupling iterate"));
        }
        trial.reject()?;
        guess = next;
        if use_midpoint {
            midpoint_guess = next_mid;
        }
    }
    Err(Error::Numerical(
        "external network coupling did not converge",
    ))
}
