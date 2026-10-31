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

#[derive(Debug, Clone)]
pub struct Report {
    pub endpoint: Endpoint,
    pub iterations: usize,
    pub network: NetworkAdvance,
    pub exchange_volume_error_m3: f64,
    pub endpoint_flow_error_m3_s: f64,
}

/// Sample the actual network boundary flux, oriented out of the 1D domain.
pub fn terminal_outflow(network: &Network, node: usize, pressure_pa: f64) -> Result<f64> {
    if !pressure_pa.is_finite()
        || !matches!(network.nodes().get(node), Some(NetworkNode::External))
        || network
            .nodes()
            .iter()
            .filter(|n| matches!(n, NetworkNode::External))
            .count()
            != 1
    {
        return Err(Error::InvalidInput("single external network port required"));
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
    let states = network
        .boundary_states(|_, _| Ok(Boundary::Pressure(Pressure::new::<pascal>(pressure_pa))))?;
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
    let initial_flow = terminal_outflow(network, node, old.pressure_pa)?;
    if (initial_flow - old.flow_m3_s).abs() > limits.flow_tolerance_m3_s {
        return Err(Error::InvalidInput(
            "external network initial flow mismatch",
        ));
    }
    let mut guess = old.flow_m3_s;
    for iteration in 1..=limits.maximum_iterations {
        control()?;
        let trial = external.trial(dt_seconds, guess)?;
        let endpoint = trial.endpoint();
        let mut candidate = network.clone();
        let network_report = candidate.advance_bounded(
            Time::new::<second>(dt_seconds),
            |_, t| {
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
        )?;
        let volume_out = -network_report.external_volume_in.value;
        let volume_rcr = 0.5 * (old.flow_m3_s + endpoint.flow_m3_s) * dt_seconds;
        let volume_error = volume_out - volume_rcr;
        let end_flow = terminal_outflow(&candidate, node, endpoint.pressure_pa)?;
        let endpoint_error = end_flow - endpoint.flow_m3_s;
        if !volume_error.is_finite()
            || !endpoint_error.is_finite()
            || !network_report.volume_balance_error.value.is_finite()
        {
            return Err(Error::Numerical("external exchange overflow"));
        }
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
            });
        }
        let target = 2. * volume_out / dt_seconds - old.flow_m3_s;
        let next = guess + limits.relaxation * (target - guess);
        if !next.is_finite() {
            return Err(Error::Numerical("external coupling iterate"));
        }
        trial.reject()?;
        guess = next;
    }
    Err(Error::Numerical(
        "external network coupling did not converge",
    ))
}
