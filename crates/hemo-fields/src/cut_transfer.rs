//! Transfer caller-supplied SI P1 fields onto a conforming cut domain.
//!
//! This interpolates supplied values only; it does not solve flow, impose
//! boundary conditions, or establish physical units or anatomical meaning.
use crate::{FieldLimits, VolumeFields};
use hemo_core::{
    Error, Pressure, Result, Velocity,
    blood::ViscosityModel,
    uom::si::{pressure::pascal, velocity::meter_per_second},
};
use hemo_geom::tetra_conforming_cut::{CutDomain, VertexSource};

#[derive(Debug, Clone, Copy)]
pub struct TransferLimits {
    pub maximum_source_vertices: usize,
    pub maximum_output_vertices: usize,
}

impl Default for TransferLimits {
    fn default() -> Self {
        Self {
            maximum_source_vertices: 250_000,
            maximum_output_vertices: 250_000,
        }
    }
}

#[derive(Debug)]
pub struct TransferredFields<'d, 'm> {
    domain: &'d CutDomain<'m>,
    velocity: Vec<[Velocity; 3]>,
    pressure: Option<Vec<Pressure>>,
}

impl TransferredFields<'_, '_> {
    pub fn domain(&self) -> &CutDomain<'_> {
        self.domain
    }
    pub fn velocity(&self) -> &[[Velocity; 3]] {
        &self.velocity
    }
    pub fn pressure(&self) -> Option<&[Pressure]> {
        self.pressure.as_deref()
    }

    /// Evaluate on the same cut domain that owns this interpolation mapping.
    pub fn evaluate(
        &self,
        viscosity: ViscosityModel,
        limits: FieldLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<VolumeFields<'_>> {
        VolumeFields::evaluate(
            self.domain.mesh(),
            &self.velocity,
            self.pressure.as_deref(),
            viscosity,
            limits,
            cancelled,
        )
    }
}

/// Values are ordered by the exact source mesh retained by `domain`. All
/// dimensions and values are validated before allocation; cancellation and
/// numerical failures return no partial output.
pub fn transfer<'d, 'm>(
    domain: &'d CutDomain<'m>,
    velocity: &[[Velocity; 3]],
    pressure: Option<&[Pressure]>,
    limits: TransferLimits,
    cancelled: impl Fn() -> bool,
) -> Result<TransferredFields<'d, 'm>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if limits.maximum_source_vertices == 0 || limits.maximum_output_vertices == 0 {
        return Err(Error::InvalidInput("cut field transfer limits"));
    }
    let source = domain.source_mesh();
    if source.vertices_m().len() > limits.maximum_source_vertices
        || domain.mesh().vertices_m().len() > limits.maximum_output_vertices
    {
        return Err(Error::ResourceLimit("cut field transfer vertices"));
    }
    if velocity.len() != source.vertices_m().len()
        || pressure.is_some_and(|p| p.len() != velocity.len())
    {
        return Err(Error::InvalidInput("cut field source dimensions"));
    }
    for (i, v) in velocity.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if v.iter().any(|x| !x.value.is_finite())
            || pressure.is_some_and(|p| !p[i].value.is_finite())
        {
            return Err(Error::InvalidInput("cut field source values"));
        }
    }
    let mut output_velocity = Vec::with_capacity(domain.vertex_sources().len());
    let mut output_pressure = pressure.map(|_| Vec::with_capacity(domain.vertex_sources().len()));
    for (i, &origin) in domain.vertex_sources().iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let (ids, weights) = match origin {
            VertexSource::Original(id) => ([id, id, id, id], [1., 0., 0., 0.]),
            VertexSource::Edge {
                vertices: [a, b],
                fraction,
            } => ([a, b, a, a], [1. - fraction, fraction, 0., 0.]),
            VertexSource::CellInterior { cell, weights } => {
                (source.cells()[cell as usize], weights)
            }
        };
        let component = |axis: usize| {
            (0..4)
                .map(|j| weights[j] * velocity[ids[j] as usize][axis].value)
                .sum::<f64>()
        };
        let v = [component(0), component(1), component(2)];
        if v.iter().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("cut velocity interpolation overflow"));
        }
        output_velocity.push(v.map(Velocity::new::<meter_per_second>));
        if let (Some(input), Some(output)) = (pressure, output_pressure.as_mut()) {
            let value = (0..4)
                .map(|j| weights[j] * input[ids[j] as usize].value)
                .sum::<f64>();
            if !value.is_finite() {
                return Err(Error::Numerical("cut pressure interpolation overflow"));
            }
            output.push(Pressure::new::<pascal>(value));
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(TransferredFields {
        domain,
        velocity: output_velocity,
        pressure: output_pressure,
    })
}
