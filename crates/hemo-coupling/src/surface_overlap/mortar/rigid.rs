//! Optional bounded rigid-mode correction and its exact transpose.
use super::{CoplanarMortar, Work, cancel};
use hemo_core::{Error, Result};
use std::collections::BTreeMap;

/// Conditioning and amplification limits for the reference rigid-mode fit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
pub struct RigidCorrectionOptions {
    /// Strictly positive lower bound on each dimensionless Cholesky pivot.
    pub minimum_normalized_pivot: f64,
    /// Largest admitted projection gap divided by the structural patch radius.
    pub maximum_relative_gap: f64,
}

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
struct Node {
    index: usize,
    weight: f64,
    position: [f64; 3],
}

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
pub(super) struct RigidCorrection {
    options: RigidCorrectionOptions,
    nodes: Vec<Node>,
    gap: Vec<[f64; 3]>,
    inverse: [[f64; 3]; 3],
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: [f64; 3]) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn mv(a: [[f64; 3]; 3], x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|j| a[i][j] * x[j]).sum())
}
fn mtv(a: [[f64; 3]; 3], x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|j| a[j][i] * x[j]).sum())
}
pub(super) fn inverse_spd(a: [[f64; 3]; 3], minimum: f64) -> Result<[[f64; 3]; 3]> {
    let mut l = [[0.; 3]; 3];
    for i in 0..3 {
        for j in 0..=i {
            let v = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if !v.is_finite() {
                return Err(Error::Numerical("mortar rigid fit"));
            }
            if i == j {
                if v < minimum {
                    return Err(Error::InvalidInput("ill-conditioned mortar rigid fit"));
                }
                l[i][j] = v.sqrt();
            } else {
                l[i][j] = v / l[j][j];
            }
        }
    }
    let mut inv = [[0.; 3]; 3];
    for col in 0..3 {
        let mut y = [0.; 3];
        let mut x = [0.; 3];
        for i in 0..3 {
            y[i] = ((if i == col { 1. } else { 0. }) - (0..i).map(|j| l[i][j] * y[j]).sum::<f64>())
                / l[i][i];
        }
        for i in (0..3).rev() {
            x[i] = (y[i] - (i + 1..3).map(|j| l[j][i] * x[j]).sum::<f64>()) / l[i][i];
        }
        for i in 0..3 {
            inv[i][col] = x[i];
        }
    }
    if inv.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("mortar rigid inverse"));
    }
    Ok(inv)
}

impl RigidCorrection {
    pub(super) fn build(
        mortar: &CoplanarMortar<'_>,
        options: RigidCorrectionOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(cancelled)?;
        if !options.minimum_normalized_pivot.is_finite()
            || options.minimum_normalized_pivot <= 0.
            || options.minimum_normalized_pivot > 1.
            || !options.maximum_relative_gap.is_finite()
            || options.maximum_relative_gap < 0.
            || options.maximum_relative_gap > 1.
        {
            return Err(Error::InvalidInput("mortar rigid correction options"));
        }
        let mut weights = BTreeMap::<usize, f64>::new();
        for (i, s) in mortar.samples.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            for (&vertex, &bary) in s.solid_vertices.iter().zip(&s.solid_weights) {
                let weight = s.area * bary;
                if weight > 0. {
                    *weights.entry(vertex).or_default() += weight;
                }
            }
        }
        let mut total = 0.;
        for (i, &weight) in weights.values().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            if !weight.is_finite() {
                return Err(Error::Numerical("mortar rigid weights"));
            }
            total += weight;
        }
        if weights.len() < 3 || !total.is_finite() || total <= 0. {
            return Err(Error::Numerical("mortar rigid weights"));
        }
        let solid = mortar.overlap.transfer.structural_mesh();
        let a = solid.vertices_m()[*weights.keys().next().unwrap()];
        let anchor = [a.x, a.y, a.z];
        let mut centroid = [0.; 3];
        for (i, (&id, &w)) in weights.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let p = solid.vertices_m()[id];
            let alpha = w / total;
            for axis in 0..3 {
                centroid[axis] += alpha * (p[axis] - anchor[axis]);
            }
        }
        if centroid.iter().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("mortar rigid centroid"));
        }
        let relative = |id: usize| {
            let p = solid.vertices_m()[id];
            std::array::from_fn(|k| p[k] - anchor[k] - centroid[k])
        };
        let mut scale = 0f64;
        for (i, &id) in weights.keys().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            scale = scale.max(norm(relative(id)));
        }
        if !scale.is_finite() || scale <= 0. {
            return Err(Error::InvalidInput("degenerate mortar rigid fit"));
        }
        let mut nodes = Vec::with_capacity(weights.len());
        let mut inertia = [[0.; 3]; 3];
        let mut centered = vec![[0.; 3]; solid.vertices_m().len()];
        for (i, (&index, &weight)) in weights.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let r = relative(index);
            centered[index] = r;
            let position = r.map(|v| v / scale);
            let weight = weight / total;
            let r2 = position.iter().map(|x| x * x).sum::<f64>();
            for a in 0..3 {
                for b in 0..3 {
                    inertia[a][b] +=
                        weight * ((if a == b { r2 } else { 0. }) - position[a] * position[b]);
                }
            }
            nodes.push(Node {
                index,
                weight,
                position,
            });
        }
        let inverse = inverse_spd(inertia, options.minimum_normalized_pivot)?;
        // Before this correction is installed, interpolate exactly the same
        // centered coordinates with the underlying consistent operator.
        let projected = mortar.interpolate(&centered, cancelled)?.values;
        let fluid = mortar.overlap.transfer.fluid_mesh();
        let mut gap = Vec::with_capacity(projected.len());
        for (i, (&id, mapped)) in mortar.fluid_vertices.iter().zip(projected).enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let p = fluid.vertices_m()[id];
            let d = std::array::from_fn(|k| (p[k] - anchor[k] - centroid[k] - mapped[k]) / scale);
            let magnitude = norm(d);
            if !magnitude.is_finite() {
                return Err(Error::Numerical("mortar rigid gap"));
            }
            if magnitude > options.maximum_relative_gap {
                return Err(Error::InvalidInput("mortar rigid correction gap"));
            }
            gap.push(d);
        }
        cancel(cancelled)?;
        Ok(Self {
            options,
            nodes,
            gap,
            inverse,
        })
    }

    pub(super) fn interpolate(
        &self,
        structural: &[[f64; 3]],
        values: &mut [[f64; 3]],
        work: &mut Work,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        work.charge(
            self.nodes
                .len()
                .checked_add(self.gap.len())
                .ok_or(Error::ResourceLimit("mortar work"))?,
        )?;
        let mut moment = [0.; 3];
        let anchor = structural[self.nodes[0].index];
        for (i, node) in self.nodes.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let delta = std::array::from_fn(|k| structural[node.index][k] - anchor[k]);
            let t = cross(node.position, delta);
            for k in 0..3 {
                moment[k] += node.weight * t[k];
            }
        }
        let omega = mv(self.inverse, moment);
        for (i, (out, &gap)) in values.iter_mut().zip(&self.gap).enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let delta = cross(omega, gap);
            for k in 0..3 {
                out[k] += delta[k];
            }
        }
        if values.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("mortar rigid motion"));
        }
        Ok(())
    }

    pub(super) fn distribute(
        &self,
        fluid: &[[f64; 3]],
        values: &mut [[f64; 3]],
        work: &mut Work,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        work.charge(
            self.nodes
                .len()
                .checked_add(self.gap.len())
                .ok_or(Error::ResourceLimit("mortar work"))?,
        )?;
        let mut torque = [0.; 3];
        for (i, (&gap, &force)) in self.gap.iter().zip(fluid).enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let t = cross(gap, force);
            for k in 0..3 {
                torque[k] += t[k];
            }
        }
        let q = mtv(self.inverse, torque);
        let mut anchor_force = [0.; 3];
        for (i, node) in self.nodes.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let force = cross(q, node.position);
            for k in 0..3 {
                let add = node.weight * force[k];
                values[node.index][k] += add;
                anchor_force[k] += add;
            }
        }
        for (value, add) in values[self.nodes[0].index].iter_mut().zip(anchor_force) {
            *value -= add;
        }
        if values.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("mortar rigid force"));
        }
        Ok(())
    }
}
