//! Template-bound P2 fluid state and mesh components for research restarts.
//!
//! The raw components are not authenticated and do not prevent rollback.
//! Callers must bind them to trusted configuration, build and coupled history.
use super::{Model, State, ViscousForm, WeakContinuityLimits, cancel};
use hemo_core::{Error, Result};
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};

const LAYOUT_MAGIC: &[u8; 8] = b"HEMOP2L1";
const BACKFLOW_LAYOUT_MAGIC: &[u8; 8] = b"HEMOP2L2";
const CONTINUITY_LAYOUT_MAGIC: &[u8; 8] = b"HEMOP2L3";
const STATE_MAGIC: &[u8; 8] = b"HEMOP2S1";
const LAYOUT_HEADER: usize = 177;
const STATE_HEADER: usize = 40;
/// Maximum length of either raw component.
pub const MAX_P2_CHECKPOINT_BYTES: usize = 64 * 1024 * 1024;

fn put_usize(bytes: &mut Vec<u8>, value: usize) -> Result<()> {
    let n = u64::try_from(value).map_err(|_| Error::ResourceLimit("P2 checkpoint integer"))?;
    bytes.extend_from_slice(&n.to_le_bytes());
    Ok(())
}
fn put_f64(bytes: &mut Vec<u8>, value: f64) {
    bytes.extend_from_slice(&value.to_le_bytes());
}
fn checked_sum(parts: &[(usize, usize)], base: usize) -> Result<usize> {
    parts.iter().try_fold(base, |n, &(count, stride)| {
        count
            .checked_mul(stride)
            .and_then(|v| n.checked_add(v))
            .filter(|&v| v <= MAX_P2_CHECKPOINT_BYTES)
            .ok_or(Error::ResourceLimit("P2 checkpoint size"))
    })
}
struct Reader<'a> {
    bytes: &'a [u8],
    position: usize,
}
impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self
            .position
            .checked_add(n)
            .ok_or(Error::InvalidInput("P2 checkpoint length"))?;
        let part = self
            .bytes
            .get(self.position..end)
            .ok_or(Error::InvalidInput("P2 checkpoint truncated"))?;
        self.position = end;
        Ok(part)
    }
    fn usize(&mut self) -> Result<usize> {
        usize::try_from(u64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
        .map_err(|_| Error::ResourceLimit("P2 checkpoint integer"))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(
            self.take(4)?.try_into().expect("four bytes"),
        ))
    }
}
#[derive(Clone, Copy)]
struct LayoutCounts {
    vertices: usize,
    cells: usize,
    nodes: usize,
    boundary: usize,
    traction: usize,
    kinetic: usize,
    gauge: usize,
    backflow: usize,
    backflow_coefficient: f64,
    extended: bool,
    weak_continuity: Option<WeakContinuityLimits>,
}
impl LayoutCounts {
    fn length(self) -> Result<usize> {
        checked_sum(
            &[
                (self.vertices, 24),
                (self.cells, 16),
                (self.nodes, 24),
                (self.cells, 80),
                (self.boundary, 8),
                (self.traction, 8),
                (self.kinetic, 8),
                (self.backflow, 8),
            ],
            LAYOUT_HEADER
                + if self.extended { 16 } else { 0 }
                + if self.weak_continuity.is_some() {
                    16
                } else {
                    0
                },
        )
    }
}
fn read_layout<'a>(layout: &'a [u8]) -> Result<(LayoutCounts, Reader<'a>)> {
    if layout.len() > MAX_P2_CHECKPOINT_BYTES {
        return Err(Error::ResourceLimit("P2 checkpoint size"));
    }
    let mut r = Reader {
        bytes: layout,
        position: 0,
    };
    let magic = r.take(8)?;
    let (extended, continuity) = if magic == LAYOUT_MAGIC {
        (false, false)
    } else if magic == BACKFLOW_LAYOUT_MAGIC {
        (true, false)
    } else if magic == CONTINUITY_LAYOUT_MAGIC {
        (true, true)
    } else {
        return Err(Error::InvalidInput("P2 checkpoint layout header"));
    };
    let mut c = LayoutCounts {
        vertices: r.usize()?,
        cells: r.usize()?,
        nodes: r.usize()?,
        boundary: r.usize()?,
        traction: r.usize()?,
        kinetic: r.usize()?,
        gauge: r.usize()?,
        backflow: 0,
        backflow_coefficient: 0.,
        extended,
        weak_continuity: None,
    };
    if extended {
        c.backflow = r.usize()?;
        c.backflow_coefficient = r.f64()?;
    }
    if continuity {
        c.weak_continuity = Some(WeakContinuityLimits {
            absolute_m3_s: r.f64()?,
            relative: r.f64()?,
        });
    }
    if c.vertices == 0
        || c.vertices > 40_000
        || c.cells == 0
        || c.cells > 100_000
        || c.nodes < c.vertices
        || c.nodes > 40_000
        || c.boundary > c.nodes
        || c.traction > c.cells.saturating_mul(4)
        || c.kinetic > c.traction
        || c.backflow > c.traction
        || (extended && !continuity && c.backflow == 0)
        || !c.backflow_coefficient.is_finite()
        || (c.backflow == 0 && c.backflow_coefficient != 0.)
        || (c.backflow > 0 && c.backflow_coefficient <= 0.)
        || c.weak_continuity.is_some_and(|limits| {
            !limits.absolute_m3_s.is_finite()
                || !limits.relative.is_finite()
                || limits.absolute_m3_s < 0.
                || limits.relative < 0.
                || (limits.absolute_m3_s == 0. && limits.relative == 0.)
        })
        || c.gauge >= c.vertices
    {
        return Err(Error::InvalidInput("P2 checkpoint layout counts"));
    }
    let metadata = r.take(113)?;
    if metadata[16] > 1 || layout.len() != c.length()? {
        return Err(Error::InvalidInput("P2 checkpoint layout length or form"));
    }
    Ok((c, r))
}

/// Reconstruct the deformed tetrahedral mesh from a raw layout, applying the
/// caller's mesh admission limits. This verifies geometry and topology, not
/// the authenticity of the layout or the coupled state.
pub fn mesh_from_checkpoint_layout(
    layout: &[u8],
    limits: VolumeLimits,
    cancelled: impl Fn() -> bool,
) -> Result<TetrahedralMesh> {
    cancel(&cancelled)?;
    let (c, mut r) = read_layout(layout)?;
    if c.vertices > limits.maximum_vertices || c.cells > limits.maximum_cells {
        return Err(Error::ResourceLimit("P2 checkpoint mesh limits"));
    }
    let mut vertices = Vec::with_capacity(c.vertices);
    for i in 0..c.vertices {
        if i % 1024 == 0 {
            cancel(&cancelled)?;
        }
        vertices.push(Point3::new(r.f64()?, r.f64()?, r.f64()?));
    }
    let mut cells = Vec::with_capacity(c.cells);
    for i in 0..c.cells {
        if i % 1024 == 0 {
            cancel(&cancelled)?;
        }
        cells.push([r.u32()?, r.u32()?, r.u32()?, r.u32()?]);
    }
    TetrahedralMesh::new(vertices, cells, limits, cancelled)
}

impl<'m> Model<'m> {
    /// Canonical deformed mesh, P2 node and element ordering, boundary and
    /// traction selections, gauge and solver configuration. It excludes state.
    pub fn checkpoint_layout(&self, cancelled: impl Fn() -> bool) -> Result<Vec<u8>> {
        cancel(&cancelled)?;
        let c = LayoutCounts {
            vertices: self.mesh.vertices_m().len(),
            cells: self.mesh.cells().len(),
            nodes: self.nodes.len(),
            boundary: self.boundary.len(),
            traction: self.traction_faces.len(),
            kinetic: self.kinetic_pressure_faces.len(),
            gauge: self.gauge,
            backflow: self.backflow_faces.len(),
            backflow_coefficient: self.backflow_coefficient,
            extended: !self.backflow_faces.is_empty() || self.options.weak_continuity.is_some(),
            weak_continuity: self.options.weak_continuity,
        };
        let expected = c.length()?;
        let mut out = Vec::with_capacity(expected);
        out.extend_from_slice(if c.weak_continuity.is_some() {
            CONTINUITY_LAYOUT_MAGIC
        } else if c.extended {
            BACKFLOW_LAYOUT_MAGIC
        } else {
            LAYOUT_MAGIC
        });
        for n in [
            c.vertices, c.cells, c.nodes, c.boundary, c.traction, c.kinetic, c.gauge,
        ] {
            put_usize(&mut out, n)?;
        }
        if c.extended {
            put_usize(&mut out, c.backflow)?;
            put_f64(&mut out, c.backflow_coefficient);
        }
        if let Some(limits) = c.weak_continuity {
            put_f64(&mut out, limits.absolute_m3_s);
            put_f64(&mut out, limits.relative);
        }
        let o = self.options;
        for x in [o.density_kg_m3, o.dynamic_viscosity_pa_s] {
            put_f64(&mut out, x);
        }
        out.push(match o.viscous_form {
            ViscousForm::VectorLaplacian => 0,
            ViscousForm::SymmetricGradient => 1,
        });
        for x in [
            o.absolute_boundary_flux_tolerance_m3_s,
            o.relative_boundary_flux_tolerance,
            o.maximum_relative_algebraic_residual,
        ] {
            put_f64(&mut out, x);
        }
        for n in [
            o.maximum_velocity_nodes,
            o.maximum_cells,
            o.sparse.maximum_nonzeros,
            o.sparse.maximum_iterations,
            o.sparse.maximum_work,
            o.sparse.restart,
            o.sparse.maximum_dense_fallback_dimension,
        ] {
            put_usize(&mut out, n)?;
        }
        for x in [
            o.sparse.relative_residual_tolerance,
            o.sparse.minimum_ilu_pivot,
        ] {
            put_f64(&mut out, x);
        }
        for (i, p) in self.mesh.vertices_m().iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            for x in [p.x, p.y, p.z] {
                put_f64(&mut out, x);
            }
        }
        for (i, cell) in self.mesh.cells().iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            for &index in cell {
                out.extend_from_slice(&index.to_le_bytes());
            }
        }
        for (i, p) in self.nodes.iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            for x in [p.x, p.y, p.z] {
                put_f64(&mut out, x);
            }
        }
        for (i, element) in self.elements.iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            for &node in &element.nodes {
                put_usize(&mut out, node)?;
            }
        }
        for indices in [
            &self.boundary,
            &self.traction_faces,
            &self.kinetic_pressure_faces,
            &self.backflow_faces,
        ] {
            for (i, &index) in indices.iter().enumerate() {
                if i % 1024 == 0 {
                    cancel(&cancelled)?;
                }
                put_usize(&mut out, index)?;
            }
        }
        cancel(&cancelled)?;
        if out.len() != expected {
            return Err(Error::Numerical("P2 checkpoint layout length"));
        }
        Ok(out)
    }

    /// Restore on this exact matching model. The residual is retained as
    /// supplied: its load and time-discretization provenance must be checked by
    /// the enclosing coupled checkpoint, not inferred from these raw bytes.
    pub fn checkpoint_restore<'a>(
        &'a self,
        layout: &[u8],
        state: &[u8],
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'a, 'm>> {
        cancel(&cancelled)?;
        if layout.len() > MAX_P2_CHECKPOINT_BYTES || state.len() > MAX_P2_CHECKPOINT_BYTES {
            return Err(Error::ResourceLimit("P2 checkpoint size"));
        }
        if self.checkpoint_layout(&cancelled)? != layout {
            return Err(Error::InvalidInput("P2 checkpoint layout"));
        }
        let mut r = Reader {
            bytes: state,
            position: 0,
        };
        if r.take(8)? != STATE_MAGIC {
            return Err(Error::InvalidInput("P2 checkpoint state header"));
        }
        let nodes = r.usize()?;
        let vertices = r.usize()?;
        let has_residual = r.usize()?;
        let time = r.f64()?;
        if nodes != self.nodes.len() || vertices != self.mesh.vertices_m().len() || has_residual > 1
        {
            return Err(Error::InvalidInput("P2 checkpoint state counts"));
        }
        let expected = checked_sum(
            &[(nodes, 24), (vertices, 8), (nodes, 24 * has_residual)],
            STATE_HEADER,
        )?;
        if state.len() != expected {
            return Err(Error::InvalidInput("P2 checkpoint state length"));
        }
        let mut velocity = Vec::with_capacity(nodes);
        for i in 0..nodes {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            velocity.push([r.f64()?, r.f64()?, r.f64()?]);
        }
        let mut pressure = Vec::with_capacity(vertices);
        for i in 0..vertices {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            pressure.push(r.f64()?);
        }
        let mut residual = Vec::with_capacity(if has_residual == 1 { nodes } else { 0 });
        if has_residual == 1 {
            for i in 0..nodes {
                if i % 1024 == 0 {
                    cancel(&cancelled)?;
                }
                residual.push([r.f64()?, r.f64()?, r.f64()?]);
            }
        }
        if r.position != state.len() {
            return Err(Error::InvalidInput("P2 checkpoint trailing bytes"));
        }
        cancel(&cancelled)?;
        if has_residual == 1 {
            self.initialize_with_momentum_residual(&velocity, &pressure, &residual, time)
        } else {
            self.initialize_with_pressure(&velocity, &pressure, time)
        }
    }
}

impl State<'_, '_> {
    /// Encode P2 velocity, P1 pressure, time and the optional uncondensed
    /// momentum residual. Trials expose candidate states, so this does not
    /// prove commitment or acceptance. The caller must enforce that boundary
    /// and provide an integrity- and provenance-protected checkpoint.
    pub fn checkpoint_state(&self, cancelled: impl Fn() -> bool) -> Result<Vec<u8>> {
        cancel(&cancelled)?;
        let nodes = self.model.nodes.len();
        let vertices = self.model.mesh.vertices_m().len();
        let has_residual = usize::from(self.momentum_residual_n.is_some());
        let expected = checked_sum(
            &[(nodes, 24), (vertices, 8), (nodes, 24 * has_residual)],
            STATE_HEADER,
        )?;
        let mut out = Vec::with_capacity(expected);
        out.extend_from_slice(STATE_MAGIC);
        for n in [nodes, vertices, has_residual] {
            put_usize(&mut out, n)?;
        }
        put_f64(&mut out, self.time_s);
        for (i, vector) in self.velocity.iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            for &value in vector {
                put_f64(&mut out, value);
            }
        }
        for (i, &value) in self.pressure.iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            put_f64(&mut out, value);
        }
        if let Some(residual) = &self.momentum_residual_n {
            for (i, vector) in residual.iter().enumerate() {
                if i % 1024 == 0 {
                    cancel(&cancelled)?;
                }
                for &value in vector {
                    put_f64(&mut out, value);
                }
            }
        }
        cancel(&cancelled)?;
        if out.len() != expected {
            return Err(Error::Numerical("P2 checkpoint state length"));
        }
        Ok(out)
    }
}
