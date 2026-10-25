//! Closed lumen containment with explicit physical-wall and artificial-cap roles.
//! Face roles survive repeated clipping, including intersecting cut planes.
use crate::{
    HalfEdgeMesh, Point3, TriangleMesh,
    surface_ops::{
        ClipFaceSource, ClipPlane, SurfaceOptions, cap_boundaries, clip_surface_with_sources,
    },
};
use hemo_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub enum LumenFace {
    Wall { source_face: usize },
    OriginalPort { boundary: usize },
    CutPlane { plane: usize },
}
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub enum BoundaryKind {
    OriginalPort {
        boundary: usize,
    },
    /// Connected cut faces may form a single nonplanar closure.
    Cut {
        planes: Vec<usize>,
    },
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct BoundaryPatch {
    pub kind: BoundaryKind,
    /// Indices in the closed lumen's triangle array.
    pub faces: Vec<usize>,
    /// Patch perimeter in the closed lumen's vertex indices. Edges internal to
    /// a nonplanar cut patch are absent, including cut-plane intersections.
    pub rim_edges: Vec<[u32; 2]>,
}
#[derive(Clone)]
pub struct LumenSurface {
    solid: HalfEdgeMesh,
    roles: Vec<LumenFace>,
}
impl LumenSurface {
    pub(crate) fn from_parts(solid: HalfEdgeMesh, roles: Vec<LumenFace>) -> Result<Self> {
        if !solid.is_closed() || solid.mesh().triangles().len() != roles.len() {
            return Err(Error::InvalidInput("invalid tagged lumen shape"));
        }
        Ok(Self { solid, roles })
    }
    /// Treat the supplied surface as physical wall and cap its planar ports.
    /// Each original opening must bound a separate connected cap patch. An
    /// annular cap spanning several original boundary loops is ambiguous for
    /// port identity and is rejected; the general surface cap kernel supports it.
    pub fn from_surface(surface: &HalfEdgeMesh, options: SurfaceOptions) -> Result<Self> {
        let solid = cap_boundaries(surface, options)?;
        let old_faces = surface.mesh().triangles().len();
        let mut roles: Vec<_> = (0..solid.mesh().triangles().len())
            .map(|f| LumenFace::Wall { source_face: f })
            .collect();
        let mut ring_at = vec![None; surface.mesh().vertices().len()];
        for (id, ring) in surface.boundary_loops().iter().enumerate() {
            for &v in ring {
                ring_at[v as usize] = Some(id);
            }
        }
        let mut cap_labels = BTreeMap::new();
        for (i, edge) in surface.half_edges().iter().enumerate() {
            if edge.twin.is_some() {
                continue;
            }
            let boundary = ring_at[edge.origin as usize].expect("boundary loop");
            let cap = solid.half_edges()[solid.half_edges()[i]
                .twin
                .ok_or(Error::Numerical("uncapped original port"))?]
            .face;
            let mut pending = vec![cap];
            while let Some(face) = pending.pop() {
                if let Some(&existing) = cap_labels.get(&face) {
                    if existing != boundary {
                        return Err(Error::Unsupported("one cap spans multiple original ports"));
                    }
                    continue;
                }
                if face < old_faces {
                    return Err(Error::Numerical("cap ancestry entered physical wall"));
                }
                cap_labels.insert(face, boundary);
                roles[face] = LumenFace::OriginalPort { boundary };
                for edge in &solid.half_edges()[3 * face..3 * face + 3] {
                    let other = solid.half_edges()[edge.twin.expect("closed cap")].face;
                    if other >= old_faces {
                        pending.push(other);
                    }
                }
            }
        }
        if cap_labels.len() != solid.mesh().triangles().len() - old_faces {
            return Err(Error::Numerical("unlabelled original cap"));
        }
        Ok(Self { solid, roles })
    }
    pub fn solid(&self) -> &HalfEdgeMesh {
        &self.solid
    }
    pub fn face_roles(&self) -> &[LumenFace] {
        &self.roles
    }

    /// Vertices incident to any artificial closure, including its wall rim.
    /// They stay fixed during wall deformation so cap geometry and terminal
    /// support remain unchanged, even for intersecting, nonplanar cut patches.
    pub fn fixed_boundary_vertices(&self) -> Vec<bool> {
        let mut fixed = vec![false; self.solid.mesh().vertices().len()];
        for (face, role) in self.solid.mesh().triangles().iter().zip(&self.roles) {
            if !matches!(role, LumenFace::Wall { .. }) {
                for &v in face {
                    fixed[v as usize] = true;
                }
            }
        }
        fixed
    }

    /// Replace physical-wall coordinates with identical vertex/face indexing.
    /// Artificial boundary vertices must remain exactly fixed. This preserves
    /// provenance and connectivity; callers must validate the new embedding.
    pub fn with_wall_vertices(&self, vertices: Vec<Point3<f64>>) -> Result<Self> {
        if vertices.len() != self.solid.mesh().vertices().len() {
            return Err(Error::InvalidInput("lumen deformation vertex count"));
        }
        if self
            .fixed_boundary_vertices()
            .into_iter()
            .enumerate()
            .any(|(i, fixed)| fixed && vertices[i] != self.solid.mesh().vertices()[i])
        {
            return Err(Error::InvalidInput(
                "lumen deformation moves an artificial boundary",
            ));
        }
        Ok(Self {
            solid: self.solid.with_vertices(vertices)?,
            roles: self.roles.clone(),
        })
    }

    /// Plane IDs identify provenance, and must be unused in the input lumen.
    /// No input data is changed; solid embedding validation belongs to the
    /// caller (and is performed by lumen-aware centerline refitting).
    pub fn clip(&self, plane: ClipPlane, plane_id: usize, options: SurfaceOptions) -> Result<Self> {
        if self
            .roles
            .contains(&LumenFace::CutPlane { plane: plane_id })
        {
            return Err(Error::InvalidInput("duplicate cut plane identity"));
        }
        let clipped = clip_surface_with_sources(&self.solid, plane, true, options)?;
        let roles = clipped
            .sources
            .iter()
            .map(|s| match *s {
                ClipFaceSource::Original(i) => self.roles[i],
                ClipFaceSource::Cap => LumenFace::CutPlane { plane: plane_id },
            })
            .collect();
        Ok(Self {
            solid: clipped.surface,
            roles,
        })
    }
    /// Original physical-wall fragments, excluding all artificial closures.
    /// Intersecting cuts can leave nonplanar openings in this triangle mesh.
    pub fn wall_mesh(&self) -> Result<TriangleMesh> {
        self.select_faces(
            &self
                .roles
                .iter()
                .enumerate()
                .filter_map(|(f, r)| matches!(r, LumenFace::Wall { .. }).then_some(f))
                .collect::<Vec<_>>(),
        )
    }
    /// Render/export the physical wall and sealed cut faces, leaving retained
    /// original ports open. This surface is distinct from the wall-distance mesh.
    pub fn display_surface(&self) -> Result<HalfEdgeMesh> {
        HalfEdgeMesh::new(
            self.select_faces(
                &self
                    .roles
                    .iter()
                    .enumerate()
                    .filter_map(|(f, r)| {
                        (!matches!(r, LumenFace::OriginalPort { .. })).then_some(f)
                    })
                    .collect::<Vec<_>>(),
            )?,
        )
    }
    /// Compact a selection while preserving face order. Reject invalid or
    /// repeated face indices; the result has no unused vertices.
    pub fn select_faces(&self, faces: &[usize]) -> Result<TriangleMesh> {
        let mut remap = BTreeMap::new();
        let mut seen = BTreeSet::new();
        let mut vertices = Vec::new();
        let mut triangles = Vec::new();
        for &face in faces {
            if !seen.insert(face) {
                return Err(Error::InvalidInput("repeated lumen face selection"));
            }
            let t = self
                .solid
                .mesh()
                .triangles()
                .get(face)
                .ok_or(Error::InvalidInput("unknown lumen face selection"))?;
            triangles.push(t.map(|old| {
                *remap.entry(old).or_insert_with(|| {
                    let id = vertices.len() as u32;
                    vertices.push(self.solid.mesh().vertices()[old as usize]);
                    id
                })
            }));
        }
        TriangleMesh::new(vertices, triangles)
    }
    /// Connected artificial boundary patches. Cut faces connect across plane
    /// labels; original ports remain separate from cut closures.
    pub fn boundary_patches(&self) -> Vec<BoundaryPatch> {
        let mut seen = vec![false; self.roles.len()];
        let mut patches = Vec::new();
        for (start, role) in self.roles.iter().enumerate() {
            if seen[start] || matches!(role, LumenFace::Wall { .. }) {
                continue;
            }
            let same = |other| match (*role, other) {
                (
                    LumenFace::OriginalPort { boundary: a },
                    LumenFace::OriginalPort { boundary: b },
                ) => a == b,
                (LumenFace::CutPlane { .. }, LumenFace::CutPlane { .. }) => true,
                _ => false,
            };
            let mut faces = Vec::new();
            let mut rim_edges = Vec::new();
            let mut planes = BTreeSet::new();
            let mut pending = vec![start];
            seen[start] = true;
            while let Some(face) = pending.pop() {
                faces.push(face);
                if let LumenFace::CutPlane { plane } = self.roles[face] {
                    planes.insert(plane);
                }
                for edge in &self.solid.half_edges()[3 * face..3 * face + 3] {
                    let other = self.solid.half_edges()[edge.twin.expect("closed lumen")].face;
                    if same(self.roles[other]) {
                        if !seen[other] {
                            seen[other] = true;
                            pending.push(other);
                        }
                    } else {
                        rim_edges.push([edge.origin, self.solid.half_edges()[edge.next].origin]);
                    }
                }
            }
            faces.sort_unstable();
            rim_edges.sort_unstable();
            let kind = match *role {
                LumenFace::OriginalPort { boundary } => BoundaryKind::OriginalPort { boundary },
                LumenFace::CutPlane { .. } => BoundaryKind::Cut {
                    planes: planes.into_iter().collect(),
                },
                LumenFace::Wall { .. } => unreachable!(),
            };
            patches.push(BoundaryPatch {
                kind,
                faces,
                rim_edges,
            });
        }
        patches
    }
}
