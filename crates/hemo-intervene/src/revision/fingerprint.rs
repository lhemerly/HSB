//! A stable exact-representation digest for owner-scoped replay checks.
use super::*;
use hemo_geom::lumen::LumenFace;
use sha2::{Digest, Sha256};

fn integer(h: &mut Sha256, n: usize) {
    h.update((n as u64).to_le_bytes());
}
fn real(h: &mut Sha256, n: f64) {
    h.update(n.to_bits().to_le_bytes());
}
fn wall(h: &mut Sha256, w: ElasticWall) {
    real(h, w.young_modulus().value);
    real(h, w.thickness().value);
    real(h, w.poisson_ratio());
}
fn mesh(h: &mut Sha256, mesh: &HalfEdgeMesh) {
    let mesh = mesh.mesh();
    integer(h, mesh.vertices().len());
    integer(h, mesh.triangles().len());
    for p in mesh.vertices() {
        for &x in p.coords.iter() {
            real(h, x);
        }
    }
    for face in mesh.triangles() {
        for index in face {
            h.update(index.to_le_bytes());
        }
    }
}

impl AnatomyRevision {
    /// Versioned digest of the exact ordered surface, centerlines, effective
    /// wall/restriction inputs and sealed terminals used by the 1D model.
    /// UUIDs, solver build, numerical state and future intervention history are
    /// excluded. Equal digests are not clinical validation or proof of semantic
    /// equivalence, and reordering an identical mesh can change the digest.
    pub fn model_fingerprint_v1(&self) -> String {
        let mut h = Sha256::new();
        h.update(b"heart-anatomy-1d-v1\0");
        mesh(&mut h, &self.surface);
        match &self.lumen {
            None => h.update([0]),
            Some(lumen) => {
                h.update([1]);
                mesh(&mut h, lumen.solid());
                integer(&mut h, lumen.face_roles().len());
                for role in lumen.face_roles() {
                    match role {
                        LumenFace::Wall { source_face } => {
                            h.update([0]);
                            integer(&mut h, *source_face);
                        }
                        LumenFace::OriginalPort { boundary } => {
                            h.update([1]);
                            integer(&mut h, *boundary);
                        }
                        LumenFace::CutPlane { plane } => {
                            h.update([2]);
                            integer(&mut h, *plane);
                        }
                    }
                }
            }
        }
        let graph = &self.centerlines;
        integer(&mut h, graph.nodes().len());
        for node in graph.nodes() {
            for &x in node.position_m.coords.iter() {
                real(&mut h, x);
            }
            real(&mut h, node.radius_m);
        }
        integer(&mut h, graph.branches().len());
        for branch in graph.branches() {
            h.update(branch.id.to_le_bytes());
            integer(&mut h, branch.nodes.len());
            for &node in &branch.nodes {
                integer(&mut h, node);
            }
        }
        wall(&mut h, self.baseline_wall);
        integer(&mut h, self.wall_patches.len());
        for patch in &self.wall_patches {
            h.update(patch.interval.branch_id.to_le_bytes());
            real(&mut h, patch.interval.start_s);
            real(&mut h, patch.interval.end_s);
            wall(&mut h, patch.wall);
        }
        integer(&mut h, self.restrictions.len());
        for (&branch, restriction) in &self.restrictions {
            h.update(branch.to_le_bytes());
            match restriction {
                FlowRestriction::Closed => h.update([0]),
                FlowRestriction::ResistanceMultiplier(value) => {
                    h.update([1]);
                    real(&mut h, *value);
                }
            }
        }
        integer(&mut h, self.terminals.len());
        for terminal in self.terminals.values() {
            h.update(terminal.branch_id.to_le_bytes());
            h.update([u8::from(terminal.at_end), u8::from(terminal.sealed)]);
        }
        format!("{:x}", h.finalize())
    }
}
