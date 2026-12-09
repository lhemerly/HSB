//! Validated geometry and spatial queries. Positions and radii are in metres.
//! This crate has no dependency on file formats, solvers, API or GPU runtimes.
pub mod centerline;
pub mod centerline_index;
pub mod centerline_refit;
pub mod cross_section;
pub mod csg;
pub mod embedding;
pub mod extraction;
pub mod fibers;
pub mod geodesic;
pub mod heart;
pub mod kdtree;
pub mod lumen;
pub mod lumen_union;
pub mod mesh;
pub mod moving_volume;
pub mod planar_remesh;
pub mod segmentation;
pub mod spatial;
pub mod spline;
pub mod surface_ops;
pub mod tetra_conforming_cut;
pub mod tetra_cut_labels;
pub mod tetra_exclusion_graph;
pub mod tetra_plane_split;
pub mod tetra_port_graph;
pub mod volume;
pub mod voxel_links;
pub mod voxel_map;
pub mod voxel_port_graph;

pub use kdtree::PointIndex;
pub use mesh::{HalfEdge, HalfEdgeMesh, TriangleMesh};
pub use nalgebra::{Point3, Vector3};
pub use spatial::SurfaceIndex;
