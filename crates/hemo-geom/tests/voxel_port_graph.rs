use hemo_core::Error;
use hemo_geom::{
    voxel_links::{
        BoundaryLink, Classification as B, FaceLabel, FluidLink, FluidLinkClassification as F,
        NEIGHBORS, UNDIRECTED_NEIGHBORS,
    },
    voxel_port_graph::{Limits, analyze},
};
use std::cell::Cell;
fn neighbor(i: usize, d: [i8; 3], n: usize) -> (usize, bool) {
    let p = [i % n, i / n % n, i / (n * n)];
    let mut q = [0; 3];
    let mut wrap = false;
    for k in 0..3 {
        let x = p[k] as isize + d[k] as isize;
        wrap |= x < 0 || x >= n as isize;
        q[k] = x.rem_euclid(n as isize) as usize;
    }
    ((q[2] * n + q[1]) * n + q[0], wrap)
}
fn records(mask: &[u8], n: usize) -> (Vec<FluidLink>, Vec<BoundaryLink>) {
    let mut f = vec![];
    let mut b = vec![];
    for (i, &v) in mask.iter().enumerate() {
        if v == 0 {
            continue;
        }
        for d in UNDIRECTED_NEIGHBORS {
            let (j, w) = neighbor(i, d, n);
            if mask[j] == 1 {
                f.push(FluidLink {
                    voxel_index: i,
                    direction: d,
                    classification: if w { F::PeriodicWrap } else { F::Clear },
                });
            }
        }
        for d in NEIGHBORS {
            let (j, w) = neighbor(i, d, n);
            if w || mask[j] == 0 {
                b.push(BoundaryLink {
                    voxel_index: i,
                    direction: d,
                    classification: if w {
                        B::OuterGrid
                    } else {
                        B::Label(FaceLabel::Wall)
                    },
                    face: if w { None } else { Some(0) },
                    fraction: if w { None } else { Some(0.5) },
                });
            }
        }
    }
    (f, b)
}
fn graph(
    mask: &[u8],
    n: usize,
    f: &[FluidLink],
    b: &[BoundaryLink],
) -> hemo_geom::voxel_port_graph::PortGraph {
    analyze(mask, [n; 3], f, b, &[1, 2, 3], Limits::default(), || false).unwrap()
}
#[test]
fn split_port_blocked_link_and_unresolved_boundary() {
    let n = 5;
    let mut mask = vec![0; n * n * n];
    let a = (2 * n + 2) * n + 1;
    let c = a + 1;
    let d = a + 2;
    for i in [a, c, d] {
        mask[i] = 1;
    }
    let (mut f, mut b) = records(&mask, n);
    f.iter_mut()
        .find(|x| x.voxel_index == c && x.direction == [1, 0, 0])
        .unwrap()
        .classification = F::BoundaryHit;
    for i in [a, d] {
        let x = b
            .iter_mut()
            .find(|x| x.voxel_index == i && x.direction == [0, 1, 0])
            .unwrap();
        x.classification = B::Label(FaceLabel::Port(1));
    }
    let x = b
        .iter_mut()
        .find(|x| x.voxel_index == d && x.direction == [0, -1, 0])
        .unwrap();
    x.classification = B::Label(FaceLabel::Port(2));
    let x = b
        .iter_mut()
        .find(|x| x.voxel_index == a && x.direction == [0, 0, 1])
        .unwrap();
    x.classification = B::MultipleCrossings;
    x.face = None;
    x.fraction = None;
    let g = graph(&mask, n, &f, &b);
    assert_eq!(g.components.len(), 2);
    assert_eq!(g.components[0].centers, 2);
    assert_eq!(g.components[1].centers, 1);
    assert_eq!(g.ports[0].components, vec![0, 1]);
    assert_eq!(g.ports[0].centers, 2);
    assert_eq!(g.ports[1].components, vec![1]);
    assert!(g.ports[2].components.is_empty());
    assert_eq!(g.components[0].unresolved_boundary_links, 1);
    assert_eq!(g.component_by_voxel[a], g.component_by_voxel[c]);
    assert_ne!(g.component_by_voxel[a], g.component_by_voxel[d]);
}
#[test]
fn periodic_wrap_is_not_inferred_clear() {
    let n = 3;
    let mut m = vec![0; 27];
    m[(n + 1) * n] = 1;
    m[(n + 1) * n + 2] = 1;
    let (f, b) = records(&m, n);
    assert!(f.iter().any(|l| l.classification == F::PeriodicWrap));
    let g = graph(&m, n, &f, &b);
    assert_eq!(g.components.len(), 2);
    assert!(g.components.iter().all(|c| c.unresolved_boundary_links > 0));
}
#[test]
fn rejects_incomplete_duplicate_bad_classification_and_limits() {
    let n = 5;
    let mut m = vec![0; 125];
    m[62] = 1;
    m[63] = 1;
    let (f, b) = records(&m, n);
    assert!(
        analyze(
            &m,
            [n; 3],
            &f[..f.len() - 1],
            &b,
            &[1],
            Limits::default(),
            || false
        )
        .is_err()
    );
    assert!(
        analyze(
            &m,
            [n; 3],
            &f,
            &b[..b.len() - 1],
            &[1],
            Limits::default(),
            || false
        )
        .is_err()
    );
    let mut ff = f.clone();
    ff.push(f[0]);
    assert!(analyze(&m, [n; 3], &ff, &b, &[1], Limits::default(), || false).is_err());
    let mut bb = b.clone();
    bb.push(b[0]);
    assert!(analyze(&m, [n; 3], &f, &bb, &[1], Limits::default(), || false).is_err());
    ff = f.clone();
    ff[0].classification = F::PeriodicWrap;
    assert!(analyze(&m, [n; 3], &ff, &b, &[1], Limits::default(), || false).is_err());
    bb = b.clone();
    bb[0].classification = B::Label(FaceLabel::Port(2));
    assert!(analyze(&m, [n; 3], &f, &bb, &[1], Limits::default(), || false).is_err());
    bb = b.clone();
    bb[0].fraction = Some(f64::NAN);
    assert!(analyze(&m, [n; 3], &f, &bb, &[1], Limits::default(), || false).is_err());
    assert!(analyze(&m, [n; 3], &f, &b, &[1, 1], Limits::default(), || false).is_err());
    assert!(matches!(
        analyze(
            &m,
            [n; 3],
            &f,
            &b,
            &[1],
            Limits {
                maximum_voxels: 1,
                maximum_links: 100
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let polls = Cell::new(0);
    assert!(matches!(
        analyze(&m, [n; 3], &f, &b, &[1], Limits::default(), || {
            polls.set(polls.get() + 1);
            polls.get() > 2
        }),
        Err(Error::Cancelled)
    ));
}
