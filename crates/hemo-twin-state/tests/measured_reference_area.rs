use hemo_core::{
    Area, Error, Length, Pressure, Result, Time,
    boundary::{Compliance, FlowRestriction, Resistance, WindkesselRcr},
    uom::si::{area::square_meter, length::meter, pressure::pascal, time::second},
    wall::ElasticWall,
    waveform::Waveform,
};
use hemo_geom::{
    HalfEdgeMesh, Point3, TriangleMesh, Vector3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    cross_section::{SectionOptions, measure},
};
use hemo_solver_1d::coupling::VesselEnd;
use hemo_twin_state::assembly::*;
use std::f64::consts::{PI, TAU};

struct Anatomy {
    graph: CenterlineGraph,
}
impl NetworkAnatomy for Anatomy {
    fn centerlines(&self) -> &CenterlineGraph {
        &self.graph
    }
    fn wall_at(&self, _: u32, _: f64) -> Result<ElasticWall> {
        ElasticWall::new(
            Pressure::new::<pascal>(300_000.),
            Length::new::<meter>(0.0002),
            0.5,
        )
    }
    fn material_boundaries(&self, _: u32) -> Result<Vec<f64>> {
        Ok(vec![])
    }
    fn restriction(&self, _: u32) -> Result<FlowRestriction> {
        Ok(FlowRestriction::ResistanceMultiplier(1.))
    }
}
fn anatomy() -> Anatomy {
    let nodes = [0.003, 0.037]
        .into_iter()
        .map(|z| CenterlineNode {
            position_m: Point3::new(0., 0., z),
            radius_m: 0.002,
        })
        .collect();
    Anatomy {
        graph: CenterlineGraph::new(
            nodes,
            vec![Branch {
                id: 7,
                nodes: vec![0, 1],
            }],
        )
        .unwrap(),
    }
}
fn surface(n: usize) -> HalfEdgeMesh {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    for z in [0., 0.04] {
        for i in 0..n {
            let t = TAU * i as f64 / n as f64;
            vertices.push(Point3::new(0.004 * t.cos(), 0.002 * t.sin(), z));
        }
    }
    for i in 0..n as u32 {
        let j = (i + 1) % n as u32;
        let top = n as u32;
        triangles.extend([[i, j, j + top], [i, j + top, i + top]]);
    }
    HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap()
}
fn config() -> NetworkConfiguration {
    let port = |end| BranchPort { branch_id: 7, end };
    NetworkConfiguration {
        boundaries: BoundaryConditions::new(vec![
            (
                port(VesselEnd::Start),
                TerminalCondition::Flow(
                    Waveform::new(vec![0., 0.005, 0.01], vec![0., 1e-7, 0.], false).unwrap(),
                ),
            ),
            (
                port(VesselEnd::End),
                TerminalCondition::Rcr {
                    parameters: WindkesselRcr {
                        proximal: Resistance::from_si(1e9).unwrap(),
                        distal: Resistance::from_si(4e9).unwrap(),
                        compliance: Compliance::from_si(2e-10).unwrap(),
                        venous_pressure: Pressure::new::<pascal>(10_000.),
                    },
                    initial_capacitor_pressure: Pressure::new::<pascal>(10_000.),
                },
            ),
        ])
        .unwrap(),
        assembly: AssemblyOptions::default(),
    }
}
#[test]
fn explicit_surface_sections_reach_network_without_changing_default() {
    let anatomy = anatomy();
    let surface = surface(48);
    let config = config();
    let original = assemble(&anatomy, &config).unwrap();
    let mut measured = assemble_with_reference_areas(&anatomy, &config, &|branch, s| {
        let point = anatomy.graph.sample(branch, s)?.position_m;
        let section = measure(&surface, point, Vector3::z(), SectionOptions::default())?;
        Ok(SuppliedReferenceArea {
            area: Area::new::<square_meter>(section.area_m2),
            provenance: "synthetic-ellipse-plane-v1".into(),
            plane: Some(ReferenceAreaPlane {
                origin_m: section.origin_m,
                unit_normal: section.unit_normal,
            }),
        })
    })
    .unwrap();
    let expected = 48.0 * 0.5 * 0.004 * 0.002 * (TAU / 48.).sin();
    assert_eq!(
        original.reference_areas().len(),
        measured.reference_areas().len()
    );
    for (default, observed) in original
        .reference_areas()
        .iter()
        .zip(measured.reference_areas())
    {
        assert!(matches!(
            default.source,
            ReferenceAreaSource::CenterlineClearanceCircle
        ));
        assert!(
            matches!(&observed.source,ReferenceAreaSource::CallerSupplied { provenance, plane: Some(plane) } if provenance=="synthetic-ellipse-plane-v1" && plane.unit_normal==Vector3::z())
        );
        assert!((default.area.value - PI * 0.002_f64.powi(2)).abs() < 1e-18);
        assert!((observed.area.value - expected).abs() < 1e-17);
        let tube = measured
            .network()
            .segment(observed.segment_id)
            .unwrap()
            .vessel()
            .tube();
        assert_eq!(tube.reference_area().value, observed.area.value);
        assert_eq!(default.segment_id, observed.segment_id);
    }
    assert!((measured.network().vessel_volume().value - expected * 0.034).abs() < 1e-16);
    assert!(
        measured.network().vessel_volume().value > 1.9 * original.network().vessel_volume().value
    );
    let report = measured.advance(Time::new::<second>(0.005)).unwrap();
    assert!(report.volume_balance_error.value.abs() < 1e-13);
    assert!(measured.frame().unwrap().branches[0].inlet_flow.value > 0.);
}
#[test]
fn explicit_area_errors_abort_without_fallback() {
    let anatomy = anatomy();
    let config = config();
    for (area, label) in [
        (0., "surface"),
        (-1., "surface"),
        (f64::NAN, "surface"),
        (1e-5, ""),
        (1e-5, "line\nbreak"),
    ] {
        let result = assemble_with_reference_areas(&anatomy, &config, &|_, _| {
            Ok(SuppliedReferenceArea {
                area: Area::new::<square_meter>(area),
                provenance: label.into(),
                plane: None,
            })
        });
        assert!(result.is_err());
    }
    assert!(
        assemble_with_reference_areas(&anatomy, &config, &|_, _| Ok(SuppliedReferenceArea {
            area: Area::new::<square_meter>(1e-5),
            provenance: "synthetic".into(),
            plane: Some(ReferenceAreaPlane {
                origin_m: Point3::origin(),
                unit_normal: Vector3::zeros()
            }),
        }))
        .is_err()
    );
    assert!(matches!(
        assemble_with_reference_areas(&anatomy, &config, &|_, _| Err(Error::Cancelled)),
        Err(Error::Cancelled)
    ));
    let normal = assemble(&anatomy, &config).unwrap();
    assert!(
        normal
            .reference_areas()
            .iter()
            .all(|r| matches!(r.source, ReferenceAreaSource::CenterlineClearanceCircle))
    );
}
