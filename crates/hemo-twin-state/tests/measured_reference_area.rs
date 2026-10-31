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
use hemo_twin_state::reference_area_manifest::{MeasurementContext, ReferenceAreaManifest};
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

fn context() -> MeasurementContext {
    MeasurementContext {
        source_sha256: "ab".repeat(32),
        segmentation_method: "synthetic elliptical surface".into(),
        coordinate_frame: "synthetic world".into(),
        acquisition_phase: Some("synthetic fixed phase".into()),
    }
}

fn measured(anatomy: &Anatomy, config: &NetworkConfiguration) -> AssembledNetwork {
    let surface = surface(48);
    assemble_with_reference_areas(anatomy, config, &|branch, s| {
        let point = anatomy.graph.sample(branch, s)?.position_m;
        let section = measure(&surface, point, Vector3::z(), SectionOptions::default())?;
        Ok(SuppliedReferenceArea {
            area: Area::new::<square_meter>(section.area_m2),
            provenance: "synthetic-section".into(),
            plane: Some(ReferenceAreaPlane {
                origin_m: section.origin_m,
                unit_normal: section.unit_normal,
            }),
        })
    })
    .unwrap()
}

#[test]
fn measured_area_manifest_round_trip_rebuilds_same_simulation() {
    let anatomy = anatomy();
    let config = config();
    let mut original = measured(&anatomy, &config);
    let manifest = ReferenceAreaManifest::capture(&anatomy, &original, context()).unwrap();
    // Independently computed from the documented binary layout with Python struct/hashlib.
    assert_eq!(
        manifest.centerline_sha256,
        "60155f53e420a2745a62ba2d8ab06a2322001d48ad9e42a917b8888d0d45e8ff"
    );
    let json = serde_json::to_string(&manifest).unwrap();
    let decoded: ReferenceAreaManifest = serde_json::from_str(&json).unwrap();
    let mut rebuilt = decoded.assemble(&anatomy, &config).unwrap();
    for (a, b) in original
        .reference_areas()
        .iter()
        .zip(rebuilt.reference_areas())
    {
        assert_eq!(a.segment_id, b.segment_id);
        assert_eq!(a.area.value.to_bits(), b.area.value.to_bits());
        assert_eq!(
            rebuilt
                .network()
                .segment(b.segment_id)
                .unwrap()
                .vessel()
                .tube()
                .reference_area()
                .value
                .to_bits(),
            a.area.value.to_bits()
        );
        assert!(
            matches!(&b.source, ReferenceAreaSource::CallerSupplied { provenance, plane: Some(p) } if provenance == "synthetic-section" && p.unit_normal == Vector3::z())
        );
    }
    let a = original.advance(Time::new::<second>(0.005)).unwrap();
    let b = rebuilt.advance(Time::new::<second>(0.005)).unwrap();
    assert_eq!(
        a.volume_balance_error.value.to_bits(),
        b.volume_balance_error.value.to_bits()
    );
    let a = original.frame().unwrap();
    let b = rebuilt.frame().unwrap();
    assert_eq!(
        a.branches[0].inlet_pressure.value.to_bits(),
        b.branches[0].inlet_pressure.value.to_bits()
    );
    assert_eq!(
        a.branches[0].outlet_flow.value.to_bits(),
        b.branches[0].outlet_flow.value.to_bits()
    );
}

#[test]
fn measured_area_manifest_rejects_changed_or_incomplete_inputs() {
    let anatomy = anatomy();
    let config = config();
    let network = measured(&anatomy, &config);
    let manifest = ReferenceAreaManifest::capture(&anatomy, &network, context()).unwrap();
    let other = Anatomy {
        graph: CenterlineGraph::new(
            anatomy
                .graph
                .nodes()
                .iter()
                .map(|node| CenterlineNode {
                    position_m: node.position_m + Vector3::new(0.0001, 0., 0.),
                    radius_m: node.radius_m,
                })
                .collect(),
            anatomy.graph.branches().to_vec(),
        )
        .unwrap(),
    };
    assert!(ReferenceAreaManifest::capture(&other, &network, context()).is_err());
    assert!(manifest.assemble(&other, &config).is_err());
    assert!(
        ReferenceAreaManifest::capture(&anatomy, &assemble(&anatomy, &config).unwrap(), context())
            .is_err()
    );

    let mut changed = config.clone();
    changed.assembly.maximum_segment_length = Length::new::<meter>(0.004);
    assert!(manifest.assemble(&anatomy, &changed).is_err());
    let mut missing = manifest.clone();
    missing.areas.pop();
    assert!(missing.assemble(&anatomy, &config).is_err());
    let mut extra = manifest.clone();
    let mut added = extra.areas.last().unwrap().clone();
    added.segment_id += 1;
    added.normalized_s = 1.0;
    extra.areas.push(added);
    assert!(extra.assemble(&anatomy, &config).is_err());
    let mut duplicate = manifest.clone();
    duplicate.areas[1].normalized_s = duplicate.areas[0].normalized_s;
    assert!(duplicate.assemble(&anatomy, &config).is_err());
    for bad in [f64::NAN, 0.0, -1.0] {
        let mut invalid = manifest.clone();
        invalid.areas[0].area_m2 = bad;
        assert!(invalid.assemble(&anatomy, &config).is_err());
    }
    let mut invalid = manifest.clone();
    invalid.context.source_sha256 = "abc".into();
    assert!(invalid.assemble(&anatomy, &config).is_err());
    let mut invalid = manifest.clone();
    invalid.areas[0].plane.as_mut().unwrap().unit_normal = [0.; 3];
    assert!(invalid.assemble(&anatomy, &config).is_err());
    let mut json: serde_json::Value = serde_json::to_value(manifest).unwrap();
    json["unexpected"] = true.into();
    assert!(serde_json::from_value::<ReferenceAreaManifest>(json).is_err());
}
