//! Fixed deformation states for a pinned svMultiPhysics material comparison.
use hemo_mechanics::hyperelastic::{Material, material_response, material_tangent_action};
use serde_json::json;
use std::{fs::OpenOptions, path::Path};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 1 {
        return Err("usage: svmultiphysics_material_parity NEW_RESULT.json".into());
    }
    let material = Material {
        young_modulus_pa: 1e7,
        poisson_ratio: 0.3,
    };
    let h = [[0.2, -0.1, 0.05], [0.03, -0.15, 0.04], [0.07, 0.02, 0.12]];
    let c = std::f64::consts::FRAC_1_SQRT_2;
    let cases = [
        ("identity", [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]),
        ("rotation", [[c, -c, 0.], [c, c, 0.], [0., 0., 1.]]),
        ("dilation", [[1.1, 0., 0.], [0., 1.1, 0.], [0., 0., 1.1]]),
        ("uniaxial", [[1.3, 0., 0.], [0., 1., 0.], [0., 0., 1.]]),
        ("shear", [[1., 0.4, 0.], [0., 1., 0.], [0., 0., 1.]]),
        (
            "compression",
            [[0.8, 0., 0.], [0., 0.9, 0.], [0., 0., 0.95]],
        ),
        (
            "mixed",
            [[1.12, 0.13, -0.04], [0.02, 0.94, 0.08], [0.06, -0.03, 1.07]],
        ),
    ];
    let mut output = Vec::new();
    for (name, f) in cases {
        let response = material_response(material, f)?;
        output.push(json!({"name":name, "deformation_gradient":f, "direction":h,
            "jacobian":response.jacobian,"first_piola":response.first_piola_pa,
            "tangent_action":material_tangent_action(material, f, h)?}));
    }
    let result = json!({"schema":"heart-svmultiphysics-material-parity-v1",
        "upstream_commit":"100b5ac4ea54e501e7750efb669339c63963fc14",
        "young_modulus":1e7,"poisson_ratio":0.3,"cases":output,
        "upstream_solver_executed":false,"physical_units_verified":false});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[0]))?;
    serde_json::to_writer_pretty(file, &result)?;
    Ok(())
}
