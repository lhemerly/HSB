#![cfg(target_os = "linux")]
use std::{fs, os::unix::fs::PermissionsExt, process::Command};

const INPUT: &str = "MODEL m_\nNODE 0 0 0 0\nNODE 1 0 0 1\nSEGMENT seg0 0 1 2 0 1 1 1 0 MAT1 NONE 0 0 0 RCR OUT\nDATATABLE OUT LIST\n0 1\nENDDATATABLE\nSOLVEROPTIONS 0.1 1 1 2 OUT FLOW 1e-8 1 1\nMATERIAL MAT1 OLUFSEN 1 1 0 1 1 1 1\nOUTPUT TEXT\n";

#[test]
fn runs_and_validates_outputs_and_rejects_bad_cases() {
    let tmp = tempfile::tempdir().unwrap();
    let input = tmp.path().join("case.in");
    let solver = tmp.path().join("solver");
    fs::write(&input, INPUT).unwrap();
    fs::write(&solver, "#!/bin/sh\nfor field in pressure flow area; do printf '1 2\\n3 4\\n5 6\\n' > m_seg0_${field}.dat; done\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o755)).unwrap();
    let run = |out: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["run-1d", "--solver"])
            .arg(&solver)
            .arg("--case")
            .arg(&input)
            .arg("--output")
            .arg(out)
            .args(["--units", "unverified", "--provenance", "test"])
            .output()
            .unwrap()
    };
    let good = tmp.path().join("good");
    assert!(run(&good).status.success());
    let csv = fs::read_to_string(good.join("results.csv")).unwrap();
    assert_eq!(csv.lines().count(), 7);
    assert!(csv.starts_with("segment,node_index,saved_index,pressure,flow,area\nseg0,0,0,"));
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(good.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "passed");
    let html = fs::read_to_string(good.join("plot.html")).unwrap();
    assert!(html.contains("Saved index from"));
    assert!(html.contains("not elapsed time"));
    assert!(!html.contains("__HEART_"));
    let embedded = html
        .split("id=\"trace-data\">")
        .nth(1)
        .unwrap()
        .split("</script>")
        .next()
        .unwrap();
    let plotted: serde_json::Value = serde_json::from_str(embedded).unwrap();
    assert_eq!(plotted["times"], serde_json::json!([0.0, 1.0]));
    assert_eq!(plotted["fields"].as_array().unwrap().len(), 6);
    assert_eq!(
        plotted["fields"][0]["values"],
        serde_json::json!([1.0, 2.0])
    );
    assert_eq!(
        plotted["fields"][3]["values"],
        serde_json::json!([5.0, 6.0])
    );
    assert_eq!(plotted["fields"][3]["name"], "seg0 node 2 pressure");
    assert!(!run(&good).status.success());
    fs::write(&solver, "#!/bin/sh\nfor field in pressure flow area; do printf '1 2\\n3 4\\n5 0\\n' > m_seg0_${field}.dat; done\n").unwrap();
    let bad = tmp.path().join("bad");
    assert!(!run(&bad).status.success());
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(bad.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "failed");
    assert!(!bad.join("results.csv").exists());
    fs::write(&solver, "#!/bin/sh\nfor field in pressure flow area; do printf '1 2\\n3 4\\n5 6\\n' > m_seg0_${field}.dat; done\nprintf 'Error: Newton not converged, exceed max iterations\\n'\n").unwrap();
    let nonconverged = tmp.path().join("nonconverged");
    assert!(!run(&nonconverged).status.success());
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(nonconverged.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "failed");
    assert!(!nonconverged.join("results.csv").exists());
    for (i, invalid) in [
        INPUT.replace("MODEL m_", "MODEL ../bad"),
        INPUT.replace("OUTPUT TEXT", "OUTPUT VTK"),
        INPUT.replace("DATATABLE OUT LIST", "DATATABLE OUT FILE"),
        INPUT.replace("0.1 1 1", "0.1 0 1"),
    ]
    .iter()
    .enumerate()
    {
        fs::write(&input, invalid).unwrap();
        let out = tmp.path().join(format!("invalid{i}"));
        assert!(!run(&out).status.success());
        assert!(!out.exists());
    }
}
