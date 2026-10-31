#![cfg(unix)]
#[path = "common/comparison_host.rs"]
mod common;
use hemo_dataset::{DatasetRepository, FileDataset};
use std::{
    io::{BufRead, BufReader},
    process::{Child, Command, Stdio},
    sync::mpsc,
    time::{Duration, Instant},
};

fn host(root: &std::path::Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_hemo-api"));
    command
        .env("HEMO_DATA_DIRECTORY", root)
        .env("HEMO_BIND_ADDRESS", "127.0.0.1:0")
        .env("HEMO_OWNER_ID", "00000000-0000-4000-8000-000000000001")
        .env(
            "HEMO_API_TOKEN",
            "synthetic-test-token-000000000000000000000000000000000000000000",
        )
        .env_remove("HEMO_COMPARISON_RECOVERY")
        .env_remove("HEMO_STUDY_RECOVERY")
        .stdout(Stdio::null())
        .stderr(Stdio::piped());
    command
}

#[test]
fn api_host_recovers_study_before_listening() {
    let root = tempfile::tempdir().unwrap();
    let ids = common::stage_study(root.path());
    let repo = FileDataset::open(root.path().join("dataset")).unwrap();
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    let mut disabled = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .spawn()
        .unwrap();
    assert!(!wait_exit(&mut disabled).success());
    let mut child = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .env("HEMO_STUDY_RECOVERY", "1")
        .spawn()
        .unwrap();
    if std::net::TcpListener::bind("127.0.0.1:0").is_err() {
        assert!(!wait_exit(&mut child).success());
        for id in ids {
            assert!(repo.get_json(id).is_ok());
        }
        assert_eq!(repo.list(None, 10).unwrap().len(), 4);
        eprintln!("loopback unavailable: verified study recovery before listener startup only");
        return;
    }
    let stderr = child.stderr.take().unwrap();
    let (send, recv) = mpsc::channel();
    std::thread::spawn(move || {
        for line in BufReader::new(stderr).lines().map_while(Result::ok) {
            if line.contains("hemo-api listening on") {
                let _ = send.send(());
                return;
            }
        }
    });
    if recv.recv_timeout(Duration::from_secs(20)).is_err() {
        let _ = child.kill();
        let _ = child.wait();
        panic!("API host did not listen");
    }
    for id in ids {
        assert!(repo.get_json(id).is_ok());
    }
    assert_eq!(repo.list(None, 10).unwrap().len(), 4);
    assert!(
        Command::new("/bin/kill")
            .args(["-TERM", &child.id().to_string()])
            .status()
            .unwrap()
            .success()
    );
    assert!(wait_exit(&mut child).success());
}
fn wait_exit(child: &mut Child) -> std::process::ExitStatus {
    let until = Instant::now() + Duration::from_secs(20);
    loop {
        if let Some(status) = child.try_wait().unwrap() {
            return status;
        }
        if Instant::now() >= until {
            child.kill().unwrap();
            let _ = child.wait();
            panic!("host did not exit");
        }
        std::thread::sleep(Duration::from_millis(20));
    }
}
#[test]
fn api_host_requires_opt_in_then_recovers_pair_before_listening() {
    let root = tempfile::tempdir().unwrap();
    let (baseline, candidate) = common::stage(root.path());
    let mut disabled = host(root.path()).spawn().unwrap();
    assert!(!wait_exit(&mut disabled).success());
    let repo = FileDataset::open(root.path().join("dataset")).unwrap();
    assert_eq!(repo.list(None, 10).unwrap(), vec![baseline]);
    let mut invalid = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "yes")
        .spawn()
        .unwrap();
    assert!(!wait_exit(&mut invalid).success());
    let mut child = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .spawn()
        .unwrap();
    let can_bind_loopback = std::net::TcpListener::bind("127.0.0.1:0").is_ok();
    if !can_bind_loopback {
        assert!(!wait_exit(&mut child).success());
        assert!(repo.get_json(baseline).is_ok());
        assert!(repo.get_json(candidate).is_ok());
        assert_eq!(repo.list(None, 10).unwrap().len(), 2);
        eprintln!("loopback unavailable: verified pair recovery before listener startup only");
        return;
    }
    let stderr = child.stderr.take().unwrap();
    let (send, recv) = mpsc::channel();
    std::thread::spawn(move || {
        let mut seen = Vec::new();
        for line in BufReader::new(stderr).lines() {
            match line {
                Ok(line) => {
                    if line.contains("hemo-api listening on") {
                        let _ = send.send(Ok(()));
                        return;
                    }
                    seen.push(line);
                }
                Err(_) => break,
            }
        }
        let _ = send.send(Err(seen.join(" | ")));
    });
    match recv.recv_timeout(Duration::from_secs(20)) {
        Ok(Ok(())) => {}
        other => {
            let _ = child.kill();
            let _ = child.wait();
            panic!("API host did not listen: {other:?}");
        }
    }
    assert!(repo.get_json(baseline).is_ok());
    assert!(repo.get_json(candidate).is_ok());
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    assert!(
        Command::new("/bin/kill")
            .args(["-TERM", &child.id().to_string()])
            .status()
            .unwrap()
            .success()
    );
    assert!(wait_exit(&mut child).success());
}
