//! Host-configured executable contract. The local network namespace is
//! mandatory and no fallback attempts to contact a service or download weights.
use super::{Diagnostic, Work, canceled};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::AtomicBool;
use std::time::{Duration, Instant};

fn unavailable() -> Diagnostic {
    Diagnostic::new(
        "worker_unavailable",
        "Configure an installed local segmentation worker, model and usable network-isolated bubblewrap runtime",
    )
}
fn configured(name: &str) -> Work<PathBuf> {
    let path = PathBuf::from(std::env::var_os(name).ok_or_else(unavailable)?);
    if !path.is_absolute() || !path.exists() {
        return Err(unavailable());
    }
    Ok(path)
}

pub(super) fn segment(source: &Path, uid: &str, dir: &Path, stop: &AtomicBool) -> Work<()> {
    let worker = configured("HEMO_SEGMENTATION_WORKER")?;
    let model = configured("HEMO_SEGMENTATION_MODEL")?;
    let interpreter = if std::env::var_os("HEMO_SEGMENTATION_PYTHON").is_some() {
        Some(configured("HEMO_SEGMENTATION_PYTHON")?)
    } else {
        None
    };
    if !worker.is_file() {
        return Err(unavailable());
    }
    let out = dir.join("worker");
    std::fs::create_dir(&out)
        .map_err(|_| Diagnostic::new("storage_unavailable", "Could not stage worker output"))?;
    let out = out.canonicalize().map_err(|_| unavailable())?;
    let mut cmd = Command::new("/usr/bin/bwrap");
    cmd.env_clear()
        .env("PATH", "/usr/bin:/bin")
        .env("HOME", "/tmp")
        .env("TMPDIR", "/tmp")
        .env("HF_HUB_OFFLINE", "1")
        .env("TRANSFORMERS_OFFLINE", "1")
        .args([
            "--die-with-parent",
            "--new-session",
            "--unshare-net",
            "--unshare-pid",
            "--unshare-ipc",
            "--ro-bind",
            "/",
            "/",
            "--proc",
            "/proc",
            "--dev",
            "/dev",
            "--tmpfs",
            "/tmp",
            "--tmpfs",
            "/run",
        ]);
    // Make explicitly configured temporary inputs visible within private /tmp.
    for path in [
        Some(source),
        Some(model.as_path()),
        Some(worker.as_path()),
        interpreter.as_deref(),
    ]
    .into_iter()
    .flatten()
    {
        if path.starts_with("/tmp") {
            cmd.arg("--ro-bind").arg(path).arg(path);
        }
    }
    cmd.arg("--bind")
        .arg(&out)
        .arg(&out)
        .arg("--chdir")
        .arg(&out)
        .args([
            "--",
            "/bin/sh",
            "-c",
            "printf started > .adapter-started && exec \"$@\"",
            "heart-worker",
            "/usr/bin/prlimit",
            "--fsize=536870912",
            "--as=25769803776",
            "--cpu=14400",
            "--",
        ]);
    if let Some(python) = interpreter {
        cmd.arg(python);
    }
    cmd.arg(&worker)
        .arg("--dicom-dir")
        .arg(source)
        .arg("--series-uid")
        .arg(uid)
        .arg("--model")
        .arg(&model)
        .arg("--output-dir")
        .arg(&out)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null());
    let mut child = cmd.spawn().map_err(|_| unavailable())?;
    let clock = Instant::now();
    loop {
        if let Some(exit) = child.try_wait().map_err(|_| unavailable())? {
            if exit.success() {
                return Ok(());
            }
            if !out.join(".adapter-started").is_file() || matches!(exit.code(), Some(126 | 127)) {
                return Err(unavailable());
            }
            if exit.code() == Some(20) {
                return Err(Diagnostic::new(
                    "heart_not_detected",
                    "The offline worker reported no foreground cardiac labels for this series",
                ));
            }
            return Err(Diagnostic::new(
                "worker_failed",
                "Configured offline segmentation process failed",
            ));
        }
        let interrupted = canceled(stop).and_then(|()| {
            if clock.elapsed() > Duration::from_secs(1800) {
                Err(Diagnostic::new(
                    "worker_timeout",
                    "Offline worker exceeded its 30 minute deadline",
                ))
            } else {
                Ok(())
            }
        });
        if interrupted.is_err() {
            let _ = child.kill();
            let _ = child.wait();
            return interrupted;
        }
        std::thread::sleep(Duration::from_millis(100));
    }
}
