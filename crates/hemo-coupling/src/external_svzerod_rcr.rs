//! Experimental, process-isolated, transactional svZeroDSolver RCR boundary.
//! This is not connected to the FSI runner, a security sandbox, or clinical use.
use hemo_core::{Error, Result};
use sha2::{Digest, Sha256};
use std::{
    io::{BufRead, BufReader, Read, Write},
    path::Path,
    process::{Child, ChildStdin, Command, Stdio},
    sync::mpsc::{self, Receiver},
    thread::{self, JoinHandle},
    time::Duration,
};

const MAX_ARTIFACT_BYTES: u64 = 64 * 1024 * 1024;
const MAX_RESPONSE_BYTES: u64 = 1025;

/// RCR parameters in SI units, supplied by the caller and not calibrated here.
#[derive(Debug, Clone, Copy)]
pub struct Parameters {
    pub proximal_pa_s_per_m3: f64,
    pub distal_pa_s_per_m3: f64,
    pub compliance_m3_per_pa: f64,
    pub distal_pressure_pa: f64,
}

/// Initial state in SI units. The initial flow derivative fixes the native
/// generalized-alpha derivative state at the first window.
#[derive(Debug, Clone, Copy)]
pub struct Initial {
    pub time_seconds: f64,
    pub capacitor_pressure_pa: f64,
    pub flow_m3_s: f64,
    pub flow_rate_m3_s2: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Endpoint {
    pub time_seconds: f64,
    /// Positive flow enters the external RCR.
    pub flow_m3_s: f64,
    pub pressure_pa: f64,
    pub capacitor_pressure_pa: f64,
}

/// Hashes are caller-supplied SHA-256 values for the worker and shared library.
/// Matching hashes establish identity, not trust or source provenance.
#[derive(Debug, Clone, Copy)]
pub struct ArtifactHashes {
    pub worker_sha256: [u8; 32],
    pub library_sha256: [u8; 32],
}

fn verify_artifact(path: &Path, expected: &[u8; 32]) -> Result<()> {
    let mut file =
        std::fs::File::open(path).map_err(|_| Error::InvalidInput("external artifact"))?;
    let metadata = file
        .metadata()
        .map_err(|_| Error::InvalidInput("external artifact"))?;
    if !metadata.is_file() || metadata.len() == 0 || metadata.len() > MAX_ARTIFACT_BYTES {
        return Err(Error::ResourceLimit("external artifact size"));
    }
    let mut hash = Sha256::new();
    let mut total = 0_u64;
    let mut buffer = [0_u8; 8192];
    loop {
        let count = file
            .read(&mut buffer)
            .map_err(|_| Error::InvalidInput("external artifact"))?;
        if count == 0 {
            break;
        }
        total += count as u64;
        if total > MAX_ARTIFACT_BYTES {
            return Err(Error::ResourceLimit("external artifact size"));
        }
        hash.update(&buffer[..count]);
    }
    if hash.finalize().as_slice() != expected {
        return Err(Error::InvalidInput("external artifact hash"));
    }
    Ok(())
}

fn parse_endpoint(line: &str, prefix: &str) -> Result<Endpoint> {
    let mut words = line.split_ascii_whitespace();
    if words.next() != Some(prefix) {
        return Err(Error::Numerical("external protocol"));
    }
    let mut next = || -> Result<f64> {
        let value = words
            .next()
            .ok_or(Error::Numerical("external protocol"))?
            .parse::<f64>()
            .map_err(|_| Error::Numerical("external protocol"))?;
        if !value.is_finite() {
            return Err(Error::Numerical("external nonfinite output"));
        }
        Ok(value)
    };
    let endpoint = Endpoint {
        time_seconds: next()?,
        flow_m3_s: next()?,
        pressure_pa: next()?,
        capacitor_pressure_pa: next()?,
    };
    if words.next().is_some() {
        return Err(Error::Numerical("external protocol"));
    }
    Ok(endpoint)
}

/// Owns one worker process. Dropping it terminates the external solver.
pub struct ExternalRcr {
    child: Child,
    stdin: ChildStdin,
    responses: Option<Receiver<std::io::Result<String>>>,
    reader: Option<JoinHandle<()>>,
    timeout: Duration,
    endpoint: Endpoint,
    proximal_resistance: f64,
    samples_per_window: usize,
    poisoned: bool,
}

impl ExternalRcr {
    pub fn spawn(
        worker: &Path,
        library: &Path,
        hashes: ArtifactHashes,
        parameters: Parameters,
        initial: Initial,
        samples_per_window: usize,
        timeout: Duration,
    ) -> Result<Self> {
        if !parameters.proximal_pa_s_per_m3.is_finite()
            || parameters.proximal_pa_s_per_m3 <= 0.
            || !parameters.distal_pa_s_per_m3.is_finite()
            || parameters.distal_pa_s_per_m3 <= 0.
            || !parameters.compliance_m3_per_pa.is_finite()
            || parameters.compliance_m3_per_pa <= 0.
            || !parameters.distal_pressure_pa.is_finite()
            || !initial.time_seconds.is_finite()
            || initial.time_seconds < 0.
            || !initial.capacitor_pressure_pa.is_finite()
            || !initial.flow_m3_s.is_finite()
            || !initial.flow_rate_m3_s2.is_finite()
            || !(2..=4096).contains(&samples_per_window)
            || timeout.is_zero()
            || timeout > Duration::from_secs(30)
        {
            return Err(Error::InvalidInput("external RCR setup"));
        }
        let expected_pressure =
            initial.capacitor_pressure_pa + parameters.proximal_pa_s_per_m3 * initial.flow_m3_s;
        let capacitor_rate = (initial.flow_m3_s
            - (initial.capacitor_pressure_pa - parameters.distal_pressure_pa)
                / parameters.distal_pa_s_per_m3)
            / parameters.compliance_m3_per_pa;
        if !expected_pressure.is_finite()
            || !capacitor_rate.is_finite()
            || !(capacitor_rate + parameters.proximal_pa_s_per_m3 * initial.flow_rate_m3_s2)
                .is_finite()
        {
            return Err(Error::InvalidInput("external RCR initial state overflow"));
        }
        let worker = worker
            .canonicalize()
            .map_err(|_| Error::InvalidInput("external worker path"))?;
        let library = library
            .canonicalize()
            .map_err(|_| Error::InvalidInput("external library path"))?;
        verify_artifact(&worker, &hashes.worker_sha256)?;
        verify_artifact(&library, &hashes.library_sha256)?;
        let mut child = Command::new(worker)
            .arg(library)
            .args(
                [
                    parameters.proximal_pa_s_per_m3,
                    parameters.distal_pa_s_per_m3,
                    parameters.compliance_m3_per_pa,
                    parameters.distal_pressure_pa,
                    initial.capacitor_pressure_pa,
                    initial.flow_m3_s,
                    initial.flow_rate_m3_s2,
                    initial.time_seconds,
                ]
                .map(|v| format!("{v:.17e}")),
            )
            .arg(samples_per_window.to_string())
            .env_clear()
            .env("LC_ALL", "C")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|_| Error::Numerical("external worker launch"))?;
        let (Some(stdin), Some(stdout)) = (child.stdin.take(), child.stdout.take()) else {
            let _ = child.kill();
            let _ = child.wait();
            return Err(Error::Numerical("external worker pipes"));
        };
        let (send, responses) = mpsc::sync_channel(1);
        let reader = thread::spawn(move || {
            let mut reader = BufReader::new(stdout);
            loop {
                let mut bytes = Vec::new();
                let result = (&mut reader)
                    .take(MAX_RESPONSE_BYTES)
                    .read_until(b'\n', &mut bytes)
                    .and_then(|count| {
                        if count == 0
                            || count >= MAX_RESPONSE_BYTES as usize
                            || bytes.last() != Some(&b'\n')
                        {
                            return Err(std::io::Error::other("invalid response length"));
                        }
                        String::from_utf8(bytes).map_err(std::io::Error::other)
                    });
                let failed = result.is_err();
                if send.send(result).is_err() || failed {
                    break;
                }
            }
        });
        let mut result = Self {
            child,
            stdin,
            responses: Some(responses),
            reader: Some(reader),
            timeout,
            endpoint: Endpoint {
                time_seconds: 0.,
                flow_m3_s: 0.,
                pressure_pa: 0.,
                capacitor_pressure_pa: 0.,
            },
            proximal_resistance: parameters.proximal_pa_s_per_m3,
            samples_per_window,
            poisoned: false,
        };
        let line = result.receive()?;
        let endpoint = parse_endpoint(&line, "READY").inspect_err(|_| result.poison())?;
        if !expected_pressure.is_finite()
            || endpoint.time_seconds != initial.time_seconds
            || endpoint.flow_m3_s != initial.flow_m3_s
            || endpoint.capacitor_pressure_pa != initial.capacitor_pressure_pa
            || (endpoint.pressure_pa - expected_pressure).abs()
                > 1e-12 * expected_pressure.abs().max(1.)
        {
            result.poison();
            return Err(Error::Numerical("external initial state"));
        }
        result.endpoint = endpoint;
        Ok(result)
    }

    pub fn endpoint(&self) -> Endpoint {
        self.endpoint
    }

    fn poison(&mut self) {
        self.poisoned = true;
        let _ = self.child.kill();
    }

    fn receive(&mut self) -> Result<String> {
        if self.poisoned {
            return Err(Error::Numerical("external worker unavailable"));
        }
        match self
            .responses
            .as_ref()
            .ok_or(Error::Numerical("external worker unavailable"))?
            .recv_timeout(self.timeout)
        {
            Ok(Ok(line)) => Ok(line),
            _ => {
                self.poison();
                Err(Error::Numerical("external worker response"))
            }
        }
    }

    fn send(&mut self, request: &str) -> Result<String> {
        if self.poisoned {
            return Err(Error::Numerical("external worker unavailable"));
        }
        if writeln!(self.stdin, "{request}")
            .and_then(|()| self.stdin.flush())
            .is_err()
        {
            self.poison();
            return Err(Error::Numerical("external worker request"));
        }
        self.receive()
    }

    fn expect_ok(&mut self, request: &str) -> Result<()> {
        let reply = self.send(request)?;
        if reply.trim_end() != "OK" {
            self.poison();
            return Err(Error::Numerical("external protocol"));
        }
        Ok(())
    }

    /// Evaluate a linear-flow window without committing the previous state.
    pub fn trial(&mut self, dt_seconds: f64, end_flow_m3_s: f64) -> Result<Trial<'_>> {
        self.trial_profile(dt_seconds, None, end_flow_m3_s)
    }

    /// Evaluate a continuous two-segment linear flow with a midpoint sample.
    /// An odd number of samples aligns the midpoint with a native time step.
    pub fn trial_with_midpoint(
        &mut self,
        dt_seconds: f64,
        mid_flow_m3_s: f64,
        end_flow_m3_s: f64,
    ) -> Result<Trial<'_>> {
        if self.samples_per_window % 2 != 1 || !mid_flow_m3_s.is_finite() {
            return Err(Error::InvalidInput("external RCR midpoint grid or flow"));
        }
        self.trial_profile(dt_seconds, Some(mid_flow_m3_s), end_flow_m3_s)
    }

    fn trial_profile(
        &mut self,
        dt_seconds: f64,
        mid_flow_m3_s: Option<f64>,
        end_flow_m3_s: f64,
    ) -> Result<Trial<'_>> {
        let end_time = self.endpoint.time_seconds + dt_seconds;
        if !dt_seconds.is_finite()
            || dt_seconds <= 0.
            || !end_flow_m3_s.is_finite()
            || !end_time.is_finite()
            || end_time <= self.endpoint.time_seconds
        {
            return Err(Error::InvalidInput("external RCR trial"));
        }
        let request = if let Some(mid) = mid_flow_m3_s {
            format!("TRY3 {dt_seconds:.17e} {mid:.17e} {end_flow_m3_s:.17e}")
        } else {
            format!("TRY {dt_seconds:.17e} {end_flow_m3_s:.17e}")
        };
        let reply = self.send(&request)?;
        let candidate = parse_endpoint(&reply, "TRIAL").inspect_err(|_| self.poison())?;
        let flow_scale = end_flow_m3_s
            .abs()
            .max(self.endpoint.flow_m3_s.abs())
            .max(1e-12);
        if candidate.time_seconds != end_time {
            self.poison();
            return Err(Error::Numerical("external RCR endpoint time"));
        }
        // A zero-flow endpoint can have roundoff from pressure/resistance
        // cancellation even when the external flow condition is satisfied.
        let pressure_flow_scale = self
            .endpoint
            .pressure_pa
            .abs()
            .max(candidate.pressure_pa.abs())
            / self.proximal_resistance;
        let flow_tolerance = 1e-8 * flow_scale + 64. * f64::EPSILON * pressure_flow_scale;
        if !flow_tolerance.is_finite()
            || (candidate.flow_m3_s - end_flow_m3_s).abs() > flow_tolerance
        {
            self.poison();
            return Err(Error::Numerical("external RCR endpoint flow"));
        }
        Ok(Trial {
            owner: self,
            candidate,
            resolved: false,
        })
    }
}

impl Drop for ExternalRcr {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
        self.responses.take();
        if let Some(reader) = self.reader.take() {
            let _ = reader.join();
        }
    }
}

/// A trial borrows its owner so a second trial cannot race with it.
pub struct Trial<'a> {
    owner: &'a mut ExternalRcr,
    candidate: Endpoint,
    resolved: bool,
}
impl Trial<'_> {
    pub fn endpoint(&self) -> Endpoint {
        self.candidate
    }
    pub fn commit(mut self) -> Result<Endpoint> {
        self.resolved = true;
        self.owner.expect_ok("COMMIT")?;
        self.owner.endpoint = self.candidate;
        Ok(self.candidate)
    }
    pub fn reject(mut self) -> Result<()> {
        self.resolved = true;
        self.owner.expect_ok("REJECT")
    }
}
impl Drop for Trial<'_> {
    fn drop(&mut self) {
        if !self.resolved {
            let _ = self.owner.expect_ok("REJECT");
        }
    }
}
