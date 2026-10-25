//! Local synthetic expiry -> uncertain write -> restart -> exact retry.
#[path = "../tests/common/mod.rs"]
mod common;
use common::*;
use hemo_dataset::*;
use hemo_lifecycle::*;
use serde_json::json;
use std::{
    path::PathBuf,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Duration,
};
use uuid::Uuid;

struct AfterEffectFailure {
    inner: FileDataset,
    fail: AtomicBool,
}
impl DatasetRepository for AfterEffectFailure {
    fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
        let receipt = self.inner.put(case)?;
        if self.fail.swap(false, Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::TimedOut).into());
        }
        Ok(receipt)
    }
    fn get_json(&self, id: Uuid) -> std::result::Result<Vec<u8>, StoreError> {
        self.inner.get_json(id)
    }
    fn list(&self, a: Option<Uuid>, n: usize) -> std::result::Result<Vec<Uuid>, StoreError> {
        self.inner.list(a, n)
    }
}
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 1 {
        return Err("usage: session_workflow <new-output-directory>".into());
    }
    let directory = PathBuf::from(&args[0]);
    if directory.exists() {
        return Err("output directory must not already exist".into());
    }
    let repository = Arc::new(AfterEffectFailure {
        inner: FileDataset::open(directory.join("dataset"))?,
        fail: AtomicBool::new(true),
    });
    let outbox = Arc::new(FileOutbox::open(directory.join("outbox"))?);
    let clock = Arc::new(ManualClock::default());
    let settings = SessionOptions {
        idle_ttl: Duration::from_millis(10),
        ..Default::default()
    };
    let registry = SessionRegistry::new(
        repository.clone(),
        outbox.clone(),
        Arc::new(hemo_dataset::FileCheckpoints::open(
            directory.join("checkpoints"),
        )?),
        clock.clone(),
        settings,
    )?;
    let owner = OwnerId::default();
    let session = registry.insert(owner, twin(), context())?;
    let completed = registry
        .prepare_simulation(session, owner)?
        .execute(request());
    let simulation = registry.commit_simulation(completed)?;
    clock.set_ms(10);
    let status = registry.sweep()?.pop().ok_or("expiry did not run")?;
    let case_id = match status.state {
        SessionState::Closing {
            case_id: Some(id),
            staged: true,
            last_failure: Some(PublicationFailure::Publish),
            ..
        } => id,
        _ => return Err("expected uncertain publication".into()),
    };
    let exact_before = repository.get_json(case_id)?;
    drop(registry);
    drop(outbox);
    drop(repository);
    let reopened = Arc::new(FileDataset::open(directory.join("dataset"))?);
    let outbox = Arc::new(FileOutbox::open(directory.join("outbox"))?);
    let restarted = SessionRegistry::new(
        reopened.clone(),
        outbox.clone(),
        Arc::new(hemo_dataset::FileCheckpoints::open(
            directory.join("checkpoints"),
        )?),
        clock,
        settings,
    )?;
    let mut results = restarted.recover_pending(None, 100)?;
    if results.len() != 1 {
        return Err("expected one recovered case".into());
    }
    let outcome = results.remove(0);
    let receipt = outcome.receipt.ok_or("recovery failed")?;
    let stored = reopened.get_json(receipt.case_id)?;
    if stored != exact_before
        || receipt.case_id != case_id
        || session == case_id
        || reopened.list(None, 100)?.len() != 1
        || !outbox.list(None, 100)?.is_empty()
    {
        return Err("reconciliation invariant failed".into());
    }
    let text = String::from_utf8(stored.clone())?;
    if text.contains(&session.to_string()) || text.contains(&owner.as_uuid().to_string()) {
        return Err("session identity leaked into dataset".into());
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"hemo-session-workflow-v1","data_kind":"synthetic","external_publication":false,
            "policy":hemo_dataset::policy::current_policy(),"close_was_pending":true,"recovered_after_registry_restart":true,
            "identical_case_bytes_after_retry":true,"case_id_differs_from_session":true,"outbox_entries_after_recovery":0,
            "dataset_records":1,"receipt":receipt,"simulation_steps":simulation.accepted_steps,
            "case":serde_json::from_slice::<serde_json::Value>(&stored)?,
            "limitations":["Local file dataset, not a deployed public API.","Synthetic context and prescribed vessel boundaries; no patient calibration.","Only the last completed run for the active anatomy revision is projected.","Observation-window means are not claimed to be cardiac cycle means or FFR.","Sessions lost before durable close staging are not recovered."]
        }))?
    );
    Ok(())
}
