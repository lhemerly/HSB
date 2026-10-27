//! Private, replaceable de-identified checkpoints. Public cases remain immutable.
use crate::{DatasetRepository, DeidentifiedCase, FileDataset, Receipt, StoreError};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File, OpenOptions},
    io::Write,
    path::Path,
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
};
use uuid::Uuid;

#[derive(Debug, Clone, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Checkpoint {
    checkpoint_version: u32,
    sequence: u64,
    case: DeidentifiedCase,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CheckpointReceipt {
    pub sequence: u64,
    /// Hash/length of the canonical public case bytes, excluding the envelope.
    pub case: Receipt,
}
impl Checkpoint {
    pub fn new(case: DeidentifiedCase) -> Self {
        Self {
            checkpoint_version: 1,
            sequence: 0,
            case,
        }
    }
    pub fn next(&self, case: DeidentifiedCase) -> Result<Self, StoreError> {
        Ok(Self {
            checkpoint_version: 1,
            sequence: self.sequence.checked_add(1).ok_or(StoreError::SizeLimit)?,
            case: case.with_identity_of(&self.case),
        })
    }
    pub fn case(&self) -> &DeidentifiedCase {
        &self.case
    }
    pub fn sequence(&self) -> u64 {
        self.sequence
    }
    pub fn receipt(&self) -> Result<CheckpointReceipt, StoreError> {
        let bytes = serde_json::to_vec(&self.case)?;
        Ok(CheckpointReceipt {
            sequence: self.sequence,
            case: Receipt {
                case_id: self.case.id(),
                sha256: format!("{:x}", Sha256::digest(&bytes)),
                bytes: bytes.len(),
            },
        })
    }
    fn recover(bytes: &[u8]) -> Result<Self, StoreError> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Stored {
            checkpoint_version: u32,
            sequence: u64,
            case: Box<serde_json::value::RawValue>,
        }
        let stored: Stored =
            serde_json::from_slice(bytes).map_err(|_| StoreError::InvalidRecord)?;
        if stored.checkpoint_version != 1 {
            return Err(StoreError::InvalidRecord);
        }
        Ok(Self {
            checkpoint_version: 1,
            sequence: stored.sequence,
            case: DeidentifiedCase::recover(stored.case.get().as_bytes())?,
        })
    }
}
/// One trusted registry owns this store. Save is atomic, durable, and compares
/// the last acknowledged receipt. An identical retry must resync after an
/// uncertain prior effect; stale/different writes must never replace newer data.
/// Host exclusivity must last through recovery and live service operation.
pub trait CheckpointStore: Send + Sync {
    /// Claim one registry inside this host, in addition to cross-process host
    /// exclusivity. Sharing the Arc must not permit another recovery manager
    /// to publish a still-active registry's checkpoints.
    fn claim_registry(&self) -> Result<CheckpointLease, StoreError>;
    fn save(
        &self,
        checkpoint: &Checkpoint,
        previous: Option<&CheckpointReceipt>,
    ) -> Result<CheckpointReceipt, StoreError>;
    fn load(&self, case_id: Uuid) -> Result<Checkpoint, StoreError>;
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError>;
    fn complete(&self, case_id: Uuid) -> Result<(), StoreError>;
}
#[derive(Default)]
pub struct CheckpointOwnership(Arc<AtomicBool>);
impl CheckpointOwnership {
    pub fn claim(&self) -> Result<CheckpointLease, StoreError> {
        self.0
            .compare_exchange(false, true, Ordering::AcqRel, Ordering::Acquire)
            .map_err(|_| StoreError::Busy)?;
        Ok(CheckpointLease(self.0.clone()))
    }
}
pub struct CheckpointLease(Arc<AtomicBool>);
impl Drop for CheckpointLease {
    fn drop(&mut self) {
        self.0.store(false, Ordering::Release);
    }
}
pub fn checkpoint_verified(
    store: &dyn CheckpointStore,
    checkpoint: &Checkpoint,
    previous: Option<&CheckpointReceipt>,
) -> Result<CheckpointReceipt, StoreError> {
    let expected = checkpoint.receipt()?;
    let receipt = store.save(checkpoint, previous)?;
    if receipt != expected
        || serde_json::to_vec(&store.load(checkpoint.case.id())?)?
            != serde_json::to_vec(checkpoint)?
    {
        return Err(StoreError::InvalidReceipt);
    }
    Ok(receipt)
}
/// Uses an OS advisory lock, retained until drop; process death releases it.
/// All participating hosts must use the same checkpoint directory. The lease
/// file contains no identities and must not be manually removed while in use.
pub struct FileCheckpoints {
    files: FileDataset,
    _lease: File,
    updates: Mutex<()>,
    registry_owner: CheckpointOwnership,
}
impl FileCheckpoints {
    pub fn open(directory: impl AsRef<Path>) -> Result<Self, StoreError> {
        let files = FileDataset::open(directory)?;
        let mut options = OpenOptions::new();
        options.create(true).truncate(false).read(true).write(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let lease = options.open(files.directory.join(".lease"))?;
        fs2::FileExt::try_lock_exclusive(&lease).map_err(|e| {
            if e.kind() == std::io::ErrorKind::WouldBlock {
                StoreError::Busy
            } else {
                e.into()
            }
        })?;
        // The exclusive lease makes these abandoned unpublished writes safe
        // to remove. Never sweep temporary files in a live unleased store.
        for entry in fs::read_dir(&files.directory)? {
            let entry = entry?;
            let name = entry.file_name();
            if entry.file_type()?.is_file()
                && name
                    .to_str()
                    .and_then(|s| s.strip_prefix('.'))
                    .and_then(|s| s.strip_suffix(".tmp"))
                    .and_then(|s| Uuid::parse_str(s).ok())
                    .is_some_and(|id| id.get_version_num() == 4)
            {
                fs::remove_file(entry.path())?;
            }
        }
        let store = Self {
            files,
            _lease: lease,
            updates: Mutex::new(()),
            registry_owner: CheckpointOwnership::default(),
        };
        store.sync_directory()?;
        Ok(store)
    }
    fn sync_directory(&self) -> Result<(), StoreError> {
        #[cfg(unix)]
        File::open(&self.files.directory)?.sync_all()?;
        Ok(())
    }
}
impl CheckpointStore for FileCheckpoints {
    fn claim_registry(&self) -> Result<CheckpointLease, StoreError> {
        self.registry_owner.claim()
    }
    fn save(
        &self,
        checkpoint: &Checkpoint,
        previous: Option<&CheckpointReceipt>,
    ) -> Result<CheckpointReceipt, StoreError> {
        let _guard = self.updates.lock().map_err(|_| StoreError::Conflict)?;
        let bytes = serde_json::to_vec(checkpoint)?;
        if bytes.len() as u64 > crate::store::MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        let destination = self.files.record_path(checkpoint.case.id());
        match self.load(checkpoint.case.id()) {
            Ok(current) => {
                if serde_json::to_vec(&current)? == bytes {
                    // Readback alone cannot repair a failed fsync. Repeat the
                    // durability steps before acknowledging this exact retry.
                    OpenOptions::new()
                        .read(true)
                        .write(true)
                        .open(&destination)?
                        .sync_all()?;
                    self.sync_directory()?;
                    return checkpoint.receipt();
                }
                if previous != Some(&current.receipt()?)
                    || current.sequence.checked_add(1) != Some(checkpoint.sequence)
                {
                    return Err(StoreError::Conflict);
                }
            }
            Err(StoreError::NotFound) if previous.is_none() && checkpoint.sequence == 0 => {}
            Err(StoreError::NotFound) => return Err(StoreError::Conflict),
            Err(e) => return Err(e),
        }
        let temporary = self
            .files
            .directory
            .join(format!(".{}.tmp", Uuid::new_v4()));
        let mut options = OpenOptions::new();
        options.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let mut file = options.open(&temporary)?;
        let result = (|| {
            file.write_all(&bytes)?;
            file.sync_all()?;
            drop(file);
            fs::rename(&temporary, &destination)?;
            self.sync_directory()?;
            checkpoint.receipt()
        })();
        let _ = fs::remove_file(temporary);
        result
    }
    fn load(&self, id: Uuid) -> Result<Checkpoint, StoreError> {
        let checkpoint = Checkpoint::recover(&self.files.read_raw_json(id)?)?;
        if checkpoint.case.id() != id {
            return Err(StoreError::InvalidRecord);
        }
        Ok(checkpoint)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.files.list(after, limit)
    }
    fn complete(&self, id: Uuid) -> Result<(), StoreError> {
        let _guard = self.updates.lock().map_err(|_| StoreError::Conflict)?;
        match fs::remove_file(self.files.record_path(id)) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
        self.sync_directory()
    }
}
