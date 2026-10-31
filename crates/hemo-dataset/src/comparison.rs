//! Durable private journal of pairs of already de-identified cases.
//!
//! The public dataset still contains individual schema-2 cases. A journaled
//! pair can be retried after either public write succeeds without its reply.
use crate::store::{MAX_RECORD_BYTES, TemporaryPath};
use crate::{
    DatasetRepository, DeidentifiedCase, FileDataset, Receipt, StoreError, publish_verified,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File, OpenOptions},
    io::Write,
    path::Path,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use uuid::Uuid;

/// Constructed only from two separately de-identified cases. The pair ID is a
/// fresh random UUID, unrelated to source session and anatomy identifiers.
#[derive(Debug, Clone, Serialize)]
#[serde(deny_unknown_fields)]
pub struct DeidentifiedPair {
    version: u32,
    pair_id: Uuid,
    baseline: DeidentifiedCase,
    candidate: DeidentifiedCase,
}
impl DeidentifiedPair {
    pub fn new(
        baseline: DeidentifiedCase,
        candidate: DeidentifiedCase,
    ) -> Result<Self, StoreError> {
        if baseline.id() == candidate.id() {
            return Err(StoreError::InvalidRecord);
        }
        Ok(Self {
            version: 1,
            pair_id: Uuid::new_v4(),
            baseline,
            candidate,
        })
    }
    pub fn id(&self) -> Uuid {
        self.pair_id
    }
    pub fn baseline(&self) -> &DeidentifiedCase {
        &self.baseline
    }
    pub fn candidate(&self) -> &DeidentifiedCase {
        &self.candidate
    }
    pub(crate) fn recover(bytes: &[u8]) -> Result<Self, StoreError> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Stored {
            version: u32,
            pair_id: Uuid,
            baseline: Box<serde_json::value::RawValue>,
            candidate: Box<serde_json::value::RawValue>,
        }
        let value: Stored = serde_json::from_slice(bytes).map_err(|_| StoreError::InvalidRecord)?;
        if value.version != 1 || value.pair_id.get_version_num() != 4 {
            return Err(StoreError::InvalidRecord);
        }
        let baseline = DeidentifiedCase::recover(value.baseline.get().as_bytes())?;
        let candidate = DeidentifiedCase::recover(value.candidate.get().as_bytes())?;
        if baseline.id() == candidate.id() {
            return Err(StoreError::InvalidRecord);
        }
        Ok(Self {
            version: value.version,
            pair_id: value.pair_id,
            baseline,
            candidate,
        })
    }
    fn bytes_and_receipt(&self) -> Result<(Vec<u8>, PairReceipt), StoreError> {
        let bytes = serde_json::to_vec(self)?;
        if bytes.len() as u64 > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        let receipt = PairReceipt {
            pair_id: self.pair_id,
            sha256: format!("{:x}", Sha256::digest(&bytes)),
            bytes: bytes.len(),
        };
        Ok((bytes, receipt))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct PairReceipt {
    pub pair_id: Uuid,
    pub sha256: String,
    pub bytes: usize,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct PublishedPairReceipt {
    pub pair: PairReceipt,
    pub baseline: Receipt,
    pub candidate: Receipt,
}

/// Private storage must atomically and durably stage the complete immutable pair.
/// Identical retries are idempotent; a changed value with the same ID conflicts.
/// In-process single-coordinator ownership, in addition to any host lock.
#[derive(Default)]
pub struct PairJournalOwnership(Arc<AtomicBool>);
impl PairJournalOwnership {
    pub fn claim(&self) -> Result<PairJournalLease, StoreError> {
        self.0
            .compare_exchange(false, true, Ordering::AcqRel, Ordering::Acquire)
            .map_err(|_| StoreError::Busy)?;
        Ok(PairJournalLease(self.0.clone()))
    }
}
pub struct PairJournalLease(Arc<AtomicBool>);
impl Drop for PairJournalLease {
    fn drop(&mut self) {
        self.0.store(false, Ordering::Release);
    }
}

pub trait PairJournal: Send + Sync {
    /// All writers sharing a journal must respect this in-process lease.
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError>;
    fn stage(&self, pair: &DeidentifiedPair) -> Result<PairReceipt, StoreError>;
    fn load(&self, id: Uuid) -> Result<DeidentifiedPair, StoreError>;
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError>;
}

pub fn stage_pair_verified(
    journal: &dyn PairJournal,
    pair: &DeidentifiedPair,
) -> Result<PairReceipt, StoreError> {
    let (bytes, expected) = pair.bytes_and_receipt()?;
    let receipt = journal.stage(pair)?;
    let loaded = journal.load(pair.id())?;
    if receipt != expected || loaded.bytes_and_receipt()?.0 != bytes {
        return Err(StoreError::InvalidReceipt);
    }
    Ok(receipt)
}

/// Stage both cases first, then publish and verify each separately. A failure
/// can follow any write; callers retry the same pair or recover it by ID.
/// A first published case can be visible before the second is published.
pub fn publish_pair(
    journal: &dyn PairJournal,
    dataset: &dyn DatasetRepository,
    pair: &DeidentifiedPair,
) -> Result<PublishedPairReceipt, StoreError> {
    let receipt = stage_pair_verified(journal, pair)?;
    let baseline = publish_verified(dataset, pair.baseline())?;
    let candidate = publish_verified(dataset, pair.candidate())?;
    Ok(PublishedPairReceipt {
        pair: receipt,
        baseline,
        candidate,
    })
}

/// Reconcile one journaled pair. The journal remains as a private durable
/// association after success; listing and recovery are explicitly paginated.
pub fn recover_pair(
    journal: &dyn PairJournal,
    dataset: &dyn DatasetRepository,
    id: Uuid,
) -> Result<PublishedPairReceipt, StoreError> {
    let pair = journal.load(id)?;
    if pair.id() != id {
        return Err(StoreError::InvalidRecord);
    }
    publish_pair(journal, dataset, &pair)
}

/// Exclusive host ownership protects staging and abandoned-temp cleanup. Keep
/// this private journal directory separate from all publicly served datasets.
pub struct FilePairJournal {
    files: FileDataset,
    _lease: File,
    owner: PairJournalOwnership,
}
impl FilePairJournal {
    pub fn open(directory: impl AsRef<Path>) -> Result<Self, StoreError> {
        let files = FileDataset::open(directory)?;
        let mut options = OpenOptions::new();
        options.create(true).truncate(false).read(true).write(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options
                .mode(0o600)
                .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
        }
        let lease = options.open(files.directory.join(".lease"))?;
        if !lease.metadata()?.file_type().is_file() {
            return Err(StoreError::Conflict);
        }
        fs2::FileExt::try_lock_exclusive(&lease).map_err(|e| {
            if e.kind() == std::io::ErrorKind::WouldBlock {
                StoreError::Busy
            } else {
                e.into()
            }
        })?;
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
        #[cfg(unix)]
        File::open(&files.directory)?.sync_all()?;
        Ok(Self {
            files,
            _lease: lease,
            owner: PairJournalOwnership::default(),
        })
    }

    /// Shared immutable private-record mechanics for pair and study journals.
    pub(crate) fn stage_bytes(&self, id: Uuid, bytes: &[u8]) -> Result<(), StoreError> {
        if bytes.len() as u64 > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        let temporary = self
            .files
            .directory
            .join(format!(".{}.tmp", Uuid::new_v4()));
        let mut options = OpenOptions::new();
        options.create_new(true).write(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let mut file = options.open(&temporary)?;
        let _cleanup = TemporaryPath(temporary.clone());
        file.write_all(bytes)?;
        file.sync_all()?;
        drop(file);
        match fs::hard_link(&temporary, self.files.record_path(id)) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if self.files.read_raw_json(id)? != bytes {
                    return Err(StoreError::Conflict);
                }
            }
            Err(e) => return Err(e.into()),
        }
        fs::remove_file(&temporary)?;
        #[cfg(unix)]
        File::open(&self.files.directory)?.sync_all()?;
        Ok(())
    }

    pub(crate) fn load_bytes(&self, id: Uuid) -> Result<Vec<u8>, StoreError> {
        self.files.read_raw_json(id)
    }
}
impl PairJournal for FilePairJournal {
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError> {
        self.owner.claim()
    }
    fn stage(&self, pair: &DeidentifiedPair) -> Result<PairReceipt, StoreError> {
        let (bytes, receipt) = pair.bytes_and_receipt()?;
        self.stage_bytes(pair.id(), &bytes)?;
        Ok(receipt)
    }
    fn load(&self, id: Uuid) -> Result<DeidentifiedPair, StoreError> {
        let pair = DeidentifiedPair::recover(&self.files.read_raw_json(id)?)?;
        if pair.id() != id {
            return Err(StoreError::InvalidRecord);
        }
        Ok(pair)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        if limit == 0 || limit > 1000 {
            return Err(StoreError::SizeLimit);
        }
        let mut ids = std::collections::BTreeSet::new();
        for entry in fs::read_dir(&self.files.directory)? {
            let entry = entry?;
            let name = entry.file_name();
            let Some(id) = name
                .to_str()
                .and_then(|s| s.strip_suffix(".json"))
                .and_then(|s| Uuid::parse_str(s).ok())
            else {
                continue;
            };
            // Never hide a journaled identity merely because its file became
            // a symlink, directory or other nonregular object.
            if !entry.file_type()?.is_file() {
                return Err(StoreError::Conflict);
            }
            if after.is_none_or(|cursor| id > cursor) {
                ids.insert(id);
                if ids.len() > limit {
                    ids.pop_last();
                }
            }
        }
        Ok(ids.into_iter().collect())
    }
}
