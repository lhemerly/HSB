use crate::DeidentifiedCase;
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::{Path, PathBuf},
};
use thiserror::Error;
use uuid::Uuid;

pub(crate) const MAX_RECORD_BYTES: u64 = 16 * 1024 * 1024;

#[derive(Debug, Error)]
pub enum StoreError {
    // Deliberately omit paths and OS errors from public messages.
    #[error("dataset persistence failed")]
    Io(#[source] std::io::Error),
    #[error("dataset serialization failed")]
    Serialization(#[source] serde_json::Error),
    #[error("immutable dataset case conflicts with an existing record")]
    Conflict,
    #[error("dataset record exceeds size limit")]
    SizeLimit,
    #[error("dataset case not found")]
    NotFound,
    #[error("invalid de-identified outbox record")]
    InvalidRecord,
    #[error("dataset publication receipt or stored bytes do not match")]
    InvalidReceipt,
    #[error("scientific checkpoint storage already has an active owner")]
    Busy,
}
impl From<std::io::Error> for StoreError {
    fn from(error: std::io::Error) -> Self {
        Self::Io(error)
    }
}
impl From<serde_json::Error> for StoreError {
    fn from(error: serde_json::Error) -> Self {
        Self::Serialization(error)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, schemars::JsonSchema)]
pub struct Receipt {
    pub case_id: Uuid,
    pub sha256: String,
    pub bytes: usize,
}

/// Storage never receives the raw case. Implementations must publish atomically,
/// preserve immutable case IDs and make identical retries idempotent.
pub trait DatasetRepository: Send + Sync {
    fn put(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError>;
    fn get_json(&self, case_id: Uuid) -> Result<Vec<u8>, StoreError>;
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError>;
}

/// Only de-identified cases cross this durable retry boundary. Staging and
/// deletion must be durable; completion is idempotent after an uncertain reply.
pub trait PublicationOutbox: Send + Sync {
    fn stage(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError>;
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError>;
    fn load(&self, case_id: Uuid) -> Result<DeidentifiedCase, StoreError>;
    fn complete(&self, case_id: Uuid) -> Result<(), StoreError>;
}
pub struct FileOutbox(FileDataset);
impl FileOutbox {
    pub fn open(directory: impl AsRef<Path>) -> Result<Self, StoreError> {
        Ok(Self(FileDataset::open(directory)?))
    }
}
impl PublicationOutbox for FileOutbox {
    fn stage(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError> {
        self.0.put(case)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.0.list(after, limit)
    }
    fn load(&self, case_id: Uuid) -> Result<DeidentifiedCase, StoreError> {
        let case = DeidentifiedCase::recover(&self.0.get_json(case_id)?)?;
        if case.id() != case_id {
            return Err(StoreError::InvalidRecord);
        }
        Ok(case)
    }
    fn complete(&self, case_id: Uuid) -> Result<(), StoreError> {
        match fs::remove_file(self.0.record_path(case_id)) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
        #[cfg(unix)]
        File::open(&self.0.directory)?.sync_all()?;
        Ok(())
    }
}
/// Check stored or returned bytes against the generalized case contract and
/// requested identity. This validates structure, not provenance or anonymity.
pub fn validate_public_json(case_id: Uuid, bytes: &[u8]) -> Result<(), StoreError> {
    if bytes.len() as u64 > MAX_RECORD_BYTES {
        return Err(StoreError::SizeLimit);
    }
    let case = DeidentifiedCase::recover(bytes)?;
    if case.id() != case_id {
        return Err(StoreError::InvalidRecord);
    }
    Ok(())
}

/// Retry the same case ID/bytes even when a previous put returned an error
/// after taking effect. A success also verifies the exact stored representation.
pub fn publish_verified(
    repository: &dyn DatasetRepository,
    case: &DeidentifiedCase,
) -> Result<Receipt, StoreError> {
    let bytes = serde_json::to_vec(case)?;
    let expected = Receipt {
        case_id: case.id(),
        sha256: format!("{:x}", Sha256::digest(&bytes)),
        bytes: bytes.len(),
    };
    let receipt = repository.put(case)?;
    if receipt != expected || repository.get_json(case.id())? != bytes {
        return Err(StoreError::InvalidReceipt);
    }
    Ok(receipt)
}

pub struct FileDataset {
    pub(crate) directory: PathBuf,
}
pub fn stage_verified(
    outbox: &dyn PublicationOutbox,
    case: &DeidentifiedCase,
) -> Result<Receipt, StoreError> {
    let bytes = serde_json::to_vec(case)?;
    let expected = Receipt {
        case_id: case.id(),
        sha256: format!("{:x}", Sha256::digest(&bytes)),
        bytes: bytes.len(),
    };
    let receipt = outbox.stage(case)?;
    if receipt != expected || serde_json::to_vec(&outbox.load(case.id())?)? != bytes {
        return Err(StoreError::InvalidReceipt);
    }
    Ok(receipt)
}
impl FileDataset {
    /// Open an existing dataset directory without creating or modifying it.
    pub fn open_existing(directory: impl AsRef<Path>) -> Result<Self, StoreError> {
        let directory = directory.as_ref().canonicalize()?;
        if !directory.is_dir() {
            return Err(StoreError::InvalidRecord);
        }
        Ok(Self { directory })
    }

    pub fn open(directory: impl AsRef<Path>) -> Result<Self, StoreError> {
        let absolute = std::env::current_dir()?.join(directory.as_ref());
        let mut probe = absolute.as_path();
        let mut created_levels = 0;
        while !probe.try_exists()? {
            created_levels += 1;
            probe = probe.parent().ok_or(StoreError::InvalidRecord)?;
        }
        fs::create_dir_all(directory.as_ref())?;
        let directory = directory.as_ref().canonicalize()?;
        // A synced record directory does not itself persist a newly created
        // entry in its parent. Sync each newly created level and its parent.
        #[cfg(unix)]
        for ancestor in directory.ancestors().take(created_levels + 1) {
            File::open(ancestor)?.sync_all()?;
        }
        #[cfg(not(unix))]
        let _ = created_levels;
        Ok(Self { directory })
    }
    pub(crate) fn record_path(&self, id: Uuid) -> PathBuf {
        self.directory.join(format!("{id}.json"))
    }

    // Checkpoint envelopes are a different format; their owner validates them
    // after this bounded raw read. Public repository reads validate below.
    pub(crate) fn read_raw_json(&self, case_id: Uuid) -> Result<Vec<u8>, StoreError> {
        let path = self.record_path(case_id);
        let metadata = fs::symlink_metadata(&path).map_err(|e| {
            if e.kind() == std::io::ErrorKind::NotFound {
                StoreError::NotFound
            } else {
                e.into()
            }
        })?;
        if !metadata.file_type().is_file() {
            return Err(StoreError::Conflict);
        }
        if metadata.len() > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        let file = open_record_file(&path)?;
        let mut bytes = Vec::new();
        file.take(MAX_RECORD_BYTES + 1).read_to_end(&mut bytes)?;
        if bytes.len() as u64 > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        Ok(bytes)
    }
}

fn open_record_file(path: &Path) -> Result<File, StoreError> {
    let mut options = OpenOptions::new();
    options.read(true);
    // The path may change after symlink_metadata. Refuse a final symlink
    // atomically and avoid blocking if it is replaced by a FIFO.
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    let file = options.open(path).map_err(|e| {
        if e.kind() == std::io::ErrorKind::NotFound {
            StoreError::NotFound
        } else {
            #[cfg(unix)]
            if e.raw_os_error() == Some(libc::ELOOP) {
                return StoreError::Conflict;
            }
            e.into()
        }
    })?;
    // Verify the opened object, rather than relying only on path metadata.
    let opened = file.metadata()?;
    if !opened.file_type().is_file() {
        return Err(StoreError::Conflict);
    }
    if opened.len() > MAX_RECORD_BYTES {
        return Err(StoreError::SizeLimit);
    }
    Ok(file)
}

impl DatasetRepository for FileDataset {
    fn put(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError> {
        let bytes = serde_json::to_vec(case)?;
        if bytes.len() as u64 > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        let receipt = Receipt {
            case_id: case.id(),
            sha256: format!("{:x}", Sha256::digest(&bytes)),
            bytes: bytes.len(),
        };
        let destination = self.record_path(case.id());
        let temporary = self.directory.join(format!(".{}.tmp", Uuid::new_v4()));
        let mut options = OpenOptions::new();
        options.create_new(true).write(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let mut file = options.open(&temporary)?;
        let _cleanup = TemporaryPath(temporary.clone());
        file.write_all(&bytes)?;
        file.sync_all()?;
        drop(file);
        // A hard link publishes the complete, flushed file without replacing
        // an existing case. Unlike exists()+rename(), this is race-free.
        match fs::hard_link(&temporary, &destination) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if self.read_raw_json(case.id())? != bytes {
                    return Err(StoreError::Conflict);
                }
            }
            Err(e) => return Err(e.into()),
        }
        fs::remove_file(&temporary)?;
        #[cfg(unix)]
        File::open(&self.directory)?.sync_all()?;
        Ok(receipt)
    }

    fn get_json(&self, case_id: Uuid) -> Result<Vec<u8>, StoreError> {
        let bytes = self.read_raw_json(case_id)?;
        validate_public_json(case_id, &bytes)?;
        Ok(bytes)
    }

    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        if limit == 0 || limit > 1000 {
            return Err(StoreError::SizeLimit);
        }
        let mut ids = std::collections::BTreeSet::new();
        for entry in fs::read_dir(&self.directory)? {
            let entry = entry?;
            if !entry.file_type()?.is_file() {
                continue;
            }
            let Some(name) = entry.file_name().to_str().map(str::to_owned) else {
                continue;
            };
            if let Some(id) = name
                .strip_suffix(".json")
                .and_then(|name| Uuid::parse_str(name).ok())
                && after.is_none_or(|cursor| id > cursor)
            {
                ids.insert(id);
                if ids.len() > limit {
                    ids.pop_last();
                }
            }
        }
        Ok(ids.into_iter().collect())
    }
}

pub(crate) struct TemporaryPath(pub(crate) PathBuf);
impl Drop for TemporaryPath {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::fs::symlink;

    // Exercise the open separately from the earlier path check. These entries
    // represent replacements made after that check, without a timing race.
    #[test]
    fn opened_record_refuses_symlink_and_nonregular_replacements() {
        let dir = tempfile::tempdir().unwrap();
        let regular = dir.path().join("regular");
        fs::write(&regular, b"record").unwrap();
        let mut bytes = Vec::new();
        open_record_file(&regular)
            .unwrap()
            .read_to_end(&mut bytes)
            .unwrap();
        assert_eq!(bytes, b"record");

        let link = dir.path().join("link");
        symlink(&regular, &link).unwrap();
        assert!(matches!(open_record_file(&link), Err(StoreError::Conflict)));
        assert!(matches!(
            open_record_file(dir.path()),
            Err(StoreError::Conflict)
        ));
        assert!(matches!(
            open_record_file(&dir.path().join("missing")),
            Err(StoreError::NotFound)
        ));
        let oversized = dir.path().join("oversized");
        File::create(&oversized)
            .unwrap()
            .set_len(MAX_RECORD_BYTES + 1)
            .unwrap();
        assert!(matches!(
            open_record_file(&oversized),
            Err(StoreError::SizeLimit)
        ));

        let fifo = dir.path().join("fifo");
        assert!(
            std::process::Command::new("mkfifo")
                .arg(&fifo)
                .status()
                .unwrap()
                .success()
        );
        // There is no writer; blocking open would hang here.
        assert!(matches!(open_record_file(&fifo), Err(StoreError::Conflict)));
    }
}
