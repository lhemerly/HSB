//! Private durable associations of already de-identified comparison pairs.
//!
//! A complete study is staged before any public case is written. Cases remain
//! individually visible and may appear incrementally during publication.
use crate::{
    DatasetRepository, StoreError,
    comparison::{
        DeidentifiedPair, FilePairJournal, PairJournal, PairJournalLease, PublishedPairReceipt,
        publish_pair,
    },
    store::MAX_RECORD_BYTES,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, path::Path};
use uuid::Uuid;

pub const MAX_STUDY_PAIRS: usize = 8;

/// An ordered collection of de-identified pairs. It contains no source IDs,
/// caller-supplied scenario names, configurations, or study statistics.
#[derive(Debug, Clone, Serialize)]
#[serde(deny_unknown_fields)]
pub struct DeidentifiedStudy {
    version: u32,
    study_id: Uuid,
    pairs: Vec<DeidentifiedPair>,
}

impl DeidentifiedStudy {
    pub fn new(pairs: Vec<DeidentifiedPair>) -> Result<Self, StoreError> {
        let study = Self {
            version: 1,
            study_id: Uuid::new_v4(),
            pairs,
        };
        study.validate()?;
        study.bytes_and_receipt()?;
        Ok(study)
    }

    pub fn id(&self) -> Uuid {
        self.study_id
    }
    pub fn pairs(&self) -> &[DeidentifiedPair] {
        &self.pairs
    }

    fn validate(&self) -> Result<(), StoreError> {
        if self.version != 1
            || self.study_id.get_version_num() != 4
            || self.pairs.is_empty()
            || self.pairs.len() > MAX_STUDY_PAIRS
        {
            return Err(StoreError::InvalidRecord);
        }
        let mut ids = BTreeSet::new();
        ids.insert(self.study_id);
        for pair in &self.pairs {
            if !ids.insert(pair.id())
                || !ids.insert(pair.baseline().id())
                || !ids.insert(pair.candidate().id())
            {
                return Err(StoreError::InvalidRecord);
            }
        }
        Ok(())
    }

    fn recover(bytes: &[u8]) -> Result<Self, StoreError> {
        if bytes.len() as u64 > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Stored {
            version: u32,
            study_id: Uuid,
            #[serde(deserialize_with = "bounded_pairs")]
            pairs: Vec<Box<serde_json::value::RawValue>>,
        }
        let stored: Stored =
            serde_json::from_slice(bytes).map_err(|_| StoreError::InvalidRecord)?;
        if stored.pairs.is_empty() || stored.pairs.len() > MAX_STUDY_PAIRS {
            return Err(StoreError::InvalidRecord);
        }
        let pairs = stored
            .pairs
            .iter()
            .map(|p| DeidentifiedPair::recover(p.get().as_bytes()))
            .collect::<Result<_, _>>()?;
        let study = Self {
            version: stored.version,
            study_id: stored.study_id,
            pairs,
        };
        study.validate()?;
        Ok(study)
    }

    fn bytes_and_receipt(&self) -> Result<(Vec<u8>, StudyReceipt), StoreError> {
        self.validate()?;
        let bytes = serde_json::to_vec(self)?;
        if bytes.len() as u64 > MAX_RECORD_BYTES {
            return Err(StoreError::SizeLimit);
        }
        let receipt = StudyReceipt {
            study_id: self.study_id,
            sha256: format!("{:x}", Sha256::digest(&bytes)),
            bytes: bytes.len(),
        };
        Ok((bytes, receipt))
    }
}

fn bounded_pairs<'de, D>(deserializer: D) -> Result<Vec<Box<serde_json::value::RawValue>>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    struct Visitor;
    impl<'de> serde::de::Visitor<'de> for Visitor {
        type Value = Vec<Box<serde_json::value::RawValue>>;
        fn expecting(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            formatter.write_str("one to eight study pairs")
        }
        fn visit_seq<A: serde::de::SeqAccess<'de>>(
            self,
            mut seq: A,
        ) -> Result<Self::Value, A::Error> {
            let mut pairs = Vec::new();
            while pairs.len() < MAX_STUDY_PAIRS {
                match seq.next_element()? {
                    Some(pair) => pairs.push(pair),
                    None => return Ok(pairs),
                }
            }
            if seq.next_element::<serde::de::IgnoredAny>()?.is_some() {
                return Err(serde::de::Error::custom("too many study pairs"));
            }
            Ok(pairs)
        }
    }
    deserializer.deserialize_seq(Visitor)
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct StudyReceipt {
    pub study_id: Uuid,
    pub sha256: String,
    pub bytes: usize,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct PublishedStudyReceipt {
    pub study: StudyReceipt,
    pub pairs: Vec<PublishedPairReceipt>,
}

/// Durable immutable private study storage. All coordinators sharing one
/// implementation must respect its single-coordinator lease.
pub trait StudyJournal: Send + Sync {
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError>;
    fn stage(&self, study: &DeidentifiedStudy) -> Result<StudyReceipt, StoreError>;
    fn load(&self, id: Uuid) -> Result<DeidentifiedStudy, StoreError>;
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError>;
}

pub fn stage_study_verified(
    journal: &dyn StudyJournal,
    study: &DeidentifiedStudy,
) -> Result<StudyReceipt, StoreError> {
    let (bytes, expected) = study.bytes_and_receipt()?;
    let receipt = journal.stage(study)?;
    let loaded = journal.load(study.id())?;
    if receipt != expected || loaded.bytes_and_receipt()?.0 != bytes {
        return Err(StoreError::InvalidReceipt);
    }
    Ok(receipt)
}

/// Stage and verify the whole study first, then publish each pair in order.
/// A failed call may already have made individual cases publicly visible.
/// Retry the same study or recover it by ID; no atomic visibility is implied.
pub fn publish_study(
    studies: &dyn StudyJournal,
    pairs: &dyn PairJournal,
    dataset: &dyn DatasetRepository,
    study: &DeidentifiedStudy,
) -> Result<PublishedStudyReceipt, StoreError> {
    let receipt = stage_study_verified(studies, study)?;
    let mut published = Vec::with_capacity(study.pairs.len());
    for pair in &study.pairs {
        published.push(publish_pair(pairs, dataset, pair)?);
    }
    Ok(PublishedStudyReceipt {
        study: receipt,
        pairs: published,
    })
}

pub fn recover_study(
    studies: &dyn StudyJournal,
    pairs: &dyn PairJournal,
    dataset: &dyn DatasetRepository,
    id: Uuid,
) -> Result<PublishedStudyReceipt, StoreError> {
    let study = studies.load(id)?;
    if study.id() != id {
        return Err(StoreError::InvalidRecord);
    }
    publish_study(studies, pairs, dataset, &study)
}

/// This journal needs its own private directory, separate from the public
/// dataset and from the pair journal. Its file lock covers the host process.
pub struct FileStudyJournal {
    files: FilePairJournal,
}
impl FileStudyJournal {
    pub fn open(directory: impl AsRef<Path>) -> Result<Self, StoreError> {
        Ok(Self {
            files: FilePairJournal::open(directory)?,
        })
    }
}
impl StudyJournal for FileStudyJournal {
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError> {
        self.files.claim_coordinator()
    }
    fn stage(&self, study: &DeidentifiedStudy) -> Result<StudyReceipt, StoreError> {
        let (bytes, receipt) = study.bytes_and_receipt()?;
        self.files.stage_bytes(study.id(), &bytes)?;
        Ok(receipt)
    }
    fn load(&self, id: Uuid) -> Result<DeidentifiedStudy, StoreError> {
        let study = DeidentifiedStudy::recover(&self.files.load_bytes(id)?)?;
        if study.id() != id {
            return Err(StoreError::InvalidRecord);
        }
        Ok(study)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.files.list(after, limit)
    }
}
