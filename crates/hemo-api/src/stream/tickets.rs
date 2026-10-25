//! Browser WebSockets cannot set Authorization. A narrowly scoped, one-use
//! subprotocol ticket grants only one stream handshake for one owned twin.
use crate::error::{ApiError, Result};
use hemo_lifecycle::OwnerId;
use sha2::{Digest, Sha256};
use std::{collections::HashMap, sync::Mutex, time::Duration};
use uuid::Uuid;

pub(super) const PREFIX: &str = "hemo.ticket.";
struct Ticket {
    owner: OwnerId,
    twin: Uuid,
    expires: Duration,
}
pub(crate) struct Tickets {
    entries: Mutex<HashMap<[u8; 32], Ticket>>,
    maximum: usize,
}
impl Tickets {
    pub fn new(maximum: usize) -> Self {
        Self {
            entries: Mutex::new(HashMap::new()),
            maximum,
        }
    }
    pub fn mint(
        &self,
        owner: OwnerId,
        twin: Uuid,
        now: Duration,
        lifetime: Duration,
    ) -> Result<String> {
        let mut entries = self.entries.lock().map_err(|_| ApiError::internal())?;
        entries.retain(|_, entry| entry.expires > now);
        if entries.len() >= self.maximum {
            return Err(ApiError::busy());
        }
        let expires = now.checked_add(lifetime).ok_or_else(ApiError::internal)?;
        let secret = format!("{}{}", Uuid::new_v4().simple(), Uuid::new_v4().simple());
        entries.insert(
            Sha256::digest(secret.as_bytes()).into(),
            Ticket {
                owner,
                twin,
                expires,
            },
        );
        Ok(format!("{PREFIX}{secret}"))
    }
    pub fn consume(&self, protocol: &str, twin: Uuid, now: Duration) -> Option<OwnerId> {
        let secret = protocol.strip_prefix(PREFIX)?;
        if secret.len() != 64 || !secret.bytes().all(|c| c.is_ascii_hexdigit()) {
            return None;
        }
        let mut entries = self.entries.lock().ok()?;
        entries.retain(|_, entry| entry.expires > now);
        let key: [u8; 32] = Sha256::digest(secret.as_bytes()).into();
        if entries.get(&key)?.twin != twin {
            return None;
        }
        Some(entries.remove(&key)?.owner)
    }
}
