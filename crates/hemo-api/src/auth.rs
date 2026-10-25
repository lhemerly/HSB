//! Authentication is separate from the lifecycle owner identifier. Deployments
//! may supply another authenticator; request bodies can never choose an owner.
use hemo_core::{Error, Result};
use hemo_lifecycle::OwnerId;
use sha2::{Digest, Sha256};
use subtle::ConstantTimeEq;

pub trait Authenticator: Send + Sync {
    fn authenticate(&self, bearer: &str) -> Option<OwnerId>;
}

/// Provision random, high-entropy bearer credentials through a private channel.
/// Only SHA-256 digests remain here; no Debug implementation exposes credentials.
pub struct StaticTokens(Vec<([u8; 32], OwnerId)>);
impl StaticTokens {
    pub fn new(entries: Vec<(zeroize::Zeroizing<String>, OwnerId)>) -> Result<Self> {
        if entries.is_empty() || entries.len() > 1024 {
            return Err(Error::InvalidInput("invalid credential count"));
        }
        let mut keys = Vec::new();
        for (token, owner) in entries {
            if !(32..=256).contains(&token.len())
                || !token
                    .bytes()
                    .all(|c| c.is_ascii_alphanumeric() || b"-._~+/=".contains(&c))
            {
                return Err(Error::InvalidInput("invalid bearer credential"));
            }
            let digest: [u8; 32] = Sha256::digest(token.as_bytes()).into();
            if keys.iter().any(|(key, _)| key == &digest) {
                return Err(Error::InvalidInput("duplicate bearer credential"));
            }
            keys.push((digest, owner));
        }
        Ok(Self(keys))
    }
}
impl Authenticator for StaticTokens {
    fn authenticate(&self, bearer: &str) -> Option<OwnerId> {
        if !(32..=256).contains(&bearer.len()) {
            return None;
        }
        let digest: [u8; 32] = Sha256::digest(bearer.as_bytes()).into();
        let mut result = None;
        for (key, owner) in &self.0 {
            if bool::from(key.ct_eq(&digest)) {
                result = Some(*owner);
            }
        }
        result
    }
}
