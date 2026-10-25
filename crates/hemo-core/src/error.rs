use thiserror::Error;

/// Errors are static, safe messages: never include uploaded clinical data.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum Error {
    #[error("operation cancelled")]
    Cancelled,
    #[error("invalid input: {0}")]
    InvalidInput(&'static str),
    #[error("numerical failure: {0}")]
    Numerical(&'static str),
    #[error("resource limit exceeded: {0}")]
    ResourceLimit(&'static str),
    #[error("unsupported: {0}")]
    Unsupported(&'static str),
}

pub type Result<T> = std::result::Result<T, Error>;

pub fn positive(value: f64, name: &'static str) -> Result<()> {
    if !value.is_finite() || value <= 0.0 {
        return Err(Error::InvalidInput(name));
    }
    Ok(())
}

pub fn nonnegative(value: f64, name: &'static str) -> Result<()> {
    if !value.is_finite() || value < 0.0 {
        return Err(Error::InvalidInput(name));
    }
    Ok(())
}
