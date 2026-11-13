//! Errors of the structural solver (new code; PyNite reports problems with exceptions and prints).

use serde::{Deserialize, Serialize};

/// One way an unsupported structure can move freely (filled by the stability check).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FreeMotion {
    pub description: String,
    pub nodes: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum StructError {
    #[error("invalid structure: {what}")]
    Invalid { what: String },
    #[error("structure too large: {what} (limit {limit})")]
    TooLarge { what: String, limit: u64 },
    #[error("the structure is unstable: {} way(s) to move freely", motions.len())]
    Unstable { motions: Vec<FreeMotion> },
    #[error("combination {combo} did not converge after {iterations} tension/compression iterations")]
    NotConverged { combo: String, iterations: u32 },
    #[error("combination {combo} fails the statics check (relative residual {relative:e})")]
    Statics { combo: String, relative: f64 },
}
