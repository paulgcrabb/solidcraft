//! Errors of the structural solver (new code; PyNite reports problems with exceptions and prints).

use serde::{Deserialize, Serialize};

/// One way an unsupported structure can move freely (filled by the stability check).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FreeMotion {
    pub description: String,
    pub nodes: Vec<String>,
}

fn describe(motions: &[FreeMotion]) -> String {
    if motions.is_empty() {
        return "it can move freely".into();
    }
    motions.iter().map(|m| m.description.as_str()).collect::<Vec<_>>().join("; ")
}

fn shell_note(shells: &bool) -> &'static str {
    if *shells { " (folded or warped shells carry a small residual from the drilling springs)" } else { "" }
}

#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum StructError {
    #[error("invalid structure: {what}")]
    Invalid { what: String },
    #[error("structure too large: {what} (limit {limit})")]
    TooLarge { what: String, limit: u64 },
    #[error("the structure is unstable: {}", describe(motions))]
    Unstable { motions: Vec<FreeMotion> },
    #[error("combination {combo} did not converge after {iterations} tension/compression iterations")]
    NotConverged { combo: String, iterations: u32 },
    /// `shells`: the model has quads, whose drilling springs leave a small residual when folded or
    /// warped (see [`crate::Quad`]).
    /// P-Delta only: with the geometric stiffness added, the stiffness is no longer positive
    /// definite, so the compression in some members reaches a buckling load of the frame.
    #[error("combination {combo}: the compressive load reaches a buckling load of the frame; the P-Delta solve has no stable answer")]
    Buckled { combo: String },
    /// The modal solve stopped: the iteration did not converge, its vectors became dependent, or
    /// the Sturm-sequence check found a skipped mode.
    #[error("modal analysis failed: {what}")]
    Modal { what: String },
    /// A pushover load step did not settle, or the primary loads alone pass the yield surface.
    #[error("pushover of combination {combo}: {what}")]
    Pushover { combo: String, what: String },
    #[error("combination {combo} fails the statics check (relative residual {relative:e}){}", shell_note(.shells))]
    Statics { combo: String, relative: f64, shells: bool },
}
