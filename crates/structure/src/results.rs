//! Analysis results: plain data per load combination (new code; PyNite writes its results onto its
//! nodes and members instead).

use std::collections::BTreeMap;

use crate::error::StructError;

#[derive(Clone, Debug, PartialEq)]
pub struct Results {
    pub combos: BTreeMap<String, ComboOutcome>,
    /// Load cases named by a load entry that no selected combination uses, sorted.
    pub unused_cases: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum ComboOutcome {
    Solved(ComboResults),
    Failed(StructError),
}

#[derive(Clone, Debug, PartialEq)]
pub struct ComboResults {
    /// Per node, global DX DY DZ RX RY RZ.
    pub displacements: BTreeMap<String, [f64; 6]>,
    /// Per supported, enforced or spring-supported node, global (zero at its other DOFs).
    pub reactions: BTreeMap<String, [f64; 6]>,
    /// Per physical member, local end forces `k d + fer` at its two physical ends.
    pub member_end_forces: BTreeMap<String, [f64; 12]>,
    /// Per physical member: each sub-member's start position along it and local end forces.
    pub segment_end_forces: BTreeMap<String, Vec<(f64, [f64; 12])>>,
    /// Per spring, axial force (positive in compression).
    pub spring_axial: BTreeMap<String, f64>,
    pub statics: Statics,
    /// Solves done for this combination (1 for a linear analysis).
    pub iterations: u32,
}

/// Loads plus reactions, which should sum to zero. `relative` = max(|force|, |moment| / L_ref)
/// over the largest load or reaction (forces, and moments / L_ref), where L_ref is the diagonal
/// of the nodes' bounding box (at least 1). Moments are about the centre of that box.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Statics {
    pub force: [f64; 3],
    pub moment: [f64; 3],
    pub relative: f64,
}
