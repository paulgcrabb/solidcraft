//! Contract and result types for `simulation.structure.solve`, `simulation.structure.modes` and
//! `simulation.structure.pushover` (`cmd/structure.rs`).
//!
//! Units are N, mm, MPa (N/mm²) and N·mm throughout. The model itself is
//! `solidcraft_structure::Model`; it stays a JSON object here because that crate carries no
//! `schemars` dependency.

use std::collections::BTreeMap;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;

fn default_stations() -> usize {
    11
}

/// Solves a structural model (frames, springs, supports, shells) for its load combinations.
#[derive(Debug, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
pub struct StructureSolveParams {
    /// The structural model, a JSON object (`solidcraft_structure::Model`): nodes, materials,
    /// sections, members, springs, quads, plates, supports, loads and combinations.
    pub model: Value,
    /// Names of the combinations to solve; all of them when omitted.
    #[serde(default)]
    pub combos: Option<Vec<String>>,
    /// Report a combination whose statics residual exceeds 1e-6 as an error.
    #[serde(default)]
    pub check_statics: bool,
    /// Hold rotations that nothing restrains instead of reporting the structure as unstable.
    #[serde(default)]
    pub hold_loose_rotations: bool,
    /// Second-order (P-Delta) analysis of the members, as PyNite's `analyze_PDelta`; springs, quads
    /// and plates get no second-order effect. Not with `check_statics`. A combination whose
    /// compression reaches a buckling load of the frame fails.
    #[serde(default)]
    pub p_delta: bool,
    /// Stations along each member (default 11, clamped to 2..=1001).
    #[serde(default = "default_stations")]
    pub stations: usize,
}

/// Internal forces and deflections at one station along a member (local axes).
#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct StationOut {
    pub x: f64,
    pub axial: f64,
    pub shear_y: f64,
    pub shear_z: f64,
    pub torque: f64,
    pub moment_y: f64,
    pub moment_z: f64,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct MemberOut {
    /// Flexible length between the rigid end offsets, mm.
    pub length: f64,
    pub stations: Vec<StationOut>,
}

/// Forces at one point of a shell: moment [Mx, My, Mxy], shear [Qx, Qy] (per unit length) and
/// membrane stress [Sx, Sy, Txy], in the element's local axes.
#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct ShellPointOut {
    pub moment: [f64; 3],
    pub shear: [f64; 2],
    pub membrane: [f64; 3],
}

/// The centre and the four corners (in node order i, j, m, n) of a quad or plate.
#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct ShellOut {
    pub centre: ShellPointOut,
    pub corners: [ShellPointOut; 4],
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct StaticsOut {
    /// Sum of loads and reactions, N.
    pub force: [f64; 3],
    /// Sum of moments about the centre of the nodes' bounding box, N·mm.
    pub moment: [f64; 3],
    /// Largest residual over the largest load or reaction.
    pub relative: f64,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct ComboOk {
    /// Per node: DX DY DZ RX RY RZ (mm, rad), global axes.
    pub displacements: BTreeMap<String, [f64; 6]>,
    /// Per supported node: FX FY FZ MX MY MZ (N, N·mm), global axes.
    pub reactions: BTreeMap<String, [f64; 6]>,
    pub members: BTreeMap<String, MemberOut>,
    /// Per spring, axial force, positive in compression.
    pub springs: BTreeMap<String, f64>,
    pub quads: BTreeMap<String, ShellOut>,
    pub plates: BTreeMap<String, ShellOut>,
    pub statics: StaticsOut,
    pub iterations: u32,
    /// Cases this combination names that no load entry uses (sorted).
    pub missing_cases: Vec<String>,
}

/// One combination's outcome: `ok` with its results, or `error` with the reason.
#[derive(Clone, Debug, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ComboOut {
    Ok(Box<ComboOk>),
    Error(String),
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct StructureSolveResult {
    pub units: String,
    pub conventions: String,
    pub combos: BTreeMap<String, ComboOut>,
    /// Load cases that a load names but no solved combination uses.
    pub unused_cases: Vec<String>,
}

fn default_modes() -> usize {
    12
}

fn default_gravity() -> f64 {
    9806.65
}

/// The global direction whose loads count as mass.
#[derive(Clone, Copy, Debug, Default, Deserialize, JsonSchema)]
pub enum MassDirection {
    X,
    Y,
    #[default]
    Z,
}

/// Finds a structural model's lowest natural frequencies and mode shapes.
#[derive(Debug, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
pub struct StructureModesParams {
    /// The structural model, the same JSON object as `simulation.structure.solve` takes.
    pub model: Value,
    /// Modes to find, the lowest first (default 12, 1..=200).
    #[serde(default = "default_modes")]
    pub modes: usize,
    /// The combination whose loads become mass: self-weight gives each member its consistent mass,
    /// node and member loads in `mass_direction` lumped mass. Default "Combo 1".
    #[serde(default)]
    pub mass_combo: Option<String>,
    /// The global direction whose loads count as mass (default Z, down being -Z).
    #[serde(default)]
    pub mass_direction: MassDirection,
    /// Acceleration due to gravity, mm/s² (default 9806.65, so masses are in tonnes and
    /// frequencies in Hz).
    #[serde(default = "default_gravity")]
    pub gravity: f64,
    /// Hold rotations that nothing restrains instead of reporting the structure as unstable.
    #[serde(default)]
    pub hold_loose_rotations: bool,
}

/// One mode.
#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct ModeOut {
    /// Natural frequency, Hz.
    pub frequency: f64,
    /// Per node, global DX DY DZ RX RY RZ, scaled so the modal mass is 1 and signed so the
    /// largest translation is positive.
    pub shape: BTreeMap<String, [f64; 6]>,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct StructureModesResult {
    pub units: String,
    pub modes: Vec<ModeOut>,
    /// Subspace iteration passes.
    pub iterations: u32,
}

fn default_steps() -> usize {
    100
}

fn default_retries() -> u32 {
    30
}

/// Stop the push once a node's displacement reaches a limit.
#[derive(Debug, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
pub struct PushControlParams {
    pub node: String,
    /// 0..5 = DX DY DZ RX RY RZ, global.
    pub dof: usize,
    /// mm or rad; the push stops once |displacement| >= |limit|.
    pub limit: f64,
}

/// Pushes one combination onto the others in steps until hinges make a mechanism.
#[derive(Debug, Deserialize, JsonSchema)]
#[schemars(deny_unknown_fields)]
pub struct StructurePushoverParams {
    /// The structural model, the same JSON object as `simulation.structure.solve` takes; every
    /// member's material needs `fy` and its section the plastic moduli `zy` and `zz`.
    pub model: Value,
    /// The combination pushed, 0 to 1 times its loads. Every other combination is a primary one,
    /// applied first, elastically (it may have no factors: the push then starts unloaded).
    pub push_combo: String,
    /// Names of the primary combinations to push from; all others when omitted.
    #[serde(default)]
    pub combos: Option<Vec<String>>,
    /// Equal load steps up to the whole push (default 100, 1..10000).
    #[serde(default = "default_steps")]
    pub steps: usize,
    /// Retries one step may take while hinges form or unload (default 30, 1..1000).
    #[serde(default = "default_retries")]
    pub max_retries: u32,
    /// Geometric stiffness (P-Delta) in the primary solve and every step.
    #[serde(default)]
    pub p_delta: bool,
    #[serde(default)]
    pub control: Option<PushControlParams>,
    /// Hold rotations that nothing restrains instead of reporting the structure as unstable.
    #[serde(default)]
    pub hold_loose_rotations: bool,
    /// Stations along each member in the final state (default 11, clamped to 2..=1001).
    #[serde(default = "default_stations")]
    pub stations: usize,
}

#[derive(Clone, Copy, Debug, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum PushStatusOut {
    /// The whole push was applied.
    Completed,
    /// The control displacement reached its limit.
    ControlLimit,
    /// Hinges (or, with P-Delta, a stability limit) made a mechanism: `load_factor` is the collapse.
    Mechanism,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct PushPointOut {
    pub load_factor: f64,
    pub control: Option<f64>,
}

/// A plastic hinge forming at a member piece end.
#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct HingeOut {
    pub member: String,
    /// Along the member's flexible length, mm.
    pub x: f64,
    /// The load step it formed in (1-based).
    pub step: usize,
    pub load_factor: f64,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct PushOk {
    pub status: PushStatusOut,
    /// The push applied in the final state.
    pub load_factor: f64,
    /// From the primary loads alone (0), after every step, and at a collapse.
    pub points: Vec<PushPointOut>,
    /// In the order they formed.
    pub hinges: Vec<HingeOut>,
    /// The final state: the primary loads plus `load_factor` times the push.
    pub state: ComboOk,
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum PushOut {
    Ok(Box<PushOk>),
    Error(String),
}

#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct StructurePushoverResult {
    pub units: String,
    pub conventions: String,
    /// Per primary combination.
    pub combos: BTreeMap<String, PushOut>,
    /// Load cases that a load names but neither the push nor a primary combination uses.
    pub unused_cases: Vec<String>,
}
