//! The structural model: plain data, adapted from the objects PyNite's `FEModel3D` keeps.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// Degree of freedom index: 0..6 = DX DY DZ RX RY RZ.
pub type Dof = usize;

pub const MAX_NODES: usize = 100_000;
pub const MAX_ELEMENTS: usize = 200_000;
pub const MAX_LOADS: usize = 1_000_000;
pub const MAX_COMBOS: usize = 1_000;
pub const MAX_ITER: u32 = 30;

/// The load case used when none is named.
pub const DEFAULT_CASE: &str = "Case 1";

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Node {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Material {
    pub e: f64,
    /// Not used by plates or quads (they take G = E/2(1+ν)), as in PyNite.
    pub g: f64,
    pub nu: f64,
    pub weight_density: f64,
    #[serde(default)]
    pub fy: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Section {
    pub a: f64,
    pub iy: f64,
    pub iz: f64,
    pub j: f64,
    /// Plastic section modulus about local y (PyNite's `Zy`); pushover needs it.
    #[serde(default)]
    pub zy: Option<f64>,
    /// Plastic section modulus about local z (PyNite's `Zz`); pushover needs it.
    #[serde(default)]
    pub zz: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Behaviour {
    #[default]
    Both,
    TensionOnly,
    CompressionOnly,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpringDirection {
    #[default]
    Both,
    Plus,
    Minus,
}

/// Lower case = local axes, upper case = global axes (PyNite's names).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum LoadDir {
    Fx,
    Fy,
    Fz,
    Mx,
    My,
    Mz,
    FX,
    FY,
    FZ,
    MX,
    MY,
    MZ,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum GlobalDir {
    FX,
    FY,
    FZ,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Member {
    pub i: String,
    pub j: String,
    pub material: String,
    pub section: String,
    #[serde(default)]
    pub rotation_deg: f64,
    #[serde(default)]
    pub local_y: Option<[f64; 3]>,
    /// End releases, `true` = released: 12 booleans, the i end then the j end, each in the
    /// member's local axes in the order Fx Fy Fz Mx My Mz.
    #[serde(default)]
    pub releases: [bool; 12],
    #[serde(default)]
    pub kind: Behaviour,
    /// Rigid end offset: a global vector from node i to the flexible member's start. Load positions
    /// and result stations are measured along the flexible length, from that start.
    #[serde(default)]
    pub offset_i: [f64; 3],
    /// Rigid end offset: a global vector from node j to the flexible member's end.
    #[serde(default)]
    pub offset_j: [f64; 3],
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Spring {
    pub i: String,
    pub j: String,
    pub k: f64,
    #[serde(default)]
    pub kind: Behaviour,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SupportSpring {
    pub node: String,
    pub dof: Dof,
    pub k: f64,
    #[serde(default)]
    pub direction: SpringDirection,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Enforced {
    pub node: String,
    pub dof: Dof,
    pub value: f64,
}

fn default_case() -> String {
    DEFAULT_CASE.to_string()
}

fn one() -> f64 {
    1.0
}

/// A four-node shell (PyNite `Quad3D`): DKMQ bending, plane-stress membrane and a weak drilling
/// spring. Nodes i, j, m, n go round the quad; local x runs from i to j, local z = x × (n − i).
/// `kx_mod` = `ky_mod` scales only the membrane normal stiffness (not the membrane shear, not the
/// bending); unequal values are refused ("not supported yet"). Results are in the quad's local
/// axes: moments and shears per unit length, membrane stresses per unit area.
///
/// As in PyNite, a weak drilling spring (1/1000 of the smallest bending-rotation diagonal term)
/// holds each node's rotation about the quad's normal to ground. Flat plates balance exactly, but
/// folded or warped shells carry a small statics residual (about 4.4e-6 on a folded angle, against
/// the 1e-6 limit), so [`Settings::statics_is_error`] can refuse them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Quad {
    pub i: String,
    pub j: String,
    pub m: String,
    pub n: String,
    pub t: f64,
    pub material: String,
    #[serde(default = "one")]
    pub kx_mod: f64,
    #[serde(default = "one")]
    pub ky_mod: f64,
}

/// A rectangular plate (PyNite `Plate3D`): 12-term polynomial bending, plane-stress membrane and
/// the same weak drilling spring as [`Quad`]. Nodes i, j, m, n go round the rectangle; local x runs
/// from i to j, local z = x × (n − i). The four nodes must form a rectangle. `kx_mod`/`ky_mod`
/// must be 1: PyNite's plate applies them to its moment recovery but not to its bending stiffness,
/// so other values are refused ("not supported yet"; use a [`Quad`] for membrane modifiers).
///
/// Unlike PyNite, the twisting moment Mxy (and the Mxy terms of the shears) is recovered with
/// `G t³/12 = D (1 − ν)/2`, as the stiffness uses; PyNite's recovery over-reports Mxy by
/// `1/(1 − ν²)`. This port follows plate theory.
///
/// As in PyNite, a weak drilling spring (1/1000 of the smallest bending-rotation diagonal term)
/// holds each node's rotation about the plate's normal to ground. Flat plates balance exactly, but
/// folded or warped shells carry a small statics residual (about 4.4e-6 on a folded angle, against
/// the 1e-6 limit), so [`Settings::statics_is_error`] can refuse them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Plate {
    pub i: String,
    pub j: String,
    pub m: String,
    pub n: String,
    pub t: f64,
    pub material: String,
    #[serde(default = "one")]
    pub kx_mod: f64,
    #[serde(default = "one")]
    pub ky_mod: f64,
}

/// A surface pressure on a quad or plate, along its local z (PyNite's sign: positive pushes along +z).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pressure {
    pub element: String,
    pub p: f64,
    #[serde(default = "default_case")]
    pub case: String,
}

/// `dof` is FX..MZ = 0..6.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NodeLoad {
    pub node: String,
    pub dof: Dof,
    pub p: f64,
    #[serde(default = "default_case")]
    pub case: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MemberPointLoad {
    pub member: String,
    pub dir: LoadDir,
    pub p: f64,
    /// Along the flexible length from its start (after `offset_i`); outside it is refused.
    pub x: f64,
    #[serde(default = "default_case")]
    pub case: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MemberDistLoad {
    pub member: String,
    pub dir: LoadDir,
    pub w1: f64,
    pub w2: f64,
    /// Start and end along the flexible length (default: all of it); outside it is refused.
    #[serde(default)]
    pub x1: Option<f64>,
    #[serde(default)]
    pub x2: Option<f64>,
    #[serde(default = "default_case")]
    pub case: String,
}

/// Self-weight of the members only (quads and plates carry none): a uniform load
/// `factor · weight_density · A` along the global `dir` over each member's flexible length.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SelfWeight {
    pub dir: GlobalDir,
    pub factor: f64,
    #[serde(default = "default_case")]
    pub case: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Combo {
    pub factors: BTreeMap<String, f64>,
    #[serde(default)]
    pub tags: Vec<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Model {
    pub nodes: BTreeMap<String, Node>,
    pub materials: BTreeMap<String, Material>,
    pub sections: BTreeMap<String, Section>,
    pub members: BTreeMap<String, Member>,
    #[serde(default)]
    pub springs: BTreeMap<String, Spring>,
    #[serde(default)]
    pub quads: BTreeMap<String, Quad>,
    #[serde(default)]
    pub plates: BTreeMap<String, Plate>,
    /// Node to held DOFs.
    #[serde(default)]
    pub supports: BTreeMap<String, [bool; 6]>,
    #[serde(default)]
    pub support_springs: Vec<SupportSpring>,
    #[serde(default)]
    pub enforced: Vec<Enforced>,
    #[serde(default)]
    pub node_loads: Vec<NodeLoad>,
    #[serde(default)]
    pub member_point_loads: Vec<MemberPointLoad>,
    #[serde(default)]
    pub member_dist_loads: Vec<MemberDistLoad>,
    #[serde(default)]
    pub self_weight: Vec<SelfWeight>,
    #[serde(default)]
    pub pressures: Vec<Pressure>,
    #[serde(default)]
    pub combos: BTreeMap<String, Combo>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    /// Solve only the combinations tagged with any of these; tags that select none are refused.
    pub combo_tags: Option<Vec<String>>,
    pub statics_is_error: bool,
    pub hold_loose_rotations: bool,
    /// Tension/compression iterations, clamped to 1..=[`MAX_ITER`] (0 means 1).
    pub max_iter: u32,
    pub spring_tolerance: f64,
    pub member_tolerance: f64,
    /// Second-order (P-Delta) analysis of the members, as PyNite's `analyze_PDelta`: a first solve,
    /// then one more with each member piece's geometric stiffness for its axial force. Springs, quads
    /// and plates get none. Past a buckling load the combination fails with
    /// [`StructError::Buckled`](crate::StructError::Buckled).
    pub p_delta: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            combo_tags: None,
            statics_is_error: false,
            hold_loose_rotations: false,
            max_iter: MAX_ITER,
            spring_tolerance: 0.0,
            member_tolerance: 0.0,
            p_delta: false,
        }
    }
}
