//! Assembly of the global stiffness matrix, adapted from PyNite `PhysMember.py` (`descritize`) and
//! `Analysis.py` (`_renumber`, `_partition_D`, `_partition`); MIT, see the notice in `lib.rs`.
//!
//! New code: splitting runs along the flexible line (after rigid offsets), DOFs are numbered by
//! reverse Cuthill–McKee over the node graph, and only the unknown DOFs are stored, in a skyline.
//! Quads (`Quad3D`) and plates (`Plate3D`) enter as 4-node elements; their pressures are grouped per quad once.

use std::collections::{BTreeMap, BTreeSet};

use crate::error::StructError;
use crate::fer::member_loads;
use crate::member::{Element, MemberFer, MemberGeom, TwoNode, global_k, local_k, local_kg, member_geom, transform};
use crate::model::*;
use crate::plate::{PlateEl, slab_of};
use crate::quad::{QuadEl, shell_of};
use crate::rcm::rcm_order;
use crate::skyline::{Factor, Skyline};
use crate::spring::{spring_geom, spring_k};

/// Skyline storage cap, checked before allocating.
#[cfg(not(target_arch = "wasm32"))]
const SKYLINE_CAP: u64 = 2 * 1024 * 1024 * 1024;
#[cfg(target_arch = "wasm32")]
const SKYLINE_CAP: u64 = 512 * 1024 * 1024;

/// Node names and indices, and the RCM numbering of their DOFs.
pub(crate) struct DofMap {
    pub node_index: BTreeMap<String, usize>,
    pub node_names: Vec<String>,
    /// RCM position per node.
    pub order: Vec<usize>,
    /// Node per RCM position (the inverse of `order`).
    by_pos: Vec<usize>,
}

impl DofMap {
    /// Global DOF of `node`'s DOF `d` (`usize::MAX`, which every `get` misses, for a bad node or DOF).
    pub(crate) fn dof(&self, node: usize, d: Dof) -> usize {
        match self.order.get(node) {
            Some(p) if d < 6 => p * 6 + d,
            _ => usize::MAX,
        }
    }
    #[allow(dead_code)] // the stability check (Task 7)
    pub(crate) fn node_of(&self, dof: usize) -> (usize, Dof) {
        (self.by_pos.get(dof / 6).copied().unwrap_or(usize::MAX), dof % 6)
    }
}

pub(crate) enum Kind {
    /// A piece of physical member `member` starting at `x0` along its flexible length.
    Sub {
        member: String,
        x0: f64,
    },
    /// `t` = the spring's local axes.
    Spring {
        name: String,
        t: [[f64; 3]; 3],
    },
    Quad,
}

pub(crate) struct Part {
    pub el: Box<dyn Element>,
    pub kind: Kind,
}

impl Part {
    /// The element's global DOFs, in the order of its matrices.
    pub(crate) fn dofs(&self, map: &DofMap) -> Vec<usize> {
        self.el.nodes().iter().flat_map(|&n| (0..6).map(move |d| map.dof(n, d))).collect()
    }

    /// The element's global stiffness, plus `p` × its unit geometric stiffness for a member piece.
    pub(crate) fn k_with(&self, p: f64) -> Vec<f64> {
        let mut k = self.el.k_global();
        if let Some(m) = self.el.member().filter(|_| p != 0.0) {
            for (x, g) in k.iter_mut().zip(m.kg_unit.iter().flatten()) {
                *x += p * g;
            }
        }
        k
    }
}

pub(crate) struct Assembly {
    pub map: DofMap,
    /// Node coordinates by node index.
    pub coords: Vec<[f64; 3]>,
    pub parts: Vec<Part>,
    /// Per global DOF: the known displacement (supported = 0, enforced = its value).
    pub known: Vec<Option<f64>>,
    /// Per global DOF: support spring stiffness (summed).
    pub spring_k: Vec<f64>,
    /// Per `Model::support_springs` entry: its global DOF (`usize::MAX` if it names none) and stiffness.
    pub support_springs: Vec<(usize, f64)>,
    /// Global DOF of each unknown, ascending.
    pub unknowns: Vec<usize>,
}

fn invalid<T>(what: String) -> Result<T, StructError> {
    Err(StructError::Invalid { what })
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Splits member `name` at every node on its flexible line strictly between its ends (`descritize`).
fn split(model: &Model, name: &str, m: &Member, map: &DofMap, coords: &[[f64; 3]], by_x: &[(f64, usize)]) -> Result<Vec<Part>, StructError> {
    let idx = |n: &str| {
        map.node_index.get(n).copied().ok_or_else(|| StructError::Invalid { what: format!("member {name} names node {n}, which does not exist") })
    };
    let (ni, nj) = (idx(&m.i)?, idx(&m.j)?);
    let at = |n: usize| coords.get(n).copied().unwrap_or([0.0; 3]);
    let (xi, xj) = (at(ni), at(nj));
    let geom = member_geom(xi, xj, m).map_err(|e| match e {
        StructError::Invalid { what } => StructError::Invalid { what: format!("member {name}: {what}") },
        other => other,
    })?;
    let len = geom.len;
    let start = [xi[0] + m.offset_i[0], xi[1] + m.offset_i[1], xi[2] + m.offset_i[2]];
    let end = [xj[0] + m.offset_j[0], xj[1] + m.offset_j[1], xj[2] + m.offset_j[2]];
    let u = geom.t[0];
    let tol = 1e-12 * (1.0 + len);

    // ponytail: nodes sorted by x and scanned over the member's x-range; a grid if long members
    // parallel to Y/Z across huge models ever make this slow.
    let (lo, hi) = (start[0].min(end[0]) - tol, start[0].max(end[0]) + tol);
    let first = by_x.partition_point(|(x, _)| *x < lo);
    let mut stations = vec![(0.0, ni)];
    for &(x, n) in by_x.get(first..).unwrap_or(&[]) {
        if x > hi {
            break;
        }
        if n == ni || n == nj {
            continue;
        }
        let d = sub3(at(n), start);
        let t = d[0] * u[0] + d[1] * u[1] + d[2] * u[2];
        if t <= tol || t >= len - tol {
            continue;
        }
        let p = [d[0] - t * u[0], d[1] - t * u[1], d[2] - t * u[2]];
        if (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() <= tol {
            stations.push((t, n));
        }
    }
    stations.sort_by(|a, b| a.0.total_cmp(&b.0));
    stations.push((len, nj));

    let mat = model
        .materials
        .get(&m.material)
        .ok_or_else(|| StructError::Invalid { what: format!("member {name} names a material that does not exist") })?;
    let sec =
        model.sections.get(&m.section).ok_or_else(|| StructError::Invalid { what: format!("member {name} names a section that does not exist") })?;
    let loads = member_loads(model, name)?;
    let count = stations.len() - 1;
    let mut parts = Vec::with_capacity(count);
    for (k, pair) in stations.windows(2).enumerate() {
        let &[(x0, a), (x1, b)] = pair else { continue };
        if x1 - x0 <= tol {
            let nm = |n: usize| map.node_names.get(n).cloned().unwrap_or_default();
            return invalid(format!("member {name}: nodes {} and {} coincide on it", nm(a), nm(b)));
        }
        let (is_first, is_last) = (k == 0, k + 1 == count);
        let mut releases = [false; 12];
        for (q, r) in releases.iter_mut().enumerate() {
            if (q < 6 && is_first) || (q >= 6 && is_last) {
                *r = m.releases.get(q).copied().unwrap_or(false);
            }
        }
        let sub = Member {
            offset_i: if is_first { m.offset_i } else { [0.0; 3] },
            offset_j: if is_last { m.offset_j } else { [0.0; 3] },
            releases,
            ..m.clone()
        };
        // The physical member's axes, so every piece shares them exactly.
        let g = MemberGeom { len: x1 - x0, t: geom.t };
        let k = global_k(&g, &local_k(mat.e, mat.g, sec, g.len, &releases), &sub);
        let kg_unit = global_k(&g, &local_kg(1.0, sec, g.len, &releases), &sub);
        let fer = MemberFer { loads: loads.slice(x0, x1), geom: g, releases, offset_i: sub.offset_i, offset_j: sub.offset_j, kg_unit };
        parts.push(Part { el: Box::new(TwoNode { nodes: [a, b], k, member: Some(fer) }), kind: Kind::Sub { member: name.to_string(), x0 } });
    }
    Ok(parts)
}

/// Numbers the DOFs, splits the members and partitions the DOFs into known and unknown.
pub(crate) fn assemble(model: &Model) -> Result<Assembly, StructError> {
    let node_names: Vec<String> = model.nodes.keys().cloned().collect();
    let node_index: BTreeMap<String, usize> = node_names.iter().enumerate().map(|(i, n)| (n.clone(), i)).collect();
    let coords: Vec<[f64; 3]> = model.nodes.values().map(|p| [p.x, p.y, p.z]).collect();
    let n = coords.len();
    let mut by_x: Vec<(f64, usize)> = coords.iter().enumerate().map(|(i, c)| (c[0], i)).collect();
    by_x.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Numbering is needed for names only while splitting; `order` is filled in below.
    let mut map = DofMap { node_index, node_names, order: Vec::new(), by_pos: Vec::new() };

    let mut parts = Vec::new();
    for (name, m) in &model.members {
        parts.extend(split(model, name, m, &map, &coords, &by_x)?);
        if parts.len() + model.springs.len() + model.quads.len() + model.plates.len() > MAX_ELEMENTS {
            return Err(StructError::TooLarge {
                what: "member pieces (after splitting at nodes), springs, quads and plates".into(),
                limit: MAX_ELEMENTS as u64,
            });
        }
    }
    for (name, s) in &model.springs {
        let idx = |n: &str| {
            map.node_index.get(n).copied().ok_or_else(|| StructError::Invalid { what: format!("spring {name} names node {n}, which does not exist") })
        };
        let (a, b) = (idx(&s.i)?, idx(&s.j)?);
        let at = |n: usize| coords.get(n).copied().unwrap_or([0.0; 3]);
        let g = spring_geom(at(a), at(b)).map_err(|_| StructError::Invalid { what: format!("spring {name} has zero length") })?;
        let k = transform(&g.t, &spring_k(s.k));
        parts.push(Part { el: Box::new(TwoNode { nodes: [a, b], k, member: None }), kind: Kind::Spring { name: name.clone(), t: g.t } });
    }
    let mut pressures: BTreeMap<&str, Vec<(String, f64)>> = BTreeMap::new();
    for p in &model.pressures {
        pressures.entry(p.element.as_str()).or_default().push((p.case.clone(), p.p));
    }
    for (name, q) in &model.quads {
        let mut nodes = [0; 4];
        for (slot, n) in nodes.iter_mut().zip([&q.i, &q.j, &q.m, &q.n]) {
            *slot = map
                .node_index
                .get(n)
                .copied()
                .ok_or_else(|| StructError::Invalid { what: format!("quad {name} names node {n}, which does not exist") })?;
        }
        let shell = shell_of(model, name, q)?;
        parts.push(Part { el: Box::new(QuadEl::new(nodes, &shell, pressures.remove(name.as_str()).unwrap_or_default())), kind: Kind::Quad });
    }
    // A plate is a shell like a quad: it shares `Kind::Quad` (stiff corners, nothing slack).
    for (name, q) in &model.plates {
        let mut nodes = [0; 4];
        for (slot, n) in nodes.iter_mut().zip([&q.i, &q.j, &q.m, &q.n]) {
            *slot = map
                .node_index
                .get(n)
                .copied()
                .ok_or_else(|| StructError::Invalid { what: format!("plate {name} names node {n}, which does not exist") })?;
        }
        let slab = slab_of(model, name, q)?;
        parts.push(Part { el: Box::new(PlateEl::new(nodes, &slab, pressures.remove(name.as_str()).unwrap_or_default())), kind: Kind::Quad });
    }

    let mut adjacency = vec![Vec::new(); n];
    for p in &parts {
        let ns = p.el.nodes();
        for &a in ns {
            for &b in ns {
                if let Some(list) = adjacency.get_mut(a).filter(|_| a != b) {
                    list.push(b);
                }
            }
        }
    }
    map.order = rcm_order(n, &adjacency);
    map.by_pos = vec![0; n];
    for (node, &pos) in map.order.iter().enumerate() {
        if let Some(x) = map.by_pos.get_mut(pos) {
            *x = node;
        }
    }

    let mut known = vec![None; 6 * n];
    let node_dof = |name: &str, d: Dof| map.node_index.get(name).map(|&i| map.dof(i, d));
    for (name, held) in &model.supports {
        for (d, h) in held.iter().enumerate() {
            if let Some(x) = node_dof(name, d).and_then(|g| known.get_mut(g)).filter(|_| *h) {
                *x = Some(0.0);
            }
        }
    }
    // Enforced DOFs are known whether or not a support lists them (`_partition_D`).
    for e in &model.enforced {
        if let Some(x) = node_dof(&e.node, e.dof).and_then(|g| known.get_mut(g)) {
            *x = Some(e.value);
        }
    }
    let mut spring_k = vec![0.0; 6 * n];
    let mut support_springs = Vec::with_capacity(model.support_springs.len());
    for s in &model.support_springs {
        let g = node_dof(&s.node, s.dof).unwrap_or(usize::MAX);
        if let Some(x) = spring_k.get_mut(g) {
            *x += s.k;
        }
        support_springs.push((g, s.k));
    }
    let unknowns = (0..6 * n).filter(|g| known.get(*g).is_some_and(Option::is_none)).collect();
    Ok(Assembly { map, coords, parts, known, spring_k, support_springs, unknowns })
}

/// The elements that carry nothing in one tension/compression iteration (PyNite's `active = False`).
#[derive(Default)]
pub(crate) struct Slack {
    /// Physical members.
    pub members: BTreeSet<String>,
    pub springs: BTreeSet<String>,
    /// Per `Model::support_springs` entry; shorter than the list means the rest are active.
    pub support: Vec<bool>,
}

impl Slack {
    pub(crate) fn part(&self, p: &Part) -> bool {
        match &p.kind {
            Kind::Sub { member, .. } => self.members.contains(member),
            Kind::Spring { name, .. } => self.springs.contains(name),
            Kind::Quad => false,
        }
    }
}

impl Assembly {
    /// Support spring stiffness per global DOF, the slack entries left out.
    pub(crate) fn spring_k_for(&self, slack: &Slack) -> Vec<f64> {
        let mut k = vec![0.0; self.spring_k.len()];
        for (i, &(g, ks)) in self.support_springs.iter().enumerate() {
            if let Some(x) = k.get_mut(g).filter(|_| !slack.support.get(i).copied().unwrap_or(false)) {
                *x += ks;
            }
        }
        k
    }

    /// Factors the unknown block K11 (elements plus support springs), all elements active.
    pub(crate) fn factor(&self) -> Result<Factor, StructError> {
        self.factor_with(&Slack::default(), None)
    }

    /// Factors K11 without the slack elements; with `axial` (one force per part, tension positive),
    /// each member piece adds its geometric stiffness (P-Delta).
    pub(crate) fn factor_with(&self, slack: &Slack, axial: Option<&[f64]>) -> Result<Factor, StructError> {
        let spring_k = self.spring_k_for(slack);
        let sky =
            self.skyline(slack, |i, p| p.k_with(axial.and_then(|a| a.get(i).copied()).unwrap_or(0.0)), |g| spring_k.get(g).copied().unwrap_or(0.0))?;
        Ok(sky.factor())
    }

    /// The unknown block of a matrix assembled like K: `part(i, p)` is part `i`'s global matrix
    /// ((6·nodes)² row-major, in `Part::dofs` order), `diag(g)` adds to global DOF `g`'s diagonal.
    /// Slack parts are left out.
    pub(crate) fn skyline(
        &self,
        slack: &Slack,
        part: impl Fn(usize, &Part) -> Vec<f64>,
        diag: impl Fn(usize) -> f64,
    ) -> Result<Skyline, StructError> {
        let mut slot = vec![usize::MAX; self.known.len()];
        for (u, &g) in self.unknowns.iter().enumerate() {
            if let Some(s) = slot.get_mut(g) {
                *s = u;
            }
        }
        let slots = |p: &Part| -> Vec<usize> { p.dofs(&self.map).iter().map(|&g| slot.get(g).copied().unwrap_or(usize::MAX)).collect() };
        let mut first_row: Vec<usize> = (0..self.unknowns.len()).collect();
        for p in self.parts.iter().filter(|p| !slack.part(p)) {
            let s = slots(p);
            let lo = s.iter().copied().min().unwrap_or(usize::MAX);
            for &c in &s {
                if let Some(f) = first_row.get_mut(c) {
                    *f = (*f).min(lo);
                }
            }
        }
        let mut sky = Skyline::new(first_row, SKYLINE_CAP)?;
        for (i, p) in self.parts.iter().enumerate().filter(|(_, p)| !slack.part(p)) {
            let s = slots(p);
            let k = part(i, p);
            let w = s.len();
            for (r, &sr) in s.iter().enumerate() {
                for (c, &sc) in s.iter().enumerate() {
                    // Each pair once (the skyline folds both triangles onto one); MAX = known DOF.
                    if sr <= sc && sc != usize::MAX {
                        sky.add(sr, sc, k.get(r * w + c).copied().unwrap_or(0.0));
                    }
                }
            }
        }
        for (u, &g) in self.unknowns.iter().enumerate() {
            let k = diag(g);
            if k != 0.0 {
                sky.add(u, u, k);
            }
        }
        Ok(sky)
    }
}
