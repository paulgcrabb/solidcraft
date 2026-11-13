//! Naming free motions (spec G5) and holding loose rotations (G5a). New code: PyNite only reports a
//! singular matrix (`Analysis._check_stability`); the rules here follow claude_fusion's
//! `_free_motions` and `_hold_loose_turns` (R15).

use std::collections::BTreeSet;

use crate::assemble::{Assembly, DofMap, Kind};
use crate::error::FreeMotion;
use crate::geom::distance;
use crate::member::{cross, solve};
use crate::model::*;

const DOF_NAMES: [&str; 6] = ["DX", "DY", "DZ", "RX", "RY", "RZ"];
const AXIS_NAMES: [&str; 3] = ["X", "Y", "Z"];
/// A node moves when its motion is over this fraction of the largest.
const MOVING: f64 = 1e-6;
/// A motion is rigid when the rigid fit's residual is at most this fraction of the motion.
const RIGID: f64 = 1e-6;
/// Members shorter than this fraction of the longest are named as a possible cause (R10b).
const SHORT: f64 = 1e-3;
const LISTED_NODES: usize = 20;
const LISTED_MECHANISM: usize = 5;
const LISTED_SHORT: usize = 5;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn abs_max(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

/// Centroid and RMS radius (at least 1) of `pts`.
fn spread(pts: &[[f64; 3]]) -> ([f64; 3], f64) {
    let n = pts.len().max(1) as f64;
    let mut c = [0.0; 3];
    for p in pts {
        for k in 0..3 {
            c[k] += p[k] / n;
        }
    }
    let ms = pts.iter().map(|p| dot([p[0] - c[0], p[1] - c[1], p[2] - c[2]], [p[0] - c[0], p[1] - c[1], p[2] - c[2]])).sum::<f64>() / n;
    (c, ms.sqrt().max(1.0))
}

/// Least-squares rigid motion (slide `a` of the centroid, spin `w` scaled by the RMS radius) of
/// points `pts` moving by `m` (3 translations, 3 rotations). `None` when the motion isn't rigid.
fn rigid_fit(pts: &[[f64; 3]], m: &[[f64; 6]]) -> Option<([f64; 3], [f64; 3])> {
    let (c, s) = spread(pts);
    let mut ata = vec![vec![0.0; 6]; 6];
    let mut atb = vec![vec![0.0]; 6];
    let mut rows: Vec<([f64; 6], f64)> = Vec::with_capacity(6 * pts.len());
    for (p, mv) in pts.iter().zip(m) {
        let q = [(p[0] - c[0]) / s, (p[1] - c[1]) / s, (p[2] - c[2]) / s];
        // Translation k = a_k + (w × q)_k; rotation k (scaled by s) = w_k.
        let spin: [[f64; 3]; 3] = [cross([1.0, 0.0, 0.0], q), cross([0.0, 1.0, 0.0], q), cross([0.0, 0.0, 1.0], q)];
        for k in 0..3 {
            let mut row = [0.0; 6];
            row[k] = 1.0;
            for j in 0..3 {
                row[3 + j] = spin[j][k];
            }
            rows.push((row, mv[k]));
            let mut row = [0.0; 6];
            row[3 + k] = 1.0;
            rows.push((row, s * mv[3 + k]));
        }
    }
    for (row, b) in &rows {
        for (r, x) in ata.iter_mut().zip(row) {
            for (y, z) in r.iter_mut().zip(row) {
                *y += x * z;
            }
        }
        for (y, x) in atb.iter_mut().zip(row) {
            y[0] += x * b;
        }
    }
    solve(&mut ata, &mut atb);
    let x: Vec<f64> = atb.iter().map(|r| r.first().copied().unwrap_or(0.0)).collect();
    let (res, size) = rows.iter().fold((0.0, 0.0), |(res, size), (row, b)| {
        let fit: f64 = row.iter().zip(&x).map(|(p, q)| p * q).sum();
        (res + (fit - b) * (fit - b), size + b * b)
    });
    let at = |k: usize| x.get(k).copied().unwrap_or(0.0);
    (res.sqrt() <= RIGID * size.sqrt()).then(|| ([at(0), at(1), at(2)], [at(3), at(4), at(5)]))
}

/// "slide along X and Y": the axes of `v`'s main components.
fn along(head: &str, v: [f64; 3]) -> String {
    let big = abs_max(&v);
    let axes: Vec<&str> = AXIS_NAMES.iter().zip(v).filter(|(_, x)| x.abs() >= 0.1 * big).map(|(a, _)| *a).collect();
    let list = match axes.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} and {last}", rest.join(", ")),
        _ => axes.join(""),
    };
    format!("{head} {list}")
}

fn rigid_description(a: [f64; 3], w: [f64; 3]) -> String {
    let big = abs_max(&a).max(abs_max(&w));
    let spins = abs_max(&w) > MOVING * big;
    // A spin's slide across its axis only places the axis; along it, it's a screw.
    let slide = if spins {
        let along_w = dot(a, w) / dot(w, w);
        [w[0] * along_w, w[1] * along_w, w[2] * along_w]
    } else {
        a
    };
    let mut parts = Vec::new();
    if abs_max(&slide) > MOVING * big {
        parts.push(along("slide along", slide));
    }
    if spins {
        parts.push(along("spin about", w));
    }
    parts.join(", ")
}

/// A length to three significant figures, without trailing zeros.
fn sig3(x: f64) -> String {
    if !(x > 0.0 && x.is_finite()) {
        return format!("{x}");
    }
    let places = 2_i32.saturating_sub(x.log10().floor() as i32).max(0) as usize;
    let s = format!("{x:.places$}");
    if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s }
}

/// Names each free motion (a null vector over all global DOFs, held DOFs zero): a rigid motion of
/// a part nothing joins to the rest is "slide along X", "spin about Z"; anything else is a
/// mechanism, "moves freely: " with the nodes that move most.
pub(crate) fn name_motions(model: &Model, dofs: &DofMap, vectors: &[Vec<f64>]) -> Vec<FreeMotion> {
    let coords: Vec<[f64; 3]> = dofs.node_names.iter().map(|n| model.nodes.get(n).map_or([0.0; 3], |p| [p.x, p.y, p.z])).collect();
    let (_, scale) = spread(&coords);
    let idx = |n: &str| dofs.node_index.get(n).copied().unwrap_or(usize::MAX);
    let at = |n: usize| coords.get(n).copied().unwrap_or([0.0; 3]);
    let joins: Vec<(usize, usize)> = model
        .members
        .values()
        .map(|m| (idx(&m.i), idx(&m.j)))
        .chain(model.springs.values().map(|s| (idx(&s.i), idx(&s.j))))
        .chain(model.quads.values().flat_map(|q| [(&q.i, &q.j), (&q.j, &q.m), (&q.m, &q.n), (&q.n, &q.i)].map(|(a, b)| (idx(a), idx(b)))))
        .chain(model.plates.values().flat_map(|q| [(&q.i, &q.j), (&q.j, &q.m), (&q.m, &q.n), (&q.n, &q.i)].map(|(a, b)| (idx(a), idx(b)))))
        .collect();
    let lengths: Vec<(&String, f64, usize, usize)> = model
        .members
        .iter()
        .map(|(name, m)| {
            let (i, j) = (idx(&m.i), idx(&m.j));
            (name, distance(at(i), at(j)), i, j)
        })
        .collect();
    let longest = lengths.iter().fold(0.0_f64, |a, l| a.max(l.1));

    vectors
        .iter()
        .map(|v| {
            let motion = |n: usize| -> [f64; 6] { std::array::from_fn(|k| v.get(dofs.dof(n, k)).copied().unwrap_or(0.0)) };
            let size = |m: &[f64; 6]| -> [f64; 6] { std::array::from_fn(|k| m[k].abs() * if k < 3 { 1.0 } else { scale }) };
            let mags: Vec<f64> = (0..coords.len()).map(|n| abs_max(&size(&motion(n)))).collect();
            let top = abs_max(&mags);
            let moving: Vec<usize> = (0..coords.len()).filter(|&n| mags.get(n).is_some_and(|&x| x > MOVING * top)).collect();
            let set: BTreeSet<usize> = moving.iter().copied().collect();
            let name = |n: usize| dofs.node_names.get(n).cloned().unwrap_or_default();

            // Rigid only when no element joins the moving part to a node that stays put, or when a
            // lone node only turns (a joint nothing stiffens).
            let lone_turn = match moving.as_slice() {
                [n] => abs_max(&motion(*n)[..3]) <= MOVING * top,
                _ => false,
            };
            let detached = lone_turn || !joins.iter().any(|(i, j)| set.contains(i) != set.contains(j));
            let pts: Vec<[f64; 3]> = moving.iter().map(|&n| at(n)).collect();
            let ms: Vec<[f64; 6]> = moving.iter().map(|&n| motion(n)).collect();
            let mut description = match rigid_fit(&pts, &ms).filter(|_| detached && !moving.is_empty()) {
                Some((a, w)) => rigid_description(a, w),
                None => {
                    let mut by_size = moving.clone();
                    by_size.sort_by(|a, b| mags.get(*b).unwrap_or(&0.0).total_cmp(mags.get(*a).unwrap_or(&0.0)));
                    let listed: Vec<String> = by_size
                        .iter()
                        .take(LISTED_MECHANISM)
                        .map(|&n| {
                            let s = size(&motion(n));
                            let k = (0..6).max_by(|&a, &b| s[a].total_cmp(&s[b])).unwrap_or(0);
                            format!("{} ({})", name(n), DOF_NAMES.get(k).unwrap_or(&""))
                        })
                        .collect();
                    format!("moves freely: {}", listed.join(", "))
                }
            };
            let short: Vec<String> = lengths
                .iter()
                .filter(|(_, len, i, j)| *len < SHORT * longest && (set.contains(i) || set.contains(j)))
                .take(LISTED_SHORT)
                .map(|(name, len, _, _)| format!("{name} ({} mm)", sig3(*len)))
                .collect();
            if !short.is_empty() {
                description.push_str(&format!(" — or these members are too short to solve accurately: {}", short.join(", ")));
            }
            FreeMotion { description, nodes: moving.iter().take(LISTED_NODES).map(|&n| name(n)).collect() }
        })
        .collect()
}

/// One element end at a node: the physical member, the index of its end's first release (0 or 6;
/// `None` for a piece end inside a member, or a quad corner: stiff) and its local axes.
struct End<'a> {
    member: &'a str,
    base: Option<usize>,
    t: [[f64; 3]; 3],
}

/// det(Σ a aᵀ) of the axes, relative: zero when they don't span 3D.
fn spans_3d(axes: &[[f64; 3]]) -> bool {
    let mut m = [[0.0; 3]; 3];
    for a in axes {
        for r in 0..3 {
            for c in 0..3 {
                m[r][c] += a[r] * a[c];
            }
        }
    }
    let det = dot(m[0], cross(m[1], m[2]));
    let n = axes.len() as f64 / 3.0;
    det > 1e-12 * n * n * n
}

/// Fewer than three axes, independent (Gram determinant).
fn independent(axes: &[[f64; 3]]) -> bool {
    match axes {
        [] | [_] => true,
        [a, b] => dot(cross(*a, *b), cross(*a, *b)) > 1e-12,
        _ => false,
    }
}

/// The global axis (0..3) `v` lies along, within 1e-9.
fn global_axis(v: [f64; 3]) -> Option<usize> {
    let n = dot(v, v).sqrt();
    (0..3).find(|&k| n > 0.0 && (0..3).all(|j| j == k || (v[j] / n).abs() <= 1e-9))
}

/// The rotation DOFs (3..6) spanning the directions dependent `axes` (not spanning 3D) leave
/// without stiffness, or `None` when those directions aren't global axes.
fn free_rotations(axes: &[[f64; 3]]) -> Option<Vec<usize>> {
    let a = *axes.first()?;
    let normal = axes.iter().map(|b| cross(a, *b)).max_by(|p, q| dot(*p, *p).total_cmp(&dot(*q, *q)))?;
    if dot(normal, normal) <= 1e-12 {
        // All along `a`: free across it.
        let k = global_axis(a)?;
        Some((0..3).filter(|&j| j != k).map(|j| 3 + j).collect())
    } else {
        global_axis(normal).map(|k| vec![3 + k])
    }
}

/// G5a, claude_fusion R15: at a node with no rotational support, spring or enforced rotation, the
/// element ends' unreleased end moments are its only rotational stiffness: bending about local y
/// and z, and twist about local x when the twist is kept at both ends (a twist released at the
/// other end carries nothing). When those axes are fewer than three and independent, equilibrium
/// makes each end moment zero: they are released and the node's three rotations held. Releasing a
/// twist removes it from the other end, so this repeats until nothing changes. Then, at a node whose
/// axes are dependent and don't span 3D, only the free directions are held, when they are global
/// axes (R14); otherwise the node is left for the stability check to name. The holds' reactions are
/// checked after solving. Returns the changed copy of the model and the held nodes, or `None`.
pub(crate) fn hold_loose_rotations(model: &Model, asm: &Assembly) -> Option<(Model, Vec<String>)> {
    let map = &asm.map;
    let n_nodes = map.node_names.len();
    let mut ends: Vec<Vec<End>> = (0..n_nodes).map(|_| Vec::new()).collect();
    let mut attached = vec![false; n_nodes];
    for p in &asm.parts {
        for (e, &n) in p.el.nodes().iter().enumerate() {
            if let Some(a) = attached.get_mut(n) {
                *a = true;
            }
            // A quad corner is stiff about all three axes: bending about its in-plane axes and the
            // drilling spring about its normal.
            if let (Kind::Quad, Some(list)) = (&p.kind, ends.get_mut(n)) {
                list.push(End { member: "", base: None, t: [[0.0; 3]; 3] });
            }
            let (Kind::Sub { member, .. }, Some(fer)) = (&p.kind, p.el.member()) else { continue };
            let Some(m) = model.members.get(member) else { continue };
            let real = |name: &str| map.node_index.get(name) == Some(&n);
            let offset = if e == 0 { fer.offset_i } else { fer.offset_j };
            // ponytail: an end with a rigid offset counts as stiff (its lever can turn the node);
            // hold the directions it leaves free if offset trusses turn up.
            let base = match e {
                _ if offset != [0.0; 3] => None,
                0 if real(&m.i) => Some(0),
                1 if real(&m.j) => Some(6),
                _ => None,
            };
            if let Some(list) = ends.get_mut(n) {
                list.push(End { member, base, t: fer.geom.t });
            }
        }
    }
    let candidates: Vec<usize> = (0..n_nodes)
        .filter(|&n| {
            let restrained = (3..6).any(|k| {
                let g = map.dof(n, k);
                asm.known.get(g).is_some_and(Option::is_some) || asm.spring_k.get(g).is_some_and(|s| *s != 0.0)
            });
            attached.get(n).copied().unwrap_or(false) && !restrained
        })
        .collect();
    // The axes and (member, release index) of the end moments still carried at a node; `None`
    // when an end inside a member or with an offset makes it stiff.
    let carried = |work: &Model, list: &[End<'_>]| -> Option<(Vec<[f64; 3]>, Vec<(String, usize)>)> {
        let mut axes = Vec::new();
        let mut kept = Vec::new();
        for end in list {
            let (base, m) = (end.base?, work.members.get(end.member)?);
            let released = |i: usize| m.releases.get(i).copied().unwrap_or(true);
            for (k, axis) in end.t.iter().enumerate() {
                let i = base + 3 + k;
                if !released(i) && (k != 0 || !released((i + 6) % 12)) {
                    axes.push(*axis);
                    kept.push((end.member.to_string(), i));
                }
            }
        }
        Some((axes, kept))
    };

    let mut work = model.clone();
    let mut holds: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut done = vec![false; n_nodes];
    // Ends each pass that changes something, and each change finishes a node, so this stops.
    let mut changed = true;
    while changed {
        changed = false;
        for &n in &candidates {
            if done.get(n).copied().unwrap_or(true) {
                continue;
            }
            let Some((axes, kept)) = ends.get(n).and_then(|list| carried(&work, list)) else { continue };
            if !independent(&axes) {
                continue;
            }
            for (member, i) in kept {
                if let Some(x) = work.members.get_mut(&member).and_then(|m| m.releases.get_mut(i)) {
                    *x = true;
                }
            }
            if let Some(d) = done.get_mut(n) {
                *d = true;
            }
            holds.push((n, vec![3, 4, 5]));
            changed = true;
        }
    }
    for &n in &candidates {
        if done.get(n).copied().unwrap_or(true) {
            continue;
        }
        let Some((axes, _)) = ends.get(n).and_then(|list| carried(&work, list)) else { continue };
        if spans_3d(&axes) {
            continue;
        }
        if let Some(free) = free_rotations(&axes) {
            holds.push((n, free));
        }
    }

    let mut held = Vec::new();
    for (n, dofs) in holds {
        let Some(name) = map.node_names.get(n) else { continue };
        let s = work.supports.entry(name.clone()).or_insert([false; 6]);
        for d in dofs {
            if let Some(x) = s.get_mut(d) {
                *x = true;
            }
        }
        held.push(name.clone());
    }
    (!held.is_empty()).then_some((work, held))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lengths_to_three_figures() {
        assert_eq!(sig3(0.1), "0.1");
        assert_eq!(sig3(0.012345), "0.0123");
        assert_eq!(sig3(1.5), "1.5");
        assert_eq!(sig3(123.4), "123");
        assert_eq!(sig3(0.0), "0");
    }

    #[test]
    fn rigid_wording() {
        assert_eq!(rigid_description([1.0, 0.0, 0.0], [0.0; 3]), "slide along X");
        assert_eq!(rigid_description([1.0, 1.0, 0.0], [0.0; 3]), "slide along X and Y");
        assert_eq!(rigid_description([0.0, 3.0, 0.0], [0.0, 0.0, 1.0]), "spin about Z");
        assert_eq!(rigid_description([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]), "slide along X, spin about X");
        assert_eq!(along("spin about", [1.0, 1.0, 1.0]), "spin about X, Y and Z");
    }
}
