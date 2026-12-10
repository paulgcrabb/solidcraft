//! Input checks (new code): every reference resolves, every number is finite, sizes are capped.

use crate::error::StructError;
use crate::geom::distance;
use crate::model::*;

fn bad<T>(what: String) -> Result<T, StructError> {
    Err(StructError::Invalid { what })
}

fn too_large<T>(what: &str, limit: usize) -> Result<T, StructError> {
    Err(StructError::TooLarge { what: what.to_string(), limit: limit as u64 })
}

fn finite(what: &str, v: f64) -> Result<(), StructError> {
    if v.is_finite() { Ok(()) } else { bad(format!("{what} is not a finite number")) }
}

fn positive(what: &str, v: f64) -> Result<(), StructError> {
    if v.is_finite() && v > 0.0 { Ok(()) } else { bad(format!("{what} must be a positive number")) }
}

impl Model {
    /// Checks the model without copying it. Geometry beyond zero length is checked by the solver.
    pub fn validate(&self) -> Result<(), StructError> {
        self.validate_with(false)
    }

    /// `validate`, letting combinations have no load cases (a pushover's unloaded primary state).
    pub(crate) fn validate_with(&self, empty_combos: bool) -> Result<(), StructError> {
        if self.nodes.len() > MAX_NODES {
            return too_large("nodes", MAX_NODES);
        }
        if self.members.len() + self.springs.len() + self.quads.len() + self.plates.len() > MAX_ELEMENTS {
            return too_large("members, springs, quads and plates", MAX_ELEMENTS);
        }
        let loads = self.support_springs.len()
            + self.enforced.len()
            + self.node_loads.len()
            + self.member_point_loads.len()
            + self.member_dist_loads.len()
            + self.self_weight.len()
            + self.pressures.len();
        if loads > MAX_LOADS {
            return too_large("load entries", MAX_LOADS);
        }
        if self.combos.len() > MAX_COMBOS {
            return too_large("load combinations", MAX_COMBOS);
        }

        for (name, n) in &self.nodes {
            for (axis, v) in [("x", n.x), ("y", n.y), ("z", n.z)] {
                finite(&format!("node {name} {axis}"), v)?;
            }
        }
        for (name, m) in &self.materials {
            positive(&format!("material {name} E"), m.e)?;
            positive(&format!("material {name} G"), m.g)?;
            finite(&format!("material {name} nu"), m.nu)?;
            finite(&format!("material {name} weight density"), m.weight_density)?;
            if let Some(fy) = m.fy {
                finite(&format!("material {name} fy"), fy)?;
            }
        }
        for (name, s) in &self.sections {
            positive(&format!("section {name} A"), s.a)?;
            positive(&format!("section {name} Iy"), s.iy)?;
            positive(&format!("section {name} Iz"), s.iz)?;
            positive(&format!("section {name} J"), s.j)?;
            for (axis, z) in [("Zy", s.zy), ("Zz", s.zz)] {
                if let Some(z) = z {
                    positive(&format!("section {name} {axis}"), z)?;
                }
            }
        }

        let node = |what: &str, n: &str| match self.nodes.get(n) {
            Some(p) => Ok([p.x, p.y, p.z]),
            None => bad(format!("{what} names node {n}, which does not exist")),
        };
        for (name, m) in &self.members {
            let what = format!("member {name}");
            let a = node(&what, &m.i)?;
            let b = node(&what, &m.j)?;
            if !self.materials.contains_key(&m.material) {
                return bad(format!("{what} names material {}, which does not exist", m.material));
            }
            if !self.sections.contains_key(&m.section) {
                return bad(format!("{what} names section {}, which does not exist", m.section));
            }
            finite(&format!("{what} rotation"), m.rotation_deg)?;
            for v in m.local_y.iter().flatten().chain(&m.offset_i).chain(&m.offset_j) {
                finite(&format!("{what} axis or offset"), *v)?;
            }
            if distance(a, b) < 1e-12 {
                return bad(format!("{what} has zero length"));
            }
            // Offsets and the local_y axis: refuse a bad axis here, naming the member.
            if let Err(StructError::Invalid { what: why }) = crate::member::member_geom(a, b, m) {
                return bad(format!("{what}: {why}"));
            }
        }
        for (name, s) in &self.springs {
            let what = format!("spring {name}");
            if self.members.contains_key(name) {
                return bad(format!("{what} has the same name as a member"));
            }
            node(&what, &s.i)?;
            node(&what, &s.j)?;
            positive(&format!("{what} stiffness"), s.k)?;
        }
        for (name, q) in &self.quads {
            let what = format!("quad {name}");
            if self.members.contains_key(name) || self.springs.contains_key(name) {
                return bad(format!("{what} has the same name as a member or spring"));
            }
            let ns = [&q.i, &q.j, &q.m, &q.n];
            for n in ns {
                node(&what, n)?;
            }
            if (0..4).any(|a| (a + 1..4).any(|b| ns.get(a) == ns.get(b))) {
                return bad(format!("{what} names a node twice"));
            }
            let Some(mat) = self.materials.get(&q.material) else {
                return bad(format!("{what} names material {}, which does not exist", q.material));
            };
            positive(&format!("{what} thickness"), q.t)?;
            positive(&format!("{what} kx_mod"), q.kx_mod)?;
            positive(&format!("{what} ky_mod"), q.ky_mod)?;
            if q.kx_mod != q.ky_mod {
                // PyNite's orthotropic membrane matrix (nu_xy = nu_yx) isn't symmetric; the
                // skyline solver needs symmetry.
                return bad(format!("{what}: not supported yet: different kx_mod and ky_mod"));
            }
            if !(mat.nu > -1.0 && mat.nu <= 0.5) {
                return bad(format!("{what}: material {} needs a Poisson's ratio above -1 and at most 0.5", q.material));
            }
            crate::quad::shell_of(self, name, q)?;
        }
        for (name, q) in &self.plates {
            let what = format!("plate {name}");
            if self.members.contains_key(name) || self.springs.contains_key(name) || self.quads.contains_key(name) {
                return bad(format!("{what} has the same name as a member, spring or quad"));
            }
            let ns = [&q.i, &q.j, &q.m, &q.n];
            for n in ns {
                node(&what, n)?;
            }
            if (0..4).any(|a| (a + 1..4).any(|b| ns.get(a) == ns.get(b))) {
                return bad(format!("{what} names a node twice"));
            }
            let Some(mat) = self.materials.get(&q.material) else {
                return bad(format!("{what} names material {}, which does not exist", q.material));
            };
            positive(&format!("{what} thickness"), q.t)?;
            positive(&format!("{what} kx_mod"), q.kx_mod)?;
            positive(&format!("{what} ky_mod"), q.ky_mod)?;
            if q.kx_mod != 1.0 || q.ky_mod != 1.0 {
                // PyNite's bending stiffness ignores them while its moment recovery applies them,
                // so the reported moments would be wrong (see plate.rs).
                return bad(format!("{what}: not supported yet: stiffness modifiers on rectangular plates"));
            }
            if !(mat.nu > -1.0 && mat.nu <= 0.5) {
                return bad(format!("{what}: material {} needs a Poisson's ratio above -1 and at most 0.5", q.material));
            }
            crate::plate::slab_of(self, name, q)?;
        }
        for n in self.supports.keys() {
            node("a support", n)?;
        }
        let dof = |what: &str, d: Dof| {
            if d < 6 { Ok(()) } else { bad(format!("{what} has DOF {d}; it must be 0 to 5")) }
        };
        for s in &self.support_springs {
            node("a support spring", &s.node)?;
            dof("a support spring", s.dof)?;
            positive("a support spring stiffness", s.k)?;
        }
        for e in &self.enforced {
            node("an enforced displacement", &e.node)?;
            dof("an enforced displacement", e.dof)?;
            finite("an enforced displacement", e.value)?;
        }
        for l in &self.node_loads {
            node("a node load", &l.node)?;
            dof("a node load", l.dof)?;
            finite("a node load", l.p)?;
        }
        let member = |what: &str, m: &str| {
            if self.members.contains_key(m) { Ok(()) } else { bad(format!("{what} names member {m}, which does not exist")) }
        };
        for l in &self.member_point_loads {
            member("a member point load", &l.member)?;
            finite("a member point load", l.p)?;
            finite("a member point load position", l.x)?;
        }
        for l in &self.member_dist_loads {
            member("a member distributed load", &l.member)?;
            for v in [l.w1, l.w2].into_iter().chain(l.x1).chain(l.x2) {
                finite("a member distributed load", v)?;
            }
        }
        for l in &self.self_weight {
            finite("a self-weight factor", l.factor)?;
        }
        for l in &self.pressures {
            if !self.quads.contains_key(&l.element) && !self.plates.contains_key(&l.element) {
                return bad(format!("a pressure names {}, which is not a quad or plate", l.element));
            }
            finite("a pressure", l.p)?;
        }
        crate::fer::validate_positions(self)?;
        for (name, c) in &self.combos {
            if c.factors.is_empty() && !empty_combos {
                return bad(format!("combination {name} has no load cases"));
            }
            for (case, f) in &c.factors {
                finite(&format!("combination {name} factor for {case}"), *f)?;
            }
        }
        Ok(())
    }
}

impl Settings {
    /// Refuses tolerances that are not finite or are negative (they would switch elements the
    /// wrong way or never), and the statics check with P-Delta. `max_iter` needs no check: it is
    /// clamped to 1..=`MAX_ITER`.
    pub fn validate(&self) -> Result<(), StructError> {
        for (name, v) in [("spring_tolerance", self.spring_tolerance), ("member_tolerance", self.member_tolerance)] {
            if !(v.is_finite() && v >= 0.0) {
                return bad(format!("{name} must be a finite number, zero or more"));
            }
        }
        if self.p_delta && self.statics_is_error {
            // The P-Delta answer balances in the deformed shape, not about the undeformed one the check
            // sums over, and PyNite's single update leaves the two solves' axial forces unequal.
            return bad("the statics check applies to a linear solve; a P-Delta solve does not balance about the undeformed shape".into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cantilever() -> Model {
        let mut m = Model::default();
        m.nodes.insert("N1".into(), Node { x: 0.0, y: 0.0, z: 0.0 });
        m.nodes.insert("N2".into(), Node { x: 1000.0, y: 0.0, z: 0.0 });
        m.materials.insert("S".into(), Material { e: 200e3, g: 77e3, nu: 0.3, weight_density: 7.7e-5, fy: None });
        m.sections.insert("R".into(), Section { a: 100.0, iy: 1e4, iz: 1e4, j: 2e4, zy: None, zz: None });
        m.members.insert(
            "M1".into(),
            Member {
                i: "N1".into(),
                j: "N2".into(),
                material: "S".into(),
                section: "R".into(),
                rotation_deg: 0.0,
                local_y: None,
                releases: [false; 12],
                kind: Behaviour::Both,
                offset_i: [0.0; 3],
                offset_j: [0.0; 3],
            },
        );
        m.supports.insert("N1".into(), [true; 6]);
        m.node_loads.push(NodeLoad { node: "N2".into(), dof: 1, p: -1000.0, case: DEFAULT_CASE.into() });
        m
    }

    fn what(r: Result<(), StructError>) -> String {
        match r {
            Err(StructError::Invalid { what }) => what,
            other => format!("unexpected {other:?}"),
        }
    }

    #[test]
    fn valid_cantilever_passes() {
        assert_eq!(cantilever().validate(), Ok(()));
    }

    #[test]
    fn unknown_node_is_invalid() {
        let mut m = cantilever();
        m.members.get_mut("M1").unwrap().j = "Z".into();
        assert!(what(m.validate()).contains('Z'));
    }

    #[test]
    fn zero_length_member_is_invalid() {
        let mut m = cantilever();
        m.nodes.insert("N2".into(), Node { x: 0.0, y: 0.0, z: 0.0 });
        assert!(what(m.validate()).contains("zero length"));
    }

    #[test]
    fn non_positive_properties_are_invalid() {
        let mut m = cantilever();
        m.materials.get_mut("S").unwrap().e = 0.0;
        assert!(what(m.validate()).contains('E'));
        let mut m = cantilever();
        m.sections.get_mut("R").unwrap().a = -1.0;
        assert!(what(m.validate()).contains('A'));
        let mut m = cantilever();
        m.sections.get_mut("R").unwrap().j = 0.0;
        assert!(what(m.validate()).contains('J'));
    }

    #[test]
    fn non_finite_number_is_invalid() {
        let mut m = cantilever();
        m.nodes.get_mut("N2").unwrap().x = f64::NAN;
        assert!(what(m.validate()).contains("finite"));
        let mut m = cantilever();
        m.node_loads[0].p = f64::INFINITY;
        assert!(what(m.validate()).contains("finite"));
    }

    #[test]
    fn combo_with_no_factors_is_invalid() {
        let mut m = cantilever();
        m.combos.insert("C".into(), Combo { factors: Default::default(), tags: vec![] });
        assert!(what(m.validate()).contains("no load cases"));
    }

    #[test]
    fn too_many_nodes_is_too_large() {
        let mut m = Model::default();
        for i in 0..=MAX_NODES {
            m.nodes.insert(i.to_string(), Node { x: 0.0, y: 0.0, z: 0.0 });
        }
        assert_eq!(m.validate(), Err(StructError::TooLarge { what: "nodes".into(), limit: 100_000 }));
    }
}
