//! Reverse Cuthill–McKee ordering (new code): renumbers graph nodes so the skyline profile of
//! the stiffness matrix stays small.

use std::collections::VecDeque;

/// New index per node. Disconnected graphs start each component at a minimum-degree node;
/// out-of-range and self neighbours are ignored.
pub(crate) fn rcm_order(n_nodes: usize, adjacency: &[Vec<usize>]) -> Vec<usize> {
    let nbrs = |u: usize| adjacency.get(u).into_iter().flatten().copied().filter(move |&v| v < n_nodes && v != u);
    let degree: Vec<usize> = (0..n_nodes).map(|u| nbrs(u).count()).collect();
    let deg = |u: usize| degree.get(u).copied().unwrap_or(0);
    let mut starts: Vec<usize> = (0..n_nodes).collect();
    starts.sort_by_key(|&u| deg(u));
    let mut seen = vec![false; n_nodes];
    let mut order = Vec::with_capacity(n_nodes);
    for s in starts {
        if seen.get(s).copied().unwrap_or(true) {
            continue;
        }
        if let Some(x) = seen.get_mut(s) {
            *x = true;
        }
        let mut queue = VecDeque::from([s]);
        while let Some(u) = queue.pop_front() {
            order.push(u);
            let mut next: Vec<usize> = nbrs(u).filter(|&v| !seen.get(v).copied().unwrap_or(true)).collect();
            next.sort_by_key(|&v| deg(v));
            for v in next {
                if let Some(x) = seen.get_mut(v).filter(|x| !**x) {
                    *x = true;
                    queue.push_back(v);
                }
            }
        }
    }
    let mut new_index = vec![0; n_nodes];
    for (pos, &u) in order.iter().enumerate() {
        if let Some(x) = new_index.get_mut(u) {
            *x = n_nodes - 1 - pos;
        }
    }
    new_index
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(n: usize, label: impl Fn(usize, usize) -> usize) -> Vec<Vec<usize>> {
        let mut adj = vec![Vec::new(); n * n];
        for r in 0..n {
            for c in 0..n {
                for (dr, dc) in [(0, 1), (1, 0)] {
                    if r + dr < n && c + dc < n {
                        let (a, b) = (label(r, c), label(r + dr, c + dc));
                        adj[a].push(b);
                        adj[b].push(a);
                    }
                }
            }
        }
        adj
    }

    fn profile(adj: &[Vec<usize>], perm: &[usize]) -> usize {
        (0..adj.len())
            .map(|u| {
                let pu = perm[u];
                adj[u].iter().map(|&v| perm[v]).filter(|&pv| pv < pu).map(|pv| pu - pv).max().unwrap_or(0)
            })
            .sum()
    }

    #[test]
    fn rcm_reduces_profile() {
        // 10x10 grid numbered with a stride so neighbours are far apart.
        let adj = grid(10, |r, c| (r * 10 + c) * 37 % 100);
        let perm = rcm_order(100, &adj);
        let mut sorted = perm.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..100).collect::<Vec<_>>());
        let identity: Vec<usize> = (0..100).collect();
        assert!(profile(&adj, &perm) < profile(&adj, &identity));
    }

    #[test]
    fn rcm_handles_disconnected_and_bad_indices() {
        let adj = vec![vec![1, 99, 0], vec![0], vec![], vec![4], vec![3]];
        let perm = rcm_order(5, &adj);
        let mut sorted = perm.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, vec![0, 1, 2, 3, 4]);
        assert_eq!(rcm_order(3, &[]).len(), 3);
    }
}
