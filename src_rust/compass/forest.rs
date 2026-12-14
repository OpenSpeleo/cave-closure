//! Arrival-order multigraph. Record indices below the source row count
//! identify measurements. Roots have their own appended records.
use super::{CompassInput, Disposition, Fix, Polar, numerics::inverse};
use crate::{Error, SolveControl, invalid};
use std::collections::{BTreeSet, HashMap};
use std::ops::Bound::{Excluded, Unbounded};

pub(super) const PROCESSED: u8 = 0x01;
const FIXED: u8 = 0x10;
pub(super) const PROTECTED: u8 = 0x80;

pub(super) struct Node {
    pub station: usize,
    pub parent: Option<usize>,
    pub record: usize,
    pub fix: Option<usize>,
    depth: usize,
}

pub(super) struct Closure {
    pub from: usize,
    pub to: usize,
    pub ancestor: Option<usize>,
    pub record: usize,
}

pub(super) struct Forest {
    pub nodes: Vec<Node>,
    pub closing: Vec<Closure>,
    pub records: Vec<Polar>,
    pub statuses: Vec<u8>,
    pub reversed: Vec<bool>,
    pub suspended: Vec<bool>,
    pub disposition: Vec<Disposition>,
    pub lookup: Vec<Option<usize>>,
}

impl Forest {
    pub fn discover(
        input: &CompassInput,
        original: &[Polar],
        fixes: &[Fix],
        roots: &[usize],
        control: &SolveControl,
    ) -> Result<Self, Error> {
        let count = original.len();
        let capacity = count + fixes.len().max(1);
        let mut records = Vec::with_capacity(capacity);
        records.extend_from_slice(original);
        let mut statuses = Vec::with_capacity(capacity);
        statuses.resize(count, 0);
        let mut g = Self {
            nodes: Vec::new(),
            closing: Vec::new(),
            records,
            statuses,
            reversed: vec![false; count],
            suspended: vec![false; count],
            disposition: vec![Disposition::Unresolved; count],
            lookup: vec![None; roots.len()],
        };
        for &i in &input.options.protected_indices {
            control.check_cancelled()?;
            if i >= count || g.statuses[i] != 0 {
                return Err(invalid("duplicate or out-of-range protected index"));
            }
            g.statuses[i] = PROTECTED;
        }
        for &i in &input.options.excluded_indices {
            control.check_cancelled()?;
            if i >= count || g.disposition[i] == Disposition::Excluded {
                return Err(invalid("duplicate or out-of-range excluded index"));
            }
            g.disposition[i] = Disposition::Excluded;
        }
        let mut first = 0;
        let mut fixes = fixes.iter().enumerate().peekable();
        for (file, &end) in input
            .options
            .file_ends
            .as_deref()
            .unwrap_or(&[count])
            .iter()
            .enumerate()
        {
            control.check_cancelled()?;
            while let Some((index, fix)) = fixes.next_if(|(_, fix)| fix.file == file) {
                control.check_cancelled()?;
                if g.lookup[fix.station].is_some()
                    || g.nodes.first().is_some_and(|n| n.fix.is_none())
                {
                    return Err(invalid(
                        "COMPASS cannot insert repeated, late or mixed ordinary/fixed roots",
                    ));
                }
                g.records.push(inverse(fix.feet).checked()?);
                g.statuses.push(FIXED);
                g.add_node(fix.station, None, g.records.len() - 1, Some(index));
            }
            let mut pending = Vec::new();
            for i in first..end {
                control.check_cancelled()?;
                if g.disposition[i] == Disposition::Excluded {
                    continue;
                }
                let row = &input.measurements[i];
                let (from, to) = (roots[row.1], roots[row.2]);
                if g.nodes.is_empty() {
                    g.records.push(Polar::default());
                    g.statuses.push(0);
                    g.add_node(from, None, g.records.len() - 1, None);
                }
                if !g.insert(i, from, to, control)? {
                    let shot = &mut g.records[i];
                    shot.bearing = f64::from(shot.bearing as f32);
                    shot.dip = f64::from(shot.dip as f32);
                    shot.checked()?;
                    g.suspended[i] = true;
                    pending.push(i);
                }
            }
            g.replay(input, roots, pending, control)?;
            first = end;
        }
        // Resolve aliases for reporting only after all arrival decisions.
        for (station, &canonical) in roots.iter().enumerate() {
            control.check_cancelled()?;
            g.lookup[station] = g.lookup[canonical];
        }
        Ok(g)
    }

    fn add_node(
        &mut self,
        station: usize,
        parent: Option<usize>,
        record: usize,
        fix: Option<usize>,
    ) {
        self.lookup[station] = Some(self.nodes.len());
        let depth = parent.map_or(0, |p| self.nodes[p].depth + 1);
        self.nodes.push(Node {
            station,
            parent,
            record,
            fix,
            depth,
        });
    }

    fn insert(
        &mut self,
        i: usize,
        from: usize,
        to: usize,
        control: &SolveControl,
    ) -> Result<bool, Error> {
        self.disposition[i] = match (self.lookup[from], self.lookup[to]) {
            (None, None) => return Ok(false),
            (Some(p), None) => {
                self.add_node(to, Some(p), i, None);
                Disposition::Tree
            }
            (None, Some(p)) => {
                self.records[i] = self.records[i].reverse();
                self.reversed[i] = true;
                self.add_node(from, Some(p), i, None);
                Disposition::Tree
            }
            (Some(u), Some(v)) if u != v => {
                let ancestor = self.ancestor(u, v, control)?;
                self.closing.push(Closure {
                    from: u,
                    to: v,
                    ancestor,
                    record: i,
                });
                Disposition::Closing
            }
            _ => Disposition::SelfObservation,
        };
        Ok(true)
    }

    // Only reachable indices can change a literal sweep. Newly enabled
    // indices behind its cursor stay ready for the opposite direction.
    fn replay(
        &mut self,
        input: &CompassInput,
        roots: &[usize],
        pending: Vec<usize>,
        control: &SolveControl,
    ) -> Result<(), Error> {
        let mut waiting = HashMap::<usize, Vec<usize>>::new();
        let mut ready = BTreeSet::new();
        for i in pending {
            control.check_cancelled()?;
            let row = &input.measurements[i];
            let (a, b) = (roots[row.1], roots[row.2]);
            if self.lookup[a].is_some() || self.lookup[b].is_some() {
                ready.insert(i);
            } else {
                waiting.entry(a).or_default().push(i);
                if a != b {
                    waiting.entry(b).or_default().push(i);
                }
            }
        }
        let mut forward = true;
        while !ready.is_empty() {
            let mut cursor = Unbounded;
            while let Some(i) = if forward {
                ready.range((cursor, Unbounded)).next().copied()
            } else {
                ready.range((Unbounded, cursor)).next_back().copied()
            } {
                control.check_cancelled()?;
                ready.remove(&i);
                cursor = Excluded(i);
                let row = &input.measurements[i];
                self.insert(i, roots[row.1], roots[row.2], control)?;
                if self.disposition[i] == Disposition::Tree {
                    let added = self.nodes.last().unwrap().station;
                    if let Some(indices) = waiting.remove(&added) {
                        for j in indices {
                            control.check_cancelled()?;
                            if self.disposition[j] == Disposition::Unresolved {
                                ready.insert(j);
                            }
                        }
                    }
                }
            }
            forward = !forward;
        }
        Ok(())
    }

    fn ancestor(
        &self,
        mut u: usize,
        mut v: usize,
        control: &SolveControl,
    ) -> Result<Option<usize>, Error> {
        while u != v {
            control.check_cancelled()?;
            let (left, right) = (&self.nodes[u], &self.nodes[v]);
            if left.depth >= right.depth {
                let Some(parent) = left.parent else {
                    return Ok(None);
                };
                u = parent;
            }
            if left.depth <= right.depth {
                let Some(parent) = right.parent else {
                    return Ok(None);
                };
                v = parent;
            }
        }
        Ok(Some(u))
    }

    // None is the synthetic parent of distinct fixed roots. In that case
    // both fixed records occur in the walk, including a fixed origin.
    pub fn members(&self, index: usize) -> impl Iterator<Item = (usize, f64)> {
        let c = &self.closing[index];
        let branch = |start: usize, sign: f64| {
            std::iter::successors(Some(start), move |&i| self.nodes[i].parent)
                .take_while(move |&i| Some(i) != c.ancestor)
                .map(move |i| (self.nodes[i].record, sign))
        };
        std::iter::once((c.record, 1.0))
            .chain(branch(c.from, 1.0))
            .chain(branch(c.to, -1.0))
    }
}
