//! Static scoring followed by sequential, irreversible length adjustment.
use super::{
    CompassPrepared, Forest, Outcome, Polar, Ranking,
    forest::PROCESSED,
    numerics::{correct, forward, variance},
    report::Projection,
};
use crate::{Error, Point, SolveControl, finite};
use std::{
    cmp::{Ordering, Reverse},
    collections::BinaryHeap,
};

const BOUND: f64 = 9.99e299;
const ZERO_LENGTH: u8 = 0x20;
const UNADJUSTABLE: u8 = 0x40;

pub(super) struct Initial {
    pub residual: Point,
    pub score: f64,
}

#[derive(PartialEq)]
struct Candidate(f64, usize);
// Only checked, finite scores enter the heap. Equal signed zeros tie.
impl Eq for Candidate {}
impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0
            .partial_cmp(&other.0)
            .unwrap()
            .then_with(|| self.1.cmp(&other.1))
    }
}

pub(super) struct Step {
    pub denominator: f64,
    pub before: Option<Point>,
    pub after: Option<Point>,
    pub outcome: Outcome,
    #[cfg(test)]
    pub eligible: Vec<usize>,
}

pub(super) struct Run {
    pub records: Vec<Polar>,
    pub statuses: Vec<u8>,
    pub adjusted: Vec<bool>,
    pub steps: Vec<Step>,
    pub positions: Vec<Point>,
    pub merged: Option<Vec<Projection>>,
}

impl Forest {
    fn residual(
        &self,
        index: usize,
        records: &[Polar],
        control: &SolveControl,
    ) -> Result<Point, Error> {
        let mut error = forward(records[self.closing[index].record]);
        for (i, sign) in self.members(index).skip(1) {
            control.check_cancelled()?;
            let vector = forward(records[i]);
            for a in 0..3 {
                error[a] += sign * vector[a];
            }
        }
        if !finite(error) {
            return Err(Error::Numerical(format!(
                "nonfinite COMPASS residual in loop {index}"
            )));
        }
        Ok(error)
    }

    pub fn rank(
        &self,
        ranking: Ranking,
        sigmas: [f64; 3],
        control: &SolveControl,
    ) -> Result<(Vec<Initial>, Vec<usize>), Error> {
        let mut initial = Vec::with_capacity(self.closing.len());
        let mut available = BinaryHeap::new();
        for (index, c) in self.closing.iter().enumerate() {
            control.check_cancelled()?;
            let residual = self.residual(index, &self.records, control)?;
            let [e, n, u] = residual;
            let q = e * e + n * n + u * u;
            let score = match ranking {
                Ranking::Absolute => q,
                Ranking::Percent => {
                    let mut length = 0.0;
                    for (i, _) in self.members(index) {
                        control.check_cancelled()?;
                        if i < self.disposition.len() {
                            length += self.records[i].length;
                        }
                    }
                    if !length.is_finite() {
                        return Err(Error::Numerical("nonfinite COMPASS loop length".into()));
                    }
                    q / if length == 0.0 { 0.1 } else { length }
                }
                Ranking::StandardDeviation => {
                    let mut slots = [0.; 3];
                    for (i, _) in self.members(index) {
                        control.check_cancelled()?;
                        variance(&mut slots, self.records[i], sigmas);
                    }
                    let v = slots[0] + slots[1] + slots[2];
                    if !v.is_finite() {
                        return Err(Error::Numerical("nonfinite COMPASS variance".into()));
                    }
                    if v == 0.0 { 0.0 } else { q / v }
                }
            };
            if !finite([q, score]) {
                return Err(Error::Numerical(format!(
                    "nonfinite COMPASS score in loop {index}"
                )));
            }
            initial.push(Initial { residual, score });
            if score < BOUND && self.statuses[c.record] & PROCESSED == 0 {
                available.push(Reverse(Candidate(score, index)));
            }
        }
        // Closings occur in exactly one cycle. No earlier adjustment can
        // mark another closing as processed or change its initial score.
        let mut order = Vec::with_capacity(available.len());
        while let Some(Reverse(Candidate(_, index))) = available.pop() {
            control.check_cancelled()?;
            order.push(index);
        }
        Ok((initial, order))
    }

    fn adjust(&self, index: usize, run: &mut Run, control: &SolveControl) -> Result<Step, Error> {
        let mut denominator = 0.0;
        let mut any = false;
        #[cfg(test)]
        let mut eligible = Vec::new();
        for (i, _) in self.members(index) {
            control.check_cancelled()?;
            if run.statuses[i] == 0 {
                any = true;
                denominator += run.records[i].length;
                #[cfg(test)]
                eligible.push(i);
            }
        }
        if !denominator.is_finite() {
            return Err(Error::Numerical(format!(
                "nonfinite eligible length in COMPASS loop {index}"
            )));
        }
        let closing = self.closing[index].record;
        let mut step = Step {
            denominator: if any { denominator } else { -1.0 },
            before: None,
            after: None,
            outcome: Outcome::Adjusted,
            #[cfg(test)]
            eligible,
        };
        if !any || denominator < 0.0 {
            step.outcome = if any {
                Outcome::NegativeDenominator
            } else {
                Outcome::NoEligible
            };
            run.statuses[closing] |= UNADJUSTABLE;
        } else if denominator == 0.0 {
            step.outcome = Outcome::ZeroLength;
            run.statuses[closing] |= ZERO_LENGTH;
        } else {
            let error = self.residual(index, &run.records, control)?;
            step.before = Some(error);
            for (i, sign) in self.members(index) {
                control.check_cancelled()?;
                if run.statuses[i] == 0 {
                    run.records[i] = correct(run.records[i], error, denominator, sign).checked()?;
                    run.statuses[i] |= PROCESSED;
                    run.adjusted[i] = true;
                }
            }
            step.after = Some(self.residual(index, &run.records, control)?);
        }
        run.statuses[closing] |= PROCESSED;
        Ok(step)
    }
}

impl CompassPrepared {
    pub(super) fn run(&self, control: &SolveControl) -> Result<Run, Error> {
        control.check_cancelled()?;
        let g = &self.forest;
        let mut run = Run {
            records: g.records.clone(),
            statuses: g.statuses.clone(),
            adjusted: vec![false; self.original.len()],
            steps: Vec::with_capacity(self.order.len()),
            positions: Vec::with_capacity(g.nodes.len()),
            merged: None,
        };
        for &index in &self.order {
            control.check_cancelled()?;
            let step = g.adjust(index, &mut run, control)?;
            run.steps.push(step);
        }
        for node in &g.nodes {
            control.check_cancelled()?;
            let position = if let Some(p) = node.parent {
                let d = forward(run.records[node.record]);
                std::array::from_fn(|a| run.positions[p][a] + d[a])
            } else {
                node.fix.map_or([0.; 3], |i| self.fixes[i].feet)
            };
            if !finite(position) {
                return Err(Error::Numerical(
                    "nonfinite COMPASS station coordinates".into(),
                ));
            }
            run.positions.push(position);
        }
        if self.input.options.merge_measurements {
            run.merged = Some(self.merged_rows(&run, control)?);
        }
        Ok(run)
    }
}
