use std::fmt::Display;

use crate::{
    align::structs::{Cloud, Seed},
    alphabet::AminoAcid,
    log_sum, max_f32,
    structs::{
        profile::{BackgroundLoop, CoreToCore, Emission, Transition},
        Profile, Sequence,
    },
    util::{log_add, MaxAssign},
};

use super::{
    structs::{Ad, BackgroundState::*, Bound, Cell, CloudMatrix, CoreState::*, NewDpMatrix},
    Nats,
};

#[derive(Clone)]
pub struct CloudSearchParams {
    pub gamma: usize,
    pub alpha: f32,
    pub beta: f32,
}

impl Display for CloudSearchParams {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "γ{} α{} β{}", self.gamma, self.alpha, self.beta)
    }
}

impl Default for CloudSearchParams {
    fn default() -> Self {
        CloudSearchParams {
            gamma: 5,
            alpha: 12.0,
            beta: 20.0,
        }
    }
}

impl CloudSearchParams {
    pub fn trim_thresh(&self, a: f32, b: f32) -> f32 {
        (a - self.alpha).max(b - self.beta)
    }

    pub fn scale(&self, scalar: f32) -> Self {
        Self {
            gamma: (self.gamma as f32 * scalar) as usize,
            alpha: self.alpha * scalar,
            beta: self.beta * scalar,
        }
    }
}

/// A rectangle of DP cells that cloud search is not allowed to prune.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ForcedRect {
    pub seq_start: usize,
    pub prf_start: usize,
    pub seq_end: usize,
    pub prf_end: usize,
}

impl ForcedRect {
    /// The smallest rectangle that holds both the last anti-diagonal of a
    /// forward cloud and the first anti-diagonal of a backward cloud, grown
    /// by `pad` cells on every side and clamped to the DP matrix.
    pub fn connecting(fwd: &Cloud, bwd: &Cloud, pad: usize) -> Self {
        let f = fwd.last();
        let b = bwd.first();
        let seq_lo = f.0.seq_idx.min(b.0.seq_idx);
        let seq_hi = f.1.seq_idx.max(b.1.seq_idx);
        let prf_lo = f.1.prf_idx.min(b.1.prf_idx);
        let prf_hi = f.0.prf_idx.max(b.0.prf_idx);
        Self {
            seq_start: seq_lo.saturating_sub(pad).max(1),
            prf_start: prf_lo.saturating_sub(pad).max(1),
            seq_end: (seq_hi + pad).min(fwd.seq_len),
            prf_end: (prf_hi + pad).min(fwd.prf_len),
        }
    }

    pub fn num_cells(&self) -> usize {
        (self.seq_end + 1 - self.seq_start) * (self.prf_end + 1 - self.prf_start)
    }

    /// The part of the rectangle that lies on anti-diagonal `ad`.
    pub fn bound_at(&self, ad: usize) -> Option<Bound> {
        if self.seq_start > self.seq_end || self.prf_start > self.prf_end {
            return None;
        }
        if ad < self.seq_start + self.prf_start || ad > self.seq_end + self.prf_end {
            return None;
        }
        let lo = self.prf_start.max(ad.saturating_sub(self.seq_end));
        let hi = self.prf_end.min(ad - self.seq_start);
        if lo > hi {
            return None;
        }
        Some(Bound(
            Cell {
                prf_idx: hi,
                seq_idx: ad - hi,
            },
            Cell {
                prf_idx: lo,
                seq_idx: ad - lo,
            },
        ))
    }
}

#[derive(Default, Debug, PartialEq)]
pub struct CloudSearchResults {
    pub max_score: Nats,
    pub max_score_within: Nats,
    pub num_cells_computed: usize,
}

#[inline]
pub fn compute_backward_cells<M>(
    prf: &Profile,
    seq: &Sequence,
    mx: &mut M,
    prf_idx: usize,
    seq_idx: usize,
) where
    M: NewDpMatrix,
{
    let residue = AminoAcid::from_u8(seq.digital_bytes[seq_idx + 1]);

    // note: the Backward recurrence is somewhat counterintuitive,
    //       since it is derived by inverting all of the transitions
    //       in the profile HMM
    //
    //       consequently, when any specific state contributes score
    //       to a Backward cell, the source cell is always the same
    //
    //       i.e., the following source states/cells are used for each
    //       of the following Backward cell computations

    let m_src = M(prf_idx + 1);
    let i_src = I(prf_idx);
    let d_src = D(prf_idx + 1);

    let m_src_cell = m_src.cell_at(seq_idx + 1);
    let i_src_cell = i_src.cell_at(seq_idx + 1);
    let d_src_cell = d_src.cell_at(seq_idx);

    let m_dest = M(prf_idx);
    let m_cell = m_dest.cell_at(seq_idx);

    mx[m_cell] = log_sum!(
        mx[m_src_cell] + prf[CoreToCore(m_dest, m_src)] + prf[Emission(m_src, residue)],
        mx[i_src_cell] + prf[CoreToCore(m_dest, i_src)] + prf[Emission(i_src, residue)],
        mx[d_src_cell] + prf[CoreToCore(m_dest, d_src)],
        mx[(E, seq_idx)]
    );

    let i_dest = I(prf_idx);
    let i_cell = i_dest.cell_at(seq_idx);

    mx[i_cell] = log_sum!(
        mx[m_src_cell] + prf[CoreToCore(i_dest, m_src)] + prf[Emission(m_src, residue)],
        mx[i_src_cell] + prf[CoreToCore(i_dest, i_src)] + prf[Emission(i_src, residue)]
    );

    let d_dest = D(prf_idx);
    let d_cell = d_dest.cell_at(seq_idx);

    mx[d_cell] = log_sum!(
        mx[m_src_cell] + prf[CoreToCore(d_dest, m_src)] + prf[Emission(m_src, residue)],
        mx[d_src_cell] + prf[CoreToCore(d_dest, d_src)],
        mx[(E, seq_idx)]
    );

    mx[(B, seq_idx)] = log_sum!(
        mx[(B, seq_idx)],
        mx[m_src_cell]
            + prf.transition_score(Transition::BM as usize, prf_idx)
            + prf[Emission(m_src, residue)]
    );
}

pub fn cloud_search_bwd<M>(
    prf: &Profile,
    seq: &Sequence,
    seed: &Seed,
    mx: &mut M,
    params: &CloudSearchParams,
    cloud: &mut Cloud,
) -> CloudSearchResults
where
    M: CloudMatrix,
{
    cloud_search_bwd_forced(prf, seq, seed, mx, params, cloud, None)
}

/// Backward cloud search that keeps every cell of `rect` in the cloud.
pub fn cloud_search_bwd_forced<M>(
    prf: &Profile,
    seq: &Sequence,
    seed: &Seed,
    mx: &mut M,
    params: &CloudSearchParams,
    cloud: &mut Cloud,
    rect: Option<ForcedRect>,
) -> CloudSearchResults
where
    M: CloudMatrix,
{
    let mut num_cells = 0usize;
    let mut max_score = -f32::INFINITY;
    let mut max_score_within = -f32::INFINITY;

    let prf_end = seed.prf_end.min(prf.length);
    let seq_end = seed.seq_end.min(seq.length);

    let ad_start = prf_end + seq_end;
    let seed_ad_start = seed.seq_start + seed.prf_start;
    let min_ad = 2usize;
    let gamma_ad = (ad_start - params.gamma).max(min_ad);

    cloud.reuse(seq.length, prf.length);
    let cell_start = Cell {
        prf_idx: prf_end,
        seq_idx: seq_end,
    };

    cloud.append(Bound(cell_start, cell_start));

    // precompute background (C) scores
    let seq_idx = cell_start.seq_idx + 1;
    let num_loops = seq.length as f32 - cell_start.seq_idx as f32 - 1.0;
    mx[(C, seq_idx)] = num_loops * prf[BackgroundLoop(C)]
        + prf.special_transitions[Profile::C_IDX][Profile::SPECIAL_MOVE_IDX];

    (1..=cell_start.seq_idx).rev().for_each(|seq_idx| {
        mx[(C, seq_idx)] = mx[(C, seq_idx + 1)] + prf[BackgroundLoop(C)];
        mx[(E, seq_idx)] =
            mx[(C, seq_idx)] + prf.special_transitions[Profile::E_IDX][Profile::SPECIAL_MOVE_IDX];
    });

    // a forced rectangle may reach past the seed end, so the rows after
    // the seed end need C/E scores as well
    let mut first_ad = cell_start.idx();
    if let Some(r) = &rect {
        (cell_start.seq_idx + 1..=seq.length).for_each(|seq_idx| {
            mx[(C, seq_idx)] = (seq.length - seq_idx) as f32 * prf[BackgroundLoop(C)]
                + prf.special_transitions[Profile::C_IDX][Profile::SPECIAL_MOVE_IDX];
            mx[(E, seq_idx)] = mx[(C, seq_idx)]
                + prf.special_transitions[Profile::E_IDX][Profile::SPECIAL_MOVE_IDX];
        });
        first_ad = first_ad.max((r.seq_end + r.prf_end).min(seq.length + prf.length));
    }

    for idx in (min_ad..=first_ad).rev() {
        let keep = rect.and_then(|r| r.bound_at(idx));
        // anti-diagonals past the seed end hold only forced cells
        let before_seed = idx > cell_start.idx();
        if before_seed && keep.is_none() {
            continue;
        }

        let co_located_bound = &cloud[Ad((idx + 3).min(seq.length + prf.length))];
        mx.reset_ad(co_located_bound);

        let bound = &mut cloud[Ad(idx)];
        match (&keep, before_seed) {
            (Some(k), true) => bound.replace_with(k),
            (Some(k), false) => bound.merge(k),
            _ => {}
        }
        let mut max_score_in_ad = -f32::INFINITY;
        bound.iter().for_each(|c| {
            compute_backward_cells(prf, seq, mx, c.prf_idx, c.seq_idx);
            max_score_in_ad = max_f32!(
                max_score_in_ad,
                mx[c.m_cell()],
                mx[c.i_cell()],
                mx[c.d_cell()]
            );
            num_cells += 1;
        });

        max_score.max_assign(max_score_in_ad);
        if idx > seed_ad_start {
            max_score_within.max_assign(max_score)
        }

        if before_seed {
            continue;
        }

        if idx <= gamma_ad {
            let thresh = params.trim_thresh(max_score_in_ad, max_score);
            match &keep {
                Some(k) => mx.trim_ad_keeping(bound, thresh, k),
                None => mx.trim_ad(bound, thresh),
            }

            if bound.is_empty() {
                break;
            }
        }

        cloud.advance_reverse();
    }

    cloud.ad_start += 1;

    (1..=cell_start.seq_idx).rev().for_each(|seq_idx| {
        mx[(N, seq_idx)] = log_sum!(
            mx[(N, seq_idx + 1)] + prf[BackgroundLoop(N)],
            mx[(B, seq_idx)] + prf.special_transitions[Profile::N_IDX][Profile::SPECIAL_MOVE_IDX]
        );
    });
    CloudSearchResults {
        max_score: Nats(max_score),
        max_score_within: Nats(max_score_within),
        num_cells_computed: num_cells,
    }
}

#[inline]
pub fn compute_forward_cells<M>(
    prf: &Profile,
    seq: &Sequence,
    mx: &mut M,
    prf_idx: usize,
    seq_idx: usize,
) where
    M: NewDpMatrix,
{
    let residue = AminoAcid::from_u8(seq.digital_bytes[seq_idx]);

    // match state
    let m_dest = M(prf_idx);
    let m_cell = (m_dest, seq_idx);

    let m_src = M(prf_idx - 1);
    let i_src = I(prf_idx - 1);
    let d_src = D(prf_idx - 1);

    let m_src_cell = (m_src, seq_idx - 1);
    let i_src_cell = (i_src, seq_idx - 1);
    let d_src_cell = (d_src, seq_idx - 1);

    mx[m_cell] = log_sum!(
        mx[m_src_cell] + prf[CoreToCore(m_src, m_dest)],
        mx[i_src_cell] + prf[CoreToCore(i_src, m_dest)],
        mx[d_src_cell] + prf[CoreToCore(d_src, m_dest)],
        mx[(B, seq_idx - 1)] + prf.transition_score(Transition::BM as usize, prf_idx - 1)
    ) + prf[Emission(m_dest, residue)];

    // insert state
    let i_dest = I(prf_idx);
    let i_cell = (i_dest, seq_idx);

    let m_src = M(prf_idx);
    let i_src = I(prf_idx);

    let m_src_cell = (m_src, seq_idx - 1);
    let i_src_cell = (i_src, seq_idx - 1);

    mx[i_cell] = log_sum!(
        mx[m_src_cell] + prf[CoreToCore(m_src, i_dest)],
        mx[i_src_cell] + prf[CoreToCore(i_src, i_dest)]
    ) + prf[Emission(i_dest, residue)];

    // delete state
    let d_dest = D(prf_idx);
    let d_cell = (d_dest, seq_idx);

    let m_src = M(prf_idx - 1);
    let d_src = D(prf_idx - 1);

    let m_src_cell = (m_src, seq_idx);
    let d_src_cell = (d_src, seq_idx);

    mx[d_cell] = log_sum!(
        mx[m_src_cell] + prf[CoreToCore(m_src, d_dest)],
        mx[d_src_cell] + prf[CoreToCore(d_src, d_dest)]
    );

    mx[(E, seq_idx)] = log_sum!(mx[m_cell], mx[d_cell], mx[(E, seq_idx)]);
}

pub fn cloud_search_fwd<M>(
    prf: &Profile,
    seq: &Sequence,
    seed: &Seed,
    mx: &mut M,
    params: &CloudSearchParams,
    cloud: &mut Cloud,
) -> CloudSearchResults
where
    M: CloudMatrix,
{
    cloud_search_fwd_forced(prf, seq, seed, mx, params, cloud, None)
}

/// Forward cloud search that keeps every cell of `rect` in the cloud.
pub fn cloud_search_fwd_forced<M>(
    prf: &Profile,
    seq: &Sequence,
    seed: &Seed,
    mx: &mut M,
    params: &CloudSearchParams,
    cloud: &mut Cloud,
    rect: Option<ForcedRect>,
) -> CloudSearchResults
where
    M: CloudMatrix,
{
    let mut num_cells = 0usize;
    let mut max_score = -f32::INFINITY;
    let mut max_score_within = -f32::INFINITY;

    let ad_start = seed.seq_start + seed.prf_start;
    let seed_ad_end = seed.seq_end + seed.prf_end;
    let gamma_ad = ad_start + params.gamma;
    let max_ad = seq.length + prf.length;

    let cell_start = Cell {
        prf_idx: seed.prf_start,
        seq_idx: seed.seq_start,
    };

    cloud.append(Bound(cell_start, cell_start));

    // precompute background (N) scores
    let seq_idx = cell_start.seq_idx - 1;
    let num_loops = seq_idx;
    mx[(N, seq_idx)] = num_loops as f32 * prf[BackgroundLoop(N)];
    mx[(B, seq_idx)] =
        mx[(N, seq_idx)] + prf.special_transitions[Profile::N_IDX][Profile::SPECIAL_MOVE_IDX];
    (cell_start.seq_idx..=seq.length).for_each(|seq_idx| {
        mx[(N, seq_idx)] = mx[(N, seq_idx - 1)] + prf[BackgroundLoop(N)];
        mx[(B, seq_idx)] =
            mx[(N, seq_idx)] + prf.special_transitions[Profile::N_IDX][Profile::SPECIAL_MOVE_IDX];
    });

    // a forced rectangle may reach before the seed start, so the rows
    // before the seed start need N/B scores as well
    let mut first_ad = ad_start;
    if let Some(r) = &rect {
        (0..cell_start.seq_idx.saturating_sub(1)).for_each(|seq_idx| {
            mx[(N, seq_idx)] = seq_idx as f32 * prf[BackgroundLoop(N)];
            mx[(B, seq_idx)] = mx[(N, seq_idx)]
                + prf.special_transitions[Profile::N_IDX][Profile::SPECIAL_MOVE_IDX];
        });
        first_ad = first_ad.min(r.seq_start + r.prf_start);
    }

    for idx in first_ad..=max_ad {
        let keep = rect.and_then(|r| r.bound_at(idx));
        // anti-diagonals before the seed start hold only forced cells
        let before_seed = idx < ad_start;
        if before_seed && keep.is_none() {
            continue;
        }

        let co_located_bound = &cloud[Ad(idx.saturating_sub(3))];
        mx.reset_ad(co_located_bound);

        let bound = &mut cloud[Ad(idx)];
        match (&keep, before_seed) {
            (Some(k), true) => bound.replace_with(k),
            (Some(k), false) => bound.merge(k),
            _ => {}
        }
        let mut max_score_in_ad = -f32::INFINITY;
        bound.iter().for_each(|c| {
            compute_forward_cells(prf, seq, mx, c.prf_idx, c.seq_idx);
            max_score_in_ad = max_f32!(
                max_score_in_ad,
                mx[c.m_cell()],
                mx[c.i_cell()],
                mx[c.d_cell()]
            );
            num_cells += 1;
        });

        max_score.max_assign(max_score_in_ad);
        if idx < seed_ad_end {
            max_score_within.max_assign(max_score)
        }

        if before_seed {
            continue;
        }

        if idx >= gamma_ad {
            let thresh = params.trim_thresh(max_score_in_ad, max_score);
            match &keep {
                Some(k) => mx.trim_ad_keeping(bound, thresh, k),
                None => mx.trim_ad(bound, thresh),
            }

            if bound.is_empty() {
                break;
            }
        }

        cloud.advance_forward();
    }

    cloud.ad_end -= 1;

    (cell_start.seq_idx..=seq.length).for_each(|seq_idx| {
        mx[(C, seq_idx)] = log_sum!(
            mx[(C, seq_idx - 1)] + prf[BackgroundLoop(C)],
            mx[(E, seq_idx)] + prf.special_transitions[Profile::E_IDX][Profile::SPECIAL_MOVE_IDX]
        );
    });

    CloudSearchResults {
        max_score: Nats(max_score),
        max_score_within: Nats(max_score_within),
        num_cells_computed: num_cells,
    }
}
