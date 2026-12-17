use std::time::{Duration, Instant};

use derive_builder::Builder;
use libnail::{
    align::{
        cloud_search_bwd, cloud_search_bwd_forced, cloud_search_fwd, cloud_search_fwd_forced,
        null_one_score, p_value,
        structs::{
            AdMatrixLinear, BackgroundState, Cloud,
            Relationship::{Disjoint, Intersecting},
            RowBounds, Seed,
        },
        Bits, CloudSearchParams, ForcedRect, Nats,
    },
    structs::{Profile, Sequence},
};

use crate::args::SearchArgs;

use super::StageResult;

pub type CloudStageResult = StageResult<RowBounds, CloudStageStats>;

#[derive(Builder, Default)]
#[builder(setter(strip_option), default)]
pub struct CloudStageStats {
    pub forward_cells: usize,
    pub backward_cells: usize,
    pub score: Bits,
    pub p_value: f64,
    pub memory_init_time: Duration,
    pub forward_time: Duration,
    pub backward_time: Duration,
    pub merge_time: Duration,
    pub trim_time: Duration,
    pub reorient_time: Duration,
}

pub trait CloudSearchStage: dyn_clone::DynClone + Send + Sync {
    fn run(&mut self, prf: &Profile, seq: &Sequence, seed: &Seed) -> CloudStageResult;
}

dyn_clone::clone_trait_object!(CloudSearchStage);

#[derive(Default, Clone)]
pub struct FullDpCloudSearchStage {}

impl CloudSearchStage for FullDpCloudSearchStage {
    fn run(&mut self, profile: &Profile, target: &Sequence, _seed: &Seed) -> CloudStageResult {
        let mut row_bounds = RowBounds::default();
        row_bounds.fill_rectangle(1, 1, target.length, profile.length);

        StageResult::Passed {
            data: row_bounds,
            stats: CloudStageStats::default(),
        }
    }
}

#[derive(Default, Clone)]
pub struct DefaultCloudSearchStage {
    mx: AdMatrixLinear,
    fwd_cloud: Cloud,
    bwd_cloud: Cloud,
    params: CloudSearchParams,
    max_attempts: usize,
    param_scale_factor: f32,
    p_value_threshold: f64,
}

impl DefaultCloudSearchStage {
    pub fn new(args: &SearchArgs) -> Self {
        Self {
            params: CloudSearchParams {
                gamma: args.pipeline_args.gamma,
                alpha: args.pipeline_args.alpha,
                beta: args.pipeline_args.beta,
            },
            p_value_threshold: args.pipeline_args.cloud_pvalue_threshold,
            max_attempts: args.pipeline_args.cloud_max_join_attempts,
            param_scale_factor: args.pipeline_args.cloud_param_scale_factor,
            ..Default::default()
        }
    }
}

impl CloudSearchStage for DefaultCloudSearchStage {
    fn run(&mut self, prf: &Profile, seq: &Sequence, seed: &Seed) -> CloudStageResult {
        let now = Instant::now();
        let mut stats = CloudStageStatsBuilder::default();
        let mut row_bounds = RowBounds::new(seq.length);
        stats.memory_init_time(now.elapsed());

        let mut fwd_results = None;
        let mut bwd_results = None;
        let mut raw_cloud_score = None;

        for num_attempts in 0..self.max_attempts {
            let now = Instant::now();
            self.mx.reuse(seq.length);
            self.fwd_cloud.reuse(seq.length, prf.length);
            self.bwd_cloud.reuse(seq.length, prf.length);
            stats.memory_init_time(now.elapsed());

            let params = self
                .params
                .scale(1.0 + (num_attempts as f32 * self.param_scale_factor));

            let now = Instant::now();
            fwd_results = Some(cloud_search_fwd(
                prf,
                seq,
                seed,
                &mut self.mx,
                &params,
                &mut self.fwd_cloud,
            ));
            stats.forward_time(now.elapsed());

            raw_cloud_score = Some(Nats(
                self.mx[(BackgroundState::C, seed.seq_end)]
                    + prf.special_transition_score(Profile::C_IDX, Profile::SPECIAL_MOVE_IDX),
            ));

            let now = Instant::now();
            self.mx.reuse(seq.length);
            stats.memory_init_time(now.elapsed());

            let now = Instant::now();
            bwd_results = Some(cloud_search_bwd(
                prf,
                seq,
                seed,
                &mut self.mx,
                &params,
                &mut self.bwd_cloud,
            ));
            stats.backward_time(now.elapsed());

            match self.fwd_cloud.anti_diagonal_relationship(&self.bwd_cloud) {
                Disjoint(_) => {
                    if num_attempts + 1 >= self.max_attempts {
                        // The clouds never met. Search once more, this time
                        // keeping every cell of the padded rectangle that
                        // spans the gap between them.
                        let rect = ForcedRect::connecting(&self.fwd_cloud, &self.bwd_cloud, 100);
                        self.mx.reuse(seq.length);
                        self.fwd_cloud.reuse(seq.length, prf.length);
                        self.bwd_cloud.reuse(seq.length, prf.length);

                        fwd_results = Some(cloud_search_fwd_forced(
                            prf,
                            seq,
                            seed,
                            &mut self.mx,
                            &params,
                            &mut self.fwd_cloud,
                            Some(rect),
                        ));

                        raw_cloud_score = Some(Nats(
                            self.mx[(BackgroundState::C, seed.seq_end)]
                                + prf.special_transition_score(
                                    Profile::C_IDX,
                                    Profile::SPECIAL_MOVE_IDX,
                                ),
                        ));

                        self.mx.reuse(seq.length);

                        bwd_results = Some(cloud_search_bwd_forced(
                            prf,
                            seq,
                            seed,
                            &mut self.mx,
                            &params,
                            &mut self.bwd_cloud,
                            Some(rect),
                        ));

                        let joined = matches!(
                            self.fwd_cloud.cloud_relationship(&self.bwd_cloud),
                            Intersecting(_)
                        );

                        if !joined {
                            return StageResult::Filtered {
                                stats: stats.build().unwrap(),
                            };
                        }
                    }
                }
                Intersecting(_) => break,
            };
        }

        let (fwd_results, bwd_results, raw_cloud_score) =
            match (fwd_results, bwd_results, raw_cloud_score) {
                (Some(f), Some(b), Some(s)) => (f, b, s),
                _ => unreachable!("finished cloud search without results"),
            };

        stats.backward_cells(bwd_results.num_cells_computed);
        stats.forward_cells(fwd_results.num_cells_computed);

        // let raw_cloud_score = cloud_score(&fwd_results, &bwd_results);

        // the null one is the denominator in the probability ratio
        let null_one = null_one_score(seq.length);

        let cloud_score = (raw_cloud_score - null_one).to_bits();

        let cloud_p_value = p_value(cloud_score, prf.fwd_lambda, prf.fwd_tau);
        stats.score(cloud_score);
        stats.p_value(cloud_p_value);

        if cloud_p_value >= self.p_value_threshold {
            return StageResult::Filtered {
                stats: stats.build().unwrap(),
            };
        }

        let now = Instant::now();
        self.fwd_cloud.merge(&self.bwd_cloud);
        stats.merge_time(now.elapsed());

        self.fwd_cloud.square_corners();

        let now = Instant::now();
        let trim_result = self.fwd_cloud.trim_wings();
        stats.trim_time(now.elapsed());

        match trim_result {
            Ok(_) => {
                let now = Instant::now();
                row_bounds.fill_from_cloud(&self.fwd_cloud);
                stats.reorient_time(now.elapsed());
            }
            // TODO: probably want to do something else/extra here
            Err(_) => {
                row_bounds.fill_rectangle(
                    seed.seq_start,
                    seed.prf_start,
                    seed.seq_end,
                    seed.prf_end,
                );
            }
        }

        StageResult::Passed {
            data: row_bounds,
            stats: stats.build().unwrap(),
        }
    }
}
