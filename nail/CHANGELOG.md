# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

<!---
## [Unreleased]
### Added
### Changed
### Deprecated
### Removed
### Fixed
### Security
-->
## [Unreleased]

### Fixed
- fixed the cloud search stage filtering a seed whose forward and backward clouds are still disjoint after the last attempt; it now searches once more, keeping every cell of a rectangle that spans the gap between the two clouds, padded by 100 cells on each side

## [0.8.0] - 2026-11-19

### Added
- added enum `stats::SetupTimed`
- added variant `Setup` to enum `stats::SerialTimed`
- added a setup branch (query index, target index, pipeline build) and a top-level `[misc.]` to the `-s` runtime tree, so it accounts for the whole wall time
- added leaves `db write`, `slice`, `decide`, `merge` to the seeding branch of the `-s` runtime tree
- added method `Stats::set_num_threads()`
- added method `Stats::add_align_iteration()`
- added per-iteration rows under the `align` leaf of the `-s` runtime tree in `--seed-mode prog`, with an iteration count on the leaf
- added dependency `libsail` 0.4.2
- added struct `io::Records`
- added methods `Fasta::name()`, `P7Hmm::get()`, `Queries::name()`
- added CLI param `--seeds-format`, which sets whether `--seeds` and `--seeds-out` name queries and targets by position, the default, or by name
- added enum `args::SeedsFormat`
- added methods `Records::position()`, `Fasta::position()`
- added functions `io::write_named_seeds()`, `io::parse_position()`, `pipeline::positional_seeds_path()`
- added type `io::FieldToPosition`
- added CLI params `--cut-ga`, `--cut-tc`, `--cut-nc`, which report hits by each profile's domain cutoff in place of `-E`
- added enum `args::CutoffKind`
- added method `ExpertArgs::cutoff_kind()`
- added enum `pipeline::ReportThreshold`
- added field `profile_pos` to struct `PipelineResult`
- added long names to the single-letter `nail search` options: `--threads`, `--summary`, `--alpha`, `--beta`, `--gamma`, `--cloud-max-attempts`, `--cloud-scale-factor`, `--seed-p`, `--cloud-p`, `--forward-p`, `--e-value`, `--target-db-size`; each letter still works

### Changed
- enum `util::FileFormat` now derives `PartialEq`
- `OutputStage::new()` now takes a `ReportThreshold` in place of an E-value
- `build_pipeline()` now takes `&Queries` and runs before seeding
- renamed enum `stats::MmseqsTimed` to `SeedTimed`, and methods `Stats::{set_mmseqs_time(), add_mmseqs_time()}` to `set_seed_time()`, `add_seed_time()`
- the seeding branch of the `-s` runtime tree is labelled `seeding` instead of `seeding (mmseqs)`
- `io::Fasta` and `io::P7Hmm` are now structs over a `libsail::index::Framed` instead of aliases of `Database`, and `Fasta::get()` takes `&self` and a record position instead of a name
- the seeds file from `--seeds-out` names queries and targets by their position in the input file instead of by name
- CLI param `--seeds` reads queries and targets as positions by default; a seeds file that names them loads with `--seeds-format names`
- `Seeds::from_path()` takes a lookup for the query field and one for the target field
- field `Pipeline::profiles` is now `Arc<Vec<Profile>>`, indexed by query position
- field `Pipeline::prf` is now `Option<(usize, Profile)>`
- `Stats::new()` now returns `anyhow::Result<Self>`
- field `Pipeline::targets` is now `Arc<Fasta>`
- variant `Queries::Profile` now holds the parsed profiles as `Arc<Vec<Profile>>` instead of a `P7Hmm`, and `read_queries()` parses them
- `write_mmseqs_profile_database()` now takes `&[Profile]` instead of `&P7Hmm`
- the `query index` leaf of the `-s` runtime tree now includes parsing hmm queries, which moved out of `pipeline build`
- struct `PrefilterDb` now reads its split files through `libsail::source::FileSource` instead of reopening a file for every record, and method `PrefilterDb::get()` takes `&self` and returns `Vec<u8>`
- enum `ByteBuffer` now holds `Vec<u8>` instead of `&[u8]`, and has no lifetime
- methods `PrefilterDb::{get(), next_n()}` return an error for a record that does not end in a null byte, where they panicked
- enum `ByteBuffer` now derives `Debug`, `PartialEq`
- the alignment branch of the `-s` runtime tree now prints each stage's derived wall time (share × branch wall), its share, and its cpu time (the sum over threads) under a column header, and the branch line carries thread count, total cpu time and utilization; it printed the raw thread sums before
- the help text of CLI params `--mmseqs-k`, `--mmseqs-s`, `--mmseqs-max-seqs` now opens with a one-line description and quotes the MMseqs2 help text below it
- CLI param `-x` now conflicts with `--tbl-out`, `--ali-out` and `--tbl-format`, so clap rejects the combination; `-x` used to win over all three without a word
- the `jemalloc` feature uses `tikv-jemallocator` 0.6 in place of `jemallocator` 0.3, whose development moved there
- the crate description reads "A profile HMM sequence aligner for amino acids, seeded by MMseqs2"; `rust-version` is 1.88, and keywords and a category are set

### Removed
- removed variant `HmmBuild` from enum `stats::ThreadedTimed`
- removed hidden CLI param `--stats-results-path` and field `DevArgs::stats_results_path`; nothing wrote to it
- removed method `PrefilterDb::open_file()`
- removed dependencies `strum_macros`, `indexmap`, `colored`; nothing used them
- removed mod `io::util`, with enum `ReadState` and trait `ReadSeekExt`
- removed dependency `datasize`
- removed mods `io::database`, `io::impl_rayon`, with struct `Database`, trait `RecordParser` and their helpers
- removed structs `FastaParser`, `P7HmmParser`; their parsing moved to `Sequence::from_fasta()` and `Profile::from_p7hmm()` in libnail
- removed trait `io::ByteBufferExt`
- removed variants `Stockholm`, `Unset` from enum `util::FileFormat`, and its `Default` derive

### Fixed
- fixed `nail search` panicking on a Stockholm query; it now reports that it can't guess the file format
- fixed the `-s` runtime tree printing a time whose fraction rounds up to a whole second as `.100`; the carry now goes into the whole seconds
- fixed `nail search` panicking on a query file that holds only blank lines, or whose first line is not a known format header and is shorter than 11 bytes; blank lines before the first record are now skipped, as HMMER does
- fixed cloud search retries ignoring CLI param `-a` (attempt limit was hardcoded)
- fixed CLI param `-a 0` reaching a panic in cloud search; clap now rejects it
- fixed CLI param `-t 0` failing inside the mmseqs prefilter; clap now rejects it
- fixed the help text of CLI param `-a`, which read as N retries after a first attempt; N counts every attempt
- fixed a target or query fasta with CRLF line endings stopping nail with a parse error
- fixed a fasta header with a tab after the name putting the tab and the next word into the name in the output
- fixed `PrefilterDb::from_path()` placing a record in an empty split file of a prefilter or align db, which could stop `--seed-mode prog` with an error
- fixed the scores of targets and sequence queries that hold B, J, Z, O, U or X; each such residue scored as another residue or as `-inf`, and an O in a sequence query made every E-value for that query NaN
- fixed the errors for CLI params `--prog-n` and `--prog-f` under `--seed-mode static`, which named a `--prog-seed` flag that does not exist; they now name `--seed-mode prog`
- fixed three typos in the `nail search` help text; `-a` and `-f` wrote `ɓ` for β, `-S` wrote "taret", and `--seed-mode` wrote `prog-f` without its `--`
- fixed the `nail search` help for CLI param `--mmseqs-max-seqs`, which showed only the `--seed-mode prog` default; it now states the default for each seed mode
- fixed `nail search` writing a raw cursor-up escape code before each `done` progress line when stdout is not a terminal; the code is written only to a terminal
- fixed the `--cut-*` per-domain warning, the `--max-seqs` saturation warning and the report nail prints when an MMseqs2 command fails going to stdout; they go to stderr
- fixed three file errors that showed only the os error; a `--seeds` file that cannot be opened or read, a query file that cannot be read, and the intermediate seeds file now name the path
- fixed a malformed line in a `--seeds` file panicking or failing without saying where; the error names the line, and the field when one does not parse. Blank lines are skipped
- fixed a `--seeds` seed outside the inputs panicking or failing mid-alignment; a query or target position past the last record fails when the file is read, naming the line, and coordinates outside the profile or target, or a start after its end, fail before cloud search, naming the query and target
- fixed a target or query record that fails to parse being reported without saying which; the error now names the record position, its name, and the file
- fixed the error for a failed `--seed-mode prog` run, which read "progessive seeding failed"
- fixed `PrefilterDb::from_path()` panicking on a malformed mmseqs `.index` line or an unparseable split suffix; each is an error naming the file and line
- fixed the error for an MMseqs2 binary that cannot be run, which said mmseqs2 was not on the system path whatever `--mmseqs-path` held; it now names the path, and mentions the system path only for a bare name

## [0.7.1] - 2026-7-31

### Fixed
- fixed panic on `nail -h`

## [0.7.0] - 2026-7-31

### Added
- added CLI params `--use-accession`, `--tbl-format` 
- added field `use_accession` to struct `AlignConfig`
- added trait `PipelineOutput`
- added structs `TableOutput`, `AlignmentOutput` (both are `impl PipelineOutput`)
- added const `pipeline::output_stage::BLAST_COLUMNS`

### Changed
- refactored pipeline output:
    - struct `OutputStage` refactored using generic `PipelineOutput`
    - struct `Pipeline` now locks output via `Arc<Mutex<OutputStage>>` instead of independently locked writers

### Removed
- removed enum `pipeline::output_stage::HeaderStatus`
- removed field `lock_time` from struct `OutputStageStats`

### Fixed
- fixed "max seqs report" hit (per query) count

<!-- ************* -->

## [0.6.0] - 2026-7-10

### Added
- added CLI param `--mmseqs-path` 
- added error Structs `io::index::{Offset, IndexCollisionError}`
- added warning for `--mmseqs-max-seqs` saturation
- added CLI params `-f`, `-a` for controlling cloud search retries in the event of a failed cloud intersection
- added CLI params `--seed-mode`, `--max-seeds`
- added flag `-hz` for printing help in "zebra" format

### Changed
- trait `IndexInner` is no longer generic over offset type
- trait method `IndexInner::extend()` now returns an error on key collisions
- method `Index::build_chunk()` now panics on key collisions
- renamed function `pipeline::seed_stage::seed_max_seqs()` to `seed_static()`
- renamed  `MmseqsArgs` to `SeedArgs`
- `Seeds::from_path()` now takes parameter `max_seeds: Option<usize>`
- changed CLI flag `--tmp-dir` behavior to use Unix epoch timestamps

### Removed
- removed structs `io::fasta::FastaOffset`, `io::p7hmm::P7HmmOffset`, `io::seeds::SeedOffset`
- removed struct `io::seeds::SeedsIndexInner`
- removed CLI param `--prog-seed`

## [0.5.0] - 2026-3-19

### Added
- added `nail dev` command to CLI
- added `Fasta::from_path_par`
- added `LexicalFastaIndex::from_path`
- added `FileExt` trait for `File` API extensions
- added `Fasta.lengths_iter()`
- added `write_seed_map()`
- added `read_seed_map()`
- added mod `io::database`
- added mod `io::index`
- added mod `io::p7hmm`
- added mod `io::seeds`
- added `SearchArgs::{validate(), write()}`
- added CLI params: `--prog-seed`, `--prog-n`, `--prog-f`
- added consts `mmseqs::consts::{ALIGN_DBTYPE, PREFILTER_DBTYPE}`
- added structs `mmseqs::PrefilterDb, Descriptor, ByteBuffer`
- added methods `MmseqsDbPaths:{destroy(), check(), db_exists(), rmeove_db()}`
- added function `mmseqs:{run_mmseqs_convertalis()}`
- added trait `TableDisplay`
- added method `PipelineResult::stat_string()`
- added enum `stats::MmseqsTimed`
- added mod `util::term`
- added dev CLi options to adjust formatting numeric precision

### Changed
- changed `FastaOffset` length fields to include `_bytes` suffix
- mod `io::rayon` renamed to `io::impl_rayon`
- `LexicalFastaIndex::new()` now also takes `start: Option<u64>` to supply a relative starting offset
- moved `Fasta` struct & related to mod `io::fasta`
- changed mmseqs2 CLI params:
    - removed `--mmseqs-k-score` and `--min-ungapped-score`
    - added `--mmseqs-s`
    - changed default `--mmseqs-k` parameter to k=6
- changed `IoArgs::temp_dir_path` default from "/tmp" to "/tmp-nail"
- split function `run_mmseqs_search()` into `run_mmseqs_align()` and `run_mmseqs_prefilter()`
- added functions `seed_max_seqs(), seed_progressive()`
- changed search pipeline:
    - SeedStage is no longer used (for now)
    - added fields `Pipeline:{profiles, prf}`
    - pipeline now parallelizes over seeds instead of profiles (better performance for unbalanced seed distributions)

### Removed
- removed `--double-seed` option from CLI
- removed method `tab_string()` from structs `AlignStageResult`, CloudStageResult`, `PipelineResult`
- removed unused error structs `ProfileNotFoundError`, `TargetNotFoundError`
- removed field `Pipeline:seed`
- removed struct `DefaultSeedStage`
- removed functions `seed_profile_to_sequence(), seed_sequence_to_sequence()`

### Fixed
- fixed a bug in `FastaParser::offset()`

## [0.4.0] - 2025-6-18

### Added
- added `--version` commmand to CLI
- added `--max-seed` command to dev CLI
- added `MaxSeedStage` to force a seed for every alignment
- added support for `--double-seed` for sequence to sequence search
- added `Fasta.names_iter()`
- added `mmseqs::consts::{BLOSUM_62, BLOSUM_80}`
- added `MmseqsScoreModel`
- added `MmseqsDbPaths.dir()`

### Changed
- changed default `alpha` and `beta` parameters to `10.0` and `16.0`

## [0.3.0] - 2024-12-23

### Added

- added module `io`
    - `Fasta` struct for `Sequence` retrieval streamed from disk
    - `SequenceDatabase` trait for generic search databases
    - submodule `io::rayon`, which includes impls for `rayon` parallel iterators over `SequenceDatabase`s
- added jemalloc support with feature flag `jemalloc`
- added `Stats` module for keeping track of pipeline summary statistics
- search pipeline now uses the `thread_local` crate instead of letting Rayon clone whenever it wants to
- added `stats_results_path` to `OutputArgs` struct
- added `StageResult<S, D>` enum where:
    - `StageResult::Filtered` indicates that the result was filtered, and
    - `StageResult::Passed` indicates that the result should be passed to the next stage
- added `PipelineResult` struct, which captures the `StageResult` returned by each pipeline stage
- added dependency on the `derive_builder` crate
- added `CloudStageStats`, `AlignStageStats`, and `OutputStageStats` structs, each of which has a derived builder struct from the `derive_builder` crate
- added dependency on `indexmap` crate


### Changed

- `OutputArgs.evalue_threshold` field renamed to `e_value_threshold`
- refactored `Pipeline` struct:
    - `output` field is now a clonable `OutputStep` instead of `Arc<Mutex<OutputStep>>`
    - `run()` now returns `anyhow::Result<()>` instead of `anyhow::Result<Vec<Alignment>>`
    - `run()` now keeps better track of filtered results and relevant stats using the `PipelineResult` struct
- refactored pipeline stage structs:
    - they have been renamed from Step to Stage
    - each stage now returns a `StageResult<S, D>` where:
        - `S` is a struct containing observations for pipeline summary statistics
        - `D` is a struct containing the data structure relevant to the stage
    - `OutputStage` now:
        - holds an `Arc<Mutex<T>>` for each individual writer
        - can optionally write any or none of the output categories
        - can now write summary statistics to the `stats_results_path` data for each call to `Pipeline.run()`
- refactored CLI


## [0.2.0] - 2024-07-12

### Added

- added support for sequence to sequence search
- added support for HMM query files
- added `Pipeline` struct
- added `SeedStep`, `CloudStep`, `AlignStep`, and `OutputStep` traits
- added `MmseqsArgs` struct
- added `write_mmseqs_database()` function
- added `write_mmseqs_profile_database()` function
- added `run_mmseqs_search()` function
- added `seeds_from_mmseqs_align_tsv()` function


### Changed

- large scale refactor of file structure
    - all pipeline code was moved around to various files
    - args structs better consolidated in args.rs
    - extension traits moved to `util.rs`
- no longer depend on `hmmbuild` at runtime
- the alignment pipeline is now flexibly configured via the Pipeline struct and step traits
- the default pipeline now runs `mmseqs search` twice at two profile relative entropy targets

### Removed

- removed `seed` and `prep` commands from the CLI
- removed `check_hmmer_installed()`
- removed `viz.rs`

