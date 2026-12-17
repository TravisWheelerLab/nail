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

### Added
- added struct `ForcedRect`
- added functions `align::cloud_search_fwd_forced()`, `align::cloud_search_bwd_forced()`
- added method `CloudMatrix::trim_ad_keeping()`

## [0.7.0] - 2026-11-19

### Added
- added methods `Sequence::from_fasta()`, `Profile::from_p7hmm()`
- added struct `Cutoff`
- added fields `gathering`, `trusted`, `noise` to struct `Profile`
- added methods `ProfileBuilder::{gathering(), trusted(), noise()}`

### Changed
- `rust-version` is 1.87, and keywords and a category are set
- `UTF8_TO_DIGITAL_AMINO`, `AMINO_INVERSE_MAP`, `AMINO_INVERSE_MAP_LOWER` and `AminoUtilsDigital::{to_utf8_byte_amino(), to_lower_utf8_byte_amino()}` now map `*` to and from the nonresidue code 27
- `Profile::serialize()` and `Profile::deserialize()` now carry the cutoffs
- renamed fields `Seed::{prf, seq}` to `prf_pos`, `seq_pos`, which hold `usize` positions instead of `String` names
- `Profile::from_blosum_62_and_seq()` sets tau to `2.33 - 1.34 ln(L)`, a fit to `hmmbuild --singlemx`; the old closed form sat about 0.34 bits above hmmbuild's tau, so p-values for sequence queries are now about 21% smaller
- `Sequence::from_fasta()` reports a residue outside the alphabet as a character, such as `'1'`, instead of a decimal byte

### Removed
- removed method `Sequence::amino_from_fasta()`
- removed dependency `seq_io`
- removed method `Profile::calibrate_tau()`; nothing called it, and `Profile::from_blosum_62_and_seq()` sets tau from a closed form
- removed dev-dependency `colored`; nothing used it
- removed the `DataSize` derive from enum `Alphabet` and struct `Profile`
- removed dependency `datasize`

### Fixed
- fixed `util::relative_entropy()` returning NaN for a vector with a zero probability; a zero now adds nothing, as in Easel
- fixed `Profile::from_blosum_62_and_seq()` setting lambda to NaN for a sequence containing `*`; a zero probability now adds nothing to the relative entropy, as in Easel
- fixed `Profile::from_p7hmm()` panicking on a `STATS` line with fewer than four values; it now returns an error quoting the line
- fixed `Profile::from_p7hmm()` panicking on a model whose `LENG` is missing or 0, or that has more rows than its `LENG`; each is an error
- fixed `Profile::from_blosum_62_and_seq()` panicking on a sequence with no residues; it returns an error naming the sequence
- fixed `Sequence::from_fasta()` rejecting `*`, the stop codon; it now reads it as the nonresidue code 27, as HMMER does
- fixed `p_value()` returning more than 1 for a score below tau; it now returns 1, as HMMER does
- fixed `Sequence::from_fasta()` failing on a record with CRLF line endings; it skips `\r` as it skips `\n`
- fixed `Sequence::from_fasta()` ending a record's name only at a space; it ends the name at any whitespace, so a tab no longer lands inside it
- fixed `ProfileBuilder::build()` reporting a missing Forward lambda as `missing: tau`; it now reports `missing: lambda`
- fixed the digital codes of the degenerate residues B, J, Z, O, U and X, which sequences and profiles numbered differently; a degenerate target residue scored as another residue or as `-inf`, and an O in a sequence query made `fwd_lambda` NaN
    - const `UTF8_TO_DIGITAL_AMINO`, consts `AMINO_INVERSE_MAP`, `AMINO_INVERSE_MAP_LOWER` and methods `AminoUtilsDigital::{to_utf8_byte_amino(), to_lower_utf8_byte_amino()}` now follow the order of enum `AminoAcid`: B 21, J 22, Z 23, O 24, U 25, X 26
    - method `Alphabet::ambiguity_map()` lists B, J, Z, O, U, X in that order and maps X to all 20 canonical residues, so X scores as their background-weighted mean instead of `-inf`
    - null2 scores O as K and U as C; it had the two swapped

## [0.6.0] - 2026-7-31

### Added
- added fields `profile_name`, `target_name` to struct `AlignmentBuilder`
- added struct `AlignmentStats`
- added variants `Length`, `Pid`, `MatchCount`, `MismatchCount`, `GapOpenCount`, `GapCount`, to enum `Field`
- added field `stats: AlignmentStats` to struct `Alignment` 

### Changed
- struct `DisplayStrings` now derives `PartialEq`
- function `map_posterior_probability_to_bin_byte()` renamed to `map_posterior_probability_to_bin_byte_utf8()`

<!-- ************* -->

## [0.5.1] - 2026-7-10

### Changed
- struct `Profile` now derives `PartialEq`

## [0.5.0] - 2026-3-19

### Added
- added struct `AmbiguityMap`
- added traits `AminoUtilsUtf8` and `AminoUtilsDigital`
- added enum `Transition` 
- added mod `profile::blosum62`
- added struct `ProfileBuilder`
- added function `Profile::from_blosum62_and_seq()`

### Changed
- Profile::from_blosum_62_and_seq() now estimates tau with a closed-form solution
- renamed `Profile.forward_tau` and `Profile.forward_lambda` to `fwd_tau` and `fwd_lambda`
- renamed `Profile.consensus_sequence_bytes_utf8` to `consensus_seq_bytes_utf8`
- moved `Alphabet` and`AminoAcid` to mod `alphabet`
- split self mutating functions from trait `VecMath` into new trait `VecMathMut`
- struct `Seed` now has `prf`, `seq`, `e_value` fields (probably temporary)

### Removed
- removed transition index constants under `Profile` namespace
- removed `Hmm` struct
- removed function `Profile::new()`

### Fixed

- fixed boundary condition bugs in `forward()`, `backward()`, and `posterior()`

## [0.4.0] - 2025-6-18

### Added
- added `PartialEq` and `PartialOrd` impls for `Bits` and `Nats`
- added struct `Cell`
- added struct `CloudImage` for better cloud visualization API
- added structs `AdMatrixSparse`, `AdMatrixLinear`, `AdMatrixQuadratic`
- added enum `AminoAcid`
- added traits `CoreCellIndexable`, `BackgroundCellIndexable`
- added enums `CoreState`, `BackgroundState`
- added structs `Emission`, `CoreToCore`, `BackgroundLoop`, `CoreEntry`
- added traits `MinAssign`, `MaxAssign` and blanket impls
- added macro `assert_eq_pairs!`

### Changed
- `Profile.match_scores` and `Profile.insert_scores` vectors combined into `Profile.emission_scores`
- structs `Sequence`, `Profile` now have an ending pad position
- changed field names on `Seed` struct to use "seq" and "prf" instead of "target" and "profile"
- renamed struct `AntiDiagonal` to `Bound`
- renamed struct `AntiDiagonalBounds` to `Cloud`
- changed cloud search implementation to better match the Forward/Backward recurrence
- renamed trait `VecUtils` to `VecMath`

### Removed
- removed structs `CloudAntiDiagonal`, `CloudMatrixLinear`

## [0.3.0] - 2024-12-23

### Added
- added `min()` to `Score`, `Nats`, and `Bits`
- added `Alignment::vert_string()`
- added consts `Alignment::PROFILE_GAP_BYTE` and `Alignment::TARGET_GAP_BYTE`
- added `TraceStep::is_core_state()`

### Changed
- `Sequence` and `DpMatrixSparse` and now call `shrink_to_fit()` on internal data
- `Profile::raise_relative_entropy()` is now `adjust_mean_relative_entropy()`
    - the mean relative entropy (MRE) can now be raised or lowered
    - the algorithm for raising (MRE) has been improved
- `util::avg_relative_entropy()` is now `mean_relative_entropy()`
- `parse_hmms_from_p7hmm_file(path)` is now `Hmm::from_p7hmm(buf)`
- refactored Alignment struct
    - fields are now grouped into sub-structs
    - refactored AlignmentBuilder for changes
    - added impl for `AsRef\<Alignment\>`
- `DpMatrixSparse` should now resize properly
- `CloudSearchScores` renamed to `CloudSearchResults`, added `num_cells_computed` field
- `TableFormat::update_widths()` now takes a slice of `AsRef\<Alignment\>` instead of `&\[Alignment\]`
- changed the formatting of the output of `Alignment::ali_string()`

### Fixed
- Fixed the score returned from `Forward()` so that it includes N/C state
  transitions from outside of the cloud
- Fixed an alignment boundary computation bug


## [0.2.0] - 2024-07-12

### Added

- added `Nats` and `Bits` structs
- added `AlignmentBuilder` struct
- added `Profile::raise_relative_entropy()`
- added `Profile::calibrate_tau()`
- added `Hmm::from_blosum_62_and_sequence()`
- added `Sequence::random_amino()`
- added several `AntiDiagonal` methods:
    - `valid()`
    - `reset()`
    - `is_default()`
    - `is_single_cell()`
    - `intersects()`
    - `merge() `
    - `replace_with()`
    - `grow_up()`
    - `grow_down()`
    - `grow_left()`
    - `grow_right()`
- added several `AntiDiagonalBounds` methods:
    - `square_corners()`
    - `advance_forward()`
    - `advance_reverse()`
    - `bounding_box()`
    - `left_offset_to()`
    - `right_offset_to()`
    - `cloud_relationship()`
    - `vec_image()`
    - `ascii()`
- added many unit tests for `AntiDiagonal` and `AntiDiagonalBounds`
- added unit tests for `DpMatrixFlat` and `DpMatrixSparse`
- added `debug` Cargo feature:
    - `image` crate dependency
    - `AntiDiagonalBounds::image()` 
- added `VecUtils` trait for some common numerical vector operations

### Changed

- `Nats` and `Bits` structs are now used to represent alignment scores
- most fields on the `Alignment` struct are now `Option<T>`
- renamed `CloudBound` to `AntiDiagonal`
- renamed `AntiDiagonalBounds::join_merge()` to `merge()` and improved merging logic to handle more edge cases
- added `score` field to `Seed` struct
- refactored and improved tabular output

### Removed

- removed `DPMatrix3D` struct

