# Changelog

## 0.3.0 (2026-12-31)

### Breaking

- Only `mem_api`, `output`, the error type and `cli_main` are public. The
  translated functions in `bwa_mem2` are private.
- Functions return a typed `Error` instead of a `String`.
- Paired-end names, to match the new single-end ones:

  | 0.2 | 0.3 |
  | --- | --- |
  | `MemReadPair` | `PairedRead` |
  | `align_pairs` | `align_paired` |
  | `align_pairs_into` | `align_paired_into` |
  | `align_pairs_into_indexed` | `align_paired_into_indexed` |
  | `write_sam_for_pairs` | `write_sam_paired` |

- The program needs the feature `cli`:
  `cargo build --release --features cli`.
- The library reads `http://` and `https://` inputs only with the feature
  `remote`. The program always has it. Without `remote` no dependency needs a C
  compiler, except for the optional mimalloc.
- Commands as input (`'< gzip -dc reads.fq.gz'`) and `ftp://` are not
  supported. Use a pipe and `-` instead.
- Rust 1.89 or later is needed.

### Changed alignments

Upstream bugs are no longer reproduced. `UPSTREAM_BUGS.md` lists them, and
`DEVIATIONS.md` all other differences.
With default options few records change, mostly rescued mates at the ends of
contigs, and pairs on references with an `.alt` file. Index files are
byte-identical to upstream's.

### Added

- Single-end alignment in the library: `SingleRead`, `align_single`,
  `align_single_records`, `align_single_into`, `align_single_into_indexed` and
  `write_sam_single`.
- Alignments as data instead of SAM text: `align_single_records` and
  `align_paired_records`.
- `MemAligner::from_fasta` builds an index in memory, and `build_index` writes
  one to files.
- `set_intra_contig_preset`, `set_insert_size` and `batch_bases`.
- In-memory reads may lack qualities, as from FASTA.
- The feature `validateinput` checks the whole index when it is loaded.

### Fixes

- Errors in files, reads and options are reported instead of ending the process
  with a panic. Damaged or truncated input is an error.
- `mem -o` and `index` refuse to overwrite their own input.
- The output does not depend on the CPU, nor on the number of threads if `-K`
  is given.

### Improvements

- The vector instructions, up to AVX-512BW, are chosen at run time. One program
  works on every x86-64 CPU, without `target-cpu` flags.
- Indexes load faster.
- Reading, alignment and writing overlap, with bounded memory.
- Remote inputs do not need `curl` or `wget`.
- The tests run on Linux, Windows and macOS.

## 0.2.2 (2026-07-02)

The changes up to this version were not recorded.
