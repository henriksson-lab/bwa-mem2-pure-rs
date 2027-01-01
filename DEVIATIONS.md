# Deviations from upstream BWA-MEM2

- Format: 1
- Upstream: BWA-MEM2 v2.3-1-g97978f9, commit 97978f950c3a
- Audited: 2026-12-29, 15 rounds
- Not covered: unknown

For valid input and default options the index files are byte-identical to upstream, and so is the
SAM output on real data, except for a few records that upstream bugs change.
`scripts/conformance-bwa.sh` and `scripts/conformance-index-matrix.sh` check this. The cases below differ on
purpose and are not upstream bugs; those are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md).

### BWA_MEM2-D001: `index` first empties the files of an older index
- Reason: safety
- Output: none
- Upstream: leaves the `.0123` and `.bwt.2bit.64` files as they are until it writes the new ones
- Here: empties those of an older index first

If `index` is stopped, they cannot be taken for a part of the new one.

### BWA_MEM2-D002: Unknown escapes in `-R` and `-H` are kept
- Reason: safety
- Output: content
- Upstream: drops unknown escapes such as `\x`
- Here: keeps them

### BWA_MEM2-D003: Control characters and bytes that are not UTF-8
- Reason: portability
- Output: content
- Upstream: copies them
- Here: in names and comments of reads they become U+FFFD

Control characters in names and comments of reads, and bytes there that are not UTF-8 text, are replaced by
U+FFFD. In the names of the reference, bytes that are not UTF-8 are an error, also in an index built by
upstream. In its descriptions (`.ann`, `XR:Z`) and in a file for `-H` they become U+FFFD.

### BWA_MEM2-D004: A negative `-d` means no limit
- Reason: feature
- Output: content
- Upstream: the scalar code has no limit, the vector kernels compare with the negative value
- Here: no limit, like `-d 0`

Upstream's side is from reading the source (`bandedSWA.cpp:210` and `:794`). For `-d 0` see BWA_MEM2-B002 in
[UPSTREAM_BUGS.md](UPSTREAM_BUGS.md).

### BWA_MEM2-D005: The program ends with the next read after a failure
- Reason: api
- Output: none
- Upstream: goes on, and exits with 0 (see BWA_MEM2-B045 in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md))
- Here: after a failure, such as a closed output pipe, the program ends with the next read that arrives

### BWA_MEM2-D006: File names must be UTF-8
- Reason: unsupported
- Output: none
- Upstream: accepts any bytes
- Here: must be valid UTF-8

### BWA_MEM2-D007: Messages on stderr
- Reason: unsupported
- Output: none
- Upstream: also reports times and memory at the end
- Here: insert sizes and the reads of each batch in the format of upstream, no report at the end

`-v 2` and below turn these off, but not the messages about the index.

### BWA_MEM2-D008: A closed stdin counts as an empty one
- Reason: portability
- Output: none
- Upstream: reports an error
- Here: counts as an empty input

### BWA_MEM2-D009: No commands as input, and no `ftp://`
- Reason: unsupported
- Output: none
- Upstream: runs `'< gzip -dc reads.fq.gz'` in a shell, and reads `ftp://`
- Here: neither is supported, see the README

Use a pipe and `-` instead.

### BWA_MEM2-D010: The vector instructions are chosen at run time
- Reason: portability
- Output: none
- Upstream: a launcher starts the program that was built for the CPU
- Here: takes the best level that the CPU has; `BWA_MEM2_SIMD` selects a lower one

Every level gives the same output. `BWA_MEM2_SIMD=avx512bw|avx2|sse42|sse2` in the environment is for
debugging. Levels that the CPU does not have are ignored.

### BWA_MEM2-D011: Full check of the index with the feature `validateinput`
- Reason: feature
- Output: none
- Upstream: has no such check
- Here: with the feature, the index files are compared with each other in full when they are loaded

Checks that cost time are off by default. So far this is the only one. It finds nearly all damage, but it does
not prove that the index is right. A few flipped bits in the suffix array stay unnoticed, and so do files made
to deceive the check. Without it only the file sizes, the totals and the reference lengths are compared. A
file with flipped bits in the middle can then lead to wrong alignments, a panic or an endless search, but not
to invalid memory accesses.

## Same as upstream

What stays, since it is deterministic and part of the scoring: the z-drop test ignores the gap
extension cost in the vector kernels, but not in the scalar one. That one computes extensions of
32768 bases and more, and those whose score could reach 32768. The `MC:Z` tag of a supplementary
record shows the clips of the mate as `H`, although the record of the mate has `S`. The mate of an
aligned read is written even if its score is below `-T`. If the mate is unmapped, a supplementary
record has its own position as that of the mate, although the mate is written next to the primary
record. A weaker hit can be missing from `XA` if the hit that it belongs to is itself covered by one
on an ALT contig. In tandem repeats, `AS` of a few reads is lower than the score of their CIGAR: the
longest seed is extended first, even if it belongs to another copy of the repeat. The same can
happen for noisy long reads: extension stops at a band of 2 times `-w`, the final alignment at 4 times.

- Mates with different names are an error, here with a message and exit code 1.
- Two files with different numbers of reads only give a warning.
- The default batch size depends on `-t`, and the insert size is estimated per batch.
- The seed for ambiguous bases of the reference is fixed.

## Determinism

The output depends neither on the CPU, nor on the number of threads if `-K` is given. Upstream's depends on
the CPU where BWA_MEM2-B021 and BWA_MEM2-B026 apply.
