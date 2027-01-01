# Bugs in upstream BWA-MEM2

- Format: 1
- Upstream: BWA-MEM2 v2.3-1-g97978f9, commit 97978f950c3a
- Audited: 2026-12-29, 15 rounds
- Not covered: unknown

These bugs are in the upstream commit above, the latest one as of the audit. None of them is reproduced here;
"Rust" says what this port does instead. Differences that are not upstream bugs are in
[DEVIATIONS.md](DEVIATIONS.md).

Most entries come from reading the source, and only those marked `reproduced` from running upstream. Few of
them can occur with default options, except on references with ALT contigs (an `.alt` file).

## Bugs that change alignments

### BWA_MEM2-B001: z-drop above 127 is stored in 8 bits
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: bandedSWA.cpp:794, 2347, 4554, vector kernels (`set1_epi8(zdrop)`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

z-drop above 127: `-d 128` and up, or `-A 2` and up without `-d`, which scales the default of 100. The limit
is stored in 8 bits. 200 becomes -56, which cuts extensions short.

`scripts/conformance-bwa.sh` runs upstream with such options, and expects its output to differ for `-A 2`, `-A
4`, `-A 5`, `-d 150` and `-d 200`.

**Rust:** the limit is used as given.

### BWA_MEM2-B002: `-d 0` stops the vector kernels at the first score drop
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bandedSWA.cpp:794, 2347, 4554, vector kernels; :210, scalar code
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

With `-d 0` the vector kernels stop at the first score drop. The scalar code, used for long extensions, has no
limit.

**Rust:** no limit. See also BWA_MEM2-D004 in [DEVIATIONS.md](DEVIATIONS.md) for negative values.

### BWA_MEM2-B003: Large penalties wrap around in the 8-bit kernels
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bandedSWA.cpp, 8-bit kernels; kswv.cpp and ksw.cpp, 8-bit kernels for mate rescue
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-B` + `-O` + `-E` of 130 or more: the kernels with 8 bits wrap around. With very large `-O` or `-E`, the
rescue of a mate also loses its gap costs.

**Rust:** clamped, or done with 16 bits.

### BWA_MEM2-B004: The 8-bit rescue kernel saturates with `-B 6` and up
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp, mem_matesw (`l_ms * opt->a < 250`); ksw.cpp:111, ksw_u8
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-B 6` and up: a mate that aligns nearly perfectly can saturate the 8-bit rescue kernel and is lost.

**Rust:** rescued with 16 bits.

### BWA_MEM2-B005: Bands above 127 are taken for signed numbers
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bandedSWA.cpp, smithWaterman256_8, smithWaterman512_8
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-w` above 127 with a large `-L`: the AVX2 and AVX-512 kernels take the 8-bit band for a signed number, which
gives wrong clipping.

**Rust:** the band is used as given.

### BWA_MEM2-B006: The band uses the smaller limit of insertions and deletions
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bandedSWA.cpp:151-156, 641-651, 1341-1351, 2192-2202, 2891-2901, 3687-3697, 4415-4425
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-O` or `-E` with different values for deletions and insertions: the band has the smaller limit of the two, so
that gaps of the cheaper kind are lost. With `-E 1,5` a deletion of 25 bases becomes a clipped end.

**Rust:** the larger limit.

### BWA_MEM2-B007: The widest useful band is computed in 8 or 16 bits and wraps
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bandedSWA.cpp, vector kernels, e.g. :630-652
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-L` of about 195 and up or below about -100, `-A 3` and up near the ends of contigs: the widest useful band
is computed in 8 or 16 bits and wraps, so that longer gaps can be lost.

**Rust:** computed without wrapping.

### BWA_MEM2-B008: Mate rescue stops at a score of 32767
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: ksw.cpp:234, ksw_i16
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Rescue of a mate with a score above 32767, e.g. more than 16 kb at `-A 2`: the score stops there, and the rest
of the mate is clipped.

**Rust:** computed with 32 bits.

### BWA_MEM2-B009: Rescued mates with an insertion and a deletion get a wrong CIGAR
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp:150, mem_matesw (`truesc` and `w` stay 0); bwamem.cpp:1732, mem_reg2aln
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Rescue of a mate that has both an insertion and a deletion: the final alignment has a band of 3 more than the
difference of the lengths, which gives a wrong CIGAR, NM and MD, such as `149M1S` with 46 mismatches instead
of `49M8I42M8D50M1S`.

**Rust:** the band has the usual width.

### BWA_MEM2-B010: Mate rescue fails near the end of a contig
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp, mem_matesw and mem_matesw_batch_pre:930; bntseq.cpp:453, bns_fetch_seq
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Rescue of a mate near the end of a contig: dropped if the middle of the search window lies past the end, even
if the mate is on the contig.

This is the most common cause of changed records on real data with default options.

**Rust:** the window is cut at the end of the contig. The additional hits can also change `XS`, lower the MAPQ
or decide between equally good pairs elsewhere.

### BWA_MEM2-B011: Suboptimal hits are counted twice with ALT contigs
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: bwamem.cpp:1420, mem_mark_primary_se (`sub_n` is not reset before the second round)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Reads with a hit on an ALT contig (reference with an `.alt` file): suboptimal hits are counted twice, which
lowers the MAPQ, e.g. from 9 to 7.

**Rust:** counted once.

### BWA_MEM2-B012: The weaker hit on the primary assembly is dropped if one on an ALT contig comes first
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: bwamem.cpp:1392, mem_mark_primary_se_core
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Reads with a hit on an ALT contig and a weaker one on the primary assembly: the weaker hit can be dropped,
since only one such hit is kept for the MAPQ and the one on the ALT contig comes first. The MAPQ is then too
high, up to 60.

**Rust:** the first of them on the primary assembly is kept too. It can also be reported, or change `XS`.

### BWA_MEM2-B013: The mate is only searched for next to hits on the ALT contig
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp:353, mem_sam_pe; :553, mem_sam_pe_batch_pre
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Pairs that fit an ALT contig much better than the primary assembly: the mate is only searched for next to the
hits on the ALT contig. One mate can be reported on the chromosome and the other on the ALT contig.

**Rust:** also next to the best hits on the primary assembly, if these reach `-T`. `-m` limits the searches
for each of the two kinds of hits.

### BWA_MEM2-B014: Weak hits below `-T` become the primary records of a pair on an ALT contig
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp:285, mem_pair; :353, mem_sam_pe
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Pairs on an ALT contig that also have weak hits, below `-T`, on the primary assembly: if the weak hits are at
a proper distance, they become the primary records, and the good hits on the ALT contig are supplementary.

**Rust:** the hits on the ALT contig are the primary records, as for single reads.

### BWA_MEM2-B015: Only the first hit on an ALT contig can get a record for paired reads
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp:496-503, mem_sam_pe; :875, mem_sam_pe_batch_post
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Paired reads with several hits on ALT contigs: only the first one can get a record. A split hit is lost,
without `SA` or `XA`.

**Rust:** all of them are considered, as for single reads.

### BWA_MEM2-B016: A hit on the next contig counts as the mate
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp, mem_matesw (the contig is not compared)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Rescue of a mate if the read is near the end of a contig: a hit on the next contig can count as the mate, and
the search is skipped.

**Rust:** only hits on the same contig count.

### BWA_MEM2-B017: `-M` is ignored for ALT hits of paired reads
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp, mem_sam_pe (`flag |= 0x800`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-M`, paired reads with a hit on an ALT contig: the record of the ALT hit still has flag 0x800.

**Rust:** 0x100, as for single reads.

### BWA_MEM2-B018: Flag 0x2 is computed from a hit that is not reported
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp, mem_sam_pe, label no_pairing
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Pairs on an ALT contig with a hit below `-T` on the primary assembly: flag 0x2 is computed from the hit that
is not reported.

**Rust:** computed from the reported hits.

### BWA_MEM2-B019: Pairs on the same strand are handled for one strand only
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp:58, mem_infer_dir; :285, mem_pair; mem_matesw
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Libraries with both mates on the same strand (FF, RR): fragments from one of the strands are not paired, and
read 1 is searched on the wrong side of read 2.

**Rust:** both strands are treated alike.

### BWA_MEM2-B020: The band of the final alignment is too narrow with `-L 20` and up
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bwa.cpp:260, bwa_gen_cigar2
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-L 20` and up, read with an insertion and a deletion: the band of the final alignment can be too narrow,
which gives a wrong CIGAR, NM and MD.

**Rust:** the band fits the score.

### BWA_MEM2-B021: With `-O 0` the result depends on the CPU
- Type: portability
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: ksw.cpp, SSE2 kernels
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-O 0`: results depend on the CPU, as the SSE2 kernels do not carry free gap openings on.

**Rust:** equal to upstream's exact AVX-512 kernels on every CPU.

### BWA_MEM2-B022: `-E 0` divides by zero
- Type: validation (CWE-369)
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: fastmap.cpp, main_mem (not checked); bwamem.cpp, cal_max_gap; bandedSWA.cpp
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-E 0`: division by zero.

**Rust:** rejected.

### BWA_MEM2-B023: Rescue windows of 32768 bases and more wrap around with AVX-512
- Type: integer
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kswv.cpp:725, kswvBatchWrapper16; :933, kswv512_16
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-I 5000,8000` and the like give rescue windows of 32768 bases and more. With AVX-512, positions wrap around,
which means a crash or lost mates.

**Rust:** works, as with upstream's SSE and AVX2 builds.

### BWA_MEM2-B024: No pairing if all inserts have the same size
- Type: numeric
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem_pair.cpp:285, mem_pair (division by `std`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Insert sizes without any variation: the deviation is 0, and pairs get a score of NaN: no pairing.

**Rust:** paired.

### BWA_MEM2-B025: The only seed of a block of reads is dropped
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem.cpp:806, mem_chain_seeds (`pos < num_smem - 1`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A block of up to 512 reads with a single seed, such as one read alone in the last block of the input: the seed
is dropped, and the read is unmapped.

**Rust:** aligned.

### BWA_MEM2-B026: Banded extensions depend on the other reads in the vector
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: bandedSWA.cpp, vector kernels
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Banded extension, rare cases: the band is trimmed for all reads that share a vector together, so results
depend on the neighbours, the CPU and the batch. Cells that have left the band are read again in some cases.

`scripts/bsw-conformance.sh` runs upstream's kernels on random extensions, both in a batch and alone, since
the two can differ. No difference was seen on real data with default options.

**Rust:** every extension is computed as if it were alone, on every CPU.

### BWA_MEM2-B027: Position lookup that meets the index sentinel is off
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: FMI_search.cpp:1202, call_one_step
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Position lookup that meets the index sentinel, for hits near the start of the reference: the position is off
by the number of steps taken.

**Rust:** correct position.

## Crashes, undefined behaviour and others

### BWA_MEM2-B028: The first chain is used after all chains were freed
- Type: memory (CWE-416)
- Effect: memory-read
- Trigger: option
- Input: option
- Severity: medium
- Security: possible
- Evidence: read
- Location: bwamem.cpp:506, mem_chain_flt
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-W`, `-x pacbio`, `-x pbref`, `-x ont2d`: if all chains of a read are dropped, upstream takes up the first
one again, although its memory is freed. It aborts, or maps a read that should be unmapped.

The reads decide whether this happens, once one of these options is set.

**Rust:** such reads are unmapped.

### BWA_MEM2-B029: Buffers for seeds are too small, or used after they are freed
- Type: memory
- Effect: memory-write
- Trigger: rare-valid-input
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: bwamem.cpp:626, mem_collect_smem; :806, mem_chain_seeds; :976, mem_kernel1_core
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Long repetitive reads, and `-c` or `-y` values that give very many seeds, make upstream use freed memory or
write past the end of a buffer. The buffers are grown by these functions at several places; which one fails
for which input was not recorded.

**Rust:** the buffers grow as needed.

### BWA_MEM2-B030: Reads longer than 32767 bases overflow 16-bit positions
- Type: integer
- Effect: hang
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: bwamem.cpp:626, mem_collect_smem (`int16_t *query_pos_ar`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Reads longer than 32767 bases: upstream hangs or crashes, since positions have 16 bits.

**Rust:** they are an error. Use minimap2 for them.

### BWA_MEM2-B031: 32-bit offsets into sequence buffers overflow with large batches
- Type: integer
- Effect: memory-write
- Trigger: rare-valid-input
- Input: user
- Severity: high
- Security: possible
- Evidence: read
- Location: bandedSWA.h:92, SeqPair (`int32_t idr, idq`); bwamem.cpp:2069, mem_chain2aln_across_reads_V2
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Several buffers have 32-bit offsets or sizes upstream and overflow with large batches. In
mem_chain2aln_across_reads_V2 the sequences are written at such an offset, so an overflow also writes outside
of the buffer.

**Rust:** the offsets have 64 bits, and batches of long reads are split up. This does not change the output.

### BWA_MEM2-B032: The cost of a gap between two joined hits overflows
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem.cpp:175, mem_patch_reg; bwa.cpp:260, bwa_gen_cigar2; ksw.cpp:558, ksw_global2
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

With very large `-E`, `-w` and `-G`, the cost of the gap between two hits of a read overflows, which gives an
alignment such as `1M215482D6M...`.

**Rust:** two hits of a read are not joined if the gap costs more than the read can score.

### BWA_MEM2-B033: `-` in a read cuts its SAM record off
- Type: validation
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem.cpp:976, mem_kernel1_core (`nst_nt4_table` gives 5); :1592, mem_aln2sam (`"ACGTN"[5]`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`-` in a read cuts its SAM record off, and the next one follows on the same line.

**Rust:** it is `N`, like every other letter than `ACGT`.

### BWA_MEM2-B034: The prefetch of suffix array entries warms the wrong lines
- Type: logic
- Effect: none
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: FMI_search.cpp:1257, get_sa_entries_prefetch (`pos & SA_COMPX_MASK == 0`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

The prefetch of suffix array entries has a precedence error and warms the wrong lines. The test is always
false. Only speed is affected.

**Rust:** the test has parentheses (`src/bwa_mem2/fmi_search.rs`).

## Input and options

### BWA_MEM2-B035: Input files are overwritten if they are also named as output
- Type: validation
- Effect: false-success
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: fastmap.cpp, main_mem (`-o`); bwtindex.cpp:61; bntseq.cpp:298
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`mem -o` with one of the inputs, and `index` with a reference that is named like one of the index files:
upstream destroys the file.

**Rust:** an error.

### BWA_MEM2-B036: Damaged FASTA, FASTQ and gzip files pass for shorter ones
- Type: error-handling
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kseq.h:185, kseq_read; bwa.cpp:170, bseq_read_orig (stops at any negative value)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Malformed FASTA/FASTQ records, truncated or damaged gzip files, quality strings of the wrong length and
characters outside of `!` to `~` in them: upstream stops as if the file had ended, or resynchronizes inside of
the record, and mostly exits with 0.

**Rust:** they are errors.

### BWA_MEM2-B037: Incomplete records, stray lines and zero bytes are accepted
- Type: validation
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kseq.h:185, kseq_read
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

An `@` record without a `+` line, which is how a file ends that was cut off, and stray lines between records:
upstream uses what is left of the record or skips the lines. It takes zero bytes for ambiguous bases, also in
the reference.

**Rust:** all of these are errors.

### BWA_MEM2-B038: A header behind a byte order mark or blanks is taken for sequence
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kseq.h:185, kseq_read
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A FASTA header behind a byte order mark or blanks: upstream takes it for sequence.

**Rust:** it is a header.

### BWA_MEM2-B039: Blanks within the sequence lines of the reference become `N`
- Type: validation
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: bntseq.cpp:249, add1; kseq.h
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Blanks within the sequence lines of the reference: upstream takes them for `N`.

**Rust:** they are skipped. In reads they count as `N`, as upstream.

### BWA_MEM2-B040: Assertions instead of errors for damaged or foreign index files
- Type: validation (CWE-617)
- Effect: crash
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: bntseq.cpp:106, bns_restore_core; FMI_search.cpp:384, load_index
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Missing or damaged index files and an index that belongs to another reference: upstream mostly has assertions.

**Rust:** errors with a message and exit code 1.

### BWA_MEM2-B041: Reference sequences of 2^31 bases or more get a wrong length
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: bntseq.cpp:249, add1
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A reference sequence of 2^31 bases or more: upstream stores a wrong length.

**Rust:** an error.

### BWA_MEM2-B042: A reference sequence without a name gives an unreadable index
- Type: validation
- Effect: false-success
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: bntseq.cpp:249, add1 (not checked); :106, bns_restore_core
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A reference sequence without a name: upstream writes an index that it cannot read.

**Rust:** an error.

### BWA_MEM2-B043: The last name of an `.alt` file is ignored without a line end
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: bntseq.cpp:188, bns_restore
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A name on the last line of an `.alt` file that has no line end: upstream ignores it.

**Rust:** it counts.

### BWA_MEM2-B044: A header that ends in a blank and CRLF leaves a CR in `.ann`
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kseq.h:185, kseq_read; bntseq.cpp:249, add1
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

If a header line of the reference ends in a blank and CRLF, upstream stores the CR as the description in
`.ann`.

**Rust:** there is no description.

### BWA_MEM2-B045: Failed writes are ignored
- Type: error-handling (CWE-252)
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: fastmap.cpp:311, kt_pipeline (`fputs`); `fclose` in fastmap.cpp
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A failure to write the output or the index: upstream ignores it and exits with 0.

**Rust:** an error.

### BWA_MEM2-B046: Option values are not checked
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: fastmap.cpp:616, main_mem (`atoi`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Upstream does not check options for their range or for complete numbers: it reads `-K 10M` as 10.

**Rust:** options are checked for their range. The limits are far from useful values, for instance 127 for
`-A` and `-B`, 10000 for `-O` and `-E`, and 1048576 for `-c`. Numbers must be complete: `-K 10M` is an error.
The options with several numbers (`-O -E -L -h -I`) are read as upstream.

### BWA_MEM2-B047: `-K` of 2^31 and more overflows
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: fastmap.cpp, main_mem (`-K` is read with `atoi`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Values of 2^31 and more for `-K` overflow, which gives other batches.

**Rust:** used as given.

### BWA_MEM2-B048: The product of `-k` and `-r` overflows
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem.cpp:626, mem_collect_smem (`split_len`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Values of 2^31 and more for the product of `-k` and `-r` overflow, which gives more seeds.

**Rust:** used as given.

### BWA_MEM2-B049: `-R` is unescaped twice
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bwa.cpp:583, bwa_set_rg; :612, bwa_insert_header
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Upstream unescapes `-R` twice, which turns `\\t` into a tab.

**Rust:** once.

### BWA_MEM2-B050: A `-H` file that cannot be read is ignored
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: fastmap.cpp, main_mem (`-H`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

A file for `-H` that cannot be read: upstream ignores it.

**Rust:** an error.

### BWA_MEM2-B051: The CR of a `-H` file with CRLF line ends stays in the header
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: fastmap.cpp, main_mem (`-H`)
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

If the file for `-H` has CRLF line ends, upstream keeps the CR in the header.

**Rust:** the CR is removed.

### BWA_MEM2-B052: Empty `SEQ` and `QNAME` columns
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: bwamem.cpp:1592, mem_aln2sam
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

`SEQ` of a read without bases and `QNAME` of one without a name: upstream leaves the column empty.

**Rust:** both are `*`.

### BWA_MEM2-B053: Tabs and line ends of the command line are copied to the `@PG` line
- Type: injection
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: main.cpp:53, main
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

Upstream writes the arguments to the `@PG` line as they are. Tabs and line ends in them can break the header,
or add fields and lines to it.

**Rust:** they are escaped.

### BWA_MEM2-B054: Exit with 0 and no reads if no thread can be started
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kthread.cpp:80, kt_for; fastmap.cpp:368, process
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2026-12-29); reported: unknown
- Port: fixed

If no thread can be started, upstream writes a header without reads and exits with 0.

**Rust:** an error.

### BWA_MEM2-B055: A long first field in the `.alt` file is written past its buffer
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: malformed-file
- Input: database
- Severity: high
- Security: possible
- Evidence: read
- Location: bntseq.cpp:201-222, bns_restore
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2027-01-01); reported: unknown
- Port: fixed

The first field of each line is copied into `char str[1024]` without a check of its length. Upstream marks the line
with "FIXME: potential segfault here". Found by reading; not tested.

**Rust:** the file is read whole and split into lines and fields.

### BWA_MEM2-B056: A long sequence name overflows the buffer of the SAM header
- Type: memory (CWE-787)
- Effect: memory-write
- Trigger: rare-valid-input
- Input: database
- Severity: high
- Security: possible
- Evidence: read
- Location: bwa.cpp:541-542, bwa_print_sam_hdr
- Upstream: found in 97978f950c3a; latest checked: 97978f950c3a (2027-01-01); reported: unknown
- Port: fixed

The `@SQ` line is made by `sprintf` in `char buf[500]`, while the index accepts names of up to 8,192 characters
(`bntseq.cpp:130`). A name of about 480 characters or more is written past the end. The older code, kept under
`#if ORIG`, printed without a buffer. Found by reading; not tested.

**Rust:** the line is written directly.
