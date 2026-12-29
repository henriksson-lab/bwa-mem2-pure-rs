# Deviations from upstream bwa-mem2

Reference: upstream commit `97978f950c3a` (`v2.3-1-g97978f9`), the latest one as of this writing.

For valid input and default options the index files are byte-identical to upstream, and so is the
SAM output on real data. `scripts/conformance-bwa.sh` and `scripts/conformance-index-matrix.sh`
check this. The cases below differ on purpose. Few of them can occur with default options, except on
references with ALT contigs (an `.alt` file).

## Upstream bugs that change alignments

These are not reproduced. Each can change records compared with upstream.

| Options or input | Upstream | Here |
|---|---|---|
| z-drop above 127: `-d 128` and up, or `-A 2` and up without `-d`, which scales the default of 100 | The limit is stored in 8 bits. 200 becomes -56, which cuts extensions short. | The limit is used as given. |
| `-d 0` | The vector kernels stop at the first score drop. The scalar code, used for long extensions, has no limit. | No limit. |
| `-B` + `-O` + `-E` of 130 or more | The kernels with 8 bits wrap around. With very large `-O` or `-E`, the rescue of a mate also loses its gap costs. | Clamped, or done with 16 bits. |
| `-B 6` and up | A mate that aligns nearly perfectly can saturate the 8-bit rescue kernel and is lost. | Rescued with 16 bits. |
| `-w` above 127 with a large `-L` | The AVX2 and AVX-512 kernels take the 8-bit band for a signed number, which gives wrong clipping. | The band is used as given. |
| `-O` or `-E` with different values for deletions and insertions | The band has the smaller limit of the two, so that gaps of the cheaper kind are lost. With `-E 1,5` a deletion of 25 bases becomes a clipped end. | The larger limit. |
| `-L` of about 195 and up or below about -100, `-A 3` and up near the ends of contigs | The widest useful band is computed in 8 or 16 bits and wraps, so that longer gaps can be lost. | Computed without wrapping. |
| Rescue of a mate with a score above 32767, e.g. more than 16 kb at `-A 2` | The score stops there, and the rest of the mate is clipped. | Computed with 32 bits. |
| Rescue of a mate that has both an insertion and a deletion | The final alignment has a band of 3 more than the difference of the lengths, which gives a wrong CIGAR, NM and MD, such as `149M1S` with 46 mismatches instead of `49M8I42M8D50M1S`. | The band has the usual width. |
| Rescue of a mate near the end of a contig | Dropped if the middle of the search window lies past the end, even if the mate is on the contig. | The window is cut at the end of the contig. The additional hits can also change `XS`, lower the MAPQ or decide between equally good pairs elsewhere. |
| Reads with a hit on an ALT contig (reference with an `.alt` file) | Suboptimal hits are counted twice, which lowers the MAPQ, e.g. from 9 to 7. | Counted once. |
| Reads with a hit on an ALT contig and a weaker one on the primary assembly | The weaker hit can be dropped, since only one such hit is kept for the MAPQ and the one on the ALT contig comes first. The MAPQ is then too high, up to 60. | The first of them on the primary assembly is kept too. It can also be reported, or change `XS`. |
| Pairs that fit an ALT contig much better than the primary assembly | The mate is only searched for next to the hits on the ALT contig. One mate can be reported on the chromosome and the other on the ALT contig. | Also next to the best hits on the primary assembly, if these reach `-T`. `-m` limits the searches for each of the two kinds of hits. |
| Pairs on an ALT contig that also have weak hits, below `-T`, on the primary assembly | If the weak hits are at a proper distance, they become the primary records, and the good hits on the ALT contig are supplementary. | The hits on the ALT contig are the primary records, as for single reads. |
| Paired reads with several hits on ALT contigs | Only the first one can get a record. A split hit is lost, without `SA` or `XA`. | All of them are considered, as for single reads. |
| Rescue of a mate if the read is near the end of a contig | A hit on the next contig can count as the mate, and the search is skipped. | Only hits on the same contig count. |
| `-M`, paired reads with a hit on an ALT contig | The record of the ALT hit still has flag 0x800. | 0x100, as for single reads. |
| Pairs on an ALT contig with a hit below `-T` on the primary assembly | Flag 0x2 is computed from the hit that is not reported. | Computed from the reported hits. |
| Libraries with both mates on the same strand (FF, RR) | Fragments from one of the strands are not paired, and read 1 is searched on the wrong side of read 2. | Both strands are treated alike. |
| `-L 20` and up, read with an insertion and a deletion | The band of the final alignment can be too narrow, which gives a wrong CIGAR, NM and MD. | The band fits the score. |
| `-O 0` | Results depend on the CPU: the SSE2 kernels do not carry free gap openings on. | Equal to upstream's exact AVX-512 kernels on every CPU. |
| `-E 0` | Division by zero. | Rejected. |
| `-I 5000,8000` and the like: rescue windows of 32768 bases and more | AVX-512: positions wrap around, crash or lost mates. | Works, as with upstream's SSE and AVX2 builds. |
| Insert sizes without any variation | The deviation is 0, and pairs get a score of NaN: no pairing. | Paired. |
| A block of up to 512 reads with a single seed, such as one read alone in the last block of the input | The seed is dropped, and the read is unmapped. | Aligned. |
| Banded extension, rare cases | The band is trimmed for all reads that share a vector together, so results depend on the neighbours, the CPU and the batch. Cells that have left the band are read again in some cases. | Every extension is computed as if it were alone, on every CPU. No difference was seen on real data with default options. |
| Position lookup that meets the index sentinel, for hits near the start of the reference | The position is off by the number of steps taken. | Correct position. |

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

## Upstream crashes and undefined behaviour

- `-W`, `-x pacbio`, `-x pbref`, `-x ont2d`: if all chains of a read are dropped, upstream takes up
  the first one again, although its memory is freed. It aborts, or maps a read that should be
  unmapped. Such reads are unmapped here.
- Long repetitive reads, and `-c` or `-y` values that give very many seeds, make upstream use freed
  memory or write past the end of a buffer.
- Reads longer than 32767 bases: upstream hangs or crashes, since positions have 16 bits. They are
  an error here. Use minimap2 for them.
- Several buffers have 32-bit offsets or sizes upstream and overflow with large batches. Here the
  offsets have 64 bits, and batches of long reads are split up. This does not change the output.
- Two hits of a read are not joined if the gap costs more than the read can score. With very large
  `-E`, `-w` and `-G`, that cost overflows upstream and gives an alignment such as `1M215482D6M...`.
- `-` in a read cuts its SAM record off upstream, and the next one follows on the same line. It is `N`
  here, like every other letter than `ACGT`.
- The prefetch of suffix array entries upstream has a precedence error and warms the wrong lines.

## Input and options

- `mem -o` with one of the inputs, and `index` with a reference that is named like one of the index
  files, are errors. Upstream destroys the file.
- Malformed FASTA/FASTQ records, truncated or damaged gzip files, quality strings of the wrong
  length and characters outside of `!` to `~` in them are errors. Upstream stops as if the file had
  ended, or resynchronizes inside of the record, and mostly exits with 0.
- An `@` record without a `+` line, which is how a file ends that was cut off, and stray lines
  between records are errors too. Upstream uses what is left of the record or skips the lines.
  So are zero bytes, also in the reference. Upstream takes them for ambiguous bases.
- A FASTA header behind a byte order mark or blanks is a header. Upstream takes it for sequence.
- Blanks within the sequence lines of the reference are skipped. Upstream takes them for `N`. In
  reads they count as `N`, as upstream.
- Mates with different names, missing or damaged index files and an index that belongs to another
  reference are errors with a message and exit code 1. Upstream mostly has assertions.
- A reference sequence of 2^31 bases or more is an error. Upstream stores a wrong length. One
  without a name is an error too. Upstream writes an index that it cannot read.
- `index` first empties the `.0123` and `.bwt.2bit.64` files of an older index. If it is stopped,
  they cannot be taken for a part of the new one.
- A name on the last line of an `.alt` file counts also without a line end. Upstream ignores it.
- If a header line of the reference ends in a blank and CRLF, upstream stores the CR as the
  description in `.ann`. Here there is none.
- A failure to write the output or the index is an error. Upstream ignores it and exits with 0.
- Options are checked for their range. The limits are far from useful values, for instance 127 for
  `-A` and `-B`, 10000 for `-O` and `-E`, and 1048576 for `-c`. Numbers must be complete: `-K 10M` is an error, where
  upstream reads 10. The options with several numbers (`-O -E -L -h -I`) are read as upstream.
- Values of 2^31 and more for `-K`, and for the product of `-k` and `-r`, are used as given. They
  overflow upstream, which gives other batches and more seeds.
- In `-R` and `-H`, unknown escapes such as `\x` are kept. Upstream drops them.
- `-R` is unescaped once. Upstream does it twice, which turns `\\t` into a tab.
- Control characters in names and comments of reads, and bytes there that are not UTF-8 text, are
  replaced by U+FFFD. In the names of the reference, bytes that are not UTF-8 are an error,
  also in an index built by upstream. In its descriptions (`.ann`, `XR:Z`) they become U+FFFD.
- A negative `-d` means no limit, like `-d 0`.
- A file for `-H` that cannot be read is an error. Upstream ignores it. If the file has CRLF line
  ends, the CR is removed. Upstream keeps it in the header. Bytes that are not UTF-8 become U+FFFD.
- `SEQ` of a read without bases and `QNAME` of one without a name are `*`. Upstream leaves the
  column empty.
- Tabs and line ends in the command line are escaped in the `@PG` line.
- After a failure, such as a closed output pipe, the program ends with the next read that arrives.
- File names must be valid UTF-8.
- The messages on stderr have the insert sizes and the reads of each batch in the format of
  upstream, but not its report of times and memory at the end. `-v 2` and below turn
  these off, but not the messages about the index.
- If no thread can be started, that is an error. Upstream writes a header without reads and exits
  with 0. A closed stdin counts as an empty one here, while upstream reports an error.
- Commands as input (`'< gzip -dc reads.fq.gz'`) and `ftp://` are not supported, see the README.
- Two files with different numbers of reads only give a warning, as upstream.

## Determinism

- The output depends neither on the CPU, nor on the number of threads if `-K` is given. As upstream,
  the default batch size depends on `-t`, and the insert size is estimated per batch.
- The seed for ambiguous bases of the reference is fixed, as upstream.

## Vector instructions

The best level that the CPU has is chosen at run time. Every level gives the same output.
`BWA_MEM2_SIMD=avx512bw|avx2|sse42|sse2` in the environment selects a lower one, for
debugging. Levels that the CPU does not have are ignored.

## Additional checks

Checks that cost time are off by default, since upstream does not have them. The feature
`validateinput` enables them. So far this is one: comparing the index files with each other in full
when they are loaded. This finds nearly all damage, but it does not prove that the index is right.
A few flipped bits in the suffix array stay unnoticed, and so do files made to deceive the check.
Without it only the file sizes, the totals and the reference lengths are compared. A file with
flipped bits in the middle can then lead to wrong alignments, a panic or an endless search, but not
to invalid memory accesses.
