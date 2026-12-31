#![allow(
    dead_code,
    non_snake_case,
    non_camel_case_types,
    non_upper_case_globals
)]

//! Port of `bwa-mem2/src/bwa.h` + `bwa-mem2/src/bwa.cpp`.

use crate::bwa_mem2::bntseq::{bns_get_seq_into, bntseq_t};
use crate::bwa_mem2::kseq::{kseq_read, kseq_t};
use crate::bwa_mem2::kstring::{kputc, kputw, kstring_t};
use crate::bwa_mem2::ksw::ksw_global2;
use crate::error::{Error, Result};
use std::io::Write;
use std::sync::atomic::{AtomicBool, AtomicI32, Ordering};
use std::sync::{LazyLock, Mutex};

// --- bwa.h ---

#[doc = "Original struct: bseq1_t (bwa-mem2/src/bwa.h)"]
#[derive(Debug, Default, Clone)]
pub struct bseq1_t {
    // `Box<str>` instead of `String`, since a batch can have millions of these.
    pub l_seq: i32,
    pub id: i32,
    pub name: Option<Box<str>>,
    pub comment: Option<Box<str>>,
    pub seq: Option<Box<str>>,
    pub qual: Option<Box<str>>,
    pub sam: Option<Box<str>>,
    // Boxed to keep this struct small, since most callers do not use it.
    #[allow(clippy::box_collection)]
    #[doc(hidden)]
    pub alignments: Option<Box<Vec<crate::mem_api::MemAlignment>>>,
}

#[doc = "Original struct: bwaidx_t (bwa-mem2/src/bwa.h)"]
#[derive(Debug, Default, Clone, Copy)]
pub struct bwaidx_t {
    pub _opaque: (),
}

// --- bwa.cpp ---

/// Positions in a read are kept in 16 bits during seeding. Upstream wraps around for longer reads.
pub const MAX_READ_LEN: usize = i16::MAX as usize;

#[inline]
pub(crate) fn take_cigar_buf() -> Vec<u32> {
    Vec::new()
}

#[inline]
pub(crate) fn return_cigar_buf(_buf: Vec<u32>) {
    // C++ frees this allocation after SAM emission.
}

#[inline]
pub(crate) fn take_md_buf() -> Vec<u8> {
    Vec::new()
}

#[inline]
pub(crate) fn return_md_buf(_buf: Vec<u8>) {
    // C++ stores MD in the alignment allocation and frees it with the CIGAR.
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct bwa_cigar_t {
    pub cigar: Vec<u32>,
    pub md: Vec<u8>,
}

pub static BWA_VERBOSE: AtomicI32 = AtomicI32::new(3);
pub static BWA_PG: LazyLock<Mutex<Option<String>>> = LazyLock::new(|| Mutex::new(None));

/// Strip a trailing `/1` or `/2` read-number suffix from a FASTQ name in-place.
///
/// Mutates the kstring_t by shortening its logical length (and writing a NUL terminator) when
/// the last two bytes are `/` followed by an ASCII digit.
#[doc = "Original function: trim_readno:62"]
pub fn trim_readno(s: &mut kstring_t) {
    if s.l > 2 && s.s[s.l - 2] == b'/' && s.s[s.l - 1].is_ascii_digit() {
        s.l -= 2;
        if s.s.len() <= s.l {
            s.s.resize(s.l + 1, 0);
            s.m = s.m.max(s.s.len());
        }
        s.s[s.l] = 0;
    }
}

/// Copy the current kseq record (name / comment / seq / qual) into a `bseq1_t`.
///
/// SAM is text, so bytes that are not UTF-8 are replaced in names and comments. In sequences they
/// count as ambiguous bases, as every other letter than ACGT does. In qualities they are an error.
/// Upstream writes all of these bytes as they are.
#[doc = "Original function: kseq2bseq1:68"]
pub fn kseq2bseq1(ks: &kseq_t, s: &mut bseq1_t) -> Result<()> {
    let text = |s: &kstring_t| {
        let text = String::from_utf8_lossy(s.as_bytes());
        if text.contains(|c: char| c.is_ascii_control() && c != '\t') {
            text.replace(|c: char| c.is_ascii_control() && c != '\t', "\u{fffd}")
        } else {
            text.into_owned()
        }
    };
    // Upstream leaves the column empty if there is no name, which is not valid SAM.
    let name = if ks.name.l > 0 {
        text(&ks.name)
    } else {
        "*".into()
    };
    s.name = Some(name.into());
    s.comment = (ks.comment.l > 0).then(|| text(&ks.comment).into());
    s.set_read(ks.seq.as_bytes(), ks.qual.as_bytes())
}

impl bseq1_t {
    /// Set the sequence and its qualities, which may be empty for FASTA.
    pub fn set_read(&mut self, seq: &[u8], qual: &[u8]) -> Result<()> {
        let fail = |what: &str| {
            let name = self.name.as_deref().unwrap_or_default();
            Err(Error::InvalidReads(format!("read `{name}` {what}")))
        };
        if seq.len() > MAX_READ_LEN {
            return fail(&format!("is longer than {MAX_READ_LEN} bases"));
        }
        if !qual.iter().all(|q| (b'!'..=b'~').contains(q)) {
            return fail("has qualities outside of the range '!' to '~'");
        }
        // Control characters are masked too, since values below 5 stand for encoded bases.
        let seq = seq
            .iter()
            .map(|&c| if c.is_ascii_graphic() { c } else { b'N' })
            .collect();
        let (Ok(seq), Ok(qual)) = (String::from_utf8(seq), String::from_utf8(qual.to_vec())) else {
            return fail("is not ASCII");
        };
        self.l_seq = seq.len() as i32;
        self.seq = (!seq.is_empty()).then(|| seq.into());
        self.qual = (!qual.is_empty()).then(|| qual.into());
        Ok(())
    }
}

/// Customized FASTA/Q chunk reader for MPI processing (upstream).
///
/// Reads chunks of records into `bseq1_t`. Currently a stub in this port.
#[doc = "Original function: bseq_read:78"]
pub(crate) fn bseq_read(
    _arg0: crate::support::Opaque,
    _arg1: crate::support::Opaque,
    _arg2: crate::support::Opaque,
    _arg3: crate::support::Opaque,
    _arg4: crate::support::Opaque,
    _arg5: crate::support::Opaque,
    _arg6: crate::support::Opaque,
) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bseq_read")
}

/// Read a chunk of records from one or two FASTQ streams into `bseq1_t`s.
///
/// Stops once accumulated sequence length meets `chunk_size` (rounded up to an even count when
/// paired). Emits warnings if one mate file is shorter than the other. Writes the per-record
/// count to `n_` and the total sequence-byte count to `s`. Ends early if `stop` is set.
#[doc = "Original function: bseq_read_orig:170"]
pub fn bseq_read_orig(
    chunk_size: i64,
    n_: &mut i32,
    ks1: &mut kseq_t,
    mut ks2: Option<&mut kseq_t>,
    s: &mut i64,
    stop: &AtomicBool,
) -> Result<Vec<bseq1_t>> {
    fn push(ks: &mut kseq_t, seqs: &mut Vec<bseq1_t>) -> Result<i64> {
        trim_readno(&mut ks.name);
        let mut seq = bseq1_t {
            id: seqs.len() as i32,
            ..Default::default()
        };
        kseq2bseq1(ks, &mut seq)?;
        let len = i64::from(seq.l_seq);
        seqs.push(seq);
        Ok(len)
    }

    let mut size = 0_i64;
    let mut seqs = Vec::new();
    while kseq_read(ks1)?.is_some() {
        if let Some(ks2) = ks2.as_deref_mut() {
            // the 2nd file has fewer reads
            if kseq_read(ks2)?.is_none() {
                eprintln!("[W::bseq_read_orig] the 2nd file has fewer sequences.");
                break;
            }
        }
        if stop.load(Ordering::Relaxed) {
            break;
        }
        size += push(ks1, &mut seqs)?;
        if let Some(ks2) = ks2.as_deref_mut() {
            size += push(ks2, &mut seqs)?;
        }
        // Reads without bases must not make a batch endless, and the number has to fit an i32.
        let max_reads = chunk_size.clamp(1 << 20, 1 << 30);
        let full = size >= chunk_size || seqs.len() as i64 >= max_reads;
        if full && (seqs.len() & 1) == 0 {
            break;
        }
    }
    // test if the 2nd file is finished
    if seqs.is_empty() && !stop.load(Ordering::Relaxed) {
        if let Some(ks2) = ks2 {
            if kseq_read(ks2)?.is_some() {
                eprintln!("[W::bseq_read_orig] the 1st file has fewer sequences.");
            }
        }
    }
    *n_ = seqs.len() as i32;
    *s = size;
    Ok(seqs)
}

/// Read a chunk of a FASTA/Q file.
#[doc = "Original function: bseq_read_one_fasta_file:218"]
pub fn bseq_read_one_fasta_file(
    chunk_size: i64,
    n_: &mut i32,
    fp: crate::input::InputReader,
    s: &mut i64,
) -> Result<Vec<bseq1_t>> {
    let mut ks = kseq_t::from_reader("input", fp);
    bseq_read_orig(chunk_size, n_, &mut ks, None, s, &AtomicBool::new(false))
}

/// Split a sequence batch into singletons and paired-end pairs by adjacent matching names.
///
/// Walks `seqs` and groups consecutive reads with identical names into `sep[1]` (paired);
/// everything else goes into `sep[0]` (singletons). Counts are written to `m[0]`/`m[1]`.
#[doc = "Original function: bseq_classify:226"]
pub fn bseq_classify(n: i32, seqs: &mut [bseq1_t], m: &mut [i32; 2], sep: &mut [Vec<bseq1_t>; 2]) {
    let limit = n.max(0) as usize;
    let limit = limit.min(seqs.len());
    let mut single = Vec::new();
    let mut paired = Vec::new();

    if limit == 0 {
        m[0] = 0;
        m[1] = 0;
        sep[0].clear();
        sep[1].clear();
        return;
    }

    let mut has_last = true;
    for i in 1..limit {
        if has_last {
            if seqs[i].name == seqs[i - 1].name {
                paired.push(std::mem::take(&mut seqs[i - 1]));
                paired.push(std::mem::take(&mut seqs[i]));
                has_last = false;
            } else {
                single.push(std::mem::take(&mut seqs[i - 1]));
            }
        } else {
            has_last = true;
        }
    }
    if has_last {
        single.push(std::mem::take(&mut seqs[limit - 1]));
    }

    m[0] = single.len() as i32;
    m[1] = paired.len() as i32;
    sep[0] = single;
    sep[1] = paired;
}

/// Fill the 5x5 ACGTN scoring matrix.
///
/// Sets diagonal of the ACGT submatrix to `+a` (match) and off-diagonals to `-b` (mismatch).
/// Row and column 4 (the ambiguous base N) are filled with -1.
#[doc = "Original function: bwa_fill_scmat:248"]
#[inline]
pub fn bwa_fill_scmat(a: i32, b: i32, mat: &mut [i8; 25]) {
    let mut k = 0_usize;
    for i in 0..4 {
        for j in 0..4 {
            mat[k] = if i == j { a as i8 } else { (-b) as i8 };
            k += 1;
        }
        // ambiguous base
        mat[k] = -1;
        k += 1;
    }
    // DEFAULT AMBIG row (N vs anything)
    while k < 25 {
        mat[k] = -1;
        k += 1;
    }
}

/// Generate the CIGAR when the alignment end points are known.
///
/// Runs banded global Needleman-Wunsch (`ksw_global2`) between the query and the reference
/// window `[rb, re)`, optionally producing the cigar ops and the NM/MD tag values. Rejects
/// alignments bridging the forward/reverse strand boundary. When `rb >= l_pac` (reverse strand),
/// query and reference are reversed for the DP so indels land at the leftmost position.
///
/// # Arguments
/// * `mat` - 5x5 ACGTN scoring matrix (see `bwa_fill_scmat`)
/// * `o_del`, `e_del`, `o_ins`, `e_ins` - gap open / extend penalties for del / ins
/// * `w_` - user-supplied band-width cap
/// * `l_pac` - packed-reference length (single-strand)
/// * `pac` - packed reference (2-bit)
/// * `l_query`, `query` - query length and 0-3 encoded query bytes
/// * `rb`, `re` - reference window (concatenated fwd|rev coordinates)
/// * `score` - written with the alignment score
/// * `n_cigar` - if `Some`, populated with the number of CIGAR ops emitted
/// * `NM` - if `Some`, populated with NM (mismatches + gap bases)
///
/// # Returns
/// `Some(bwa_cigar_t)` with the CIGAR ops and the MD string when `n_cigar` was requested, or
/// `None` for rejected windows.
#[doc = "Original function: bwa_gen_cigar2:260"]
pub fn bwa_gen_cigar2(
    mat: &[i8; 25],
    o_del: i32,
    e_del: i32,
    o_ins: i32,
    e_ins: i32,
    w_: i32,
    l_pac: i64,
    pac: &[u8],
    l_query: i32,
    query: &mut [u8],
    rb: i64,
    re: i64,
    score: &mut i32,
    n_cigar: Option<&mut i32>,
    NM: Option<&mut i32>,
) -> Option<bwa_cigar_t> {
    let mut n_cigar_slot = n_cigar;
    let mut nm_slot = NM;
    if let Some(n_cigar) = n_cigar_slot.as_deref_mut() {
        *n_cigar = 0;
    }
    if let Some(nm) = nm_slot.as_deref_mut() {
        *nm = -1;
    }
    // reject if negative length or bridging the forward and reverse strand
    if l_query <= 0 || rb >= re || (rb < l_pac && re > l_pac) {
        return None;
    }

    let mut rlen = 0_i64;
    let mut rseq = Vec::new();
    if !bns_get_seq_into(l_pac, pac, rb, re, &mut rlen, &mut rseq) || re - rb != rlen {
        return None;
    }

    let l_query_usize = l_query as usize;
    let query = &mut query[..l_query_usize];
    if rb >= l_pac {
        // then reverse both query and rseq; this is to ensure indels to be placed at the leftmost
        // position
        query[..l_query_usize].reverse();
        rseq.reverse();
    }

    let mut out_cigar: Option<Vec<u32>> = None;
    // no gap; no need to do DP. UPDATE (upstream): we come to this block now... FIXME: due to an
    // issue in mem_reg2aln(), we never come to this block. This does not affect accuracy, but it
    // hurts performance.
    if i64::from(l_query) == re - rb && w_ == 0 {
        if n_cigar_slot.is_some() {
            out_cigar = Some(vec![(l_query as u32) << 4]);
            if let Some(n_cigar) = n_cigar_slot.as_deref_mut() {
                *n_cigar = 1;
            }
        }
        // Hoist score into a local so the compiler doesn't reload from memory each iter.
        *score = rseq
            .iter()
            .zip(query.iter())
            .map(|(&r, &q)| i32::from(mat[usize::from(r.min(4) * 5 + q.min(4))]))
            .sum();
    } else {
        // set the band-width, with a floor of |rlen-l_query|+3. Upstream also limits it to the longest
        // gap that half of the query can pay for. That is too narrow if an end is only kept because
        // of a high clipping penalty (`-L`), and the caller derives `w_` from the score anyway.
        let band_delta = (rlen - i64::from(l_query)).abs() as i32;
        let min_w = band_delta + 3;
        let w = w_.max(min_w);
        // NW alignment

        let mut n_cigar_tmp = 0_i32;
        let mut cigar_tmp = take_cigar_buf();
        *score = ksw_global2(
            l_query,
            &query[..l_query_usize],
            rlen as i32,
            &rseq,
            5,
            &mat[..],
            o_del,
            e_del,
            o_ins,
            e_ins,
            w,
            if n_cigar_slot.is_some() {
                Some(&mut n_cigar_tmp)
            } else {
                None
            },
            if n_cigar_slot.is_some() {
                Some(&mut cigar_tmp)
            } else {
                None
            },
        );
        if n_cigar_slot.is_some() {
            if let Some(n_cigar) = n_cigar_slot.as_deref_mut() {
                *n_cigar = n_cigar_tmp;
            }
            out_cigar = Some(cigar_tmp);
        } else {
            return_cigar_buf(cigar_tmp);
        }
    }

    let mut md = take_md_buf();
    // compute NM and MD (append MD to CIGAR buffer in the C++; here we build md into a separate
    // kstring backed by a pooled Vec<u8>).
    if nm_slot.is_some() && n_cigar_slot.is_some() {
        // Take an md buffer from the pool, wrap in a temp kstring_t for kput* helpers, then
        // unwrap and truncate to logical length for the returned bwa_cigar_t.md. The kstring
        // invariant requires s.len() == m; the pool buf has cap but len=0, so resize up so
        // ensure_allocated sees a valid initial state.
        let mut buf = std::mem::take(&mut md);
        let cap = buf.capacity();
        if buf.len() < cap {
            buf.resize(cap, 0);
        }
        let mut str = kstring_t {
            l: 0,
            m: buf.len(),
            s: buf,
        };
        // Const-size LUTs let the compiler elide bounds checks on the per-base index.
        const ACGTN_LUT: [u8; 5] = *b"ACGTN";
        const TGCAN_LUT: [u8; 5] = *b"TGCAN";
        let int2base: &[u8; 5] = if rb < l_pac { &ACGTN_LUT } else { &TGCAN_LUT };
        let cigar = out_cigar.as_ref().expect("cigar available with n_cigar");
        let mut x = 0_usize;
        let mut y = 0_usize;
        let mut u = 0_i32;
        let mut n_mm = 0_i32;
        let mut n_gap = 0_i32;
        for (k, cigar_op) in cigar.iter().enumerate() {
            let op = cigar_op & 0xf;
            let len = (cigar_op >> 4) as usize;
            // op codes: 0=match, 1=insertion, 2=deletion
            if op == 0 {
                for i in 0..len {
                    if query[x + i] != rseq[y + i] {
                        kputw(u, &mut str);
                        let base_idx = usize::from(rseq[y + i].min(4));
                        kputc(i32::from(int2base[base_idx]), &mut str);
                        n_mm += 1;
                        u = 0;
                    } else {
                        u += 1;
                    }
                }
                x += len;
                y += len;
            } else if op == 2 {
                // deletion: don't emit the leading "^..." block if D is the first or the last CIGAR
                if k > 0 && k + 1 < cigar.len() {
                    kputw(u, &mut str);
                    kputc(i32::from(b'^'), &mut str);
                    for i in 0..len {
                        let base_idx = usize::from(rseq[y + i].min(4));
                        kputc(i32::from(int2base[base_idx]), &mut str);
                    }
                    u = 0;
                    n_gap += len as i32;
                }
                y += len;
            } else if op == 1 {
                // insertion
                x += len;
                n_gap += len as i32;
            }
        }
        kputw(u, &mut str);
        if let Some(nm) = nm_slot {
            *nm = n_mm + n_gap;
        }
        md = str.s;
        md.truncate(str.l);
    } else {
        return_md_buf(md);
        md = Vec::new();
    }

    if rb >= l_pac {
        // reverse back query (rseq is local scratch, no need to restore order)
        query[..l_query_usize].reverse();
    }

    out_cigar.map(|cigar| bwa_cigar_t { cigar, md })
}

/// Convenience wrapper around `bwa_gen_cigar2` using a single gap-open/extend pair `q`/`r` for
/// both deletions and insertions.
#[doc = "Original function: bwa_gen_cigar:349"]
pub fn bwa_gen_cigar(
    mat: &[i8; 25],
    q: i32,
    r: i32,
    w_: i32,
    l_pac: i64,
    pac: &[u8],
    l_query: i32,
    query: &mut [u8],
    rb: i64,
    re: i64,
    score: &mut i32,
    n_cigar: Option<&mut i32>,
    NM: Option<&mut i32>,
) -> Option<bwa_cigar_t> {
    bwa_gen_cigar2(
        mat, q, r, q, r, w_, l_pac, pac, l_query, query, rb, re, score, n_cigar, NM,
    )
}

#[doc = "Original function: bwa_idx_infer_prefix:358"]
pub(crate) fn bwa_idx_infer_prefix(_arg0: crate::support::Opaque) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bwa_idx_infer_prefix")
}

#[doc = "Original function: bwa_idx_load_bwt:384"]
pub(crate) fn bwa_idx_load_bwt(_arg0: crate::support::Opaque) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bwa_idx_load_bwt")
}

#[doc = "Original function: bwa_idx_load_from_disk:402"]
pub(crate) fn bwa_idx_load_from_disk(
    _arg0: crate::support::Opaque,
    _arg1: crate::support::Opaque,
) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bwa_idx_load_from_disk")
}

#[doc = "Original function: bwa_idx_load:433"]
pub(crate) fn bwa_idx_load(
    _arg0: crate::support::Opaque,
    _arg1: crate::support::Opaque,
) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bwa_idx_load")
}

#[doc = "Original function: bwa_idx_destroy:438"]
pub(crate) fn bwa_idx_destroy(_arg0: crate::support::Opaque) {
    crate::support::stub::<()>("bwa_idx_destroy")
}

#[doc = "Original function: bwa_mem2idx:452"]
pub(crate) fn bwa_mem2idx(
    _arg0: crate::support::Opaque,
    _arg1: crate::support::Opaque,
    _arg2: crate::support::Opaque,
) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bwa_mem2idx")
}

#[doc = "Original function: bwa_idx2mem:477"]
pub(crate) fn bwa_idx2mem(_arg0: crate::support::Opaque) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("bwa_idx2mem")
}

/// Emit the SAM header to `fp`.
///
/// If `hdr_line` is `None` (or contains no `@SQ`), one `@SQ\tSN:<name>\tLN:<len>` line is
/// emitted per reference sequence (with `\tAH:*` for ALT contigs). When `hdr_line` is provided
/// it is appended verbatim, followed by the `@PG` line stashed in `BWA_PG` (if any).
#[doc = "Original function: bwa_print_sam_hdr:523"]
pub fn bwa_print_sam_hdr(
    bns: &bntseq_t,
    hdr_line: Option<&str>,
    fp: &mut dyn Write,
) -> std::io::Result<()> {
    let mut n_sq = 0_i32;
    if let Some(hdr_line) = hdr_line {
        let mut p = 0_usize;
        while let Some(found) = hdr_line[p..].find("@SQ\t") {
            let idx = p + found;
            if idx == 0 || hdr_line.as_bytes()[idx - 1] == b'\n' {
                n_sq += 1;
            }
            p = idx + 4;
        }
    }
    if n_sq == 0 {
        for ann in &bns.anns {
            let ah = if ann.is_alt != 0 { "\tAH:*" } else { "" };
            writeln!(fp, "@SQ\tSN:{}\tLN:{}{ah}", ann.name, ann.len)?;
        }
    } else if n_sq != bns.n_seqs && BWA_VERBOSE.load(Ordering::Relaxed) >= 2 {
        eprintln!(
            "[W::bwa_print_sam_hdr] {} @SQ lines provided with -H; {} sequences in the index. Continue anyway.",
            n_sq, bns.n_seqs
        );
    }

    if let Some(hdr_line) = hdr_line {
        writeln!(fp, "{hdr_line}")?;
    }
    if let Some(pg) = BWA_PG.lock().expect("bwa_pg lock").as_ref() {
        fp.write_all(pg.as_bytes())?;
    }
    Ok(())
}

/// Replace C-style backslash escapes (`\t`, `\n`, `\r`, `\\`) with the literal byte.
///
/// Used to unescape user-supplied `@RG` lines so command-line input like `\t` produces a real
/// tab. Unrecognized escapes are passed through unchanged.
#[doc = "Original function: bwa_escape:567"]
pub fn bwa_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(ch) = chars.next() {
        if ch == '\\' {
            match chars.next() {
                Some('t') => out.push('\t'),
                Some('n') => out.push('\n'),
                Some('r') => out.push('\r'),
                Some('\\') => out.push('\\'),
                Some(other) => {
                    out.push('\\');
                    out.push(other);
                }
                None => out.push('\\'),
            }
        } else {
            out.push(ch);
        }
    }
    out
}

/// Parse the user-supplied `@RG` line. Returns the unescaped line and its `ID`.
///
/// Validates that `s` begins with `@RG` and has an `ID:` token of at most 255 characters. Upstream
/// stores the ID in the global `bwa_rg_id`; here it belongs into [`mem_opt_t::rg_id`].
///
/// [`mem_opt_t::rg_id`]: crate::bwa_mem2::bwamem::mem_opt_t::rg_id
#[doc = "Original function: bwa_set_rg:583"]
pub fn bwa_set_rg(s: &str) -> Result<(String, String)> {
    let fail = |msg: &str| Err(Error::InvalidOption(msg.into()));
    if !s.starts_with("@RG") {
        return fail("the read group line is not started with @RG");
    }
    let rg_line = bwa_escape(s);
    let Some((_, id)) = rg_line.split_once("\tID:") else {
        return fail("no ID at the read group line");
    };
    let id = id
        .split(['\t', '\n'])
        .next()
        .unwrap_or_default()
        .to_string();
    if id.len() > 255 {
        return fail("@RG:ID is longer than 255 characters");
    }
    Ok((rg_line, id))
}

/// Append a user-supplied SAM header line to the accumulated header.
///
/// Skips lines that do not start with `@`. Only the newly-appended portion is run through
/// `bwa_escape`, preserving any earlier escape pass on the existing header (C++ bwa.cpp:623).
#[doc = "Original function: bwa_insert_header:612"]
pub fn bwa_insert_header(s: Option<&str>, hdr: Option<String>) -> Option<String> {
    let s = s?;
    if !s.starts_with('@') {
        return hdr;
    }
    // C++ bwa.cpp:623 escapes only the newly-appended portion (`bwa_escape(hdr + len)`),
    // preserving any earlier escape pass on the existing header.
    let escaped_new = bwa_escape(s);
    Some(if let Some(mut hdr) = hdr {
        hdr.push('\n');
        hdr.push_str(&escaped_new);
        hdr
    } else {
        escaped_new
    })
}

#[cfg(test)]
mod tests {
    use super::{
        bseq_classify, bseq_read_one_fasta_file, bseq_read_orig, bwa_escape, bwa_fill_scmat,
        bwa_gen_cigar, bwa_gen_cigar2, bwa_insert_header, bwa_print_sam_hdr, bwa_set_rg,
        kseq2bseq1, trim_readno, BWA_PG, BWA_VERBOSE,
    };
    use crate::bwa_mem2::bntseq::{bntann1_t, bntseq_t};
    use crate::bwa_mem2::bwa::bseq1_t;
    use crate::bwa_mem2::kseq::{kseq_read, kseq_t};
    use crate::bwa_mem2::kstring::kstring_t;
    use std::sync::atomic::Ordering;

    fn pack_seq(seq: &[u8]) -> Vec<u8> {
        let mut pac = vec![0_u8; seq.len().div_ceil(4)];
        for (i, &base) in seq.iter().enumerate() {
            let shift = (((!i64::try_from(i).expect("i")) & 3) << 1) as u8;
            pac[i >> 2] |= base << shift;
        }
        pac
    }

    fn temp_path(label: &str) -> std::path::PathBuf {
        let mut p = std::env::temp_dir();
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock")
            .as_nanos();
        p.push(format!("bwa_mem2_rs_bwa_{label}_{stamp}.sam"));
        p
    }

    #[test]
    fn trim_readno_removes_numeric_slash_suffix_only() {
        let mut s = kstring_t {
            l: 6,
            m: 8,
            s: b"read/1\0x".to_vec(),
        };
        trim_readno(&mut s);
        assert_eq!(s.as_str(), "read");

        let mut unchanged = kstring_t {
            l: 6,
            m: 7,
            s: b"read/x\0".to_vec(),
        };
        trim_readno(&mut unchanged);
        assert_eq!(unchanged.as_str(), "read/x");
    }

    #[test]
    fn bseq_classify_splits_singletons_and_pairs_by_adjacent_name() {
        let mut seqs = vec![
            bseq1_t {
                name: Some("solo0".into()),
                id: 0,
                ..Default::default()
            },
            bseq1_t {
                name: Some("pair1".into()),
                id: 1,
                ..Default::default()
            },
            bseq1_t {
                name: Some("pair1".into()),
                id: 2,
                ..Default::default()
            },
            bseq1_t {
                name: Some("solo3".into()),
                id: 3,
                ..Default::default()
            },
            bseq1_t {
                name: Some("pair4".into()),
                id: 4,
                ..Default::default()
            },
            bseq1_t {
                name: Some("pair4".into()),
                id: 5,
                ..Default::default()
            },
            bseq1_t {
                name: Some("solo6".into()),
                id: 6,
                ..Default::default()
            },
        ];
        let mut counts = [0, 0];
        let mut sep = [Vec::new(), Vec::new()];
        bseq_classify(
            i32::try_from(seqs.len()).expect("len"),
            &mut seqs,
            &mut counts,
            &mut sep,
        );

        assert_eq!(counts, [3, 4]);
        assert_eq!(
            sep[0]
                .iter()
                .map(|s| s.name.as_deref().unwrap())
                .collect::<Vec<_>>(),
            vec!["solo0", "solo3", "solo6"]
        );
        assert_eq!(
            sep[1].iter().map(|s| s.id).collect::<Vec<_>>(),
            vec![1, 2, 4, 5]
        );
    }

    #[test]
    fn kseq2bseq1_copies_current_record_fields() {
        let mut ks = kseq_t::from_text("@read0 desc\nACGT\n+\nIIII\n");
        assert_eq!(kseq_read(&mut ks).unwrap(), Some(4));
        let mut out = bseq1_t::default();
        kseq2bseq1(&ks, &mut out).unwrap();
        assert_eq!(out.name.as_deref(), Some("read0"));
        assert_eq!(out.comment.as_deref(), Some("desc"));
        assert_eq!(out.seq.as_deref(), Some("ACGT"));
        assert_eq!(out.qual.as_deref(), Some("IIII"));
        assert_eq!(out.l_seq, 4);
    }

    #[test]
    fn a_read_without_a_name_gets_a_star() {
        let mut ks = kseq_t::from_text("@ comment\nACGT\n+\nIIII\n");
        crate::bwa_mem2::kseq::kseq_read(&mut ks).unwrap();
        let mut read = bseq1_t::default();
        super::kseq2bseq1(&ks, &mut read).unwrap();
        assert_eq!(read.name.as_deref(), Some("*"));
    }

    #[test]
    fn bseq_read_orig_ends_early_after_a_failure() {
        use std::sync::atomic::AtomicBool;
        let mut ks = kseq_t::from_text("@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n");
        let (mut n, mut size) = (0, 0);
        let stop = AtomicBool::new(true);
        let seqs = bseq_read_orig(1000, &mut n, &mut ks, None, &mut size, &stop).unwrap();
        assert!(seqs.is_empty());
        // Only one record was read.
        let stop = AtomicBool::new(false);
        let seqs = bseq_read_orig(1000, &mut n, &mut ks, None, &mut size, &stop).unwrap();
        assert_eq!(seqs.len(), 1);
    }

    #[test]
    fn bseq_read_orig_preserves_pair_chunking_and_trimmed_names() {
        let mut ks1 = kseq_t::from_text("@pairA/1\nACGT\n+\nIIII\n@pairB/1\nTT\n+\nJJ\n");
        let mut ks2 = kseq_t::from_text("@pairA/2\nTGCA\n+\nHHHH\n@pairB/2\nAA\n+\nKK\n");
        let mut n = 0;
        let mut size = 0;
        let seqs = bseq_read_orig(
            5,
            &mut n,
            &mut ks1,
            Some(&mut ks2),
            &mut size,
            &std::sync::atomic::AtomicBool::new(false),
        )
        .unwrap();
        assert_eq!(n, 2);
        assert_eq!(size, 8);
        assert_eq!(seqs.len(), 2);
        assert_eq!(seqs[0].name.as_deref(), Some("pairA"));
        assert_eq!(seqs[1].name.as_deref(), Some("pairA"));
        assert_eq!(seqs[0].id, 0);
        assert_eq!(seqs[1].id, 1);
    }

    #[test]
    fn bseq_read_one_fasta_file_reads_all_records_from_text() {
        let mut n = 0;
        let mut size = 0;
        let seqs = bseq_read_one_fasta_file(
            100,
            &mut n,
            Box::new(&b">r0\nACGT\n>r1 note\nTT\n"[..]),
            &mut size,
        )
        .unwrap();
        assert_eq!(n, 2);
        assert_eq!(size, 6);
        assert_eq!(seqs[0].name.as_deref(), Some("r0"));
        assert_eq!(seqs[0].comment, None);
        assert_eq!(seqs[1].name.as_deref(), Some("r1"));
        assert_eq!(seqs[1].comment.as_deref(), Some("note"));
        assert_eq!(seqs[1].seq.as_deref(), Some("TT"));
    }

    #[test]
    fn bwa_gen_cigar2_handles_ungapped_forward_alignment_and_md() {
        let mut mat = [0_i8; 25];
        bwa_fill_scmat(1, 4, &mut mat);
        let pac = pack_seq(&[0, 1, 2, 3]);
        let mut query = vec![0_u8, 1, 2, 3];
        let mut score = 0;
        let mut n_cigar = 0;
        let mut nm = -1;
        let result = bwa_gen_cigar2(
            &mat,
            6,
            1,
            6,
            1,
            0,
            4,
            &pac,
            4,
            &mut query,
            0,
            4,
            &mut score,
            Some(&mut n_cigar),
            Some(&mut nm),
        )
        .expect("cigar");
        assert_eq!(score, 4);
        assert_eq!(n_cigar, 1);
        assert_eq!(nm, 0);
        assert_eq!(result.cigar, vec![4 << 4]);
        assert_eq!(result.md, b"4");
        assert_eq!(query, vec![0, 1, 2, 3]);
    }

    #[test]
    fn bwa_gen_cigar2_handles_mismatch_md_and_nm() {
        let mut mat = [0_i8; 25];
        bwa_fill_scmat(1, 4, &mut mat);
        let pac = pack_seq(&[0, 1, 2, 3]);
        let mut query = vec![0_u8, 1, 3, 3];
        let mut score = 0;
        let mut n_cigar = 0;
        let mut nm = -1;
        let result = bwa_gen_cigar2(
            &mat,
            6,
            1,
            6,
            1,
            0,
            4,
            &pac,
            4,
            &mut query,
            0,
            4,
            &mut score,
            Some(&mut n_cigar),
            Some(&mut nm),
        )
        .expect("cigar");
        assert_eq!(score, -1);
        assert_eq!(n_cigar, 1);
        assert_eq!(nm, 1);
        assert_eq!(result.md, b"2G1");
    }

    #[test]
    fn bwa_gen_cigar_wrapper_matches_symmetric_gap_penalties() {
        let mut mat = [0_i8; 25];
        bwa_fill_scmat(2, 3, &mut mat);
        let pac = pack_seq(&[0, 1, 2]);
        let mut query = vec![0_u8, 1, 2];
        let mut score = 0;
        let mut n_cigar = 0;
        let result = bwa_gen_cigar(
            &mat,
            5,
            1,
            0,
            3,
            &pac,
            3,
            &mut query,
            0,
            3,
            &mut score,
            Some(&mut n_cigar),
            None,
        )
        .expect("cigar");
        assert_eq!(score, 6);
        assert_eq!(n_cigar, 1);
        assert_eq!(result.cigar, vec![3 << 4]);
    }

    #[test]
    fn bwa_escape_unescapes_control_sequences() {
        assert_eq!(
            bwa_escape(r"@RG\tID:foo\nSM:bar\\baz"),
            "@RG\tID:foo\nSM:bar\\baz"
        );
    }

    #[test]
    fn bwa_set_rg_extracts_id_and_returns_escaped_line() {
        let (line, id) = bwa_set_rg(r"@RG\tID:foo\tSM:bar").expect("rg");
        assert_eq!(line, "@RG\tID:foo\tSM:bar");
        assert_eq!(id, "foo");
        for bad in ["RG", r"@RG\tSM:bar"] {
            assert!(bwa_set_rg(bad).is_err());
        }
    }

    #[test]
    fn bwa_insert_header_appends_and_escapes() {
        let hdr = bwa_insert_header(Some(r"@HD\tVN:1.6"), None).expect("hdr");
        let hdr = bwa_insert_header(Some(r"@RG\tID:foo"), Some(hdr)).expect("hdr2");
        assert_eq!(hdr, "@HD\tVN:1.6\n@RG\tID:foo");
    }

    #[test]
    fn bwa_print_sam_hdr_emits_sq_lines_header_and_pg() {
        *BWA_PG.lock().expect("lock") = Some("@PG\tID:bwa-mem2\n".to_string());
        BWA_VERBOSE.store(3, Ordering::Relaxed);
        let bns = bntseq_t {
            n_seqs: 2,
            anns: vec![
                bntann1_t {
                    name: "chr1".into(),
                    len: 10,
                    is_alt: 0,
                    ..Default::default()
                },
                bntann1_t {
                    name: "alt1".into(),
                    len: 7,
                    is_alt: 1,
                    ..Default::default()
                },
            ],
            ..Default::default()
        };
        let mut out = Vec::new();
        bwa_print_sam_hdr(&bns, Some("@HD\tVN:1.6"), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains("@SQ\tSN:chr1\tLN:10\n"));
        assert!(text.contains("@SQ\tSN:alt1\tLN:7\tAH:*\n"));
        assert!(text.contains("@HD\tVN:1.6\n"));
        assert!(text.contains("@PG\tID:bwa-mem2\n"));
        *BWA_PG.lock().expect("lock") = None;
    }
}
