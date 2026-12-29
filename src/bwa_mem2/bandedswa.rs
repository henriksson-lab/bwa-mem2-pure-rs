#![allow(
    dead_code,
    non_snake_case,
    non_camel_case_types,
    non_upper_case_globals
)]

//! Port of `bwa-mem2/src/bandedswa.h` + `bwa-mem2/src/bandedswa.cpp`.

#[cfg(target_arch = "x86_64")]
use crate::simd::avx512::{Avx512Bw, I16x32, I8x64};
use crate::simd::{FVec, SimdLevel, SwElem, SwMask, SwVec};
use fearless_simd::Simd;

// --- bandedswa.h ---

#[doc = "Original struct: OutScore (bwa-mem2/src/bandedSWA.h)"]
#[derive(Debug, Default, Clone, Copy)]
pub struct OutScore {
    pub _opaque: (),
}

#[doc = "Original struct: SeqPair (bwa-mem2/src/bandedSWA.h)"]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SeqPair {
    // 32 bits upstream, which is too few for a chunk of long reads.
    pub idr: i64,
    pub idq: i64,
    pub id: i32,
    pub len1: i32,
    pub len2: i32,
    pub h0: i32,
    pub seqid: i32,
    pub regid: i32,
    pub score: i32,
    pub tle: i32,
    pub gtle: i32,
    pub qle: i32,
    pub gscore: i32,
    pub max_off: i32,
}

#[doc = "Original struct: dnaOutScore (bwa-mem2/src/bandedSWA.h)"]
#[derive(Debug, Default, Clone, Copy)]
pub struct dnaOutScore {
    pub _opaque: (),
}

#[doc = "Original struct: dnaSeqPair (bwa-mem2/src/bandedSWA.h)"]
#[derive(Debug, Default, Clone, Copy)]
pub struct dnaSeqPair {
    pub _opaque: (),
}

// --- bandedswa.cpp ---

const DEFAULT_AMBIG: i8 = -1;
const MAX_SEQ_LEN8: usize = 128;
const MAX_SEQ_LEN16: usize = 32768;

#[doc = "Original class: BandedPairWiseSW (bwa-mem2/src/bandedSWA.cpp)"]
#[derive(Debug, Clone)]
pub struct BandedPairWiseSW {
    pub mat: [i8; 25],
    pub m: i32,
    pub end_bonus: i32,
    pub zdrop: i32,
    pub o_del: i32,
    pub o_ins: i32,
    pub e_del: i32,
    pub e_ins: i32,
    pub w_match: i8,
    pub w_mismatch: i8,
    pub w_open: i32,
    pub w_extend: i32,
    /// ambig penalty
    pub w_ambig: i8,
    pub swTicks: i64,
    pub SW_cells: u64,
    pub setupTicks: i64,
    pub sort1Ticks: i64,
    pub sort2Ticks: i64,
}

#[derive(Debug, Default, Clone, Copy)]
struct eh_t {
    h: i32,
    e: i32,
}

// Thread-local scratch for scalar_banded_swa (qp, eh_h, eh_e). Saves 3 allocations per call;
// the function is called many times per read in mem_chain2aln_across_reads_v2's chain extension.
// Note: SoA (split eh_h / eh_e) measured slightly faster than AoS (Vec<EhCell{h,e}>) on this
// codebase's hot loop — the compiler vectorizes paired sequential accesses to the two arrays
// better than the AoS struct path; benchmarked 8.27s SoA vs 8.7s AoS on 50K-read parity test.
thread_local! {
    static BANDED_SCRATCH: std::cell::RefCell<(Vec<i8>, Vec<i32>, Vec<i32>)> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
}

/// Encoded ambiguous base (`N`).
const AMBIG_BASE: u8 = 4;
/// Target padding; never equal to `DUMMY2` or a base.
const DUMMY1: i32 = 99;
/// Query padding.
const DUMMY2: i32 = 100;

impl Default for BandedPairWiseSW {
    fn default() -> Self {
        Self {
            mat: [0; 25],
            m: 0,
            end_bonus: 0,
            zdrop: 0,
            o_del: 0,
            o_ins: 0,
            e_del: 0,
            e_ins: 0,
            w_match: 0,
            w_mismatch: 0,
            w_open: 0,
            w_extend: 0,
            w_ambig: 0,
            swTicks: 0,
            SW_cells: 0,
            setupTicks: 0,
            sort1Ticks: 0,
            sort2Ticks: 0,
        }
    }
}

// ------------------------------------------------------------------------------------
// Banded SWA - vector code
// ------------------------------------------------------------------------------------

/// Scratch reused across batches by one thread. Upstream allocates the same arrays per thread
/// in the constructor (`F8_`, `H8_`, `H8__`, `seq1SoA`, `seq2SoA`), sized for the maximum
/// sequence length; here they grow to what is actually used.
pub(crate) struct SwScratch<E> {
    seq1: Vec<E>,
    seq2: Vec<E>,
    h_v: Vec<E>,
    h_h: Vec<E>,
    f: Vec<E>,
}

impl<E> SwScratch<E> {
    const fn new() -> Self {
        Self {
            seq1: Vec::new(),
            seq2: Vec::new(),
            h_v: Vec::new(),
            h_h: Vec::new(),
            f: Vec::new(),
        }
    }
}

thread_local! {
    static SCRATCH8: std::cell::RefCell<SwScratch<i8>> =
        const { std::cell::RefCell::new(SwScratch::new()) };
    static SCRATCH16: std::cell::RefCell<SwScratch<i16>> =
        const { std::cell::RefCell::new(SwScratch::new()) };
}

/// Transpose one sequence per lane into rows of `lanes` elements. Ambiguous bases become -1, so
/// that their sign bit marks them; positions past the end of a sequence get `pad`.
#[inline(always)]
fn encode_soa<V: SwVec>(
    pairs: &[SeqPair],
    seq_of: impl Fn(&SeqPair) -> (i64, i32),
    seq_buf: &[u8],
    pad: i32,
    max_len: usize,
    out: &mut Vec<V::Elem>,
) {
    out.clear();
    out.resize(max_len * V::LANES, V::Elem::wrap(pad));
    for (lane, p) in pairs.iter().enumerate() {
        let (start, len) = seq_of(p);
        let seq = &seq_buf[start as usize..start as usize + len as usize];
        for (row, &b) in out.chunks_exact_mut(V::LANES).zip(seq) {
            row[lane] = V::Elem::wrap(if b < AMBIG_BASE { i32::from(b) } else { -1 });
        }
    }
}

/// Column `j` of a structure-of-arrays buffer.
#[inline(always)]
fn row<V: SwVec>(t: V::Token, buf: &[V::Elem], j: usize) -> V {
    V::load(t, &buf[j * V::LANES..(j + 1) * V::LANES])
}

#[inline(always)]
fn set_row<V: SwVec>(buf: &mut [V::Elem], j: usize, v: V) {
    v.store(&mut buf[j * V::LANES..(j + 1) * V::LANES]);
}

impl BandedPairWiseSW {
    /// Extend up to `V::LANES` pairs at once.
    ///
    /// This is upstream's `smithWatermanBatchWrapper{8,16}` body followed by
    /// `smithWaterman{128,256,512}_{8,16}`, which are six copies of the same algorithm for
    /// different vector types. Differences from upstream are listed in DEVIATIONS.md.
    #[inline(always)]
    fn sw_batch<V: SwVec>(
        &self,
        t: V::Token,
        pairs: &mut [SeqPair],
        seq_buf_ref: &[u8],
        seq_buf_qer: &[u8],
        w: i32,
        scratch: &mut SwScratch<V::Elem>,
    ) {
        assert!(!pairs.is_empty() && pairs.len() <= V::LANES);
        let w = w.max(0);
        let splat = |v: i32| V::splat(t, V::Elem::wrap(v));
        let penalty = |v: i32| V::splat(t, V::Elem::clamp_nonneg(v));
        let gather = |f: &dyn Fn(&SeqPair) -> i32| {
            let mut lanes = [V::Elem::default(); 64];
            for (l, p) in lanes.iter_mut().zip(pairs.iter()) {
                *l = V::Elem::wrap(f(p));
            }
            V::load(t, &lanes[..V::LANES])
        };

        let zero = splat(0);
        let one = splat(1);
        let two = splat(2);
        let nrow = pairs.iter().map(|p| p.len1).max().unwrap_or(0).max(0) as usize;
        let ncol = pairs.iter().map(|p| p.len2).max().unwrap_or(0).max(0) as usize;
        debug_assert!(nrow.max(ncol) <= V::Elem::MAX_I32 as usize);

        let SwScratch {
            seq1,
            seq2,
            h_v,
            h_h,
            f,
        } = scratch;
        encode_soa::<V>(pairs, |p| (p.idr, p.len1), seq_buf_ref, DUMMY1, nrow, seq1);
        encode_soa::<V>(pairs, |p| (p.idq, p.len2), seq_buf_qer, DUMMY2, ncol, seq2);

        let match_v = splat(i32::from(self.w_match));
        let mismatch_v = splat(i32::from(self.w_mismatch));
        let ambig_v = splat(i32::from(self.w_ambig));
        let e_ins = penalty(self.e_ins);
        let oe_ins = penalty(self.o_ins.saturating_add(self.e_ins));
        let e_del = penalty(self.e_del);
        let oe_del = penalty(self.o_del.saturating_add(self.e_del));
        // Scores never exceed the lane maximum, so a clamped threshold never fires, like the
        // unclamped one. A threshold of 0 disables z-drop, as in the scalar code.
        let use_zdrop = self.zdrop > 0;
        let zdrop = penalty(self.zdrop);

        let h0 = gather(&|p| p.h0);
        // First column. The extra last row is read, but never used, when i == nrow - 1.
        h_v.resize((nrow + 1) * V::LANES, V::Elem::default());
        set_row(h_v, 0, h0);
        let mut h = h0.subs_u(penalty(self.o_del));
        for k in 1..nrow {
            h = h.subs_u(e_del);
            set_row(h_v, k, h);
        }
        if nrow > 0 {
            set_row(h_v, nrow, zero);
        }
        // First row
        h_h.resize((ncol + 1) * V::LANES, V::Elem::default());
        f.clear();
        f.resize((ncol + 1) * V::LANES, V::Elem::default());
        set_row(h_h, 0, h0);
        h = h0.subs_u(oe_ins);
        for k in 1..ncol {
            set_row(h_h, k, h);
            h = h.subs_u(e_ins);
        }
        if ncol > 0 {
            set_row(h_h, ncol, zero);
        }

        // Banding calculation in pre-processing
        let band = gather(&|p| self.band(w, p.len2).clamp(0, V::Elem::MAX_I32));

        let tlen = gather(&|p| p.len1);
        let qlen = gather(&|p| p.len2);
        let minq = pairs.iter().map(|p| p.len2).min().unwrap_or(0) - 1; // for gscore
        let mlen = qlen.add(band).min_u(tlen);
        let mut head = zero;
        let mut tail = qlen;

        let mut max_v = h0;
        let mut x = zero;
        let mut y = zero;
        let mut gscore = splat(-1);
        let mut max_ie = zero;
        let mut max_off = zero;
        // Lanes that still take part in the DP (`exit0` upstream).
        let mut live = zero.eq(zero);

        let (mut nbeg, mut nend) = (0_usize, ncol);
        let mut prev_end = ncol;
        for i in 0..nrow {
            let s1 = row::<V>(t, seq1, i);
            let mut beg = nbeg.max((i as i32).saturating_sub(w).max(0) as usize);
            let end = nend.min(i.saturating_add(w as usize).saturating_add(1));
            beg = beg.min(end);
            // The band can shrink and then grow by two columns. The second one was not written
            // in the previous row. Upstream reads whatever is left there from older rows, unless
            // a wider pair in the same batch has cleared it. Cells outside the band are zero.
            for l in prev_end + 1..end {
                set_row(h_h, l, zero);
                set_row(f, l, zero);
            }
            prev_end = end;

            let mut h10 = if beg == 0 {
                row::<V>(t, h_v, i + 1)
            } else {
                zero
            };
            let i1 = splat(i as i32 + 1);
            let mut e11 = zero;
            let mut row_max = zero;
            let mut y1 = zero;

            // Banding
            let phead = head;
            head = head.max(splat(i as i32).sub(band));
            tail = tail.min_u(i1.add(band)).min_u(qlen);

            // Trimming: cells that just left the band on the left must not feed new gaps.
            // Upstream also clears cells right of the band, but only up to the largest head of
            // the batch, which makes results depend on which pairs share a batch.
            if head.gt(phead).any() {
                for l in beg..end {
                    let out = head.gt(splat(l as i32));
                    if !out.any() {
                        break;
                    }
                    let h = V::select(out, zero, row::<V>(t, h_h, l));
                    let g = V::select(out, zero, row::<V>(t, f, l));
                    set_row(h_h, l, h);
                    set_row(f, l, g);
                }
            }

            // Updating row exit status
            live = live.and(i1.gt(mlen).or(head.eq(tail)).or(head.gt(tail)).not());

            let mut j_v = splat(beg as i32);
            {
                let n = V::LANES;
                let cols = seq2[beg * n..end * n]
                    .chunks_exact(n)
                    .zip(h_h[beg * n..end * n].chunks_exact_mut(n))
                    .zip(f[beg * n..end * n].chunks_exact_mut(n));
                for (j, ((s2, h_col), f_col)) in (beg..end).zip(cols) {
                    let s2 = V::load(t, s2);
                    let h00 = V::load(t, h_col);
                    let f11 = V::load(t, f_col);
                    let pj = j_v;
                    j_v = j_v.add(one);

                    // MAIN_CODE: separate H and M to disallow a cigar like "100M3I3D20M"
                    let sbt = V::select(s1.eq(s2), match_v, mismatch_v);
                    let sbt = V::select(zero.gt(s1.bitor(s2)), ambig_v, sbt);
                    let m11 = V::select(h00.eq(zero), zero, h00.add(sbt));
                    let h11 = m11.max(e11).max(f11);
                    let m11 = m11.max(zero);
                    e11 = e11.sub(e_ins).max(m11.subs_u(oe_ins));
                    let f21 = f11.sub(e_del).max(m11.subs_u(oe_del));

                    // Masked writing
                    let left = head.gt(pj);
                    let out = left.or(pj.gt(tail));
                    V::select(out, zero, h10).store(h_col);
                    V::select(out, zero, f21).store(f_col);
                    h10 = h11;

                    // Row maximum; ties go to the larger column
                    let over_tail = j_v.gt(tail);
                    let better = row_max.gt(h11).or(over_tail).or(left).not();
                    row_max = V::select(better, h11, row_max);
                    y1 = V::select(better, j_v, y1);

                    // gscore calculations
                    if j as i32 >= minq {
                        let edge = j_v.eq(qlen).and(live).and(over_tail.not());
                        let better = edge.and(gscore.gt(h11).not());
                        gscore = V::select(better, h11, gscore);
                        max_ie = V::select(better, i1, max_ie);
                    }
                }
            }
            let end_v = splat(end as i32);
            let out = head.gt(end_v).or(end_v.gt(tail));
            set_row(h_h, end, V::select(out, zero, h10));
            set_row(f, end, zero);

            // exit due to zero score by a row
            let dead = row_max.eq(zero);
            if dead.all() {
                break;
            }
            live = live.and(dead.not());

            let improved = live.and(row_max.gt(max_v));
            max_v = V::select(improved, row_max, max_v);
            y = V::select(improved, y1, y);
            x = V::select(improved, i1, x);
            let off = max_off.max(y1.sub(i1).abs());
            max_off = V::select(improved, off, max_off);

            // Z-score condition for exit
            if use_zdrop {
                let diag = i1.sub(x).sub(y1.sub(y)).abs();
                live = live.and(max_v.sub(row_max).sub(diag).gt(zdrop).not());
            }
            // All results are final once no lane is live.
            if !live.any() {
                break;
            }

            // Narrowing of the band, for the batch...
            let used = |h_h: &[V::Elem], f: &[V::Elem], l: usize| {
                row::<V>(t, h_h, l).bitor(row::<V>(t, f, l))
            };
            for l in beg..end {
                if !used(h_h, f, l).eq(zero).all() {
                    break;
                }
                nbeg = l;
            }
            let last = (beg..=end).rev().find(|&l| !used(h_h, f, l).eq(zero).all());
            nend = last.map_or(beg + 1, |l| l + 2).min(ncol);

            // ... and setting of head and tail for each pair.
            let mut run = live;
            let mut l_v = splat(beg as i32);
            for l in beg..end {
                run = run.and(used(h_h, f, l).eq(zero));
                if !run.any() {
                    break;
                }
                l_v = l_v.add(one);
                head = V::select(run, l_v, head);
            }
            let mut index = tail;
            run = live;
            l_v = splat(end as i32);
            for l in (beg..=end).rev() {
                run = run.and(used(h_h, f, l).eq(zero));
                if !run.any() {
                    break;
                }
                l_v = l_v.sub(one);
                index = V::select(run, l_v, index);
            }
            tail = index.add(two).min_u(qlen);
        }

        let store = |v: V| {
            let mut lanes = [V::Elem::default(); 64];
            v.store(&mut lanes[..V::LANES]);
            lanes
        };
        let (score, tle, qle) = (store(max_v), store(x), store(y));
        let (max_off, gscore, gtle) = (store(max_off), store(gscore), store(max_ie));
        for (lane, p) in pairs.iter_mut().enumerate() {
            p.score = score[lane].into();
            p.tle = tle[lane].into();
            p.qle = qle[lane].into();
            p.max_off = max_off[lane].into();
            p.gscore = gscore[lane].into();
            p.gtle = gtle[lane].into();
        }
    }

    #[inline(always)]
    fn sw_batches<V: SwVec>(
        &self,
        t: V::Token,
        pairs: &mut [SeqPair],
        seq_buf_ref: &[u8],
        seq_buf_qer: &[u8],
        w: i32,
        scratch: &mut SwScratch<V::Elem>,
    ) {
        for chunk in pairs.chunks_mut(V::LANES) {
            self.sw_batch::<V>(t, chunk, seq_buf_ref, seq_buf_qer, w, scratch);
        }
    }

    pub(crate) fn get_scores8_with(
        &self,
        level: SimdLevel,
        pairs: &mut [SeqPair],
        seq_buf_ref: &[u8],
        seq_buf_qer: &[u8],
        w: i32,
    ) {
        SCRATCH8.with_borrow_mut(|scratch| match level {
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx512(t) => {
                #[target_feature(enable = "avx512f,avx512bw")]
                fn run(
                    sw: &BandedPairWiseSW,
                    t: Avx512Bw,
                    pairs: &mut [SeqPair],
                    r: &[u8],
                    q: &[u8],
                    w: i32,
                    scratch: &mut SwScratch<i8>,
                ) {
                    sw.sw_batches::<I8x64>(t, pairs, r, q, w, scratch);
                }
                // SAFETY: the token proves that the CPU has these features.
                unsafe { run(self, t, pairs, seq_buf_ref, seq_buf_qer, w, scratch) }
            }
            SimdLevel::Fearless(level) => fearless_simd::dispatch!(level, simd => {
                self.sw_batches_i8(simd, pairs, seq_buf_ref, seq_buf_qer, w, scratch)
            }),
        });
    }

    #[inline(always)]
    fn sw_batches_i8<S: Simd>(
        &self,
        simd: S,
        pairs: &mut [SeqPair],
        seq_buf_ref: &[u8],
        seq_buf_qer: &[u8],
        w: i32,
        scratch: &mut SwScratch<i8>,
    ) {
        self.sw_batches::<FVec<S, S::i8s>>(simd, pairs, seq_buf_ref, seq_buf_qer, w, scratch);
    }

    pub(crate) fn get_scores16_with(
        &self,
        level: SimdLevel,
        pairs: &mut [SeqPair],
        seq_buf_ref: &[u8],
        seq_buf_qer: &[u8],
        w: i32,
    ) {
        SCRATCH16.with_borrow_mut(|scratch| match level {
            #[cfg(target_arch = "x86_64")]
            SimdLevel::Avx512(t) => {
                #[target_feature(enable = "avx512f,avx512bw")]
                fn run(
                    sw: &BandedPairWiseSW,
                    t: Avx512Bw,
                    pairs: &mut [SeqPair],
                    r: &[u8],
                    q: &[u8],
                    w: i32,
                    scratch: &mut SwScratch<i16>,
                ) {
                    sw.sw_batches::<I16x32>(t, pairs, r, q, w, scratch);
                }
                // SAFETY: the token proves that the CPU has these features.
                unsafe { run(self, t, pairs, seq_buf_ref, seq_buf_qer, w, scratch) }
            }
            SimdLevel::Fearless(level) => fearless_simd::dispatch!(level, simd => {
                self.sw_batches_i16(simd, pairs, seq_buf_ref, seq_buf_qer, w, scratch)
            }),
        });
    }

    #[inline(always)]
    fn sw_batches_i16<S: Simd>(
        &self,
        simd: S,
        pairs: &mut [SeqPair],
        seq_buf_ref: &[u8],
        seq_buf_qer: &[u8],
        w: i32,
        scratch: &mut SwScratch<i16>,
    ) {
        self.sw_batches::<FVec<S, S::i16s>>(simd, pairs, seq_buf_ref, seq_buf_qer, w, scratch);
    }

    /// Extend `numPairs` pairs in 8-bit lanes. Sequences must be shorter than `MAX_SEQ_LEN8`,
    /// and `h0` plus the best possible gain must fit in an `i8`.
    pub fn get_scores8(
        &self,
        pairArray: &mut [SeqPair],
        seqBufRef: &[u8],
        seqBufQer: &[u8],
        numPairs: i32,
        _nthreads: u16,
        w: i32,
    ) {
        let pairs = &mut pairArray[..numPairs as usize];
        self.get_scores8_with(SimdLevel::get(), pairs, seqBufRef, seqBufQer, w);
    }

    /// Extend `numPairs` pairs in 16-bit lanes. Sequences must be shorter than `MAX_SEQ_LEN16`,
    /// and `h0` plus the best possible gain must fit in an `i16`.
    pub fn get_scores16(
        &self,
        pairArray: &mut [SeqPair],
        seqBufRef: &[u8],
        seqBufQer: &[u8],
        numPairs: i32,
        _nthreads: u16,
        w: i32,
    ) {
        let pairs = &mut pairArray[..numPairs as usize];
        self.get_scores16_with(SimdLevel::get(), pairs, seqBufRef, seqBufQer, w);
    }

    /// Constructor: initialise scoring parameters (gap-open/extend per ins/del,
    /// `zdrop`, `end_bonus`), the 5x5 substitution matrix `mat_`, and the
    /// per-direction `w_match` / `w_mismatch` weights used by the vector kernels.
    ///
    /// In upstream C++ this also allocates per-thread `F8_`/`H8_`/`H8__` and
    /// `F16_`/`H16_`/`H16__` SIMD scratch arrays; the Rust port uses
    /// thread-local `Vec` scratch instead so `_numThreads` is unused.
    #[doc = "Original function: BandedPairWiseSW::BandedPairWiseSW:50"]
    pub fn ctor(
        o_del: i32,
        e_del: i32,
        o_ins: i32,
        e_ins: i32,
        zdrop: i32,
        end_bonus: i32,
        mat_: &[i8; 25],
        w_match: i32,
        w_mismatch: i32,
        _numThreads: i32,
    ) -> Self {
        Self {
            mat: *mat_,
            m: 5,
            end_bonus,
            zdrop,
            o_del,
            o_ins,
            e_del,
            e_ins,
            w_match: i8::try_from(w_match).expect("w_match"),
            w_mismatch: i8::try_from(-w_mismatch).expect("w_mismatch"),
            w_open: o_del,   // redundant, used in vector code.
            w_extend: e_del, // redundant, used in vector code.
            w_ambig: DEFAULT_AMBIG,
            swTicks: 0,
            SW_cells: 0,
            setupTicks: 0,
            sort1Ticks: 0,
            sort2Ticks: 0,
        }
    }

    /// Destructor.
    ///
    /// Upstream C++ frees the per-thread `F8_`/`H8_`/`H8__` /
    /// `F16_`/`H16_`/`H16__` scratch arrays here. The Rust port relies on
    /// thread-local `Vec` scratch (`BANDED_SCRATCH` / `SIMD8_PROTO_SCRATCH` /
    /// `SIMD16_PROTO_SCRATCH`) instead, so there is nothing to free.
    #[doc = "Original function: BandedPairWiseSW::~BandedPairWiseSW:97"]
    pub fn dtor(&mut self) {
        self.SW_cells = 0;
    }

    /// Return the sum of accumulated TSC tick counters
    /// (`sort1Ticks + setupTicks + swTicks + sort2Ticks`) used by upstream
    /// profiling code.
    #[doc = "Original function: BandedPairWiseSW::getTicks:102"]
    pub fn get_ticks(&self) -> i64 {
        self.sort1Ticks + self.setupTicks + self.swTicks + self.sort2Ticks
    }

    // ------------------------------------------------------------------------------------
    // Banded SWA - scalar code
    // ------------------------------------------------------------------------------------
    /// Limit the band `w` to the longest gap that can pay off with a query of `qlen` bases.
    ///
    /// Upstream has the smaller one of the limits for insertions and deletions, although the band
    /// holds both, so that it loses gaps if their costs differ. Its vector kernels also compute
    /// the limits in unsigned 8- or 16-bit lanes. There a negative gain becomes a wide band, as
    /// here, but a large gain can become a narrow band.
    fn band(&self, w: i32, qlen: i32) -> i32 {
        let max_score = i32::from(self.w_match.max(self.w_mismatch).max(self.w_ambig)).max(0);
        let max_gap = |open: i32, ext: i32| {
            let gain = qlen
                .wrapping_mul(max_score)
                .wrapping_add(self.end_bonus)
                .wrapping_sub(open);
            if gain < 0 {
                return i32::MAX;
            }
            gain.checked_div(ext).map_or(i32::MAX, |g| g + 1)
        };
        w.min(max_gap(self.o_ins, self.e_ins).max(max_gap(self.o_del, self.e_del)))
    }

    /// Scalar banded Smith-Waterman extension over `query` (length `qlen`) vs
    /// `target` (length `tlen`) within band `w` and starting score `h0`.
    ///
    /// Writes back the best query / target / global-extension offsets and the
    /// global score into `qle` / `tle` / `gtle` / `gscore` / `max_off`, and
    /// returns the best local score.
    ///
    /// Hoists the thread-local `BANDED_SCRATCH` query-profile and DP scratch
    /// buffers once per call before delegating to
    /// [`Self::scalar_banded_swa_inner`].
    #[doc = "Original function: BandedPairWiseSW::scalarBandedSWA:116"]
    #[inline]
    pub fn scalar_banded_swa(
        &self,
        qlen: i32,
        query: &[u8],
        tlen: i32,
        target: &[u8],
        w: i32,
        h0: i32,
        qle: &mut i32,
        tle: &mut i32,
        gtle: &mut i32,
        gscore: &mut i32,
        max_off: &mut i32,
    ) -> i32 {
        BANDED_SCRATCH.with(|cell| {
            let mut buf = cell.borrow_mut();
            let (qp, eh_h, eh_e) = &mut *buf;
            self.scalar_banded_swa_inner(
                qlen, query, tlen, target, w, h0, qle, tle, gtle, gscore, max_off, qp, eh_h, eh_e,
            )
        })
    }

    // Same body as scalar_banded_swa but takes scratch buffers as &mut so callers that process
    // a batch can hoist the BANDED_SCRATCH.with(...) once across all pairs (avoids per-pair
    // thread-local borrow + alloc-amortization overhead in scalar_banded_swa_wrapper, which the
    // profiler showed at >50% of total runtime when the with() was inside this function).
    #[allow(clippy::too_many_arguments)]
    fn scalar_banded_swa_inner(
        &self,
        qlen: i32,
        query: &[u8],
        tlen: i32,
        target: &[u8],
        mut w: i32,
        h0: i32,
        qle: &mut i32,
        tle: &mut i32,
        gtle: &mut i32,
        gscore: &mut i32,
        max_off: &mut i32,
        qp: &mut Vec<i8>,
        eh_h: &mut Vec<i32>,
        eh_e: &mut Vec<i32>,
    ) -> i32 {
        // qp: query profile, eh_h/eh_e: score array {H, E} split into SoA. Allocated to
        // qlen*m and qlen+1 respectively; thread-local buffers are reused across calls.
        let qlen_usize = qlen as usize;
        let tlen_usize = tlen as usize;
        let m_usize = self.m as usize;
        qp.clear();
        qp.resize(qlen_usize * m_usize, 0);
        eh_h.clear();
        eh_h.resize(qlen_usize + 1, 0);
        eh_e.clear();
        eh_e.resize(qlen_usize + 1, 0);
        let oe_del = self.o_del + self.e_del;
        let oe_ins = self.o_ins + self.e_ins;
        // Hoist e_del/e_ins out of the inner DP loop. The borrow checker may not realize they're
        // immutable across iterations since `self` could in principle alias eh_h/eh_e (it can't,
        // but explicit locals are easier on codegen).
        let e_del_loc = self.e_del;
        let e_ins_loc = self.e_ins;

        // generate the query profile
        let mut idx = 0_usize;
        for k in 0..m_usize {
            let p = &self.mat[k * m_usize..(k + 1) * m_usize];
            for &q in query.iter().take(qlen_usize) {
                qp[idx] = p[usize::from(q)];
                idx += 1;
            }
        }

        // fill the first row
        eh_h[0] = h0;
        eh_h[1] = if h0 > oe_ins { h0 - oe_ins } else { 0 };
        let mut j = 2_usize;
        while j <= qlen_usize && eh_h[j - 1] > self.e_ins {
            eh_h[j] = eh_h[j - 1] - self.e_ins;
            j += 1;
        }

        // adjust $w if it is too large
        w = self.band(w.max(0), qlen);

        // DP loop
        let mut max = h0;
        let mut max_i = -1_i32;
        let mut max_j = -1_i32;
        let mut max_ie = -1_i32;
        let mut best_gscore = -1_i32;
        *max_off = 0;
        let mut beg = 0_i32;
        let mut end = qlen;
        let mut prev_end = qlen;

        for i in 0..tlen_usize {
            // i fits in i32 because tlen is i32 (passed in as such). Hoist the cast.
            let i_i32 = i as i32;
            let mut t;
            let mut f = 0_i32;
            let mut h1;
            let mut m = 0_i32;
            let mut mj = -1_i32;
            let target_base = usize::from(target[i]);
            let qprof = &qp[target_base * qlen_usize..target_base * qlen_usize + qlen_usize];

            // apply the band and the constraint (if provided)
            if beg < i_i32 - w {
                beg = i_i32 - w;
            }
            if end > i_i32 + w + 1 {
                end = i_i32 + w + 1;
            }
            if end > qlen {
                end = qlen;
            }
            // The band can shrink and then grow by two columns. Upstream reads the second one as
            // older rows have left it.
            for l in prev_end as usize + 1..end.max(0) as usize {
                eh_h[l] = 0;
                eh_e[l] = 0;
            }
            prev_end = end.max(0);
            // compute the first column
            if beg == 0 {
                h1 = h0 - (self.o_del + self.e_del * (i_i32 + 1));
                if h1 < 0 {
                    h1 = 0;
                }
            } else {
                h1 = 0;
            }

            // At the beginning of the loop: eh_h[j] = H(i-1, j-1), eh_e[j] = E(i, j),
            // f = F(i, j), and h1 = H(i, j-1). Cells are computed in the order:
            //   H(i, j)   = max{ H(i-1, j-1) + S(i, j), E(i, j), F(i, j) }
            //   E(i+1, j) = max{ H(i, j) - gapo, E(i, j) } - gape
            //   F(i, j+1) = max{ H(i, j) - gapo, F(i, j) } - gape
            //
            // Inner-loop bounds-check elimination — beg<end<=qlen, qprof has qlen elements,
            // eh_h/eh_e have qlen+1 elements, so j∈[beg,end) is in range.
            let beg_us = beg as usize;
            let end_us = end as usize;
            for j in beg_us..end_us {
                unsafe {
                    // load H(i-1, j-1) into m_score and E(i, j) into e
                    let mut m_score = *eh_h.get_unchecked(j);
                    let mut e = *eh_e.get_unchecked(j);
                    *eh_h.get_unchecked_mut(j) = h1; // save H(i, j-1) for the next row
                                                     // separating H and M to disallow a cigar like "100M3I3D20M"
                    m_score = if m_score != 0 {
                        m_score + i32::from(*qprof.get_unchecked(j))
                    } else {
                        0
                    };
                    // e and f are guaranteed to be non-negative, so h>=0 even if M<0
                    let mut h = m_score.max(e);
                    h = h.max(f);
                    h1 = h; // save H(i, j) to h1 for the next column
                            // record the position where the row max is achieved (m is stored at eh[mj+1])
                    if h >= m {
                        mj = j as i32;
                        m = h;
                    }
                    // computed E(i+1, j); save E(i+1, j) for the next row
                    t = (m_score - oe_del).max(0);
                    e -= e_del_loc;
                    e = e.max(t);
                    *eh_e.get_unchecked_mut(j) = e;
                    // computed F(i, j+1)
                    t = (m_score - oe_ins).max(0);
                    f -= e_ins_loc;
                    f = f.max(t);
                }
            }
            unsafe {
                *eh_h.get_unchecked_mut(end_us) = h1;
                *eh_e.get_unchecked_mut(end_us) = 0;
            }
            if end_us == qlen_usize {
                // C++ bandedSWA.cpp:202-204 uses `gscore > h1 ? max_ie : i` ternary which
                // updates on TIE (== treated as not-strictly-greater → use new i). Equivalent to >=.
                if h1 >= best_gscore {
                    max_ie = i_i32;
                    best_gscore = h1;
                }
            }
            if m == 0 {
                break;
            }
            if m > max {
                max = m;
                max_i = i_i32;
                max_j = mj;
                *max_off = (*max_off).max((mj - i_i32).abs());
            } else if self.zdrop > 0 {
                // Match upstream scalar BandedPairWiseSW::scalar_banded_swa: z-drop is disabled
                // when zdrop <= 0. The SIMD kernels have their own ZSCORE handling.
                let di = i_i32 - max_i;
                let dj = mj - max_j;
                if di > dj {
                    if max - m - (di - dj) * self.e_del > self.zdrop {
                        break;
                    }
                } else if max - m - (dj - di) * self.e_ins > self.zdrop {
                    break;
                }
            }
            // update beg and end for the next round (drop leading/trailing zero columns)
            let mut jb = beg as usize;
            while jb < end as usize && eh_h[jb] == 0 && eh_e[jb] == 0 {
                jb += 1;
            }
            beg = jb as i32;
            let mut je = end as usize;
            while je >= jb && eh_h[je] == 0 && eh_e[je] == 0 {
                if je == 0 {
                    break;
                }
                je -= 1;
            }
            end = (je as i32 + 2).min(qlen);
        }

        *qle = max_j + 1;
        *tle = max_i + 1;
        *gtle = max_ie + 1;
        *gscore = best_gscore;
        max
    }

    /// Banded-SWA wrapper: run [`Self::scalar_banded_swa`] over a batch of
    /// `SeqPair`s, indexing into `seqBufRef` / `seqBufQer` by each pair's
    /// `idr` / `idq` offsets and writing the scalar DP output back into the
    /// pair's `score` / `qle` / `tle` / `gtle` / `gscore` / `max_off` fields.
    ///
    /// Hoists `BANDED_SCRATCH` once across the batch so the per-pair DP only
    /// borrows the scratch buffers by `&mut`, eliminating per-pair
    /// thread-local borrow + drop cost.
    #[doc = "Original function: BandedPairWiseSW::scalarBandedSWAWrapper:242"]
    pub fn scalar_banded_swa_wrapper(
        &self,
        seqPairArray: &mut [SeqPair],
        seqBufRef: &[u8],
        seqBufQer: &[u8],
        numPairs: i32,
        _nthreads: u16,
        w: i32,
    ) {
        // Hoist BANDED_SCRATCH.with() once across the whole batch so we don't pay a
        // per-pair thread-local borrow + drop. The inner DP just takes &mut to the buffers.
        BANDED_SCRATCH.with(|cell| {
            let mut buf = cell.borrow_mut();
            let (qp, eh_h, eh_e) = &mut *buf;
            for p in seqPairArray.iter_mut().take(numPairs as usize) {
                let idr = p.idr as usize;
                let idq = p.idq as usize;
                let seq1 = &seqBufRef[idr..idr + p.len1 as usize];
                let seq2 = &seqBufQer[idq..idq + p.len2 as usize];
                p.score = self.scalar_banded_swa_inner(
                    p.len2,
                    seq2,
                    p.len1,
                    seq1,
                    w,
                    p.h0,
                    &mut p.qle,
                    &mut p.tle,
                    &mut p.gtle,
                    &mut p.gscore,
                    &mut p.max_off,
                    qp,
                    eh_h,
                    eh_e,
                );
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type Outcome = [i32; 6];

    struct Case {
        bits: u32,
        sw: BandedPairWiseSW,
        w: i32,
        pairs: Vec<SeqPair>,
        target: Vec<u8>,
        query: Vec<u8>,
    }

    impl Case {
        /// `par` is a, b, o_del, e_del, o_ins, e_ins, zdrop, end_bonus.
        fn new(bits: u32, par: [i32; 8], w: i32) -> Self {
            let [a, b, o_del, e_del, o_ins, e_ins, zdrop, end_bonus] = par;
            let mut mat = [-1_i8; 25];
            for i in 0..4 {
                for j in 0..4 {
                    mat[i * 5 + j] = if i == j { a as i8 } else { -b as i8 };
                }
            }
            Self {
                bits,
                sw: BandedPairWiseSW::ctor(
                    o_del, e_del, o_ins, e_ins, zdrop, end_bonus, &mat, a, b, 1,
                ),
                w,
                pairs: Vec::new(),
                target: Vec::new(),
                query: Vec::new(),
            }
        }

        fn push(&mut self, h0: i32, target: &[u8], query: &[u8]) {
            self.pairs.push(SeqPair {
                idr: self.target.len() as i64,
                idq: self.query.len() as i64,
                id: self.pairs.len() as i32,
                len1: target.len() as i32,
                len2: query.len() as i32,
                h0,
                ..Default::default()
            });
            self.target.extend(target);
            self.query.extend(query);
        }

        fn run(&self, level: SimdLevel, order: impl Iterator<Item = usize>) -> Vec<Outcome> {
            let mut pairs: Vec<_> = order.map(|i| self.pairs[i]).collect();
            if self.bits == 8 {
                self.sw
                    .get_scores8_with(level, &mut pairs, &self.target, &self.query, self.w);
            } else {
                self.sw
                    .get_scores16_with(level, &mut pairs, &self.target, &self.query, self.w);
            }
            pairs.sort_by_key(|p| p.id);
            pairs.iter().map(outcome).collect()
        }

        fn run_scalar(&self) -> Vec<Outcome> {
            let mut pairs = self.pairs.clone();
            let n = pairs.len() as i32;
            self.sw
                .scalar_banded_swa_wrapper(&mut pairs, &self.target, &self.query, n, 1, self.w);
            pairs.iter().map(outcome).collect()
        }
    }

    fn outcome(p: &SeqPair) -> Outcome {
        [p.score, p.tle, p.qle, p.gscore, p.gtle, p.max_off]
    }

    /// Format: "B bits a b o_del e_del o_ins e_ins zdrop end_bonus w n", then n lines of
    /// "h0 target query".
    fn parse_cases(text: &str) -> Vec<Case> {
        let bases = |s: &str| s.bytes().map(|b| b - b'0').collect::<Vec<_>>();
        let mut lines = text.lines();
        let mut cases = Vec::new();
        while let Some(line) = lines.next() {
            let v: Vec<i32> = line[2..].split(' ').map(|x| x.parse().unwrap()).collect();
            let mut case = Case::new(v[0] as u32, v[1..9].try_into().unwrap(), v[9]);
            for line in lines.by_ref().take(v[10] as usize) {
                let mut it = line.split(' ');
                let h0 = it.next().unwrap().parse().unwrap();
                let target = bases(it.next().unwrap());
                case.push(h0, &target, &bases(it.next().unwrap()));
            }
            cases.push(case);
        }
        cases
    }

    fn parse_outcomes(text: &str) -> Vec<Outcome> {
        text.lines()
            .map(|l| {
                let v: Vec<i32> = l.split(' ').map(|x| x.parse().unwrap()).collect();
                v.try_into().unwrap()
            })
            .collect()
    }

    fn compare_with_upstream(cases: &str, batched: &str, alone: &str) -> Vec<(String, usize)> {
        let (batched, alone) = (parse_outcomes(batched), parse_outcomes(alone));
        assert_eq!(batched.len(), alone.len());
        let cases = parse_cases(cases);
        SimdLevel::all_supported()
            .into_iter()
            .map(|level| {
                let mut expected = batched.iter().zip(&alone);
                let mut diffs = 0;
                for (n, case) in cases.iter().enumerate() {
                    for (i, got) in case.run(level, 0..case.pairs.len()).iter().enumerate() {
                        let want = expected.next().unwrap();
                        if want.0 != got && want.1 != got {
                            println!("batch {n} pair {i}: {got:?}, upstream {want:?}");
                            diffs += 1;
                        }
                    }
                }
                assert!(expected.next().is_none());
                (format!("{level:?}"), diffs)
            })
            .collect()
    }

    /// Small deterministic generator, so that failures can be reproduced.
    struct Rng(u64);

    impl Rng {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 % n as u64) as usize
        }

        fn bases(&mut self, n: usize) -> Vec<u8> {
            (0..n)
                .map(|_| match self.below(100) {
                    0 => 4,
                    r => (r % 4) as u8,
                })
                .collect()
        }

        fn mutate(&mut self, seq: &[u8], per_mille: usize) -> Vec<u8> {
            let mut out = Vec::new();
            for &c in seq {
                match self.below(1000) {
                    r if r >= per_mille => out.push(c),
                    r if r % 5 < 3 => out.push(self.below(4) as u8),
                    r if r % 5 == 3 => {}
                    _ => {
                        out.push(c);
                        let n = 1 + self.below(12);
                        out.extend(self.bases(n));
                    }
                }
            }
            out
        }

        fn case(&mut self) -> Case {
            let bits = [8, 16][self.below(2)];
            let a = [1, 1, 2, 3, 5][self.below(5)];
            let mut pen = |n| 1 + self.below(n) as i32;
            let par = [
                a,
                pen(9),
                pen(16),
                pen(4),
                pen(16),
                pen(4),
                pen(120),
                pen(20) - 1,
            ];
            let mut case = Case::new(bits, par, [1, 2, 5, 10, 100][self.below(5)]);
            let max_len = if bits == 8 { 127 } else { 300 };
            for _ in 0..1 + self.below(100) {
                let n = 1 + self.below(max_len);
                let mut query = self.bases(n);
                let rate = [0, 20, 100, 300][self.below(4)];
                let mut target = self.mutate(&query, rate);
                let n = 1 + self.below(50);
                target.extend(self.bases(n));
                target.truncate(max_len);
                let h0 = 1 + self.below(60) as i32;
                if bits == 8 {
                    query.truncate(((127 - h0) / a) as usize);
                }
                case.push(h0, &target, &query);
            }
            case
        }
    }

    /// Results may depend neither on the CPU nor on which pairs happen to share a batch.
    #[test]
    fn vector_kernels_agree_for_all_levels_and_batches() {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let levels = SimdLevel::all_supported();
        let rounds = if cfg!(miri) {
            2
        } else if cfg!(debug_assertions) {
            15
        } else {
            150
        };
        for round in 0..rounds {
            let case = rng.case();
            let n = case.pairs.len();
            let alone: Vec<_> = (0..n)
                .map(|i| case.run(levels[0], std::iter::once(i))[0])
                .collect();
            for &level in &levels {
                assert_eq!(case.run(level, 0..n), alone, "round {round} {level:?}");
                assert_eq!(
                    case.run(level, (0..n).rev()),
                    alone,
                    "round {round} {level:?}"
                );
            }
        }
    }

    /// The scalar kernel takes over from the vector kernels for large scores. With extension costs
    /// other than 1 its z-drop test differs, as upstream.
    #[test]
    fn scalar_kernel_agrees_with_vector_kernels() {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        for (o_del, o_ins, bonus) in [(6, 6, 5), (6, 100, 0), (100, 6, 5)] {
            for zdrop in [0, 20, 100] {
                let w = [5, 20, 100][rng.below(3)];
                let mut case = Case::new(16, [1, 4, o_del, 1, o_ins, 1, zdrop, bonus], w);
                let n = if cfg!(miri) { 4 } else { 200 };
                for _ in 0..n {
                    let len = 1 + rng.below(200);
                    let q = rng.bases(len);
                    let rate = [0, 20, 60][rng.below(3)];
                    let mut target = rng.mutate(&q, rate);
                    let (at, gap) = (rng.below(target.len() + 1), rng.below(30));
                    if rng.below(2) == 0 {
                        target.splice(at..at, rng.bases(gap));
                    } else {
                        target.drain(at..(at + gap).min(target.len()));
                    }
                    target.extend(rng.bases(20));
                    case.push(19 + rng.below(40) as i32, &target, &q);
                }
                // Callers ignore end-to-end scores that are not positive.
                let key = |o: &Outcome| match *o {
                    [score, tle, qle, g, _, off] if g <= 0 => [score, tle, qle, 0, 0, off],
                    all => all,
                };
                let scalar: Vec<_> = case.run_scalar().iter().map(key).collect();
                let vector = case.run(SimdLevel::get(), 0..n);
                assert_eq!(scalar, vector.iter().map(key).collect::<Vec<_>>());
            }
        }
    }

    /// The band of this extension shrinks and grows again. Upstream then reads cells that older
    /// rows have left, and finds an end-to-end score of 8.
    #[test]
    fn cells_that_left_the_band_are_not_used() {
        let bases = |s: &str| s.bytes().map(|b| b - b'0').collect::<Vec<_>>();
        let mut case = Case::new(8, [3, 7, 8, 1, 3, 1, 100, 5], 3);
        case.push(
            40,
            &bases("3002121220320032333311032001310221323013012213011"),
            &bases("10320110210002211232320122134"),
        );
        let expected = vec![[40, 0, 0, -1, 0, 0]];
        assert_eq!(case.run_scalar(), expected);
        for level in SimdLevel::all_supported() {
            assert_eq!(case.run(level, 0..1), expected, "{level:?}");
        }
    }

    /// `scripts/bsw-conformance.sh` generates the files and runs this against upstream's own
    /// kernels.
    #[test]
    #[ignore = "run by scripts/bsw-conformance.sh"]
    fn vector_kernels_match_upstream_dump() {
        let read = |var| std::fs::read_to_string(std::env::var(var).unwrap()).unwrap();
        let limit: usize =
            std::env::var("BSW_MAX_DIFFS").map_or(0, |v| v.parse().expect("BSW_MAX_DIFFS"));
        let diffs = compare_with_upstream(
            &read("BSW_CASES"),
            &read("BSW_EXPECTED"),
            &read("BSW_EXPECTED_ALONE"),
        );
        println!("{diffs:?}");
        assert!(diffs.iter().all(|&(_, n)| n <= limit), "{diffs:?}");
    }
}
