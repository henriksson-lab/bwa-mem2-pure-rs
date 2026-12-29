#![allow(
    dead_code,
    non_snake_case,
    non_camel_case_types,
    non_upper_case_globals
)]

//! Port of `bwa-mem2/src/bntseq.h` + `bwa-mem2/src/bntseq.cpp`.

use crate::bwa_mem2::kseq::{kseq_read, kseq_t};
use crate::error::{Error, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::Path;

// --- bntseq.h ---

#[doc = "Original struct: bntann1_t (bwa-mem2/src/bntseq.h)"]
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct bntann1_t {
    pub offset: i64,
    pub len: i32,
    pub n_ambs: i32,
    pub gi: u32,
    pub is_alt: i32,
    pub name: String,
    pub anno: String,
}

#[doc = "Original struct: bntamb1_t (bwa-mem2/src/bntseq.h)"]
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct bntamb1_t {
    pub offset: i64,
    pub len: i32,
    pub amb: u8,
}

#[doc = "Original struct: bntseq_t (bwa-mem2/src/bntseq.h)"]
#[derive(Debug, Default)]
pub struct bntseq_t {
    pub l_pac: i64,
    pub n_seqs: i32,
    pub seed: u32,
    pub anns: Vec<bntann1_t>,
    pub n_holes: i32,
    pub ambs: Vec<bntamb1_t>,
    pub fp_pac: Option<File>,
}

/// Map a packed position to its forward-strand coordinate.
///
/// If `pos >= bns.l_pac` the position is on the reverse strand; this
/// returns the reflected forward-strand position and sets `is_rev = 1`.
/// Otherwise the position is returned unchanged with `is_rev = 0`.
#[doc = "Original function: bns_depos:87"]
#[inline]
pub fn bns_depos(bns: &bntseq_t, pos: i64, is_rev: &mut i32) -> i64 {
    if pos >= bns.l_pac {
        *is_rev = 1;
        (bns.l_pac << 1) - 1 - pos
    } else {
        *is_rev = 0;
        pos
    }
}

#[cfg(test)]
mod tests_h {
    use super::{bns_depos, bntseq_t};

    #[test]
    fn bns_depos_tracks_forward_and_reverse_coordinates() {
        let bns = bntseq_t {
            l_pac: 10,
            ..Default::default()
        };
        let mut is_rev = -1;
        assert_eq!(bns_depos(&bns, 3, &mut is_rev), 3);
        assert_eq!(is_rev, 0);
        assert_eq!(bns_depos(&bns, 12, &mut is_rev), 7);
        assert_eq!(is_rev, 1);
    }
}

// --- bntseq.cpp ---

/// Reads the lines of a text file of the index.
struct LineReader<'a> {
    path: &'a str,
    /// Descriptions may be in any encoding.
    text: String,
    /// Whether `text` has replacement characters for bytes that are not UTF-8.
    lossy: bool,
    pos: usize,
}

impl<'a> LineReader<'a> {
    fn open(path: &'a str) -> Result<Self> {
        let bytes =
            std::fs::read(path).map_err(|e| Error::io(format!("fail to open file '{path}'"), e))?;
        Ok(Self {
            path,
            lossy: std::str::from_utf8(&bytes).is_err(),
            text: String::from_utf8_lossy(&bytes).into_owned(),
            pos: 0,
        })
    }

    fn next_line(&mut self) -> Result<&str> {
        let rest = &self.text[self.pos..];
        if rest.is_empty() {
            return Err(Error::InvalidIndex(format!(
                "unexpected end of file '{}'",
                self.path
            )));
        }
        let line = rest.split('\n').next().unwrap_or_default();
        self.pos = (self.pos + line.len() + 1).min(self.text.len());
        Ok(line)
    }

    /// Read a line of exactly `N` numbers.
    fn next_numbers<const N: usize>(&mut self) -> Result<[i64; N]> {
        let path = self.path;
        let mut fields = self.next_line()?.split_ascii_whitespace();
        let mut out = [0; N];
        for value in &mut out {
            *value = parse(fields.next(), path)?;
        }
        Ok(out)
    }
}

fn parse<T: std::str::FromStr>(field: Option<&str>, path: &str) -> Result<T> {
    field
        .and_then(|text| text.parse().ok())
        .ok_or_else(|| Error::InvalidIndex(format!("parse error reading '{path}'")))
}

/// Split off the first word, as `fscanf("%s")` does.
fn split_word(line: &str) -> (&str, &str) {
    let line = line.trim_start_matches(|c: char| c.is_ascii_whitespace());
    let end = line
        .find(|c: char| c.is_ascii_whitespace())
        .unwrap_or(line.len());
    line.split_at(end)
}

#[inline(always)]
fn get_pac(pac: &[u8], l: i64) -> u8 {
    let idx = (l >> 2) as usize;
    let shift = ((!l) & 3) << 1;
    (pac[idx] >> shift) & 3
}

fn set_pac(pac: &mut [u8], l: i64, c: u8) {
    let idx = usize::try_from(l >> 2).expect("pac index overflow");
    let shift = ((!l) & 3) << 1;
    pac[idx] |= c << shift;
}

#[inline]
fn nt4(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        b'-' => 5,
        _ => 4,
    }
}

/// Write the `.ann` and `.amb` companion files for a `bntseq_t`.
///
/// `.ann` lists each contig's gi, name, comment, offset, length, and
/// ambiguous-base count; `.amb` lists the ambiguous-base runs. Used
/// by `bns_fasta2bntseq` at the end of `bwa index`.
#[doc = "Original function: bns_dump:73"]
pub fn bns_dump(bns: &bntseq_t, prefix: &str) -> Result<()> {
    // dump .ann
    write_file(&format!("{prefix}.ann"), |w| {
        writeln!(w, "{} {} {}", bns.l_pac, bns.n_seqs, bns.seed)?;
        for ann in &bns.anns {
            write!(w, "{} {}", ann.gi, ann.name)?;
            if !ann.anno.is_empty() {
                write!(w, " {}", ann.anno)?;
            }
            writeln!(w, "\n{} {} {}", ann.offset, ann.len, ann.n_ambs)?;
        }
        Ok(())
    })?;
    // dump .amb
    write_file(&format!("{prefix}.amb"), |w| {
        writeln!(w, "{} {} {}", bns.l_pac, bns.n_seqs, bns.n_holes)?;
        for amb in &bns.ambs {
            write!(w, "{} {} ", amb.offset, amb.len)?;
            w.write_all(&[amb.amb, b'\n'])?;
        }
        Ok(())
    })
}

/// Create `path` and let `f` fill it. Errors of the final flush are reported too.
pub(crate) fn write_file(
    path: &str,
    f: impl FnOnce(&mut BufWriter<File>) -> io::Result<()>,
) -> Result<()> {
    (|| {
        let mut w = BufWriter::with_capacity(1 << 20, File::create(path)?);
        f(&mut w)?;
        w.flush()
    })()
    .map_err(|e| Error::io(format!("failed to write '{path}'"), e))
}

/// Reconstruct a `bntseq_t` from explicit `.ann`/`.amb`/`.pac` paths.
///
/// Parses contig metadata and ambiguous-base runs and opens the `.pac` for later random access.
/// The searches in these tables rely on their order, so anything inconsistent is an error.
#[doc = "Original function: bns_restore_core:106"]
pub fn bns_restore_core(
    ann_filename: &str,
    amb_filename: &str,
    pac_filename: &str,
) -> Result<bntseq_t> {
    let invalid = |path: &str, what: &str| Error::InvalidIndex(format!("'{path}': {what}"));

    // read .ann
    let mut lines = LineReader::open(ann_filename)?;
    let [l_pac, n_seqs, seed] = lines.next_numbers()?;
    let mut bns = bntseq_t {
        l_pac,
        seed: seed as u32,
        ..Default::default()
    };
    let mut offset = 0;
    let lossy = lines.lossy;
    for _ in 0..n_seqs {
        // read gi and sequence name; remainder of header line is the FASTA comment ("anno"),
        // skipping the leading space. " (null)" placeholder collapses to an empty anno.
        let (gi, rest) = split_word(lines.next_line()?);
        let (name, tail) = split_word(rest);
        let anno = match tail.get(1..) {
            Some(anno) if anno != "(null)" => anno.to_string(),
            _ => String::new(),
        };
        let gi = parse(Some(gi), ann_filename)?;
        if name.is_empty() {
            return Err(invalid(ann_filename, "a sequence has no name"));
        }
        // An index of upstream can have such names. `add1` refuses them.
        if lossy && name.contains(char::REPLACEMENT_CHARACTER) {
            return Err(invalid(
                ann_filename,
                &format!("the name of sequence `{name}` is not valid UTF-8"),
            ));
        }
        let name = name.to_string();
        // read the rest
        let [ann_offset, len, n_ambs] = lines.next_numbers()?;
        let (Ok(len), Ok(n_ambs)) = (u32::try_from(len), i32::try_from(n_ambs)) else {
            return Err(invalid(ann_filename, "a sequence length is out of range"));
        };
        let Ok(len) = i32::try_from(len) else {
            return Err(invalid(ann_filename, "a sequence is too long"));
        };
        if ann_offset != offset {
            return Err(invalid(ann_filename, "the sequences are not contiguous"));
        }
        offset += i64::from(len);
        bns.anns.push(bntann1_t {
            offset: ann_offset,
            len,
            n_ambs,
            gi,
            is_alt: 0,
            name,
            anno,
        });
    }
    if offset != l_pac || l_pac == 0 {
        return Err(invalid(ann_filename, "wrong total length"));
    }
    bns.n_seqs = i32::try_from(n_seqs).map_err(|_| invalid(ann_filename, "too many sequences"))?;

    // read .amb
    let mut lines = LineReader::open(amb_filename)?;
    let [amb_l_pac, amb_n_seqs, n_holes] = lines.next_numbers()?;
    if amb_l_pac != l_pac || amb_n_seqs != n_seqs {
        return Err(Error::InvalidIndex(
            "inconsistent .ann and .amb files".into(),
        ));
    }
    bns.n_holes = i32::try_from(n_holes)
        .ok()
        .filter(|&n| n >= 0)
        .ok_or_else(|| invalid(amb_filename, "wrong number of holes"))?;
    let mut end = 0;
    for _ in 0..n_holes {
        let mut fields = lines.next_line()?.split_ascii_whitespace();
        let offset: i64 = parse(fields.next(), amb_filename)?;
        let len: u32 = parse(fields.next(), amb_filename)?;
        let amb: String = parse(fields.next(), amb_filename)?;
        if offset < end || offset > l_pac || i64::from(len) > l_pac - offset {
            return Err(invalid(amb_filename, "a hole is out of place"));
        }
        end = offset + i64::from(len);
        bns.ambs.push(bntamb1_t {
            offset,
            len: i32::try_from(len).map_err(|_| invalid(amb_filename, "a hole is too long"))?,
            amb: amb.as_bytes()[0],
        });
    }

    // open .pac
    let pac = File::open(pac_filename)
        .map_err(|e| Error::io(format!("fail to open file '{pac_filename}'"), e))?;
    bns.fp_pac = Some(pac);
    Ok(bns)
}

/// Restore a `bntseq_t` from `prefix.{ann,amb,pac}` and optional `prefix.alt`.
///
/// Wraps `bns_restore_core`; when `prefix.alt` exists, each contig
/// whose name appears in the file is marked `is_alt = 1`.
#[doc = "Original function: bns_restore:188"]
pub fn bns_restore(prefix: &str) -> Result<bntseq_t> {
    let alt_filename = format!("{prefix}.alt");
    let mut bns = bns_restore_core(
        &format!("{prefix}.ann"),
        &format!("{prefix}.amb"),
        &format!("{prefix}.pac"),
    )?;
    // read .alt file if present: mark contigs whose names appear there as ALT
    if Path::new(&alt_filename).is_file() {
        let text = std::fs::read(&alt_filename)
            .map_err(|e| Error::io(format!("fail to open file '{alt_filename}'"), e))?;
        let index: HashMap<_, _> = (bns.anns.iter().enumerate())
            .map(|(i, ann)| (ann.name.as_bytes(), i))
            .collect();
        let alts: Vec<_> = text
            .split(|&c| c == b'\n' || c == b'\r')
            .filter(|line| !line.starts_with(b"@"))
            .filter_map(|line| line.split(|&c| c == b'\t').next())
            .filter_map(|name| index.get(name).copied())
            .collect();
        for i in alts {
            bns.anns[i].is_alt = 1;
        }
    }
    Ok(bns)
}

/// Release the `.pac` file handle and clear annotation/ambiguity tables.
///
/// Mirrors C's `bns_destroy(bntseq_t *)` minus the `free(bns)` — the
/// caller still owns the struct in Rust.
#[doc = "Original function: bns_destroy:230"]
pub fn bns_destroy(bns: &mut bntseq_t) {
    bns.fp_pac = None;
    bns.ambs.clear();
    bns.anns.clear();
    bns.n_seqs = 0;
    bns.n_holes = 0;
}

/// Append one FASTA record into the growing `bntseq_t` and `.pac` buffer.
///
/// Translates ASCII bases via `nt4`, opens/extends ambiguous-base
/// (`N`) runs as `bntamb1_t`, packs 2-bit bases into `pac` (doubling
/// `m_pac` when full), and replaces `N`s with a random base drawn
/// from a shared LCG state (`rng_state`) that matches glibc
/// `srand48(bns.seed) ; lrand48()` semantics in upstream.
#[doc = "Original function: add1:249"]
fn add1<R: BufRead>(
    seq: &kseq_t<R>,
    bns: &mut bntseq_t,
    pac: &mut Vec<u8>,
    m_pac: &mut i64,
    rng_state: &mut u64,
) -> Result<()> {
    let Ok(name) = std::str::from_utf8(seq.name.as_bytes()) else {
        return Err(Error::InvalidReference(format!(
            "the name of sequence `{}` is not valid UTF-8",
            String::from_utf8_lossy(seq.name.as_bytes())
        )));
    };
    if name.is_empty() {
        // Upstream writes an index that it cannot read.
        return Err(Error::InvalidReference("a sequence has no name".into()));
    }
    let offset = bns.l_pac;
    let ann_index = bns.anns.len();
    bns.anns.push(bntann1_t {
        name: name.to_string(),
        anno: if seq.comment.l > 0 {
            String::from_utf8_lossy(seq.comment.as_bytes()).into_owned()
        } else {
            "(null)".to_string()
        },
        gi: 0,
        len: 0,
        offset,
        n_ambs: 0,
        is_alt: 0,
    });

    let mut lasts = None;
    // C++ bntseq.cpp:315 calls srand48(bns.seed) ONCE in bns_fasta2bntseq; lrand48() state is then
    // shared across all add1 calls (one per record). Caller initializes `rng_state` once and
    // threads it in here so the state persists across records.
    // Upstream takes blanks for ambiguous bases, and then cannot read its own .amb file.
    let bases = seq.seq.as_bytes().iter();
    for &base in bases.filter(|c| !c.is_ascii_whitespace()) {
        let mut c = nt4(base);
        if c >= 4 {
            // N (ambiguous base)
            if lasts == Some(base) {
                // contiguous N — extend the current hole rather than opening a new one
                if let Some(last) = bns.ambs.last_mut() {
                    last.len += 1;
                }
            } else {
                bns.ambs.push(bntamb1_t {
                    len: 1,
                    offset: bns.l_pac,
                    amb: base,
                });
                bns.anns[ann_index].n_ambs += 1;
                bns.n_holes += 1;
            }
        }
        lasts = Some(base);

        // fill buffer: pack 2-bit base into the pac, replacing N with a random base.
        if c >= 4 {
            // Step LCG mod 2^48, then take bits 17..18 (== `(state >> 17) & 3`) — what
            // `lrand48() & 3` returns. The mask after multiply trims to 48 bits.
            *rng_state =
                rng_state.wrapping_mul(0x5deece66d).wrapping_add(0xb) & 0x0000_FFFF_FFFF_FFFF;
            c = ((*rng_state >> 17) & 3) as u8;
        }
        if bns.l_pac == *m_pac {
            // double the pac size
            *m_pac <<= 1;
            pac.resize((*m_pac / 4) as usize, 0);
        }
        set_pac(pac, bns.l_pac, c);
        bns.l_pac += 1;
    }

    let ann = &mut bns.anns[ann_index];
    ann.len = i32::try_from(bns.l_pac - offset)
        .map_err(|_| Error::InvalidReference(format!("sequence `{}` is too long", ann.name)))?;
    bns.n_seqs += 1;
    Ok(())
}

/// Convert a FASTA stream to packed `.pac` + `.ann` + `.amb` indices.
///
/// Calls `add1` per record, optionally appends the reverse complement
/// of the concatenated forward strand (controlled by `for_only`), and
/// writes the final `.pac` with the upstream tail byte convention.
/// Returns the total packed length `l_pac` after the optional rc append.
///
/// # Arguments
/// * `reader` - FASTA input (gzip is handled by the caller)
/// * `prefix` - output filename prefix for `.pac`/`.ann`/`.amb`
/// * `for_only` - if nonzero, skip the reverse-complement half
#[doc = "Original function: bns_fasta2bntseq:298"]
pub fn bns_fasta2bntseq(reader: impl BufRead, prefix: &str, for_only: i32) -> Result<i64> {
    let (mut bns, mut pac) = pack_forward_reference(reader)?;
    if for_only == 0 {
        // add the reverse complemented sequence after the forward strand
        let l_pac = bns.l_pac;
        pac.resize(((l_pac * 2 + 3) / 4) as usize, 0);
        for l in (0..l_pac).rev() {
            let base = get_pac(&pac, l);
            set_pac(&mut pac, bns.l_pac, 3 - base);
            bns.l_pac += 1;
        }
    }

    // finalize .pac file
    write_file(&format!("{prefix}.pac"), |w| {
        w.write_all(&pac[..((bns.l_pac + 3) / 4) as usize])?;
        // the following codes make the pac file size always (l_pac/4+1+1)
        if bns.l_pac % 4 == 0 {
            w.write_all(&[0])?;
        }
        w.write_all(&[(bns.l_pac % 4) as u8])
    })?;

    bns_dump(&bns, prefix)?;
    Ok(bns.l_pac)
}

pub(crate) fn pack_forward_reference(reader: impl BufRead) -> Result<(bntseq_t, Vec<u8>)> {
    let mut bns = bntseq_t {
        // fixed seed for random generator (matches C++ bntseq.cpp:314)
        seed: 11,
        ..Default::default()
    };
    let mut m_pac = 0x10000_i64;
    let mut pac = vec![0_u8; (m_pac / 4) as usize];

    // Mirror glibc srand48(bns.seed): X = ((seed & 0xFFFFFFFF) << 16) | 0x330e (48-bit state).
    // C++ bntseq.cpp:315 calls this once before the per-record add1 loop.
    let mut rng_state = (u64::from(bns.seed) << 16) | 0x330e;
    let mut seq = kseq_t::from_reader("reference", reader);
    // The reader does not know that these are not reads.
    let not_reads = |e| match e {
        Error::InvalidReads(what) => Error::InvalidReference(what),
        e => e,
    };
    while kseq_read(&mut seq).map_err(not_reads)?.is_some() {
        add1(&seq, &mut bns, &mut pac, &mut m_pac, &mut rng_state)?;
    }
    if bns.l_pac == 0 {
        return Err(Error::InvalidReference("reference has no bases".into()));
    }

    pac.resize((bns.l_pac / 4 + 1) as usize, 0);
    Ok((bns, pac))
}

/// CLI driver for the `fa2pac` subcommand.
///
/// Parses `-f` (forward-only) plus 1-2 positional arguments
/// (`<in.fasta> [<out.prefix>]`), opens the input (transparently
/// handling `.gz`), and invokes `bns_fasta2bntseq`.
#[doc = "Original function: bwa_fa2pac:359"]
pub fn bwa_fa2pac(argv: &[String]) -> i32 {
    let mut for_only = 0;
    let mut positional = Vec::new();
    let mut end_options = false;
    for arg in &argv[1..] {
        if !end_options && arg == "--" {
            end_options = true;
        } else if !end_options && arg.starts_with('-') && arg.len() > 1 {
            if arg.as_bytes()[1..].iter().all(|&b| b == b'f') {
                for_only = 1;
            } else {
                return 1;
            }
        } else {
            positional.push(arg.clone());
        }
    }
    if positional.is_empty() || positional.len() > 2 {
        eprintln!("Usage: bwa fa2pac [-f] <in.fasta> [<out.prefix>]");
        return 1;
    }
    let input = &positional[0];
    let prefix = positional.get(1).unwrap_or(input);
    let result = crate::input::open(input).and_then(|r| bns_fasta2bntseq(r, prefix, for_only));
    match result {
        Ok(_) => 0,
        Err(err) => {
            eprintln!("[E::bwa_fa2pac] {err}");
            1
        }
    }
}

/// Look up the contig id (`rid`) bracketing a forward-strand position.
///
/// Returns `-1` if `pos_f >= bns.l_pac`. Otherwise binary-searches
/// `bns.anns` for the contig whose `[offset, offset + len)` brackets
/// `pos_f`.
#[doc = "Original function: bns_pos2rid:378"]
#[inline(always)]
pub fn bns_pos2rid(bns: &bntseq_t, pos_f: i64) -> i32 {
    if pos_f >= bns.l_pac {
        return -1;
    }
    let mut left = 0_i32;
    let mut mid = 0_i32;
    let mut right = bns.n_seqs;
    // binary search for the rid whose contig brackets pos_f
    while left < right {
        mid = (left + right) >> 1;
        let mid_usize = mid as usize;
        if pos_f >= bns.anns[mid_usize].offset {
            if mid == bns.n_seqs - 1 {
                break;
            }
            if pos_f < bns.anns[mid_usize + 1].offset {
                break; // bracketed
            }
            left = mid + 1;
        } else {
            right = mid;
        }
    }
    mid
}

/// Resolve a `[rb, re)` reference interval to a single `rid`.
///
/// Returns `-2` if the interval straddles the forward/reverse boundary,
/// the shared `rid` if both endpoints map to the same contig, or `-1`
/// if they fall on different contigs.
#[doc = "Original function: bns_intv2rid:394"]
#[inline(always)]
pub fn bns_intv2rid(bns: &bntseq_t, rb: i64, re: i64) -> i32 {
    let mut is_rev = 0;
    if rb < bns.l_pac && re > bns.l_pac {
        return -2;
    }
    assert!(rb <= re);
    let rid_b = bns_pos2rid(bns, bns_depos(bns, rb, &mut is_rev));
    let rid_e = if rb < re {
        bns_pos2rid(bns, bns_depos(bns, re - 1, &mut is_rev))
    } else {
        rid_b
    };
    if rid_b == rid_e {
        rid_b
    } else {
        -1
    }
}

/// Count ambiguous bases overlapping a `[pos_f, pos_f + len)` window.
///
/// Binary-searches `bns.ambs` for the first overlapping run and
/// returns the size of the intersection. Optionally writes the
/// owning contig's `rid` into `ref_id` via `bns_pos2rid`.
#[doc = "Original function: bns_cnt_ambi:404"]
pub fn bns_cnt_ambi(bns: &bntseq_t, pos_f: i64, len: i32, ref_id: Option<&mut i32>) -> i32 {
    if let Some(ref_id) = ref_id {
        *ref_id = bns_pos2rid(bns, pos_f);
    }
    let mut left = 0_i32;
    let mut right = bns.n_holes;
    let mut nn = 0_i32;
    while left < right {
        let mid = (left + right) >> 1;
        let amb = &bns.ambs[mid as usize];
        if pos_f >= amb.offset + i64::from(amb.len) {
            left = mid + 1;
        } else if pos_f + i64::from(len) <= amb.offset {
            right = mid;
        } else {
            // overlap with an ambiguous-base run
            if pos_f >= amb.offset {
                let overlap_end = (amb.offset + i64::from(amb.len)).min(pos_f + i64::from(len));
                nn += (overlap_end - pos_f) as i32;
            } else {
                let overlap_end = (amb.offset + i64::from(amb.len)).min(pos_f + i64::from(len));
                nn += (overlap_end - amb.offset) as i32;
            }
            break;
        }
    }
    nn
}

/// Decode the 2-bit reference slice `[beg, end)` into a fresh byte vec.
///
/// Forward intervals walk `pac` directly; intervals on the reverse
/// half reflect back into the forward strand and emit
/// complemented bases. Intervals straddling the forward/reverse
/// boundary return `None`. Writes the decoded length into `len`.
#[doc = "Original function: bns_get_seq:427"]
pub fn bns_get_seq(l_pac: i64, pac: &[u8], beg: i64, end: i64, len: &mut i64) -> Option<Vec<u8>> {
    let mut seq = Vec::new();
    if bns_get_seq_into(l_pac, pac, beg, end, len, &mut seq) {
        Some(seq)
    } else {
        None
    }
}

/// Variant of `bns_get_seq` that writes into a caller-provided buffer (cleared first).
/// Returns true if the requested range was valid; false otherwise.
pub fn bns_get_seq_into(
    l_pac: i64,
    pac: &[u8],
    mut beg: i64,
    mut end: i64,
    len: &mut i64,
    out: &mut Vec<u8>,
) -> bool {
    // if end is smaller, swap
    if end < beg {
        std::mem::swap(&mut beg, &mut end);
    }
    if end > l_pac << 1 {
        end = l_pac << 1;
    }
    if beg < 0 {
        beg = 0;
    }
    // The decoding below relies on this.
    assert!(
        pac.len() as i64 >= (l_pac + 3) / 4,
        "packed reference is too short"
    );
    if beg <= end && (beg >= l_pac || end <= l_pac) {
        *len = end - beg;
        out.clear();
        out.reserve((end - beg + 64) as usize);
        if beg >= l_pac {
            // reverse strand: mirror the requested interval back into the forward half of the
            // pac and emit base complements as we walk backward.
            let beg_f = (l_pac << 1) - 1 - end;
            let end_f = (l_pac << 1) - 1 - beg;
            // Walk backward over (beg_f, end_f] complementing each base.
            decode_pac_reverse_complement_into(pac, beg_f + 1, end_f + 1, out);
        } else {
            // forward strand: walk [beg, end).
            decode_pac_forward_into(pac, beg, end, out);
        }
        true
    } else {
        // bridging the forward-reverse boundary: return nothing
        *len = 0;
        false
    }
}

/// Decode 4 bases per byte for a forward range [beg, end) and append to `out`.
/// pac is the bit-packed reference (4 bases per byte, bit-position 6,4,2,0 for offsets 0,1,2,3).
#[inline]
fn decode_pac_forward_into(pac: &[u8], beg: i64, end: i64, out: &mut Vec<u8>) {
    let mut k = beg;
    // Prefix: bring k to a 4-byte boundary
    while k < end && (k & 3) != 0 {
        out.push(get_pac(pac, k));
        k += 1;
    }
    // Middle: read each byte once, emit 4 bases via extend_from_slice (single bounds check).
    while k + 4 <= end {
        let byte = pac[(k >> 2) as usize];
        out.extend_from_slice(&[(byte >> 6) & 3, (byte >> 4) & 3, (byte >> 2) & 3, byte & 3]);
        k += 4;
    }
    // Suffix
    while k < end {
        out.push(get_pac(pac, k));
        k += 1;
    }
}

/// Decode 4 bases per byte for a reverse-complement walk over (beg, end] reversed and append.
/// We emit `3 - base` for each k from end-1 down to beg.
#[inline]
fn decode_pac_reverse_complement_into(pac: &[u8], beg: i64, end: i64, out: &mut Vec<u8>) {
    // Walk k from end-1 down to beg, outputting 3 - get_pac(pac, k).
    let mut k = end - 1;
    // Suffix (high-k side): align k+1 down to a 4-byte boundary
    while k >= beg && (k & 3) != 3 {
        out.push(3 - get_pac(pac, k));
        k -= 1;
    }
    // Middle: read each byte once, emit 4 complemented bases in reverse via extend_from_slice.
    while k - 3 >= beg {
        let byte = pac[(k >> 2) as usize];
        // For this byte, k corresponds to offset 3 (lowest 2 bits), then offsets 2, 1, 0.
        out.extend_from_slice(&[
            3 - (byte & 3),
            3 - ((byte >> 2) & 3),
            3 - ((byte >> 4) & 3),
            3 - ((byte >> 6) & 3),
        ]);
        k -= 4;
    }
    // Prefix (low-k side)
    while k >= beg {
        out.push(3 - get_pac(pac, k));
        k -= 1;
    }
}

/// Fetch the reference slice around `mid`, clipped to the owning contig.
///
/// Determines the contig containing `mid` via `bns_pos2rid`, clamps
/// the caller-supplied `[beg, end)` to that contig's range
/// (flipping for reverse-strand `mid`), and decodes the resulting
/// window. `beg`, `end`, and `rid` are updated in place.
#[doc = "Original function: bns_fetch_seq:453"]
pub fn bns_fetch_seq(
    bns: &bntseq_t,
    pac: &[u8],
    beg: &mut i64,
    mid: i64,
    end: &mut i64,
    rid: &mut i32,
) -> Vec<u8> {
    let mut out = Vec::new();
    bns_fetch_seq_into(bns, pac, beg, mid, end, rid, &mut out);
    out
}

/// Variant of `bns_fetch_seq` that writes into a caller-provided buffer.
pub fn bns_fetch_seq_into(
    bns: &bntseq_t,
    pac: &[u8],
    beg: &mut i64,
    mid: i64,
    end: &mut i64,
    rid: &mut i32,
    out: &mut Vec<u8>,
) {
    // if end is smaller, swap
    if *end < *beg {
        std::mem::swap(end, beg);
    }
    assert!(*beg <= mid && mid < *end);

    let mut is_rev = 0;
    *rid = bns_pos2rid(bns, bns_depos(bns, mid, &mut is_rev));
    let ann = &bns.anns[*rid as usize];
    let mut far_beg = ann.offset;
    let mut far_end = far_beg + i64::from(ann.len);
    if is_rev != 0 {
        // flip to the reverse strand
        let tmp = far_beg;
        far_beg = (bns.l_pac << 1) - far_end;
        far_end = (bns.l_pac << 1) - tmp;
    }
    *beg = (*beg).max(far_beg);
    *end = (*end).min(far_end);

    let mut len = 0;
    let ok = bns_get_seq_into(bns.l_pac, pac, *beg, *end, &mut len, out);
    if !ok {
        panic!(
            "[E::bns_fetch_seq] begin={}, mid={}, end={}",
            *beg, mid, *end
        );
    }
    assert_eq!(*end - *beg, len);
}

#[cfg(test)]
mod tests {
    use std::fs::{self, File};
    use std::io::{BufReader, Write};
    use std::path::{Path, PathBuf};
    use std::time::{SystemTime, UNIX_EPOCH};

    use super::{
        add1, bns_cnt_ambi, bns_destroy, bns_dump, bns_fasta2bntseq, bns_fetch_seq, bns_get_seq,
        bns_intv2rid, bns_pos2rid, bns_restore, bns_restore_core, bwa_fa2pac, nt4,
        pack_forward_reference,
    };
    use crate::bwa_mem2::bntseq::{bntamb1_t, bntann1_t, bntseq_t};
    use crate::bwa_mem2::kseq::{kseq_read, kseq_t};
    use crate::error::Error;

    fn temp_prefix(name: &str) -> PathBuf {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_{name}_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        dir.join("ref")
    }

    fn sample_bns() -> bntseq_t {
        bntseq_t {
            l_pac: 8,
            n_seqs: 2,
            anns: vec![
                bntann1_t {
                    offset: 0,
                    len: 4,
                    name: "chr1".into(),
                    ..Default::default()
                },
                bntann1_t {
                    offset: 4,
                    len: 4,
                    name: "chr2".into(),
                    ..Default::default()
                },
            ],
            n_holes: 1,
            ambs: vec![bntamb1_t {
                offset: 2,
                len: 3,
                amb: b'N',
            }],
            ..Default::default()
        }
    }

    fn sample_pac() -> Vec<u8> {
        vec![
            (0 << 6) | (1 << 4) | (2 << 2) | 3,
            (1 << 6) | (0 << 4) | (3 << 2) | 2,
        ]
    }

    #[test]
    fn reference_records_follow_kseq() {
        let pack = |fasta: &[u8]| pack_forward_reference(fasta).unwrap();
        let (bns, _) = pack(b">chr1  comment one \nAC \nTG\n>chr2\nNN\n");
        assert_eq!(bns.n_seqs, 2);
        assert_eq!(bns.anns[0].name, "chr1");
        assert_eq!(bns.anns[0].anno, " comment one ");
        // Blanks are not bases. Upstream stores them as N.
        assert_eq!(bns.anns[0].len, 4);
        assert_eq!((bns.anns[1].name.as_str(), bns.anns[1].len), ("chr2", 2));
        assert_eq!((bns.ambs[0].offset, bns.ambs[0].len), (4, 2));

        let (bns, pac) = pack(b"@read0 note\nACGT\n+\nIIII\n");
        assert_eq!((bns.anns[0].name.as_str(), bns.l_pac), ("read0", 4));
        assert_eq!(pac[0], 0b00_01_10_11);

        assert!(matches!(
            pack_forward_reference(&b">empty\n"[..]),
            Err(Error::InvalidReference(_))
        ));
    }

    #[test]
    fn bns_destroy_clears_owned_state() {
        let mut bns = bntseq_t {
            n_seqs: 2,
            n_holes: 1,
            anns: vec![bntann1_t::default(), bntann1_t::default()],
            ambs: vec![Default::default()],
            ..Default::default()
        };
        bns_destroy(&mut bns);
        assert_eq!(bns.n_seqs, 0);
        assert_eq!(bns.n_holes, 0);
        assert!(bns.anns.is_empty());
        assert!(bns.ambs.is_empty());
        assert!(bns.fp_pac.is_none());
    }

    #[test]
    fn bns_restore_core_reads_ann_amb_and_pac() {
        let prefix = temp_prefix("restore_core");
        fs::write(
            prefix.with_extension("ann"),
            "12 2 7\n1 chr1 comment one\n0 5 0\n2 chr2 (null)\n5 7 1\n",
        )
        .expect("write ann");
        fs::write(prefix.with_extension("amb"), "12 2 1\n9 3 N\n").expect("write amb");
        let mut pac = File::create(prefix.with_extension("pac")).expect("write pac");
        pac.write_all(&[1, 2, 3, 4]).expect("pac bytes");

        let bns = bns_restore_core(
            prefix.with_extension("ann").to_str().expect("utf8"),
            prefix.with_extension("amb").to_str().expect("utf8"),
            prefix.with_extension("pac").to_str().expect("utf8"),
        )
        .unwrap();

        assert_eq!(bns.l_pac, 12);
        assert_eq!(bns.n_seqs, 2);
        assert_eq!(bns.seed, 7);
        assert_eq!(bns.anns[0].name, "chr1");
        assert_eq!(bns.anns[0].anno, "comment one");
        assert_eq!(bns.anns[1].anno, "");
        assert_eq!(bns.ambs.len(), 1);
        assert!(bns.fp_pac.is_some());
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn text_that_is_not_fasta_is_an_invalid_reference() {
        let err = pack_forward_reference(b"no sequences\n".as_slice()).unwrap_err();
        assert!(matches!(err, Error::InvalidReference(_)), "{err}");
    }

    #[test]
    fn bns_restore_core_refuses_names_that_are_not_utf8() {
        let prefix = temp_prefix("restore_latin1");
        let paths = ["ann", "amb", "pac"].map(|ext| prefix.with_extension(ext));
        let restore = |ann: &[u8]| {
            fs::write(&paths[0], ann).unwrap();
            let [ann, amb, pac] = paths.each_ref().map(|p| p.to_str().unwrap());
            bns_restore_core(ann, amb, pac)
        };
        fs::write(&paths[1], "4 1 0\n").unwrap();
        fs::write(&paths[2], [27, 0]).unwrap();
        let bns = restore(b"4 1 11\n0 x caf\xe9\n0 4 0\n").unwrap();
        assert_eq!(bns.anns[0].anno, "caf\u{fffd}");
        let err = restore(b"4 1 11\n0 x\xe9 (null)\n0 4 0\n").unwrap_err();
        assert!(matches!(err, Error::InvalidIndex(_)), "{err}");
        fs::remove_dir_all(prefix.parent().unwrap()).unwrap();
    }

    #[test]
    fn bns_restore_marks_alt_contigs() {
        let prefix = temp_prefix("restore");
        fs::write(
            prefix.with_extension("ann"),
            "12 2 7\n1 chr1 comment one\n0 5 0\n2 chr2 comment two\n5 7 1\n",
        )
        .expect("write ann");
        fs::write(prefix.with_extension("amb"), "12 2 0\n").expect("write amb");
        let mut pac = File::create(prefix.with_extension("pac")).expect("write pac");
        pac.write_all(&[1, 2, 3, 4]).expect("pac bytes");
        fs::write(prefix.with_extension("alt"), "@header\nchr2\tfoo\n").expect("write alt");

        let bns = bns_restore(prefix.to_str().expect("utf8")).unwrap();
        assert_eq!(bns.anns[0].is_alt, 0);
        assert_eq!(bns.anns[1].is_alt, 1);
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bns_restore_alt_parsing_matches_tab_newline_delimiters() {
        let prefix = temp_prefix("restore_alt_delims");
        fs::write(
            prefix.with_extension("ann"),
            "12 2 7\n1 chr1 comment one\n0 5 0\n2 chr2 comment two\n5 7 1\n",
        )
        .expect("write ann");
        fs::write(prefix.with_extension("amb"), "12 2 0\n").expect("write amb");
        let mut pac = File::create(prefix.with_extension("pac")).expect("write pac");
        pac.write_all(&[1, 2, 3, 4]).expect("pac bytes");
        fs::write(prefix.with_extension("alt"), "chr2 comment\nchr1").expect("write alt");

        let bns = bns_restore(prefix.to_str().expect("utf8")).unwrap();
        assert_eq!(bns.anns[0].is_alt, 1);
        assert_eq!(bns.anns[1].is_alt, 0);
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bns_restore_alt_ignores_later_tab_fields() {
        let prefix = temp_prefix("restore_alt_tab_skip");
        fs::write(
            prefix.with_extension("ann"),
            "12 2 7\n1 chr1 comment one\n0 5 0\n2 chr2 comment two\n5 7 1\n",
        )
        .expect("write ann");
        fs::write(prefix.with_extension("amb"), "12 2 0\n").expect("write amb");
        let mut pac = File::create(prefix.with_extension("pac")).expect("write pac");
        pac.write_all(&[1, 2, 3, 4]).expect("pac bytes");
        fs::write(prefix.with_extension("alt"), "@HD\tchr1\nchr1\tchr2\n").expect("write alt");

        let bns = bns_restore(prefix.to_str().expect("utf8")).unwrap();
        assert_eq!(bns.anns[0].is_alt, 1);
        assert_eq!(bns.anns[1].is_alt, 0);
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn nt4_treats_u_as_ambiguous_like_upstream_table() {
        assert_eq!(nt4(b'U'), 4);
        assert_eq!(nt4(b'u'), 4);
        assert_eq!(nt4(b'T'), 3);
    }

    #[test]
    fn add1_builds_ann_amb_and_pac() {
        let mut bns = bntseq_t {
            seed: 11,
            ..Default::default()
        };
        let mut pac = vec![0_u8; 8];
        let mut m_pac = 32_i64;
        let mut rec = kseq_t::from_text(
            ">chr1 comment
ACNN
",
        );
        kseq_read(&mut rec).unwrap();
        let mut rng_state: u64 = (((bns.seed as u32) as u64) << 16) | 0x330e_u64;
        add1(&rec, &mut bns, &mut pac, &mut m_pac, &mut rng_state).unwrap();
        assert_eq!(bns.n_seqs, 1);
        assert_eq!(bns.anns[0].name, "chr1");
        assert_eq!(bns.anns[0].anno, "comment");
        assert_eq!(bns.anns[0].n_ambs, 1);
        assert_eq!(bns.ambs.len(), 1);
        assert_eq!(bns.ambs[0].offset, 2);
        assert_eq!(bns.l_pac, 4);
    }

    #[test]
    fn bns_dump_round_trips_restore_core() {
        let prefix = temp_prefix("dump");
        let pac_path = prefix.with_extension("pac");
        let mut pac_file = File::create(&pac_path).expect("create pac");
        pac_file.write_all(&[1, 2, 3, 4]).expect("pac bytes");

        let bns = bntseq_t {
            l_pac: 12,
            n_seqs: 2,
            seed: 7,
            anns: vec![
                bntann1_t {
                    gi: 1,
                    name: "chr1".into(),
                    anno: "comment one".into(),
                    offset: 0,
                    len: 5,
                    n_ambs: 0,
                    ..Default::default()
                },
                bntann1_t {
                    gi: 2,
                    name: "chr2".into(),
                    anno: String::new(),
                    offset: 5,
                    len: 7,
                    n_ambs: 1,
                    ..Default::default()
                },
            ],
            n_holes: 1,
            ambs: vec![bntamb1_t {
                offset: 9,
                len: 3,
                amb: b'N',
            }],
            fp_pac: Some(File::open(&pac_path).expect("open pac")),
        };
        bns_dump(&bns, prefix.to_str().expect("utf8")).unwrap();
        let restored = bns_restore_core(
            prefix.with_extension("ann").to_str().expect("utf8"),
            prefix.with_extension("amb").to_str().expect("utf8"),
            prefix.with_extension("pac").to_str().expect("utf8"),
        )
        .unwrap();
        assert_eq!(restored.l_pac, 12);
        assert_eq!(restored.anns[0].anno, "comment one");
        assert_eq!(restored.anns[1].anno, "");
        assert_eq!(restored.ambs[0].amb, b'N');
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bns_fasta2bntseq_writes_index_files() {
        let prefix = temp_prefix("fa2pac");
        let fasta = b">chr1 comment one\nACGT\n>chr2\nNN\n";
        let l_pac = bns_fasta2bntseq(
            BufReader::new(&fasta[..]),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();
        assert_eq!(l_pac, 6);
        assert!(prefix.with_extension("pac").is_file());
        let restored = bns_restore_core(
            prefix.with_extension("ann").to_str().expect("utf8"),
            prefix.with_extension("amb").to_str().expect("utf8"),
            prefix.with_extension("pac").to_str().expect("utf8"),
        )
        .unwrap();
        assert_eq!(restored.n_seqs, 2);
        assert_eq!(restored.anns[0].name, "chr1");
        assert_eq!(restored.anns[1].n_ambs, 1);
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bwa_fa2pac_accepts_plain_fasta_args() {
        let prefix = temp_prefix("argv");
        let fasta_path = prefix.with_extension("fa");
        fs::write(&fasta_path, b">chr1\nACGT\n").expect("write fasta");
        let prefix_out = prefix.with_extension("out");
        let argv = vec![
            "bwa".to_string(),
            fasta_path.to_str().expect("utf8").to_string(),
            prefix_out.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_fa2pac(&argv), 0);
        assert!(Path::new(&format!("{}.pac", prefix_out.display())).is_file());
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bwa_fa2pac_rejects_unknown_options_like_getopt() {
        let argv = vec!["bwa".to_string(), "-x".to_string(), "ref.fa".to_string()];
        assert_eq!(bwa_fa2pac(&argv), 1);
    }

    #[test]
    fn bwa_fa2pac_accepts_f_flag_after_positional_operand() {
        let prefix = temp_prefix("argv_permute");
        let fasta_path = prefix.with_extension("fa");
        fs::write(&fasta_path, b">chr1\nACGT\n").expect("write fasta");
        let prefix_out = prefix.with_extension("out");
        let argv = vec![
            "bwa".to_string(),
            fasta_path.to_str().expect("utf8").to_string(),
            "-f".to_string(),
            prefix_out.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_fa2pac(&argv), 0);
        assert!(Path::new(&format!("{}.pac", prefix_out.display())).is_file());
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bwa_fa2pac_honors_option_permutation_and_terminator() {
        let prefix = temp_prefix("argv_dash");
        let dir = prefix.parent().expect("temp dir").to_path_buf();
        let cwd = std::env::current_dir().expect("cwd");
        std::env::set_current_dir(&dir).expect("chdir temp");
        fs::write("-input.fa", b">chr1\nACGT\n").expect("write fasta");
        let argv = vec![
            "bwa".to_string(),
            "-f".to_string(),
            "--".to_string(),
            "-input.fa".to_string(),
            "out".to_string(),
        ];
        assert_eq!(bwa_fa2pac(&argv), 0);
        assert!(Path::new("out.pac").is_file());
        std::env::set_current_dir(cwd).expect("restore cwd");
        fs::remove_dir_all(dir).expect("cleanup");
    }

    #[test]
    fn bwa_fa2pac_accepts_clustered_f_flag_like_getopt() {
        let prefix = temp_prefix("argv_cluster_f");
        let fasta_path = prefix.with_extension("fa");
        fs::write(&fasta_path, b">chr1\nACGT\n").expect("write fasta");
        let prefix_out = prefix.with_extension("out");
        let argv = vec![
            "bwa".to_string(),
            "-ff".to_string(),
            fasta_path.to_str().expect("utf8").to_string(),
            prefix_out.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(bwa_fa2pac(&argv), 0);
        assert!(Path::new(&format!("{}.pac", prefix_out.display())).is_file());
        fs::remove_dir_all(prefix.parent().expect("temp dir")).expect("cleanup");
    }

    #[test]
    fn bwa_fa2pac_rejects_extra_positional_operands() {
        let argv = vec![
            "bwa".to_string(),
            "in.fa".to_string(),
            "out".to_string(),
            "extra".to_string(),
        ];
        assert_eq!(bwa_fa2pac(&argv), 1);
    }

    #[test]
    fn bns_pos2rid_binary_searches_reference_blocks() {
        let bns = sample_bns();
        assert_eq!(bns_pos2rid(&bns, 0), 0);
        assert_eq!(bns_pos2rid(&bns, 3), 0);
        assert_eq!(bns_pos2rid(&bns, 4), 1);
        assert_eq!(bns_pos2rid(&bns, 8), -1);
    }

    #[test]
    fn bns_intv2rid_handles_boundary_cases() {
        let bns = sample_bns();
        assert_eq!(bns_intv2rid(&bns, 1, 3), 0);
        assert_eq!(bns_intv2rid(&bns, 3, 5), -1);
        assert_eq!(bns_intv2rid(&bns, 7, 9), -2);
    }

    #[test]
    fn bns_cnt_ambi_counts_overlap_and_sets_ref_id() {
        let bns = sample_bns();
        let mut rid = -1;
        assert_eq!(bns_cnt_ambi(&bns, 1, 4, Some(&mut rid)), 3);
        assert_eq!(rid, 0);
        assert_eq!(bns_cnt_ambi(&bns, 5, 2, None), 0);
    }

    #[test]
    fn bns_get_seq_handles_forward_reverse_and_boundary() {
        let pac = sample_pac();
        let mut len = -1;
        assert_eq!(bns_get_seq(8, &pac, 1, 4, &mut len), Some(vec![1, 2, 3]));
        assert_eq!(len, 3);
        assert_eq!(bns_get_seq(8, &pac, 9, 12, &mut len), Some(vec![0, 3, 2]));
        assert_eq!(bns_get_seq(8, &pac, 7, 9, &mut len), None);
        assert_eq!(len, 0);
    }

    #[test]
    fn bns_fetch_seq_clamps_to_reference_interval() {
        let bns = sample_bns();
        let pac = sample_pac();
        let mut beg = 2;
        let mut end = 7;
        let mut rid = -1;
        let seq = bns_fetch_seq(&bns, &pac, &mut beg, 5, &mut end, &mut rid);
        assert_eq!(rid, 1);
        assert_eq!((beg, end), (4, 7));
        assert_eq!(seq, vec![1, 0, 3]);
    }

    #[test]
    fn holes_do_not_reach_into_the_next_sequence() {
        let (bns, _) = pack_forward_reference(&b">a\nACNNN\n>b\nXACG\n>c\nNNA\n"[..]).unwrap();
        let holes: Vec<_> = bns.ambs.iter().map(|h| (h.offset, h.len, h.amb)).collect();
        assert_eq!(holes, [(2, 3, b'N'), (5, 1, b'X'), (9, 2, b'N')]);
        assert_eq!(
            bns.anns.iter().map(|a| a.n_ambs).collect::<Vec<_>>(),
            [1, 1, 1]
        );
    }
}
