#![allow(
    dead_code,
    non_snake_case,
    non_camel_case_types,
    non_upper_case_globals
)]

//! Port of `bwa-mem2/src/kseq.h`.

use crate::bwa_mem2::kstring::kstring_t;
use crate::error::{Error, Result};
use crate::input::{self, InputReader};
use std::fmt;
use std::io::{self, BufRead};

// --- kseq.h ---

/// Buffered input with the line-based reading that [`kseq_read`] needs.
///
/// Upstream's `ks_getc`/`ks_getuntil2` are covered by [`BufRead`].
#[doc = "Original struct: __kstream_t (bwa-mem2/src/kseq.h)"]
pub struct __kstream_t<R = InputReader> {
    reader: R,
    /// Where the data comes from, for messages.
    name: String,
    /// The latest header line. It is only known to be one once the record before it has ended.
    header: Vec<u8>,
    header_pending: bool,
    /// Whether a header has been seen.
    started: bool,
    /// Whether a line was skipped before the first header.
    skipped: bool,
}

pub type kstream_t<R = InputReader> = __kstream_t<R>;

impl<R> fmt::Debug for __kstream_t<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("__kstream_t")
            .field("name", &self.name)
            .finish_non_exhaustive()
    }
}

/// Append a line to `buf` without its line ending. Returns false at the end of the input.
fn append_line(reader: &mut impl BufRead, buf: &mut Vec<u8>) -> io::Result<bool> {
    let start = buf.len();
    if reader.read_until(b'\n', buf)? == 0 {
        return Ok(false);
    }
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    if buf.len() > start && buf.last() == Some(&b'\r') {
        buf.pop();
    }
    Ok(true)
}

fn is_header(line: &[u8]) -> bool {
    matches!(line.first(), Some(b'>' | b'@'))
}

/// Skip a byte order mark (also from joined files) and blanks, which may be in front of a header.
fn skip_blanks(mut line: &[u8]) -> &[u8] {
    while let Some(rest) = line.strip_prefix(b"\xef\xbb\xbf").or_else(|| {
        let (first, rest) = line.split_first()?;
        first.is_ascii_whitespace().then_some(rest)
    }) {
        line = rest;
    }
    line
}

#[doc = "Original struct: kseq_t (bwa-mem2/src/kseq.h)"]
#[derive(Debug)]
pub struct kseq_t<R = InputReader> {
    pub name: kstring_t,
    pub comment: kstring_t,
    pub seq: kstring_t,
    pub qual: kstring_t,
    pub f: kstream_t<R>,
}

impl kseq_t {
    /// Read from the file `path`, which is already open. Gzip is detected from the content.
    pub fn from_raw(path: &str, raw: input::RawInput) -> Result<Self> {
        Ok(Self::from_reader(path, raw.decompress()?))
    }

    #[cfg(test)]
    pub fn from_text(text: &str) -> Self {
        let text = text.as_bytes().to_vec();
        Self::from_reader("text", Box::new(io::Cursor::new(text)))
    }
}

impl<R: BufRead> kseq_t<R> {
    pub fn from_reader(name: &str, reader: R) -> Self {
        Self {
            name: kstring_t::default(),
            comment: kstring_t::default(),
            seq: kstring_t::default(),
            qual: kstring_t::default(),
            f: kstream_t {
                reader,
                name: name.to_string(),
                header: Vec::new(),
                header_pending: false,
                started: false,
                skipped: false,
            },
        }
    }

    /// Read the next record. Returns `None` at the end of the input.
    fn read(&mut self) -> Result<Option<usize>> {
        let Self {
            name,
            comment,
            seq,
            qual,
            f: ks,
        } = self;
        let ks_name = &ks.name;
        let io_error = |e| Error::io(format!("failed to read `{ks_name}`"), e);

        // Jump to the next header line, unless it was read in the previous call.
        while !std::mem::take(&mut ks.header_pending) {
            ks.header.clear();
            if !append_line(&mut ks.reader, &mut ks.header).map_err(io_error)? {
                if ks.skipped && !ks.started {
                    return Err(Error::InvalidReads(format!(
                        "`{ks_name}` is neither FASTA nor FASTQ"
                    )));
                }
                return Ok(None);
            }
            let line = skip_blanks(&ks.header);
            let blanks = ks.header.len() - line.len();
            if line.first() == Some(&0) {
                // A file with zeros instead of its data comes from an interrupted copy.
                return Err(Error::InvalidReads(format!(
                    "`{ks_name}` has zero bytes in place of text"
                )));
            }
            ks.header.drain(..blanks);
            ks.header_pending = is_header(&ks.header);
            if !ks.header_pending && !ks.header.is_empty() {
                // Upstream skips these lines, and with them a record that has lost its header.
                if ks.started {
                    return Err(Error::InvalidReads(format!(
                        "`{ks_name}`: expected a header after read `{}`",
                        String::from_utf8_lossy(name.as_bytes())
                    )));
                }
                ks.skipped = true;
            }
            ks.started |= ks.header_pending;
        }
        let needs_qual = ks.header[0] == b'@';
        let header = &ks.header[1..];
        // The name ends at the first isspace(). The rest of the line is the comment.
        let name_len = header
            .iter()
            .position(|&c| c.is_ascii_whitespace() || c == b'\x0b')
            .unwrap_or(header.len());
        name.set(&header[..name_len]);
        comment.set(header.get(name_len + 1..).unwrap_or_default());

        // Read the sequence. It ends at a header, a '+' line or the end of the input.
        let line = seq.start_writing();
        let mut is_fastq = false;
        loop {
            let start = line.len();
            if !append_line(&mut ks.reader, line).map_err(io_error)? {
                break;
            }
            is_fastq = line.get(start) == Some(&b'+');
            let header = skip_blanks(&line[start..]);
            ks.header_pending = is_header(header);
            if ks.header_pending {
                ks.header.clear();
                ks.header.extend_from_slice(header);
            }
            if is_fastq || ks.header_pending {
                line.truncate(start);
                break;
            }
        }
        seq.finish_writing();
        if seq.as_bytes().contains(&0) {
            // Upstream takes them for ambiguous bases.
            return Err(Error::InvalidReads(format!(
                "`{ks_name}`: sequence `{}` has zero bytes",
                String::from_utf8_lossy(name.as_bytes())
            )));
        }
        if needs_qual && !is_fastq {
            // The input was cut off, or the line is missing. Upstream takes what there is.
            return Err(Error::InvalidReads(format!(
                "`{ks_name}`: read `{}` is incomplete, it has no '+' line",
                String::from_utf8_lossy(name.as_bytes())
            )));
        }

        let line = qual.start_writing();
        if is_fastq {
            while append_line(&mut ks.reader, line).map_err(io_error)? && line.len() < seq.l {}
        }
        qual.finish_writing();
        if is_fastq && qual.l != seq.l {
            // Upstream stops the batch here, or all of the input if it is the first in a batch.
            return Err(Error::InvalidReads(format!(
                "`{ks_name}`: read `{}` has {} bases but {} qualities",
                String::from_utf8_lossy(name.as_bytes()),
                seq.l,
                qual.l
            )));
        }
        Ok(Some(seq.l))
    }
}

/// Read the next FASTA or FASTQ record into `seq`.
///
/// Returns the length of the sequence, or `None` at the end of the input. Damaged input is an
/// error, where upstream returns -2 or takes it for the end of the input.
#[doc = "Original function: kseq_read:223"]
pub fn kseq_read<R: BufRead>(seq: &mut kseq_t<R>) -> Result<Option<usize>> {
    seq.read()
}

#[cfg(test)]
mod tests {
    use super::{kseq_read, kseq_t};
    use crate::error::Error;

    fn read_all(text: &str) -> Vec<[String; 4]> {
        let mut ks = kseq_t::from_text(text);
        let mut out = Vec::new();
        while let Some(len) = kseq_read(&mut ks).expect("valid input") {
            assert_eq!(len, ks.seq.l);
            out.push([&ks.name, &ks.comment, &ks.seq, &ks.qual].map(|s| s.as_str().to_string()));
        }
        out
    }

    #[test]
    fn records_follow_the_grammar_of_kseq_h() {
        let cases: [(&str, &[[&str; 4]]); 9] = [
            ("", &[]),
            (
                "@r0 note\nAC\nGT\n+\nII\nJJ\n@r1\nTT\n+r1\nHH",
                &[["r0", "note", "ACGT", "IIJJ"], ["r1", "", "TT", "HH"]],
            ),
            (
                "\n>a x\ty\nAC\n\nGT\n>b\n>c\nT\n",
                &[
                    ["a", "x\ty", "ACGT", ""],
                    ["b", "", "", ""],
                    ["c", "", "T", ""],
                ],
            ),
            // '>' with qualities
            (
                ">a\nAC\n+\nII\n>b\nGT\n+\nJJ\n",
                &[["a", "", "AC", "II"], ["b", "", "GT", "JJ"]],
            ),
            (
                "@a\r\nAC\r\n+\r\nII\r\n@b\r\nG\r\n+\r\nI\r\n",
                &[["a", "", "AC", "II"], ["b", "", "G", "I"]],
            ),
            // quality lines that look like something else
            (
                "@a\nAC\n+\n@+\n@b\nGTG\n+\n+>@\n",
                &[["a", "", "AC", "@+"], ["b", "", "GTG", "+>@"]],
            ),
            (
                "@a\n\n+\n\n@b\nG\n+\nI\n",
                &[["a", "", "", ""], ["b", "", "G", "I"]],
            ),
            ("@\nA\n+\nI\n", &[["", "", "A", "I"]]),
            (
                "junk\n \u{feff}>a\nAC\n>b\nG\n",
                &[["a", "", "AC", ""], ["b", "", "G", ""]],
            ),
        ];
        for (text, want) in cases {
            assert_eq!(read_all(text), want, "{text:?}");
        }
    }

    #[test]
    fn wrong_quality_length_is_an_error() {
        for text in [
            "@a\nACGT\n+\nIII\n",
            "@a\nACGT\n+\nIIIII\n",
            "@a\nACGT\n+\n",
            "@a\nACGT\n+",
        ] {
            let got = kseq_read(&mut kseq_t::from_text(text));
            assert!(matches!(got, Err(Error::InvalidReads(_))), "{text:?}");
        }
    }

    #[test]
    fn a_header_after_a_byte_order_mark_is_not_sequence() {
        let mut ks = kseq_t::from_text(">a\nAC\n\u{feff}>b\nGTT\n  >c\nA\n");
        for (name, len) in [("a", 2), ("b", 3), ("c", 1)] {
            assert_eq!(kseq_read(&mut ks).unwrap(), Some(len));
            assert_eq!(ks.name.as_bytes(), name.as_bytes());
        }
        assert_eq!(kseq_read(&mut ks).unwrap(), None);
    }

    #[test]
    fn zeros_instead_of_data_are_errors() {
        for text in [">a\nAC\n\0\0\0", ">a\nAC\n\0\0>b\nAC\n", "\0\0>a\nAC\n"] {
            assert!(kseq_read(&mut kseq_t::from_text(text)).is_err(), "{text:?}");
        }
        let mut ks = kseq_t::from_text("@a\nAC\n+\nII\n\0\0@b\nAC\n+\nII\n");
        assert_eq!(kseq_read(&mut ks).unwrap(), Some(2));
        assert!(kseq_read(&mut ks).is_err());
        let mut ks = kseq_t::from_text(&"\0".repeat(5000));
        assert!(kseq_read(&mut ks).is_err());
        let mut ks = kseq_t::from_text(&format!("@r\nAC\n+\nII\n{}", "\0".repeat(5000)));
        assert_eq!(kseq_read(&mut ks).unwrap(), Some(2));
        assert!(kseq_read(&mut ks).is_err());
    }

    #[test]
    fn cut_off_and_stray_records_are_errors() {
        let count = |text: &str| {
            let mut ks = kseq_t::from_text(text);
            let mut n = 0;
            while ks.read()?.is_some() {
                n += 1;
            }
            Ok::<_, Error>(n)
        };
        let whole = "@a\nAC\n+\nII\n@b\nACGT\n+\nIIII\n";
        assert_eq!(count(whole).unwrap(), 2);
        // The first record has 11 bytes. Only the last line end may be missing.
        for len in 12..whole.len() - 1 {
            assert!(count(&whole[..len]).is_err(), "{len}");
        }
        assert_eq!(count(whole.trim_end()).unwrap(), 2);

        for bad in [
            "@a\nAC\n@b\nGT\n",
            "@a\nAC\nII\n@b\nAC\n+\nII\n",
            "@a\nAC\n+\nII\nstray\n@b\nAC\n+\nII\n",
            "no sequences\n",
        ] {
            assert!(count(bad).is_err(), "{bad:?}");
        }
        for good in [
            "\u{feff}@a\nAC\n+\nII\n\u{feff}@b\nAC\n+\nII\n",
            "@a\nAC\n+\nII\n\n  @b\nAC\n+\nII\n\n",
            "; comment\n>a\nAC\n>b\n",
        ] {
            assert_eq!(count(good).unwrap(), 2, "{good:?}");
        }
        assert_eq!(count("").unwrap(), 0);
        assert_eq!(count("\n\n").unwrap(), 0);
    }
}
