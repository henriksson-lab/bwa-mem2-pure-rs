use std::io::BufRead;
use std::path::Path;
use std::sync::Arc;

use crate::bwa_mem2::bntseq::{bntseq_t, pack_forward_reference};
use crate::bwa_mem2::bwa::{bseq1_t, bwa_fill_scmat};
use crate::bwa_mem2::bwamem::{mem_opt_init, mem_pestat_t, with_current_rayon_pool, worker_t};
use crate::bwa_mem2::fastmap::{
    apply_intra_contig_scores, fr_insert_stats, insert_stats, load_reference_genome,
};
use crate::bwa_mem2::fmi_search::FMI_search;
use crate::error::{Error, Result};
use crate::output::RunOutput;

pub use crate::bwa_mem2::bwamem::{
    mem_opt_t, MEM_F_ALL, MEM_F_KEEP_SUPP_MAPQ, MEM_F_NOPAIRING, MEM_F_NO_MULTI, MEM_F_NO_RESCUE,
    MEM_F_PE, MEM_F_PRIMARY5, MEM_F_REF_HDR, MEM_F_SMARTPE, MEM_F_SOFTCLIP,
};

/// Build the index files `<prefix>.*` for the FASTA file (plain or gzip) `fasta`.
///
/// They are the same as those of upstream's `bwa-mem2 index`.
pub fn build_index(fasta: &Path, prefix: &Path) -> Result<()> {
    crate::bwa_mem2::bwtindex::bwa_idx_build(path_str(fasta)?, path_str(prefix)?)
}

fn path_str(path: &Path) -> Result<&str> {
    path.to_str().ok_or_else(|| {
        Error::InvalidOption(format!("the path is not valid UTF-8: {}", path.display()))
    })
}

/// One unpaired read. The name must be nonempty and contain no blanks or control characters.
pub struct SingleRead<'a> {
    pub name: &'a str,
    /// Bases as letters. Bases outside ACGTacgt count as N.
    pub seq: &'a [u8],
    /// Phred+33 quality characters, one per base, or empty if unknown, as for FASTA.
    pub qual: &'a [u8],
}

enum Batch<'a> {
    Single(&'a [SingleRead<'a>]),
    Paired(&'a [PairedRead<'a>]),
}

/// Two reads of the same fragment, as they are in the FASTQ files.
pub struct PairedRead<'a> {
    /// The name, usually without `/1` or `/2`. It must not be empty, and must not
    /// contain blanks or control characters.
    pub name: &'a str,
    /// Bases of the first read as letters. Others than `ACGT` and `acgt` count as `N`.
    pub r1: &'a [u8],
    /// Its qualities as characters (Phred+33), one for each base, or empty if unknown.
    pub q1: &'a [u8],
    /// Bases of the second read.
    pub r2: &'a [u8],
    /// Its qualities.
    pub q2: &'a [u8],
}

/// Alignment fields needed for pileup, using the reference dictionary order.
#[derive(Clone, Debug)]
pub struct MemAlignment {
    pub flags: u16,
    /// Index into the `@SQ` lines of [`MemAligner::sam_header`].
    pub reference: Option<usize>,
    /// One-based alignment start, or zero when absent.
    pub start: usize,
    pub mapq: u32,
    pub mate_reference: Option<usize>,
    pub mate_start: usize,
    pub template_length: i32,
    /// Length in the high bits and operation in the low four bits: 0 to 4 for M, I, D, S and H.
    ///
    /// These are the numbers of BWA. In BAM, S is 4 and H is 5.
    pub cigar: Vec<u32>,
    pub(crate) sequence: std::ops::Range<usize>,
}

impl MemAlignment {
    pub fn sequence_len(&self) -> usize {
        self.sequence.len()
    }
}

/// One input read and its alignments. Sequence storage is shared by its hits.
pub struct MemAlignedRead {
    read: bseq1_t,
}

impl MemAlignedRead {
    pub fn name(&self) -> &str {
        self.read.name.as_deref().unwrap_or_default()
    }

    pub fn alignments(&self) -> &[MemAlignment] {
        self.read.alignments.as_deref().map_or(&[], Vec::as_slice)
    }

    /// Decode the aligned sequence and numeric Phred scores into caller-owned scratch.
    /// They stay empty if `alignment` is from another, longer read.
    pub fn write_read(
        &self,
        alignment: &MemAlignment,
        bases: &mut Vec<u8>,
        qualities: &mut Vec<u8>,
    ) {
        bases.clear();
        qualities.clear();
        let sequence = crate::bwa_mem2::bwamem::nt4_cow(&self.read);
        let Some(seq) = sequence.get(alignment.sequence.clone()) else {
            return;
        };
        let qual = &self.read.qual.as_deref().unwrap_or_default().as_bytes();
        let qual = qual.get(alignment.sequence.clone()).unwrap_or_default();
        if alignment.flags & 0x10 == 0 {
            bases.extend(seq.iter().map(|&base| b"ACGTN"[usize::from(base.min(4))]));
            qualities.extend(qual.iter().map(|&score| score.wrapping_sub(33)));
        } else {
            bases.extend(
                seq.iter()
                    .rev()
                    .map(|&base| b"TGCAN"[usize::from(base.min(4))]),
            );
            qualities.extend(qual.iter().rev().map(|&score| score.wrapping_sub(33)));
        }
    }
}

/// Aligns single reads and read pairs against one in-memory index.
/// Calls can alternate between modes. As in the CLI, tie breaking depends on
/// the number of reads processed by previous calls.
pub struct MemAligner {
    opt: mem_opt_t,
    worker: worker_t,
    n_processed: i64,
    insert_size: Option<[mem_pestat_t; 4]>,
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

pub struct MemAlignerBuilder<'a> {
    index_prefix: &'a Path,
    threads: Option<usize>,
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

impl<'a> MemAlignerBuilder<'a> {
    /// The number of threads. The default is that of the thread pool, or 1 without one.
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads);
        self
    }

    /// Use this thread pool instead of one of its own.
    pub fn thread_pool(mut self, rayon_pool: Arc<rayon::ThreadPool>) -> Self {
        self.rayon_pool = Some(rayon_pool);
        self
    }

    pub fn build(self) -> Result<MemAligner> {
        let pool_threads = |pool: &Arc<rayon::ThreadPool>| pool.current_num_threads();
        let threads = self
            .threads
            .unwrap_or_else(|| self.rayon_pool.as_ref().map_or(1, pool_threads));
        MemAligner::new_inner(self.index_prefix, threads, self.rayon_pool)
    }
}

impl MemAligner {
    pub fn builder(index_prefix: &Path) -> MemAlignerBuilder<'_> {
        MemAlignerBuilder {
            index_prefix,
            threads: None,
            rayon_pool: None,
        }
    }

    pub fn new(index_prefix: &Path, threads: usize) -> Result<Self> {
        Self::builder(index_prefix).threads(threads).build()
    }

    pub fn new_with_thread_pool(
        index_prefix: &Path,
        threads: usize,
        rayon_pool: Arc<rayon::ThreadPool>,
    ) -> Result<Self> {
        Self::builder(index_prefix)
            .threads(threads)
            .thread_pool(rayon_pool)
            .build()
    }

    /// Build an aligner from a buffered FASTA source without writing index files.
    ///
    /// The FASTA must not be compressed. There are no ALT contigs.
    pub fn from_fasta(reference: impl BufRead, threads: usize) -> Result<Self> {
        let (bns, pac) = pack_forward_reference(reference)?;
        let (fmi, ref_string) = FMI_search::from_packed_reference(bns, pac)?;
        Self::from_index(fmi, ref_string, threads, None)
    }

    fn new_inner(
        index_prefix: &Path,
        threads: usize,
        rayon_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Result<Self> {
        let prefix = path_str(index_prefix)?;
        let mut fmi = FMI_search::ctor(prefix);
        fmi.load_index()?;
        let l_pac = fmi.base.idx.bns.as_ref().expect("loaded bns").l_pac;
        let ref_string = load_reference_genome(prefix, l_pac * 2)?;
        #[cfg(feature = "validateinput")]
        fmi.check_reference(&ref_string)?;

        Self::from_index(fmi, ref_string, threads, rayon_pool)
    }

    fn from_index(
        fmi: FMI_search,
        ref_string: Vec<u8>,
        threads: usize,
        rayon_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Result<Self> {
        let mut opt = *mem_opt_init();
        opt.n_threads = i32::try_from(threads.max(1)).unwrap_or(i32::MAX);
        opt.validate()?;
        let worker = worker_t {
            fmi: Some(fmi),
            ref_string,
            ..Default::default()
        };

        Ok(Self {
            opt,
            worker,
            n_processed: 0,
            insert_size: None,
            rayon_pool,
        })
    }

    pub fn opt(&self) -> &mem_opt_t {
        &self.opt
    }

    /// The options for the next batches, which fail if a value is out of range.
    /// The method called determines pairing regardless of MEM_F_PE and MEM_F_SMARTPE.
    pub fn opt_mut(&mut self) -> &mut mem_opt_t {
        &mut self.opt
    }

    /// Apply the CLI's `-x intractg` scoring preset, including its substitution matrix.
    pub fn set_intra_contig_preset(&mut self) {
        apply_intra_contig_scores(&mut self.opt, true, true, true);
        bwa_fill_scmat(self.opt.a, self.opt.b, &mut self.opt.mat);
    }

    /// Set the mean and standard deviation of the insert size, like the CLI's `-I`.
    ///
    /// With `None`, the default, they are estimated from every batch. That needs at least ten
    /// pairs with unique hits. Otherwise mates are not rescued, and no pair is marked as proper.
    pub fn set_insert_size(&mut self, mean_std: Option<(f64, f64)>) -> Result<()> {
        self.insert_size = match mean_std {
            None => None,
            Some((mean, std)) if mean > 0.0 && std >= 0.0 && (mean + std).is_finite() => {
                Some(fr_insert_stats(insert_stats(mean, std)))
            }
            Some((mean, std)) => {
                return Err(Error::InvalidOption(format!(
                    "insert size {mean} with standard deviation {std}"
                )))
            }
        };
        Ok(())
    }

    /// The CLI's default number of sequence bases to collect per batch.
    /// Batch boundaries affect paired-end insert-size estimation.
    pub fn batch_bases(&self) -> u64 {
        (self.opt.chunk_size.max(1) as u64).saturating_mul(self.opt.n_threads.max(1) as u64)
    }

    /// The `@SQ` and `@PG` lines, and an `@RG` line with the id if a read group is set.
    pub fn sam_header(&self) -> Result<String> {
        self.opt.clone().validate()?;
        let bns = self.bns();
        let mut out = String::new();
        for ann in &bns.anns {
            out.push_str("@SQ\tSN:");
            out.push_str(&ann.name);
            out.push_str("\tLN:");
            out.push_str(&ann.len.to_string());
            if ann.is_alt != 0 {
                out.push_str("\tAH:*");
            }
            out.push('\n');
        }
        if !self.opt.rg_id.is_empty() {
            out.push_str("@RG\tID:");
            out.push_str(&self.opt.rg_id);
            out.push('\n');
        }
        out.push_str("@PG\tID:bwa-mem2-rs\tPN:bwa-mem2-rs\n");
        Ok(out)
    }

    /// Align one single-end batch. Each string contains all SAM records for one input read.
    pub fn align_single(&mut self, reads: &[SingleRead<'_>]) -> Result<Vec<String>> {
        self.sam(Batch::Single(reads))
    }

    /// Align one paired-end batch. Each pair produces two strings in mate order.
    /// Each string can contain several SAM records. See [`Self::set_insert_size`].
    pub fn align_paired(&mut self, pairs: &[PairedRead<'_>]) -> Result<Vec<String>> {
        self.sam(Batch::Paired(pairs))
    }

    /// Return single-end hits in input order without SAM text or auxiliary tags.
    pub fn align_single_records(
        &mut self,
        reads: &[SingleRead<'_>],
    ) -> Result<Vec<MemAlignedRead>> {
        self.records(Batch::Single(reads))
    }

    /// Return both mates in input order without SAM text or auxiliary tags.
    pub fn align_paired_records(
        &mut self,
        pairs: &[PairedRead<'_>],
    ) -> Result<Vec<MemAlignedRead>> {
        self.records(Batch::Paired(pairs))
    }

    fn sam(&mut self, batch: Batch<'_>) -> Result<Vec<String>> {
        Ok(self
            .run(batch, false)?
            .into_iter()
            .map(|read| read.sam.expect("SAM for each read").into_string())
            .collect())
    }

    fn records(&mut self, batch: Batch<'_>) -> Result<Vec<MemAlignedRead>> {
        Ok(self
            .run(batch, true)?
            .into_iter()
            .map(|read| MemAlignedRead { read })
            .collect())
    }

    fn run(&mut self, batch: Batch<'_>, typed: bool) -> Result<Vec<bseq1_t>> {
        use crate::bwa_mem2::bwamem::mem_process_seqs;
        let mut opt = self.opt.clone();
        opt.flag &= !(MEM_F_PE | MEM_F_SMARTPE);
        let (mut seqs, insert_size) = match batch {
            Batch::Single(reads) => (prepare_single(reads)?, None),
            Batch::Paired(pairs) => {
                opt.flag |= MEM_F_PE;
                (prepare_pairs(pairs)?, self.insert_size.as_ref())
            }
        };
        if seqs.is_empty() {
            return Ok(seqs);
        }
        if typed {
            for read in &mut seqs {
                read.alignments = Some(Box::default());
            }
        }
        let n = seqs.len() as i32;
        let mut process = || {
            mem_process_seqs(
                &mut opt,
                self.n_processed,
                n,
                &mut seqs,
                insert_size,
                &mut self.worker,
            )
        };
        if let Some(pool) = &self.rayon_pool {
            pool.install(|| with_current_rayon_pool(process))?;
        } else {
            process()?;
        }
        self.n_processed += i64::from(n);
        Ok(seqs)
    }

    /// Pass all SAM records for each single read to the sink in input order.
    pub fn align_single_into<F>(&mut self, reads: &[SingleRead<'_>], mut sink: F) -> Result<()>
    where
        F: FnMut(&str) -> Result<()>,
    {
        self.align_single_into_indexed(reads, |_, line| sink(line))
    }

    /// Like [`Self::align_single_into`], with the zero-based input read index.
    pub fn align_single_into_indexed<F>(
        &mut self,
        reads: &[SingleRead<'_>],
        mut sink: F,
    ) -> Result<()>
    where
        F: FnMut(usize, &str) -> Result<()>,
    {
        for (index, line) in self.align_single(reads)?.into_iter().enumerate() {
            sink(index, &line)?;
        }
        Ok(())
    }

    /// Write a complete single-end SAM file. For multiple batches, write
    /// [`Self::sam_header`] once and use [`Self::align_single_into`].
    pub fn write_sam_single(
        &mut self,
        reads: &[SingleRead<'_>],
        output: &dyn RunOutput,
    ) -> Result<()> {
        self.write_sam(Batch::Single(reads), output)
    }

    /// Pass the SAM records of every read to `sink`, in input order, once the batch is aligned.
    ///
    /// Not part of upstream.
    pub fn align_paired_into<F>(&mut self, pairs: &[PairedRead<'_>], mut sink: F) -> Result<()>
    where
        F: FnMut(&str) -> Result<()>,
    {
        self.align_paired_into_indexed(pairs, |_pair_index, line| sink(line))
    }

    /// Like [`Self::align_paired_into`], with the index of the pair, so that callers can keep
    /// metadata out of the read names.
    pub fn align_paired_into_indexed<F>(
        &mut self,
        pairs: &[PairedRead<'_>],
        mut sink: F,
    ) -> Result<()>
    where
        F: FnMut(usize, &str) -> Result<()>,
    {
        for (read_index, line) in self.align_paired(pairs)?.into_iter().enumerate() {
            sink(read_index / 2, &line)?;
        }
        Ok(())
    }

    /// Write a complete SAM file for one batch. For several batches, write
    /// [`Self::sam_header`] once and use [`Self::align_paired_into`].
    pub fn write_sam_paired(
        &mut self,
        pairs: &[PairedRead<'_>],
        output: &dyn RunOutput,
    ) -> Result<()> {
        self.write_sam(Batch::Paired(pairs), output)
    }

    fn write_sam(&mut self, batch: Batch<'_>, output: &dyn RunOutput) -> Result<()> {
        // Nothing is written if the options or the reads are unusable.
        let header = self.sam_header()?;
        let records = self.sam(batch)?;
        for line in header.lines() {
            output
                .stdout(format_args!("{line}"))
                .map_err(|e| Error::io("failed to write the SAM header", e))?;
        }
        // A read has one line for each of its records.
        for line in records.iter().flat_map(|records| records.lines()) {
            output
                .stdout(format_args!("{line}"))
                .map_err(|e| Error::io("failed to write a SAM record", e))?;
        }
        Ok(())
    }

    fn bns(&self) -> &bntseq_t {
        self.worker
            .fmi
            .as_ref()
            .and_then(|fmi| fmi.base.idx.bns.as_ref())
            .expect("loaded index")
    }
}

fn prepare_single(reads: &[SingleRead<'_>]) -> Result<Vec<bseq1_t>> {
    if reads.len() > i32::MAX as usize {
        return Err(Error::InvalidReads("too many reads in a batch".into()));
    }
    reads
        .iter()
        .enumerate()
        .map(|(i, read)| make_bseq(i as i32, read.name, read.seq, read.qual))
        .collect()
}

fn prepare_pairs(pairs: &[PairedRead<'_>]) -> Result<Vec<bseq1_t>> {
    if pairs.len() > i32::MAX as usize / 2 {
        return Err(Error::InvalidReads("too many reads in a batch".into()));
    }
    let mut seqs = Vec::with_capacity(pairs.len() * 2);
    for pair in pairs {
        for (seq, qual) in [(pair.r1, pair.q1), (pair.r2, pair.q2)] {
            seqs.push(make_bseq(seqs.len() as i32, pair.name, seq, qual)?);
        }
    }
    Ok(seqs)
}

/// User-approved deviation from CCC: construct translated `bseq1_t` records from in-memory
/// library inputs instead of the original FASTQ reader path.
fn make_bseq(id: i32, name: &str, seq: &[u8], qual: &[u8]) -> Result<bseq1_t> {
    if name.is_empty() || name.contains(|c: char| c.is_ascii_whitespace() || c.is_ascii_control()) {
        return Err(Error::InvalidReads(format!(
            "{name:?} cannot be used as a read name"
        )));
    }
    if !qual.is_empty() && seq.len() != qual.len() {
        return Err(Error::InvalidReads(format!(
            "read `{name}` has {} bases but {} qualities",
            seq.len(),
            qual.len()
        )));
    }
    let mut read = bseq1_t {
        id,
        name: Some(name.into()),
        ..Default::default()
    };
    read.set_read(seq, qual)?;
    Ok(read)
}

#[cfg(test)]
mod tests {
    use super::MemAligner;
    use super::MemAlignerBuilder;
    use super::{PairedRead, SingleRead};
    use crate::bwa_mem2::bntseq::bns_fasta2bntseq;
    use crate::bwa_mem2::bwamem::mem_pestat_t;
    use crate::bwa_mem2::fastmap::insert_stats;
    #[cfg(feature = "cli")]
    use crate::bwa_mem2::fastmap::main_mem;
    use crate::bwa_mem2::fmi_search::FMI_search;
    use crate::error::Error;
    use crate::output::{RunOutput, SharedWriterOutput};
    use rayon::ThreadPoolBuilder;
    use std::fs;
    use std::io::Cursor;
    #[cfg(feature = "cli")]
    use std::io::Write;
    use std::sync::Arc;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn builder_api_is_available() {
        let _builder: fn(&std::path::Path) -> MemAlignerBuilder<'_> = MemAligner::builder;
        let pool = Arc::new(
            ThreadPoolBuilder::new()
                .num_threads(1)
                .build()
                .expect("thread pool"),
        );
        let _builder = MemAligner::builder(std::path::Path::new("index"))
            .threads(1)
            .thread_pool(pool.clone());
        assert_eq!(pool.current_num_threads(), 1);
    }

    #[test]
    fn legacy_new_with_thread_pool_is_available() {
        let _ctor: fn(
            &std::path::Path,
            usize,
            Arc<rayon::ThreadPool>,
        ) -> super::Result<MemAligner> = MemAligner::new_with_thread_pool;
    }

    #[test]
    fn new_returns_err_for_missing_index_prefix() {
        let mut path = std::env::temp_dir();
        path.push(format!(
            "bwa_mem2_rs_missing_index_{}",
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .expect("clock")
                .as_nanos()
        ));
        let err = match MemAligner::new(&path, 1) {
            Ok(_) => panic!("missing index should return Err"),
            Err(err) => err,
        };
        assert!(matches!(err, Error::Io { .. }), "{err}");
    }

    #[test]
    fn output_capture_api_is_available() {
        let output = SharedWriterOutput::with_stream_labels(Vec::new());
        output.stdout(format_args!("@HD\tVN:1.6")).unwrap();
        output.stderr(format_args!("diagnostic")).unwrap();
        let text = String::from_utf8(output.into_inner().unwrap()).unwrap();
        assert_eq!(text, "[stdout] @HD\tVN:1.6\n[stderr] diagnostic\n");
    }

    #[test]
    fn builder_shared_pool_and_output_capture_write_sam() {
        let dir = unique_temp_dir("bwa_mem2_rs_mem_api");
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let prefix_str = prefix.to_str().expect("utf8 path");

        let reference = deterministic_reference(800);
        let fasta = format!(">chr1\n{reference}\n");
        let l_pac = bns_fasta2bntseq(Cursor::new(fasta.as_bytes()), prefix_str, 1).unwrap();
        assert_eq!(l_pac, 800);
        let mut fmi = FMI_search::ctor(prefix_str);
        fmi.build_index().unwrap();
        fmi.dtor();

        let pool = Arc::new(
            ThreadPoolBuilder::new()
                .num_threads(1)
                .build()
                .expect("thread pool"),
        );
        let mut aligner = MemAligner::builder(&prefix)
            .threads(1)
            .thread_pool(pool)
            .build()
            .expect("load generated index");
        {
            let opt = aligner.opt_mut();
            opt.min_seed_len = 2;
            opt.split_factor = 1.5;
            opt.split_width = 10;
            opt.max_mem_intv = 20;
            opt.min_chain_weight = 1;
            opt.T = 1;
        }
        let mut pairs = Vec::new();
        let qual = b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        let names: Vec<String> = (0..20).map(|i| format!("read-lib-{i}")).collect();
        for i in 0..20 {
            let start = 10 + i * 9;
            pairs.push(PairedRead {
                name: names[i].as_str(),
                r1: &reference.as_bytes()[start..start + 60],
                q1: qual,
                r2: &reference.as_bytes()[start + 140..start + 200],
                q2: qual,
            });
        }
        let output = SharedWriterOutput::with_stream_labels(Vec::new());

        aligner
            .write_sam_paired(&pairs, &output)
            .expect("write SAM");

        let text = String::from_utf8(output.into_inner().unwrap()).unwrap();
        assert!(text.contains("[stdout] @SQ\tSN:chr1\tLN:800"), "{text}");
        assert!(
            text.contains("[stdout] @PG\tID:bwa-mem2-rs\tPN:bwa-mem2-rs"),
            "{text}"
        );
        assert!(text.contains("[stdout] read-lib-0\t"), "{text}");
        assert!(text.contains("\tchr1\t"), "{text}");

        fs::remove_dir_all(dir).expect("remove temp dir");
    }

    #[test]
    fn in_memory_reference_matches_file_index() {
        let dir = unique_temp_dir("bwa_mem2_rs_memory_index");
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let prefix_str = prefix.to_str().expect("utf8 path");
        let reference = deterministic_reference(801);
        let fasta = format!(
            ">chr1 note\n{}NNRy{}\n>chr2\n{}\n",
            &reference[..400],
            &reference[400..],
            deterministic_reference(37)
        );

        bns_fasta2bntseq(fasta.as_bytes(), prefix_str, 1).unwrap();
        FMI_search::ctor(prefix_str).build_index().unwrap();
        let mut disk = MemAligner::new(&prefix, 1).expect("load generated index");
        let mut memory = MemAligner::from_fasta(fasta.as_bytes(), 1).expect("build in memory");

        assert_eq!(memory.sam_header().unwrap(), disk.sam_header().unwrap());
        assert_eq!(memory.worker.ref_string, disk.worker.ref_string);
        let bns = memory.bns();
        assert_eq!(bns.anns, disk.bns().anns);
        assert_eq!(bns.ambs, disk.bns().ambs);
        assert!(bns.fp_pac.is_none());
        let quality = [b'I'; 75];
        let pairs = [PairedRead {
            name: "pair",
            r1: &reference.as_bytes()[250..325],
            q1: &quality,
            r2: &reference.as_bytes()[410..485],
            q2: &quality,
        }];
        let alignments = memory
            .align_paired(&pairs)
            .expect("align with memory index");
        assert!(alignments.iter().any(|sam| sam.contains("\tchr1\t")));
        assert_eq!(
            alignments,
            disk.align_paired(&pairs).expect("align with file index")
        );
        drop(disk);
        fs::remove_dir_all(dir).expect("remove index files");
    }

    #[test]
    fn in_memory_reference_rejects_empty_fasta() {
        let result = MemAligner::from_fasta(b">empty\n".as_slice(), 1);
        assert!(matches!(result, Err(Error::InvalidReference(_))));
    }

    #[cfg(feature = "cli")]
    #[test]
    fn mem_aligner_matches_cli_for_paired_and_single_batches() {
        let dir = unique_temp_dir("bwa_mem2_rs_mem_api_parity");
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let prefix_str = prefix.to_str().expect("utf8 path");

        let reference = deterministic_reference(1000);
        let fasta = format!(">chr1\n{reference}\n");
        assert_eq!(
            bns_fasta2bntseq(Cursor::new(fasta.as_bytes()), prefix_str, 1).unwrap(),
            1000
        );
        let mut fmi = FMI_search::ctor(prefix_str);
        fmi.build_index().unwrap();
        fmi.dtor();

        let reads1 = dir.join("reads_1.fq");
        let reads2 = dir.join("reads_2.fq");
        let out = dir.join("stock.sam");
        let qual = b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        let names: Vec<String> = (0..12).map(|i| format!("read-parity-{i}")).collect();
        let mut pairs = Vec::new();
        {
            let mut fq1 = fs::File::create(&reads1).expect("create reads1");
            let mut fq2 = fs::File::create(&reads2).expect("create reads2");
            for i in 0..names.len() {
                let start = 20 + i * 13;
                let r1 = &reference.as_bytes()[start..start + 60];
                let r2 = &reference.as_bytes()[start + 180..start + 240];
                writeln!(
                    fq1,
                    "@{}\n{}\n+\n{}",
                    names[i],
                    std::str::from_utf8(r1).expect("r1 utf8"),
                    std::str::from_utf8(qual).expect("qual utf8")
                )
                .expect("write reads1");
                writeln!(
                    fq2,
                    "@{}\n{}\n+\n{}",
                    names[i],
                    std::str::from_utf8(r2).expect("r2 utf8"),
                    std::str::from_utf8(qual).expect("qual utf8")
                )
                .expect("write reads2");
                pairs.push(PairedRead {
                    name: names[i].as_str(),
                    r1,
                    q1: qual,
                    r2,
                    q2: qual,
                });
            }
        }

        let argv = vec![
            "mem".to_string(),
            "-o".to_string(),
            out.to_str().expect("utf8").to_string(),
            "-x".to_string(),
            "intractg".to_string(),
            "-t".to_string(),
            "1".to_string(),
            "-k".to_string(),
            "2".to_string(),
            "-W".to_string(),
            "1".to_string(),
            "-T".to_string(),
            "1".to_string(),
            prefix_str.to_string(),
            reads1.to_str().expect("utf8").to_string(),
            reads2.to_str().expect("utf8").to_string(),
        ];
        assert_eq!(main_mem(&argv), 0);
        let stock_body = fs::read_to_string(&out)
            .expect("read stock sam")
            .lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| line.to_string())
            .collect::<Vec<_>>();

        let mut aligner =
            MemAligner::from_fasta(fasta.as_bytes(), 1).expect("build index in memory");
        aligner.set_intra_contig_preset();
        assert_eq!(aligner.batch_bases(), 10_000_000);
        {
            let opt = aligner.opt_mut();
            opt.min_seed_len = 2;
            opt.min_chain_weight = 1;
            opt.T = 1;
        }
        let embedded_body = aligner
            .align_paired(&pairs)
            .expect("align pairs")
            .into_iter()
            .map(|line| line.trim_end_matches('\n').to_owned())
            .collect::<Vec<_>>();

        assert_eq!(embedded_body, stock_body);

        // Run the same first mates as independent reads with the same CLI options.
        assert_eq!(main_mem(&argv[..argv.len() - 1]), 0);
        let stock_single: String = fs::read_to_string(&out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('@'))
            .map(|line| format!("{line}\n"))
            .collect();
        let reads: Vec<_> = pairs
            .iter()
            .map(|p| SingleRead {
                name: p.name,
                seq: p.r1,
                qual: p.q1,
            })
            .collect();
        assert_eq!(aligner.align_single(&reads).unwrap().concat(), stock_single);
        fs::remove_dir_all(dir).expect("remove temp dir");
    }

    fn unique_temp_dir(prefix: &str) -> std::path::PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("system time")
            .as_nanos();
        // The clock can be too coarse to tell tests apart that run at the same time.
        let thread = std::thread::current().id();
        std::env::temp_dir().join(format!(
            "{prefix}_{}_{nanos}_{thread:?}",
            std::process::id()
        ))
    }

    #[test]
    fn typed_alignments_match_sam_core_fields() {
        let reference = deterministic_reference(1200);
        let fasta = format!(">chr1\n{reference}\n");
        let fasta = fasta.as_bytes();
        let mut sam_aligner = MemAligner::from_fasta(fasta, 1).unwrap();
        let mut typed_aligner = MemAligner::from_fasta(fasta, 1).unwrap();
        let reverse: Vec<_> = reference.as_bytes()[310..390]
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let quality: Vec<_> = (0..80).map(|i| 33 + i % 45).collect();
        let pairs = [
            PairedRead {
                name: "mapped",
                r1: &reference.as_bytes()[100..180],
                r2: &reverse,
                q1: &quality,
                q2: &quality,
            },
            PairedRead {
                name: "mate-unmapped",
                r1: &reference.as_bytes()[100..180],
                r2: &[b'N'; 80],
                q1: &quality,
                q2: &quality,
            },
        ];
        let sam = sam_aligner.align_paired(&pairs).unwrap();
        let typed = typed_aligner.align_paired_records(&pairs).unwrap();
        assert_eq!(typed.len(), sam.len());
        let mut bases = Vec::new();
        let mut qualities = Vec::new();
        let mut flags_seen = 0;
        for (read, text) in typed.iter().zip(sam) {
            assert_eq!(read.alignments().len(), text.lines().count());
            for (record, line) in read.alignments().iter().zip(text.lines()) {
                let fields: Vec<_> = line.split('\t').collect();
                assert_eq!(read.name(), fields[0]);
                assert_eq!(record.flags, fields[1].parse::<u16>().unwrap());
                flags_seen |= record.flags;
                assert_eq!(record.reference, (fields[2] == "chr1").then_some(0));
                assert_eq!(record.start, fields[3].parse::<usize>().unwrap());
                assert_eq!(record.mapq, fields[4].parse::<u32>().unwrap());
                let cigar = record
                    .cigar
                    .iter()
                    .map(|&word| {
                        format!(
                            "{}{}",
                            word >> 4,
                            char::from(b"MIDSH"[(word & 15) as usize])
                        )
                    })
                    .collect::<String>();
                assert_eq!(if cigar.is_empty() { "*" } else { &cigar }, fields[5]);
                assert_eq!(
                    record.mate_reference,
                    matches!(fields[6], "=" | "chr1").then_some(0)
                );
                assert_eq!(record.mate_start, fields[7].parse::<usize>().unwrap());
                assert_eq!(record.template_length, fields[8].parse::<i32>().unwrap());
                read.write_read(record, &mut bases, &mut qualities);
                assert_eq!(
                    if bases.is_empty() {
                        b"*".as_slice()
                    } else {
                        bases.as_slice()
                    },
                    fields[9].as_bytes()
                );
                assert_eq!(
                    qualities,
                    fields[10]
                        .bytes()
                        .filter(|_| fields[10] != "*")
                        .map(|q| q - 33)
                        .collect::<Vec<_>>()
                );
            }
        }
        assert_eq!(
            flags_seen & 0x14,
            0x14,
            "expected reverse and unmapped test hits"
        );
    }

    fn deterministic_reference(len: usize) -> String {
        const BASES: &[u8; 4] = b"ACGT";
        let mut out = String::with_capacity(len);
        let mut state = 0x1357_2468_u32;
        for _ in 0..len {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            out.push(BASES[((state >> 29) & 3) as usize] as char);
        }
        out
    }

    fn small_aligner() -> (String, MemAligner) {
        let reference = deterministic_reference(5000);
        let fasta = format!(">chr1\n{reference}\n");
        let aligner = MemAligner::from_fasta(fasta.as_bytes(), 1).unwrap();
        (reference, aligner)
    }

    #[test]
    fn single_outputs_match_across_modes_and_formats() {
        let (reference, mut aligner) = small_aligner();
        let forward = &reference.as_bytes()[700..800];
        let reverse = reverse_complement(&reference.as_bytes()[900..1000]);
        let qual = &[b'I'; 100];
        let reads = [
            SingleRead {
                name: "same",
                seq: forward,
                qual,
            },
            SingleRead {
                name: "same",
                seq: &reverse,
                qual,
            },
            SingleRead {
                name: "unmapped",
                seq: &[b'N'; 100],
                qual,
            },
        ];
        aligner.set_insert_size(Some((300., 20.))).unwrap();
        aligner.opt_mut().flag |= super::MEM_F_PE | super::MEM_F_SMARTPE;
        let sam = aligner.align_single(&reads).unwrap();
        assert_eq!(sam.len(), 3);
        assert!(sam[0].starts_with("same\t0\tchr1\t701\t"));
        assert!(sam[1].starts_with("same\t16\tchr1\t901\t"));
        assert!(sam[2].starts_with("unmapped\t4\t*\t0\t"));
        aligner.opt_mut().flag = 0;
        let paired = aligner
            .align_paired(&[pair("p", forward, &reverse, qual)])
            .unwrap();
        assert_eq!(fields(&paired[0]).0, 99);
        assert_eq!(fields(&paired[1]).0, 147);
        let records = aligner.align_single_records(&reads).unwrap();
        assert_eq!(records.len(), reads.len());
        for (i, record) in records.iter().enumerate() {
            assert_eq!(record.name(), reads[i].name);
            let hit = &record.alignments()[0];
            let (flags, start, mapq, _) = fields(&sam[i]);
            assert_eq!((hit.flags, hit.start, hit.mapq), (flags, start, mapq));
            assert_eq!(hit.mate_reference, None);
        }
        let mut indexed = Vec::new();
        aligner
            .align_single_into_indexed(&reads, |i, line| {
                indexed.push((i, line.to_owned()));
                Ok(())
            })
            .unwrap();
        assert_eq!(indexed, sam.iter().cloned().enumerate().collect::<Vec<_>>());
        let mut lines = String::new();
        aligner
            .align_single_into(&reads[..1], |line| {
                lines.push_str(line);
                Ok(())
            })
            .unwrap();
        assert_eq!(lines, sam[0]);
        let output = SharedWriterOutput::new(Vec::new());
        aligner.write_sam_single(&reads, &output).unwrap();
        assert_eq!(
            output.into_inner().unwrap(),
            (aligner.sam_header().unwrap() + &sam.concat()).as_bytes()
        );
    }

    #[test]
    fn reads_may_lack_qualities() {
        let (reference, mut aligner) = small_aligner();
        let seq = &reference.as_bytes()[700..800];
        let read = |qual| SingleRead {
            name: "r",
            seq,
            qual,
        };
        let with = aligner.align_single(&[read(&[b'I'; 100])]).unwrap();
        let without = aligner.align_single(&[read(b"")]).unwrap();
        assert_eq!(without[0], with[0].replace(&"I".repeat(100), "*"));
        let hits = aligner.align_single_records(&[read(b"")]).unwrap();
        let (mut bases, mut qualities) = (Vec::new(), Vec::new());
        hits[0].write_read(&hits[0].alignments()[0], &mut bases, &mut qualities);
        assert_eq!(bases, seq);
        assert!(qualities.is_empty());
    }

    #[test]
    fn single_batches_validate_before_output() {
        let (_, mut aligner) = small_aligner();
        assert!(aligner.align_single(&[]).unwrap().is_empty());
        assert!(aligner.align_single_records(&[]).unwrap().is_empty());
        let bad = [SingleRead {
            name: "r",
            seq: b"AC",
            qual: b"I",
        }];
        let output = SharedWriterOutput::new(Vec::new());
        assert!(matches!(
            aligner.write_sam_single(&bad, &output),
            Err(Error::InvalidReads(_))
        ));
        assert!(output.into_inner().unwrap().is_empty());
        assert!(aligner.align_single_records(&bad).is_err());
    }

    fn pair<'a>(name: &'a str, r1: &'a [u8], r2: &'a [u8], q: &'a [u8]) -> PairedRead<'a> {
        PairedRead {
            name,
            r1,
            q1: &q[..r1.len()],
            r2,
            q2: &q[..r2.len()],
        }
    }

    /// Upstream leaves such a batch unmapped.
    #[test]
    fn a_batch_with_a_single_seed_is_aligned() {
        let (reference, mut aligner) = small_aligner();
        let read = &reference.as_bytes()[700..800];
        let sam = aligner
            .align_paired(&[pair("r", read, &[b'N'; 100], &[b'I'; 100])])
            .unwrap();
        assert!(
            sam[0].starts_with("r\t73\tchr1\t701\t60\t100M\t"),
            "{sam:?}"
        );
    }

    /// Upstream computes the band in 8 bits, where it can become too narrow for the gap.
    #[test]
    fn gaps_near_contig_ends_are_found_with_high_match_scores() {
        let (reference, mut aligner) = small_aligner();
        let reference = reference.as_bytes();
        let opt = aligner.opt_mut();
        (opt.a, opt.b, opt.T) = (3, 12, 90);
        (opt.o_del, opt.o_ins, opt.e_del, opt.e_ins) = (18, 18, 3, 3);
        (opt.pen_clip5, opt.pen_clip3, opt.zdrop) = (15, 15, 300);
        for junk in 60..90 {
            let mut read: Vec<u8> = reference[3000..3000 + junk].to_vec();
            read.reverse();
            read.extend_from_slice(&reference[..14]);
            read.extend_from_slice(&reference[16..42]);
            let qual = vec![b'I'; read.len()];
            let sam = aligner
                .align_paired(&[pair("r", &read, &[b'N'; 50], &qual)])
                .unwrap();
            assert!(sam[0].contains("M2D"), "{junk}: {}", sam[0]);
        }
    }

    /// Upstream limits the band by the costs of both kinds of gaps.
    #[test]
    fn long_deletions_are_found_if_insertions_cost_more() {
        let (reference, mut aligner) = small_aligner();
        let reference = reference.as_bytes();
        aligner.opt_mut().e_ins = 5;
        let read = [&reference[1000..1090], &reference[1115..1175]].concat();
        let sam = aligner
            .align_paired(&[pair("r", &read, &[b'N'; 50], &[b'I'; 150])])
            .unwrap();
        assert!(sam[0].contains("\t90M25D60M\t"), "{sam:?}");
    }

    #[test]
    fn a_given_insert_size_pairs_small_batches() {
        let (reference, mut aligner) = small_aligner();
        let reference = reference.as_bytes();
        let mate: Vec<u8> = (reference[900..1000].iter().rev())
            .map(|&b| b"TGCA"[b"ACGT".iter().position(|&x| x == b).unwrap()])
            .collect();
        let pairs = [pair("r", &reference[700..800], &mate, &[b'I'; 100])];
        assert!(aligner.align_paired(&pairs).unwrap()[0].starts_with("r\t97\t"));
        aligner.set_insert_size(Some((300.0, 30.0))).unwrap();
        assert!(aligner.align_paired(&pairs).unwrap()[0].starts_with("r\t99\t"));
        let records = aligner.align_paired_records(&pairs).unwrap();
        assert_eq!(records[1].alignments()[0].flags, 147);
        aligner.set_insert_size(None).unwrap();
        assert!(aligner.align_paired(&pairs).unwrap()[0].starts_with("r\t97\t"));
        for bad in [
            (0.0, 1.0),
            (300.0, -1.0),
            (f64::NAN, 1.0),
            (300.0, f64::INFINITY),
        ] {
            assert!(aligner.set_insert_size(Some(bad)).is_err());
        }

        // An empty read has no empty column, and the header has the read group.
        let sam = aligner
            .align_paired(&[pair("r", b"", &mate, &[b'I'; 100])])
            .unwrap();
        assert_eq!(sam[0].split('\t').nth(9), Some("*"), "{sam:?}");
        aligner.opt_mut().rg_id = "g1".into();
        assert!(aligner.sam_header().unwrap().contains("\n@RG\tID:g1\n"));
        aligner.opt_mut().rg_id = "g1\n@CO\tx".into();
        assert!(aligner.sam_header().is_err());
        aligner.opt_mut().rg_id.clear();
        let output = SharedWriterOutput::new(Vec::new());
        let bad = [pair("a b", &mate, &mate, &[b'I'; 100])];
        assert!(aligner.write_sam_paired(&bad, &output).is_err());
        assert!(output.into_inner().unwrap().is_empty());
    }

    /// Upstream aligns such a mate with a band that is too narrow.
    #[test]
    fn a_rescued_mate_keeps_an_insertion_and_a_deletion() {
        let (reference, mut aligner) = small_aligner();
        let reference = reference.as_bytes();
        let other = |b: u8| b"CATG"[b"ACGT".iter().position(|&x| x == b).unwrap()];
        // a mismatch every 18 bases, so that there is no seed
        let mut mate = reference[950..1100].to_vec();
        for base in mate.iter_mut().skip(9).step_by(18) {
            *base = other(*base);
        }
        mate.drain(92..100);
        let inserted: Vec<u8> = mate[50..58].iter().map(|&b| other(b)).collect();
        mate.splice(50..50, inserted);
        mate.reverse();
        for base in &mut mate {
            *base = b"TGCA"[b"ACGT".iter().position(|x| x == base).unwrap()];
        }
        aligner.set_insert_size(Some((400.0, 50.0))).unwrap();
        let sam = aligner
            .align_paired(&[pair("r", &reference[700..850], &mate, &[b'I'; 150])])
            .unwrap();
        let cigar = sam[1].split('\t').nth(5).unwrap();
        assert!(cigar.contains("8I") && cigar.contains("8D"), "{sam:?}");
    }

    /// Upstream limits the band of the final alignment too much for a high clipping penalty.
    #[test]
    fn a_deletion_and_an_insertion_are_kept_with_a_high_clipping_penalty() {
        let (reference, mut aligner) = small_aligner();
        let reference = reference.as_bytes();
        let mut read = reference[1000..1060].to_vec();
        read.extend(reverse_complement(&reference[4000..4075]));
        read.extend(&reference[1060..1165]);
        read.extend(&reference[1240..1300]);
        aligner.opt_mut().pen_clip5 = 30;
        aligner.opt_mut().pen_clip3 = 30;
        let sam = aligner
            .align_paired(&[pair("r", &read, &[b'N'; 100], &[b'I'; 300])])
            .unwrap();
        // The gaps can move by some bases.
        let cigar = fields(&sam[0]).3;
        assert!(cigar.contains("M75I") && cigar.contains("M75D"), "{sam:?}");
    }

    fn reverse_complement(seq: &[u8]) -> Vec<u8> {
        let complement = |b: &u8| b"TGCA"[b"ACGT".iter().position(|x| x == b).unwrap()];
        seq.iter().rev().map(complement).collect()
    }

    /// A mismatch every 18 bases, so that there is no seed and the mate has to be rescued.
    fn without_seeds(seq: &[u8]) -> Vec<u8> {
        let mut seq = seq.to_vec();
        for base in seq.iter_mut().skip(9).step_by(18) {
            *base = b"CATG"[b"ACGT".iter().position(|x| x == base).unwrap()];
        }
        seq
    }

    fn fields(sam: &str) -> (u16, usize, u32, String) {
        let f: Vec<&str> = sam.split('\t').collect();
        (
            f[1].parse().unwrap(),
            f[3].parse().unwrap(),
            f[4].parse().unwrap(),
            f[5].into(),
        )
    }

    /// Upstream gives up if the middle of the search window is past the end of the contig.
    #[test]
    fn mates_are_rescued_at_the_ends_of_contigs() {
        let reference = deterministic_reference(5000);
        let (one, two) = reference.split_at(2000);
        let fasta = format!(">one\n{one}\n>two\n{two}\n");
        let mut aligner = MemAligner::from_fasta(fasta.as_bytes(), 1).unwrap();
        aligner.set_insert_size(Some((600.0, 100.0))).unwrap();
        let contigs = [(one.as_bytes(), 1700), (two.as_bytes(), 0)];
        for (contig, start) in contigs {
            // The fragment has 300 bases. The mate next to the end of the contig has no seed.
            let read1 = &contig[start..start + 150];
            let read2 = reverse_complement(&contig[start + 150..start + 300]);
            let pairs = if start > 0 {
                [read1.to_vec(), without_seeds(&read2)]
            } else {
                [without_seeds(read1), read2]
            };
            let sam = aligner
                .align_paired(&[pair("r", &pairs[0], &pairs[1], &[b'I'; 150])])
                .unwrap();
            assert_eq!(fields(&sam[0]).1, start + 1, "{sam:?}");
            assert_eq!(fields(&sam[1]).1, start + 151, "{sam:?}");
            assert_eq!(fields(&sam[1]).3, "150M", "{sam:?}");
        }
    }

    /// Upstream pairs only the fragments of one strand, and searches for read 1 on the wrong side.
    #[test]
    fn mates_on_the_same_strand_are_paired_and_rescued() {
        let (reference, mut aligner) = small_aligner();
        let reference = reference.as_bytes();
        let quality = [b'I'; 100];
        // the first read of the fragment, the second one and the fragment on the other strand
        let fragments: Vec<[Vec<u8>; 4]> = (0..40)
            .map(|i| {
                let at = 200 + 100 * i;
                let end = at + 280 + i % 10 * 5;
                let first = reference[at..at + 100].to_vec();
                let last = reference[end - 100..end].to_vec();
                let reverse = [reverse_complement(&last), reverse_complement(&first)];
                let [reverse_first, reverse_last] = reverse;
                [first, last, reverse_first, reverse_last]
            })
            .collect();
        for swap in [false, true] {
            // FF if read 1 comes first, else RR
            let order = |a: &Vec<u8>, b: &Vec<u8>| {
                if swap {
                    [b.clone(), a.clone()]
                } else {
                    [a.clone(), b.clone()]
                }
            };
            let mut reads: Vec<[Vec<u8>; 2]> = Vec::new();
            for (i, [a, b, c, d]) in fragments.iter().enumerate() {
                reads.push(order(a, b));
                reads.push(order(c, d));
                if i % 10 == 0 {
                    reads.push(order(&without_seeds(a), b));
                    reads.push(order(a, &without_seeds(b)));
                    reads.push(order(&without_seeds(c), d));
                    reads.push(order(c, &without_seeds(d)));
                }
            }
            let pairs: Vec<_> = (reads.iter())
                .map(|[r1, r2]| pair("r", r1, r2, &quality))
                .collect();
            for sam in aligner.align_paired(&pairs).unwrap() {
                let (flag, _, _, cigar) = fields(&sam);
                assert_eq!(flag & 0xf, 3, "{sam}");
                // The last base can be a mismatch.
                assert!(
                    ["100M", "99M1S", "1S99M"].contains(&cigar.as_str()),
                    "{sam}"
                );
            }
        }
    }

    /// The other mate tells which copy of a repeat is right, on both strands.
    #[test]
    fn mates_on_the_same_strand_resolve_repeats() {
        let mut reference = deterministic_reference(5000);
        let copy = reference[1000..1100].to_string();
        reference.replace_range(3000..3100, &copy);
        let fasta = format!(">chr1\n{reference}\n");
        let mut aligner = MemAligner::from_fasta(fasta.as_bytes(), 1).unwrap();
        let mut sizes = [mem_pestat_t::default(); 4];
        for size in &mut sizes {
            size.failed = 1;
        }
        let reference = reference.as_bytes();
        let unique = &reference[3180..3280];
        let forward = [copy.as_bytes().to_vec(), unique.to_vec()];
        let reverse = [&forward[1], &forward[0]].map(|read| reverse_complement(read));
        sizes[0] = insert_stats(180.0, 20.0);
        aligner.insert_size = Some(sizes);
        for ([read1, read2], repeat) in [(forward, 0), (reverse, 1)] {
            // The number of the read decides between equal hits if the mate does not.
            for _ in 0..10 {
                let sam = aligner
                    .align_paired(&[pair("r", &read1, &read2, &[b'I'; 100])])
                    .unwrap();
                let (flag, start, quality, _) = fields(&sam[repeat]);
                assert_eq!((flag & 0xf, start), (3, 3001), "{sam:?}");
                assert!(quality > 0, "{sam:?}");
            }
        }
    }

    /// An aligner for `chr` and the ALT contig `alt`.
    fn alt_aligner(chr: &str, alt: &str) -> MemAligner {
        let fasta = format!(">chr\n{chr}\n>alt\n{alt}\n");
        let mut aligner = MemAligner::from_fasta(fasta.as_bytes(), 1).unwrap();
        let fmi = aligner.worker.fmi.as_mut().unwrap();
        fmi.base.idx.bns.as_mut().unwrap().anns[1].is_alt = 1;
        aligner
    }

    /// Upstream counts the suboptimal hits twice if there is also a hit on an ALT contig.
    #[test]
    fn an_alt_hit_does_not_change_the_mapping_quality() {
        let mut chr = deterministic_reference(3000);
        let read = chr[1000..1100].to_string();
        let mut copy = read.clone();
        let other = if &read[50..51] == "A" { "C" } else { "A" };
        copy.replace_range(50..51, other);
        chr.replace_range(2000..2100, &copy);
        let unrelated = reverse_complement(&deterministic_reference(9000).as_bytes()[8000..8500]);
        let unrelated = String::from_utf8(unrelated).unwrap();
        let mut with_copy = unrelated.clone();
        with_copy.replace_range(200..300, &read);
        let quality = |alt: &str| {
            let reads = [pair("r", read.as_bytes(), &[b'N'; 100], &[b'I'; 100])];
            let sam = alt_aligner(&chr, alt).align_paired(&reads).unwrap();
            let (_, start, quality, _) = fields(&sam[0]);
            assert_eq!(start, 1001, "{sam:?}");
            quality
        };
        let expected = quality(&unrelated);
        assert!((1..60).contains(&expected), "{expected}");
        assert_eq!(quality(&with_copy), expected);
    }

    /// Upstream drops the weaker copy if a better one is on an ALT contig.
    #[test]
    fn an_alt_hit_does_not_hide_a_weaker_copy() {
        let mut chr = deterministic_reference(3000);
        let read = chr[1000..1100].to_string();
        let other = |base: &str| if base == "A" { "C" } else { "A" };
        let mut weaker = read.clone();
        for at in (48..100).step_by(12) {
            weaker.replace_range(at..at + 1, other(&read[at..at + 1]));
        }
        chr.replace_range(2000..2100, &weaker);
        let unrelated = reverse_complement(&deterministic_reference(9000).as_bytes()[8000..8500]);
        let unrelated = String::from_utf8(unrelated).unwrap();
        let mut with_copy = unrelated.clone();
        with_copy.replace_range(200..300, &read);
        with_copy.replace_range(205..206, other(&read[5..6]));
        let align = |alt: &str| {
            let reads = [pair("r", read.as_bytes(), &[b'N'; 100], &[b'I'; 100])];
            let sam = alt_aligner(&chr, alt).align_paired(&reads).unwrap();
            let suboptimal = sam[0].split_once("XS:i:").unwrap().1;
            let suboptimal = suboptimal.split(['\t', '\n']).next().unwrap().to_string();
            (fields(&sam[0]), suboptimal)
        };
        let expected = align(&unrelated);
        assert_ne!(expected.1, "0");
        assert_eq!(align(&with_copy), expected);
    }

    /// Upstream only searches next to the hits on the ALT contig, which are much better here.
    #[test]
    fn mates_are_rescued_next_to_hits_on_the_primary_assembly() {
        let chr = deterministic_reference(5000);
        let mut region = chr.as_bytes()[1000..1300].to_vec();
        for at in (10..30).step_by(4) {
            region[at] = if region[at] == b'A' { b'C' } else { b'A' };
        }
        let last = without_seeds(&region[200..]);
        region.splice(200.., last);
        let flank = String::from_utf8(reverse_complement(&chr.as_bytes()[4500..5000])).unwrap();
        let alt = format!("{flank}{}{flank}", std::str::from_utf8(&region).unwrap());
        let mut aligner = alt_aligner(&chr, &alt);
        aligner.set_insert_size(Some((300.0, 30.0))).unwrap();
        let read2 = reverse_complement(&region[200..]);
        let sam = aligner
            .align_paired(&[pair("r", &region[..100], &read2, &[b'I'; 100])])
            .unwrap();
        assert!(sam[0].starts_with("r\t99\tchr\t"), "{sam:?}");
        assert!(sam[1].starts_with("r\t147\tchr\t"), "{sam:?}");
    }

    /// Upstream reports the weak hits on the primary assembly if they are at a proper distance.
    #[test]
    fn weak_hits_do_not_replace_good_ones_on_an_alt_contig() {
        let bases = deterministic_reference(8000);
        let (chr, alt) = bases.split_at(5000);
        // The contig has 21 bases of each mate, which score less than `-T`.
        let mut chr = chr.to_string();
        chr.replace_range(2030..2051, &alt[1030..1051]);
        chr.replace_range(2240..2261, &alt[1240..1261]);
        let mut aligner = alt_aligner(&chr, alt);
        aligner.set_insert_size(Some((300.0, 30.0))).unwrap();
        let read2 = reverse_complement(&alt.as_bytes()[1200..1300]);
        let sam = aligner
            .align_paired(&[pair("r", &alt.as_bytes()[1000..1100], &read2, &[b'I'; 100])])
            .unwrap();
        assert!(sam[0].starts_with("r\t99\talt\t1001\t"), "{sam:?}");
        assert!(sam[1].starts_with("r\t147\talt\t1201\t"), "{sam:?}");
    }

    #[test]
    fn each_record_is_written_as_a_line_of_its_own() {
        let reference = deterministic_reference(5000);
        let mut aligner =
            MemAligner::from_fasta(format!(">chr\n{reference}\n").as_bytes(), 1).unwrap();
        let split = format!("{}{}", &reference[1000..1080], &reference[3000..3070]);
        let mate = reverse_complement(&reference.as_bytes()[1150..1300]);
        let output = SharedWriterOutput::with_stream_labels(Vec::new());
        aligner
            .write_sam_paired(&[pair("r", split.as_bytes(), &mate, &[b'I'; 150])], &output)
            .unwrap();
        let text = String::from_utf8(output.into_inner().unwrap()).unwrap();
        assert_eq!(text.lines().filter(|l| l.contains("\tSA:Z:")).count(), 2);
        assert!(text.lines().all(|l| l.starts_with("[stdout] ")), "{text}");
    }

    /// Upstream only considers the first ALT hit of a paired read.
    #[test]
    fn split_hits_on_alt_contigs_are_reported_for_pairs() {
        let chr = deterministic_reference(5000);
        let other = String::from_utf8(reverse_complement(
            &deterministic_reference(9000).as_bytes()[7000..9000],
        ))
        .unwrap();
        // a copy of a part of `chr`, and a part that only the ALT contig has
        let alt = format!("{}{}{}", &other[..500], &chr[1000..1200], &other[500..]);
        let read1 = format!("{}{}", &chr[1000..1080], &alt[1500..1570]);
        let read2 = reverse_complement(&chr.as_bytes()[1150..1300]);
        let mut aligner = alt_aligner(&chr, &alt);
        aligner.set_insert_size(Some((300.0, 30.0))).unwrap();
        let reads = [pair("r", read1.as_bytes(), &read2, &[b'I'; 150])];
        let sam = aligner.align_paired(&reads).unwrap();
        // The base before the second part happens to be the same as in the read.
        assert!(sam[0].contains("\talt\t1500\t"), "{sam:?}");
        assert!(sam[0].contains("SA:Z:alt,1500,"), "{sam:?}");
    }

    /// Upstream takes the hit at the start of the next contig for the mate.
    #[test]
    fn a_hit_on_the_next_contig_does_not_prevent_a_rescue() {
        let reference = deterministic_reference(6000);
        let (one, two) = reference.split_at(3000);
        let mate = without_seeds(&one.as_bytes()[2800..2900]);
        let two = format!("{}{two}", std::str::from_utf8(&mate).unwrap());
        let fasta = format!(">one\n{one}\n>two\n{two}\n");
        let mut aligner = MemAligner::from_fasta(fasta.as_bytes(), 1).unwrap();
        aligner.set_insert_size(Some((400.0, 50.0))).unwrap();
        let read1 = &one.as_bytes()[2600..2700];
        let read2 = reverse_complement(&mate);
        let sam = aligner
            .align_paired(&[pair("r", read1, &read2, &[b'I'; 100])])
            .unwrap();
        assert!(!sam[1].contains("XS:i:0"), "{sam:?}");
    }

    /// Upstream still writes flag 0x800 for the ALT hits of pairs.
    #[test]
    fn alt_hits_of_pairs_are_secondary_if_split_hits_are() {
        let chr = deterministic_reference(5000);
        let reverse = String::from_utf8(reverse_complement(&chr.as_bytes()[4500..5000])).unwrap();
        // The fragment is from the ALT contig. Its copy on `chr` has a mismatch in read 1.
        let mut alt = format!("{reverse}{}{reverse}", &chr[1000..1300]);
        let base = if &alt[550..551] == "A" { "C" } else { "A" };
        alt.replace_range(550..551, base);
        let mut aligner = alt_aligner(&chr, &alt);
        aligner.set_insert_size(Some((300.0, 30.0))).unwrap();
        aligner.opt_mut().flag |= crate::mem_api::MEM_F_NO_MULTI;
        let read1 = &alt.as_bytes()[500..600];
        let read2 = reverse_complement(&alt.as_bytes()[700..800]);
        let sam = aligner
            .align_paired(&[pair("r", read1, &read2, &[b'I'; 100])])
            .unwrap()
            .concat();
        let flags: Vec<u16> = sam.lines().map(|line| fields(line).0).collect();
        assert!(flags.iter().any(|flag| flag & 0x100 != 0), "{sam}");
        assert!(flags.iter().all(|flag| flag & 0x800 == 0), "{sam}");
    }

    /// Upstream computes flag 0x2 from the hit on the primary assembly, which is not reported.
    #[test]
    fn pairs_on_alt_contigs_are_proper() {
        let both = deterministic_reference(9000);
        let (chr, alt) = both.split_at(5000);
        let read1 = &alt.as_bytes()[1000..1100];
        let read2 = reverse_complement(&alt.as_bytes()[1200..1300]);
        let mut chr = chr.to_string();
        chr.replace_range(3000..3024, &alt[1030..1054]);
        let mut aligner = alt_aligner(&chr, alt);
        aligner.set_insert_size(Some((300.0, 30.0))).unwrap();
        let sam = aligner
            .align_paired(&[pair("r", read1, &read2, &[b'I'; 100])])
            .unwrap();
        assert_eq!(fields(&sam[0]).0, 99, "{sam:?}");
        assert_eq!(fields(&sam[1]).0, 147, "{sam:?}");
    }

    #[test]
    fn unusable_reads_are_errors() {
        let (reference, mut aligner) = small_aligner();
        let read = &reference.as_bytes()[700..800];
        let good = [b'I'; 100];
        for name in ["", "a b", "a\tb", "a\nb", "a\0"] {
            let result = aligner.align_paired(&[pair(name, read, read, &good)]);
            assert!(matches!(result, Err(Error::InvalidReads(_))), "{name:?}");
        }
        for byte in [b'\n', b' ', 0x7f, 0xc3] {
            let mut qual = good;
            qual[50] = byte;
            assert!(aligner
                .align_paired(&[pair("r", read, read, &qual)])
                .is_err());
        }
        let mut short = pair("r", read, read, &good);
        short.q1 = &good[..99];
        assert!(aligner.align_paired(&[short]).is_err());
        let long = vec![b'A'; 40_000];
        assert!(aligner
            .align_paired(&[pair("r", &long, read, &long)])
            .is_err());

        // Odd reads are fine, and the aligner is still usable.
        let odd: [&[u8]; 5] = [b"", b"A", &[b'N'; 100], &[0xff; 100], &[1; 100]];
        for r1 in odd {
            for r2 in odd {
                let sam = aligner.align_paired(&[pair("r", r1, r2, &good)]).unwrap();
                assert!(sam
                    .iter()
                    .all(|line| line.split('\t').count() >= 11 && line.ends_with('\n')));
            }
        }
        let sam = aligner
            .align_paired(&[pair("r", read, read, &good)])
            .unwrap();
        assert!(sam[0].contains("\tchr1\t701\t"));
    }

    #[test]
    fn unusable_options_are_errors() {
        type Change = fn(&mut super::mem_opt_t);
        let changes: [Change; 14] = [
            |o| o.a = 0,
            |o| o.a = 128,
            |o| o.b = -1,
            |o| o.o_del = -1,
            |o| o.e_ins = 0,
            |o| o.w = -1,
            |o| o.w = i32::MAX,
            |o| o.max_occ = i32::MAX,
            |o| o.min_seed_len = 0,
            |o| o.split_factor = f32::NAN,
            |o| o.n_threads = 0,
            |o| o.chunk_size = 0,
            |o| o.max_mem_intv = u64::MAX,
            |o| o.rg_id = "a\tb".into(),
        ];
        let (reference, mut aligner) = small_aligner();
        let read = &reference.as_bytes()[700..800];
        let pairs = [pair("r", read, read, &[b'I'; 100])];
        let good = aligner.opt().clone();
        for (i, change) in changes.iter().enumerate() {
            change(aligner.opt_mut());
            let result = aligner.align_paired(&pairs);
            assert!(matches!(result, Err(Error::InvalidOption(_))), "{i}");
            assert!(aligner.align_paired_records(&pairs).is_err(), "{i}");
            *aligner.opt_mut() = good.clone();
        }
        aligner.align_paired(&pairs).unwrap();
    }

    #[test]
    fn read_groups_belong_to_their_aligner() {
        let (reference, mut one) = small_aligner();
        let (_, mut two) = small_aligner();
        one.opt_mut().rg_id = "one".into();
        let read = &reference.as_bytes()[700..800];
        let pairs = [pair("r", read, read, &[b'I'; 100])];
        assert!(one.align_paired(&pairs).unwrap()[0].contains("\tRG:Z:one"));
        assert!(!two.align_paired(&pairs).unwrap()[0].contains("RG:Z"));
    }

    #[test]
    fn write_read_ignores_alignments_of_longer_reads() {
        let (reference, mut aligner) = small_aligner();
        let (long, short) = (
            &reference.as_bytes()[700..800],
            &reference.as_bytes()[900..960],
        );
        let reads = aligner
            .align_paired_records(&[pair("r", long, short, &[b'I'; 100])])
            .unwrap();
        let (mut bases, mut quals) = (vec![0], vec![0]);
        reads[1].write_read(&reads[0].alignments()[0], &mut bases, &mut quals);
        assert!(bases.is_empty() && quals.is_empty());
        reads[0].write_read(&reads[0].alignments()[0], &mut bases, &mut quals);
        assert_eq!(bases, long);
    }
}
