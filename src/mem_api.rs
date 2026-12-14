use std::io::BufRead;
use std::path::Path;
use std::sync::Arc;

use crate::bwa_mem2::bntseq::{bntseq_t, pack_forward_reference};
use crate::bwa_mem2::bwa::{bseq1_t, bwa_fill_scmat};
use crate::bwa_mem2::bwamem::{mem_opt_init, with_current_rayon_pool, MEM_F_PE};
use crate::bwa_mem2::bwamem::{mem_opt_t, worker_t};
use crate::bwa_mem2::fastmap::{
    apply_intra_contig_scores, ktp_aux_t, ktp_data_t, load_reference_genome, memory_alloc,
    process_batch,
};
use crate::bwa_mem2::fmi_search::FMI_search;
use crate::output::RunOutput;

pub type Result<T> = std::result::Result<T, String>;

pub struct MemReadPair<'a> {
    pub name: &'a str,
    pub r1: &'a [u8],
    pub q1: &'a [u8],
    pub r2: &'a [u8],
    pub q2: &'a [u8],
}

/// Alignment fields needed for pileup, using the reference dictionary order.
#[derive(Clone, Debug)]
pub struct MemAlignment {
    pub flags: u16,
    pub reference: Option<usize>,
    /// One-based alignment start, or zero when absent.
    pub start: usize,
    pub mapq: u32,
    pub mate_reference: Option<usize>,
    pub mate_start: usize,
    pub template_length: i32,
    /// Length in the high bits and operation in the low four bits (M, I, D, S, H).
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
        self.read.alignments.as_deref().unwrap_or_default()
    }

    /// Decode the aligned sequence and numeric Phred scores into caller-owned scratch.
    /// The alignment must come from this read.
    pub fn write_read(
        &self,
        alignment: &MemAlignment,
        bases: &mut Vec<u8>,
        qualities: &mut Vec<u8>,
    ) {
        bases.clear();
        qualities.clear();
        if alignment.sequence.is_empty() {
            return;
        }
        let sequence = crate::bwa_mem2::bwamem::nt4_cow(&self.read);
        let seq = &sequence[alignment.sequence.clone()];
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

pub struct MemAligner {
    opt: mem_opt_t,
    worker: worker_t,
    n_processed: i64,
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

pub struct MemAlignerBuilder<'a> {
    index_prefix: &'a Path,
    threads: usize,
    rayon_pool: Option<Arc<rayon::ThreadPool>>,
}

impl<'a> MemAlignerBuilder<'a> {
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    pub fn thread_pool(mut self, rayon_pool: Arc<rayon::ThreadPool>) -> Self {
        self.rayon_pool = Some(rayon_pool);
        self
    }

    pub fn build(self) -> Result<MemAligner> {
        MemAligner::new_inner(self.index_prefix, self.threads, self.rayon_pool)
    }
}

impl MemAligner {
    pub fn builder(index_prefix: &Path) -> MemAlignerBuilder<'_> {
        MemAlignerBuilder {
            index_prefix,
            threads: 1,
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

    /// Build a paired-end aligner from a buffered FASTA source without writing index files.
    pub fn from_fasta(reference: impl BufRead, threads: usize) -> Result<Self> {
        let (bns, pac) = pack_forward_reference(reference)
            .map_err(|error| format!("failed to read the BWA-MEM2 reference: {error}"))?;
        let (fmi, ref_string) = FMI_search::from_packed_reference(bns, pac)?;
        Self::from_index(fmi, ref_string, threads, None)
    }

    fn new_inner(
        index_prefix: &Path,
        threads: usize,
        rayon_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Result<Self> {
        let prefix = index_prefix
            .to_str()
            .ok_or_else(|| format!("index path is not valid UTF-8: {}", index_prefix.display()))?;
        for suffix in [".0123", ".bwt.2bit.64", ".ann", ".amb", ".pac"] {
            let path = format!("{prefix}{suffix}");
            if !Path::new(&path).is_file() {
                return Err(format!(
                    "failed to load bwa-mem2 index from {prefix}: missing {path}"
                ));
            }
        }
        let mut fmi = FMI_search::ctor(prefix);
        fmi.load_index();
        if fmi.base.idx.bns.is_none() {
            return Err(format!("failed to load bwa-mem2 index from {}", prefix));
        }
        let l_pac = fmi.base.idx.bns.as_ref().expect("bns checked above").l_pac;
        let ref_string = load_reference_genome(prefix, l_pac.saturating_mul(2))?;

        Self::from_index(fmi, ref_string, threads, rayon_pool)
    }

    fn from_index(
        fmi: FMI_search,
        ref_string: Vec<u8>,
        threads: usize,
        rayon_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Result<Self> {
        let mut opt = *mem_opt_init();
        opt.n_threads = i32::try_from(threads.max(1))
            .map_err(|_| format!("thread count is too large: {}", threads))?;
        opt.flag |= MEM_F_PE;

        let mut worker = worker_t {
            fmi: Some(fmi),
            ref_string,
            ..Default::default()
        };
        worker.nthreads = i16::try_from(opt.n_threads)
            .map_err(|_| format!("thread count is too large: {threads}"))?;
        let actual_chunk_size = opt.chunk_size * i64::from(opt.n_threads.max(1));
        let nreads = i32::try_from(actual_chunk_size / 151 + 10)
            .map_err(|_| format!("estimated read capacity is too large: {actual_chunk_size}"))?;
        let aux = ktp_aux_t {
            opt: Some(Box::new(opt.clone())),
            task_size: actual_chunk_size,
            actual_chunk_size,
            ..Default::default()
        };
        memory_alloc(&aux, &mut worker, nreads, opt.n_threads);

        Ok(Self {
            opt,
            worker,
            n_processed: 0,
            rayon_pool,
        })
    }

    pub fn opt(&self) -> &mem_opt_t {
        &self.opt
    }

    pub fn opt_mut(&mut self) -> &mut mem_opt_t {
        &mut self.opt
    }

    /// Apply the CLI's `-x intractg` scoring preset, including its substitution matrix.
    pub fn set_intra_contig_preset(&mut self) {
        apply_intra_contig_scores(&mut self.opt, true, true, true);
        bwa_fill_scmat(self.opt.a, self.opt.b, &mut self.opt.mat);
    }

    /// The CLI's default number of sequence bases to collect per batch.
    /// Batch boundaries affect paired-end insert-size estimation.
    pub fn batch_bases(&self) -> u64 {
        (self.opt.chunk_size.max(1) as u64).saturating_mul(self.opt.n_threads.max(1) as u64)
    }

    pub fn sam_header(&self) -> Result<String> {
        let bns = self.bns()?;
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
        out.push_str("@PG\tID:bwa-mem2-rs\tPN:bwa-mem2-rs\n");
        Ok(out)
    }

    /// Return the alignment engine's owned SAM buffers for this batch.
    /// Each element can contain several SAM records for one read.
    pub fn align_pairs(&mut self, pairs: &[MemReadPair<'_>]) -> Result<Vec<String>> {
        if pairs.is_empty() {
            return Ok(Vec::new());
        }

        let seqs = prepare_pairs(pairs)?;
        let n = i32::try_from(seqs.len()).map_err(|_| "too many reads in batch".to_string())?;
        let mut batch = ktp_data_t {
            n_seqs: n,
            seqs,
            sam_lines: Vec::new(),
        };
        if let Some(pool) = self.rayon_pool.clone() {
            pool.install(|| {
                with_current_rayon_pool(|| {
                    process_batch(
                        &mut batch,
                        &mut self.opt,
                        self.n_processed,
                        None,
                        &mut self.worker,
                    );
                });
            });
        } else {
            process_batch(
                &mut batch,
                &mut self.opt,
                self.n_processed,
                None,
                &mut self.worker,
            );
        }
        self.n_processed += i64::from(n);

        Ok(batch.sam_lines)
    }

    /// Return the aligned reads in input order without constructing SAM text.
    /// Each hit includes the core fields for pileup. SAM auxiliary tags are omitted.
    pub fn align_pairs_records(
        &mut self,
        pairs: &[MemReadPair<'_>],
    ) -> Result<Vec<MemAlignedRead>> {
        use crate::bwa_mem2::{bwamem::mem_process_seqs, fastmap::MEM_F_SMARTPE};
        if pairs.is_empty() {
            return Ok(Vec::new());
        }
        let mut seqs = prepare_pairs(pairs)?;
        for read in &mut seqs {
            read.alignments = Some(Vec::new());
        }
        let n = i32::try_from(seqs.len()).map_err(|_| "too many reads in batch".to_string())?;
        let mut opt = self.opt.clone();
        if opt.flag & MEM_F_SMARTPE != 0 {
            opt.flag |= MEM_F_PE;
        }
        let process = || {
            mem_process_seqs(
                &mut opt,
                self.n_processed,
                n,
                &mut seqs,
                None,
                &mut self.worker,
            );
        };
        if let Some(pool) = &self.rayon_pool {
            pool.install(|| with_current_rayon_pool(process));
        } else {
            let mut process = process;
            process();
        }
        self.n_processed += i64::from(n);
        Ok(seqs
            .into_iter()
            .map(|read| MemAlignedRead { read })
            .collect())
    }

    /// User-approved deviation from CCC: this library callback API exposes generated SAM
    /// records without materializing a Vec, while leaving the translated core unchanged.
    pub fn align_pairs_into<F>(&mut self, pairs: &[MemReadPair<'_>], mut sink: F) -> Result<()>
    where
        F: FnMut(&str) -> Result<()>,
    {
        self.align_pairs_into_indexed(pairs, |_pair_index, line| sink(line))
    }

    /// User-approved deviation from CCC: the callback includes the input pair index so callers can
    /// keep metadata out of QNAMEs and recover one-read-to-many-output associations explicitly.
    pub fn align_pairs_into_indexed<F>(
        &mut self,
        pairs: &[MemReadPair<'_>],
        mut sink: F,
    ) -> Result<()>
    where
        F: FnMut(usize, &str) -> Result<()>,
    {
        for (read_index, line) in self.align_pairs(pairs)?.into_iter().enumerate() {
            sink(read_index / 2, &line)?;
        }
        Ok(())
    }

    pub fn write_sam_for_pairs(
        &mut self,
        pairs: &[MemReadPair<'_>],
        output: &dyn RunOutput,
    ) -> Result<()> {
        for line in self.sam_header()?.lines() {
            output
                .stdout(format_args!("{line}"))
                .map_err(|e| format!("failed to write SAM header: {e}"))?;
        }
        self.align_pairs_into(pairs, |line| {
            output
                .stdout(format_args!("{}", line.trim_end_matches('\n')))
                .map_err(|e| format!("failed to write SAM record: {e}"))
        })?;
        Ok(())
    }

    fn bns(&self) -> Result<&bntseq_t> {
        self.worker
            .fmi
            .as_ref()
            .and_then(|fmi| fmi.base.idx.bns.as_ref())
            .ok_or_else(|| "bwa-mem2 index is not loaded".to_string())
    }
}

impl Drop for MemAligner {
    fn drop(&mut self) {
        if let Some(fmi) = self.worker.fmi.as_mut() {
            fmi.dtor();
        }
    }
}

fn prepare_pairs(pairs: &[MemReadPair<'_>]) -> Result<Vec<bseq1_t>> {
    let mut seqs = Vec::with_capacity(pairs.len() * 2);
    for pair in pairs {
        seqs.push(make_bseq(
            i32::try_from(seqs.len()).map_err(|_| "too many reads in batch".to_string())?,
            pair.name,
            pair.r1,
            pair.q1,
        )?);
        seqs.push(make_bseq(
            i32::try_from(seqs.len()).map_err(|_| "too many reads in batch".to_string())?,
            pair.name,
            pair.r2,
            pair.q2,
        )?);
    }

    Ok(seqs)
}

/// User-approved deviation from CCC: construct translated `bseq1_t` records from in-memory
/// library inputs instead of the original FASTQ reader path.
fn make_bseq(id: i32, name: &str, seq: &[u8], qual: &[u8]) -> Result<bseq1_t> {
    if seq.len() != qual.len() {
        return Err(format!(
            "sequence/quality length mismatch for {}: {} != {}",
            name,
            seq.len(),
            qual.len()
        ));
    }
    let seq = std::str::from_utf8(seq)
        .map_err(|e| format!("read sequence for {} is not valid UTF-8: {}", name, e))?;
    let qual = std::str::from_utf8(qual)
        .map_err(|e| format!("read qualities for {} are not valid UTF-8: {}", name, e))?;
    Ok(bseq1_t {
        l_seq: i32::try_from(seq.len()).map_err(|_| format!("read is too long for {}", name))?,
        id,
        name: Some(name.to_string()),
        comment: None,
        seq: Some(seq.to_string()),
        qual: Some(qual.to_string()),
        sam: None,
        alignments: None,
    })
}

#[cfg(test)]
mod tests {
    use super::MemAligner;
    use super::MemAlignerBuilder;
    use super::MemReadPair;
    use crate::bwa_mem2::bntseq::bns_fasta2bntseq;
    #[cfg(feature = "cli")]
    use crate::bwa_mem2::fastmap::main_mem;
    use crate::bwa_mem2::fmi_search::FMI_search;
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
        assert!(err.contains("failed to load bwa-mem2 index"), "{err}");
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
        let l_pac = bns_fasta2bntseq(Cursor::new(fasta.as_bytes()), prefix_str, 1);
        assert_eq!(l_pac, 800);
        let mut fmi = FMI_search::ctor(prefix_str);
        assert_eq!(fmi.build_index(), 0);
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
            opt.flag &= !super::MEM_F_PE;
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
            pairs.push(MemReadPair {
                name: names[i].as_str(),
                r1: reference[start..start + 60].as_bytes(),
                q1: qual,
                r2: reference[start + 140..start + 200].as_bytes(),
                q2: qual,
            });
        }
        let output = SharedWriterOutput::with_stream_labels(Vec::new());

        aligner
            .write_sam_for_pairs(&pairs, &output)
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

        bns_fasta2bntseq(fasta.as_bytes(), prefix_str, 1);
        FMI_search::ctor(prefix_str).build_index();
        let mut disk = MemAligner::new(&prefix, 1).expect("load generated index");
        let mut memory = MemAligner::from_fasta(fasta.as_bytes(), 1).expect("build in memory");

        assert_eq!(memory.sam_header().unwrap(), disk.sam_header().unwrap());
        assert_eq!(memory.worker.ref_string, disk.worker.ref_string);
        let bns = memory.bns().unwrap();
        assert_eq!(bns.anns, disk.bns().unwrap().anns);
        assert_eq!(bns.ambs, disk.bns().unwrap().ambs);
        assert!(bns.fp_pac.is_none());
        let quality = [b'I'; 75];
        let pairs = [MemReadPair {
            name: "pair",
            r1: &reference.as_bytes()[250..325],
            q1: &quality,
            r2: &reference.as_bytes()[410..485],
            q2: &quality,
        }];
        let alignments = memory.align_pairs(&pairs).expect("align with memory index");
        assert!(alignments.iter().any(|sam| sam.contains("\tchr1\t")));
        assert_eq!(
            alignments,
            disk.align_pairs(&pairs).expect("align with file index")
        );
        drop(disk);
        fs::remove_dir_all(dir).expect("remove index files");
    }

    #[test]
    fn in_memory_reference_rejects_empty_fasta() {
        let result = MemAligner::from_fasta(b">empty\n".as_slice(), 1);
        assert!(matches!(result, Err(error) if error == "reference has no bases"));
    }

    #[cfg(feature = "cli")]
    #[test]
    fn mem_aligner_matches_stock_fastmap_process_for_paired_batch() {
        let dir = unique_temp_dir("bwa_mem2_rs_mem_api_parity");
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let prefix_str = prefix.to_str().expect("utf8 path");

        let reference = deterministic_reference(1000);
        let fasta = format!(">chr1\n{reference}\n");
        assert_eq!(
            bns_fasta2bntseq(Cursor::new(fasta.as_bytes()), prefix_str, 1),
            1000
        );
        let mut fmi = FMI_search::ctor(prefix_str);
        assert_eq!(fmi.build_index(), 0);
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
                let r1 = reference[start..start + 60].as_bytes();
                let r2 = reference[start + 180..start + 240].as_bytes();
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
                pairs.push(MemReadPair {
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
            .align_pairs(&pairs)
            .expect("align pairs")
            .into_iter()
            .map(|line| line.trim_end_matches('\n').to_owned())
            .collect::<Vec<_>>();

        assert_eq!(embedded_body, stock_body);
        fs::remove_dir_all(dir).expect("remove temp dir");
    }

    fn unique_temp_dir(prefix: &str) -> std::path::PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("system time")
            .as_nanos();
        std::env::temp_dir().join(format!("{prefix}_{}_{}", std::process::id(), nanos))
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
            MemReadPair {
                name: "mapped",
                r1: &reference.as_bytes()[100..180],
                r2: &reverse,
                q1: &quality,
                q2: &quality,
            },
            MemReadPair {
                name: "mate-unmapped",
                r1: &reference.as_bytes()[100..180],
                r2: &[b'N'; 80],
                q1: &quality,
                q2: &quality,
            },
        ];
        let sam = sam_aligner.align_pairs(&pairs).unwrap();
        let typed = typed_aligner.align_pairs_records(&pairs).unwrap();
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
}
