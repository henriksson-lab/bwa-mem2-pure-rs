#![allow(
    dead_code,
    non_snake_case,
    non_camel_case_types,
    non_upper_case_globals
)]

//! Port of `bwa-mem2/src/fmi_search.h` + `bwa-mem2/src/fmi_search.cpp`.

use crate::bwa_mem2::bntseq::write_file;
use crate::bwa_mem2::bwa::bseq1_t;
use crate::bwa_mem2::read_index_ele::{indexEle, BWA_IDX_ALL};
use crate::bwa_mem2::sais::sais_suffixes_i64_upstream_port_mapped;
use crate::error::{try_filled_vec, try_vec, Error, Result};
use crate::simd::with_popcnt;
use std::fs::File;
use std::io::{self, Read, Write};
#[cfg(unix)]
use std::os::fd::AsRawFd;

// --- fmi_search.h ---

#[doc = "Original struct: SMEM (bwa-mem2/src/FMI_search.h)"]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SMEM {
    pub rid: u32,
    pub m: u32,
    pub n: u32,
    pub k: i64,
    pub l: i64,
    pub s: i64,
}

#[doc = "Original struct: checkpoint_occ_scalar (bwa-mem2/src/FMI_search.h)"]
#[derive(Debug, Default, Clone, Copy)]
pub struct checkpoint_occ_scalar {
    pub _opaque: (),
}

#[doc = "Original struct: smem_struct (bwa-mem2/src/FMI_search.h)"]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct smem_struct {
    pub rid: u32,
    pub m: u32,
    pub n: u32,
    pub k: i64,
    pub l: i64,
    pub s: i64,
}

#[doc = "Original function: _mm_countbits_64:61"]
pub(crate) fn mm_countbits_64(_arg0: crate::support::Opaque) -> crate::support::Opaque {
    crate::support::stub::<crate::support::Opaque>("_mm_countbits_64")
}

// --- fmi_search.cpp ---

const DUMMY_CHAR: u8 = 6;
const CP_BLOCK_SIZE: usize = 64;
const CP_FILENAME_SUFFIX: &str = ".bwt.2bit.64";
const CP_SHIFT: usize = 6;
const CP_MASK: usize = 63;
const SA_COMPX: usize = 3;
const SA_COMPX_MASK: usize = 0x7;
/// Suffix array entries have 40 bits.
const MAX_REFERENCE_SEQ_LEN: i64 = 0x7f_ffff_ffff;

/// One block per cache line, as upstream arranges with `_mm_malloc(.., 64)`.
#[repr(C, align(64))]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct CP_OCC {
    pub cp_count: [i64; 4],
    pub one_hot_bwt_str: [u64; 4],
}

#[derive(Debug, Default)]
pub struct FMI_search {
    pub base: indexEle,
    pub file_name: String,
    pub reference_seq_len: i64,
    pub sentinel_index: i64,
    pub count: [i64; 5],
    pub sa_ls_word: Vec<u32>,
    pub sa_ms_byte: Vec<i8>,
    pub cp_occ: Vec<CP_OCC>,
    pub one_hot_mask_array: Vec<u64>,
}

fn read_i64<R: Read>(reader: &mut R) -> io::Result<i64> {
    let mut buf = [0_u8; 8];
    reader.read_exact(&mut buf)?;
    Ok(i64::from_le_bytes(buf))
}

#[cfg(not(target_endian = "little"))]
fn read_u64<R: Read>(reader: &mut R) -> io::Result<u64> {
    let mut buf = [0_u8; 8];
    reader.read_exact(&mut buf)?;
    Ok(u64::from_le_bytes(buf))
}

#[cfg(not(target_endian = "little"))]
fn read_u32<R: Read>(reader: &mut R) -> io::Result<u32> {
    let mut buf = [0_u8; 4];
    reader.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf))
}

/// Types that can be populated by copying arbitrary index-file bytes directly
/// into their storage.
///
/// # Safety
/// Every bit pattern must be valid, and the type must not contain padding that
/// remains unread. The on-disk byte order must also match before using the raw
/// reader.
unsafe trait RawIndexValue: Copy + Default {}

unsafe impl RawIndexValue for i8 {}
unsafe impl RawIndexValue for u32 {}
unsafe impl RawIndexValue for CP_OCC {}

#[cfg(unix)]
fn read_raw_vec<T: RawIndexValue>(file: &mut File, len: usize) -> io::Result<Vec<T>> {
    let byte_len = len
        .checked_mul(std::mem::size_of::<T>())
        .ok_or(io::ErrorKind::OutOfMemory)?;
    let mut storage: Vec<std::mem::MaybeUninit<T>> = try_vec(len)?;
    unsafe {
        // SAFETY: MaybeUninit<T> may be uninitialized. The loop below fills all
        // `byte_len` bytes before the allocation is converted into Vec<T>.
        storage.set_len(len);
    }

    let mut filled = 0_usize;
    while filled < byte_len {
        // Linux limits a single read below 2 GiB. One-GiB chunks also keep this
        // portable across Unix kernels while retaining bulk-read behaviour.
        let request = (byte_len - filled).min(1 << 30);
        let read = unsafe {
            // SAFETY: `filled..filled+request` lies within the allocation, and
            // libc::read initializes the returned number of bytes.
            libc::read(
                file.as_raw_fd(),
                storage.as_mut_ptr().cast::<u8>().add(filled).cast(),
                request,
            )
        };
        if read == 0 {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        if read < 0 {
            let err = std::io::Error::last_os_error();
            if err.kind() == std::io::ErrorKind::Interrupted {
                continue;
            }
            return Err(err);
        }
        filled += read as usize;
    }

    let ptr = storage.as_mut_ptr().cast::<T>();
    let capacity = storage.capacity();
    std::mem::forget(storage);
    unsafe {
        // SAFETY: every byte of every element was initialized above, and
        // RawIndexValue guarantees that all resulting bit patterns are valid.
        Ok(Vec::from_raw_parts(ptr, len, capacity))
    }
}

#[cfg(not(unix))]
fn read_raw_vec<T: RawIndexValue>(file: &mut File, len: usize) -> io::Result<Vec<T>> {
    let mut values = try_filled_vec(T::default(), len)?;
    let bytes = unsafe {
        // SAFETY: the allocation is initialized and RawIndexValue guarantees
        // arbitrary bytes represent valid values.
        std::slice::from_raw_parts_mut(
            values.as_mut_ptr().cast::<u8>(),
            std::mem::size_of_val(values.as_slice()),
        )
    };
    file.read_exact(bytes)?;
    Ok(values)
}

fn read_i8_vec(file: &mut File, len: usize) -> io::Result<Vec<i8>> {
    read_raw_vec(file, len)
}

#[cfg(target_endian = "little")]
fn read_u32_vec_le(file: &mut File, len: usize) -> io::Result<Vec<u32>> {
    read_raw_vec(file, len)
}

#[cfg(not(target_endian = "little"))]
fn read_u32_vec_le(file: &mut File, len: usize) -> io::Result<Vec<u32>> {
    (0..len).map(|_| read_u32(file)).collect()
}

#[cfg(target_endian = "little")]
fn read_cp_occ_vec_le(file: &mut File, len: usize) -> io::Result<Vec<CP_OCC>> {
    assert_eq!(std::mem::size_of::<CP_OCC>(), 64);
    read_raw_vec(file, len)
}

#[cfg(not(target_endian = "little"))]
fn read_cp_occ_vec_le(file: &mut File, len: usize) -> io::Result<Vec<CP_OCC>> {
    let mut values = Vec::with_capacity(len);
    for _ in 0..len {
        let mut cp = CP_OCC::default();
        for value in &mut cp.cp_count {
            *value = read_i64(file)?;
        }
        for value in &mut cp.one_hot_bwt_str {
            *value = read_u64(file)?;
        }
        values.push(cp);
    }
    Ok(values)
}

fn write_i8_slice<W: Write>(writer: &mut W, values: &[i8]) -> io::Result<()> {
    let bytes = unsafe { std::slice::from_raw_parts(values.as_ptr().cast::<u8>(), values.len()) };
    writer.write_all(bytes)
}

#[cfg(target_endian = "little")]
fn write_u32_slice_le<W: Write>(writer: &mut W, values: &[u32]) -> io::Result<()> {
    let bytes = unsafe {
        std::slice::from_raw_parts(values.as_ptr().cast::<u8>(), std::mem::size_of_val(values))
    };
    writer.write_all(bytes)
}

#[cfg(not(target_endian = "little"))]
fn write_u32_slice_le<W: Write>(writer: &mut W, values: &[u32]) -> io::Result<()> {
    for value in values {
        writer.write_all(&value.to_le_bytes())?;
    }
    Ok(())
}

#[cfg(target_endian = "little")]
fn write_cp_occ_slice_le<W: Write>(writer: &mut W, values: &[CP_OCC]) -> io::Result<()> {
    let bytes = unsafe {
        std::slice::from_raw_parts(values.as_ptr().cast::<u8>(), std::mem::size_of_val(values))
    };
    writer.write_all(bytes)
}

#[cfg(not(target_endian = "little"))]
fn write_cp_occ_slice_le<W: Write>(writer: &mut W, values: &[CP_OCC]) -> io::Result<()> {
    for cpo in values {
        for value in cpo.cp_count {
            writer.write_all(&value.to_le_bytes())?;
        }
        for value in cpo.one_hot_bwt_str {
            writer.write_all(&value.to_le_bytes())?;
        }
    }
    Ok(())
}

#[inline(always)]
fn countbits_64(x: u64) -> i32 {
    x.count_ones() as i32
}

/// Ask for the cache line holding `data[idx]`. Only a hint, so any index is fine.
#[inline(always)]
fn prefetch<T>(data: &[T], idx: usize) {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        // SAFETY: prefetching never faults, and `wrapping_add` may leave the allocation.
        unsafe { _mm_prefetch::<_MM_HINT_T0>(data.as_ptr().wrapping_add(idx).cast()) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (data, idx);
}

#[inline(always)]
fn decode_bwt_base(cp_occ: &[CP_OCC], sp: i64) -> u8 {
    let occ_id = (sp >> CP_SHIFT) as usize;
    let y = CP_BLOCK_SIZE - ((sp & CP_MASK as i64) as usize) - 1;
    debug_assert!(occ_id < cp_occ.len());
    let one_hot_bwt_str = &cp_occ[occ_id].one_hot_bwt_str;
    // Branchless: pack the y-th bit of each lane into a 4-bit nibble, then trailing_zeros gives
    // the base index (0..3). Sentinel value 4 when no lane bit is set. Avoids the chain of 4
    // mispredict-prone branches in the if/else-if version.
    let bit0 = ((one_hot_bwt_str[0] >> y) & 1) as u32;
    let bit1 = ((one_hot_bwt_str[1] >> y) & 1) as u32;
    let bit2 = ((one_hot_bwt_str[2] >> y) & 1) as u32;
    let bit3 = ((one_hot_bwt_str[3] >> y) & 1) as u32;
    let packed = bit0 | (bit1 << 1) | (bit2 << 2) | (bit3 << 3);
    if packed == 0 {
        4
    } else {
        packed.trailing_zeros() as u8
    }
}

#[inline(always)]
fn occ(cp_occ: &[CP_OCC], one_hot_mask_array: &[u64], sp: i64, b: u8) -> i64 {
    // sp is a BWT position bounded by reference_seq_len; cp_occ is sized to fit all
    // (sp >> CP_SHIFT) values, and y_sp is masked to CP_MASK so it indexes one_hot_mask_array
    // (which is exactly 64 elements). b ∈ 0..4 indexes cp_count (size 4) and one_hot_bwt_str.
    let occ_id_sp = (sp >> CP_SHIFT) as usize;
    let y_sp = (sp & CP_MASK as i64) as usize;
    let b_us = usize::from(b);
    {
        let entry = &cp_occ[occ_id_sp];
        let mut occ_sp = entry.cp_count[b_us];
        let one_hot_bwt_str_c_sp = entry.one_hot_bwt_str[b_us];
        let match_mask_sp = one_hot_bwt_str_c_sp & one_hot_mask_array[y_sp];
        occ_sp += i64::from(countbits_64(match_mask_sp));
        occ_sp
    }
}

/// `qsort`-style three-way comparator on `SMEM` records.
///
/// Orders primarily by ascending `rid`, then ascending `m` (left edge), then
/// descending `n` (right edge). Returns `-1`, `0`, or `1` like the C++
/// `compare_smem`. Used by `sort_smems` to stabilise per-thread SMEM slices.
#[doc = "Original function: compare_smem:987"]
#[inline]
pub fn compare_smem(a: &SMEM, b: &SMEM) -> i32 {
    match compare_smem_ord(a, b) {
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Equal => 0,
    }
}

#[inline]
pub fn compare_smem_ord(a: &SMEM, b: &SMEM) -> std::cmp::Ordering {
    a.rid
        .cmp(&b.rid)
        .then_with(|| a.m.cmp(&b.m))
        .then_with(|| b.n.cmp(&a.n))
}

/// Both strands of the packed reference as letters.
fn bidirectional_reference(pac: &[u8], len: usize) -> Result<String> {
    const BASES: [char; 4] = ['A', 'C', 'G', 'T'];
    let decode = |i: usize| usize::from((pac[i >> 2] >> ((3 - (i & 3)) << 1)) & 3);
    let mut reference = String::new();
    reference
        .try_reserve_exact(len * 2)
        .map_err(|_| io::ErrorKind::OutOfMemory.into())
        .map_err(|e| Error::io("failed to unpack the reference", e))?;
    reference.extend((0..len).map(|i| BASES[decode(i)]));
    reference.extend((0..len).rev().map(|i| BASES[3 - decode(i)]));
    Ok(reference)
}

impl FMI_search {
    /// Construct an `FMI_search` whose on-disk artefacts share the prefix `fname`.
    ///
    /// All FM-index buffers start empty; populate them via [`load_index`] for
    /// reads or [`build_index`] for index construction.
    #[doc = "Original function: FMI_search::FMI_search:44"]
    pub fn ctor(fname: &str) -> Self {
        Self {
            base: indexEle::ctor(),
            file_name: fname.to_string(),
            reference_seq_len: 0,
            sentinel_index: 0,
            count: [0; 5],
            sa_ls_word: Vec::new(),
            sa_ms_byte: Vec::new(),
            cp_occ: Vec::new(),
            one_hot_mask_array: Vec::new(),
        }
    }

    /// Release every owned FM-index buffer and the underlying `indexEle`.
    #[doc = "Original function: FMI_search::~FMI_search:58"]
    pub fn dtor(&mut self) {
        self.sa_ms_byte.clear();
        self.sa_ls_word.clear();
        self.cp_occ.clear();
        self.one_hot_mask_array.clear();
        self.base.dtor();
    }

    /// Return the unpacked length of the reference encoded in `pac`.
    ///
    /// The `.pac` file stores 2-bit-packed bases; the final byte records the
    /// trailing-base count (0..3) so that the unpacked length is
    /// `(file_size - 1) * 4 + tail_byte`, where the last byte is not counted.
    #[doc = "Original function: FMI_search::pac_seq_len:70"]
    fn pac_seq_len(pac: &[u8]) -> Option<usize> {
        let (&tail, packed) = pac.split_last()?;
        (packed.len().checked_sub(1)?.checked_mul(4)?).checked_add(usize::from(tail))
    }

    /// Decode the 2-bit-packed reference at `fn_pac` into its forward
    /// strand followed by the reverse-complement strand.
    ///
    /// Used by index construction to materialise the concatenated
    /// forward+reverse reference that the suffix-array builder consumes.
    #[doc = "Original function: FMI_search::pac2nt:83"]
    pub fn pac2nt(fn_pac: &str) -> Result<String> {
        let pac = std::fs::read(fn_pac)
            .map_err(|e| Error::io(format!("fail to open file '{fn_pac}'"), e))?;
        let seq_len = Self::pac_seq_len(&pac)
            .filter(|len| len.div_ceil(4) < pac.len())
            .ok_or_else(|| Error::InvalidIndex(format!("'{fn_pac}' is damaged")))?;
        Self::check_reference_len(seq_len)?;
        bidirectional_reference(&pac, seq_len)
    }

    fn check_reference_len(len: usize) -> Result<()> {
        if len == 0 {
            return Err(Error::InvalidReference("reference has no bases".into()));
        }
        if len as u64 > (MAX_REFERENCE_SEQ_LEN as u64 - 1) / 2 || len.checked_mul(2).is_none() {
            return Err(Error::InvalidReference("reference is too long".into()));
        }
        Ok(())
    }

    /// Build the checkpointed FM-index from the suffix array of `binary_seq`.
    ///
    /// Materialises the BWT, builds the per-`CP_BLOCK_SIZE` checkpointed
    /// occurrence table and downsamples the suffix array by `SA_COMPX`.
    ///
    /// # Arguments
    /// * `binary_seq` - reference encoded as 0..3 base codes.
    /// * `ref_seq_len` - length of `binary_seq` excluding the appended `$` sentinel.
    /// * `suffixes` - suffix array without the entry of the sentinel.
    /// * `count` - cumulative base counts (size 5) used to derive `self.count`.
    #[doc = "Original function: FMI_search::build_fm_index:144"]
    fn build_fm_index<T>(
        &mut self,
        binary_seq: &[u8],
        ref_seq_len: i64,
        suffixes: Vec<T>,
        count: &[i64; 5],
    ) -> io::Result<()>
    where
        T: Copy + Into<i64>,
    {
        let ref_seq_len_with_sentinel = ref_seq_len + 1;
        let ref_seq_len_aligned =
            (((usize::try_from(ref_seq_len_with_sentinel).expect("len") + CP_BLOCK_SIZE - 1)
                / CP_BLOCK_SIZE)
                * CP_BLOCK_SIZE) as i64;
        let ref_seq_len_with_sentinel_usize =
            usize::try_from(ref_seq_len_with_sentinel).expect("sa len");
        let bwt_len = usize::try_from(ref_seq_len_aligned).expect("aligned len");
        let mut bwt = try_filled_vec(DUMMY_CHAR, bwt_len)?;
        let sa_len = (ref_seq_len_with_sentinel_usize >> SA_COMPX) + 1;
        let mut sa_ls_word = try_filled_vec(0_u32, sa_len)?;
        let mut sa_ms_byte = try_filled_vec(0_i8, sa_len)?;
        let mut sentinel_index = -1_i64;
        let mut pos = 0_usize;
        for i in 0..ref_seq_len_with_sentinel_usize {
            let sai = if i == 0 {
                ref_seq_len
            } else {
                suffixes[i - 1].into()
            };
            if (i & SA_COMPX_MASK) == 0 {
                sa_ls_word[pos] = (sai & 0xffff_ffff) as u32;
                sa_ms_byte[pos] = ((sai >> 32) & 0xff) as i8;
                pos += 1;
            };
            if sai == 0 {
                bwt[i] = 4;
                sentinel_index = i as i64;
            } else {
                let c = binary_seq[usize::try_from(sai - 1).expect("binary idx")];
                assert!(c < 4, "ERROR! i = {i}, c = {c}");
                bwt[i] = c;
            }
        }
        drop(suffixes);

        // create checkpointed occ
        let cp_occ_size =
            (usize::try_from(ref_seq_len_with_sentinel).expect("cp len") >> CP_SHIFT) + 1;
        let mut cp_occ = try_filled_vec(CP_OCC::default(), cp_occ_size)?;
        let mut cp_count = [0_i64; 16];
        for i in 0..usize::try_from(ref_seq_len_with_sentinel).expect("loop len") {
            if (i & CP_MASK) == 0 {
                let mut cpo = CP_OCC::default();
                cpo.cp_count.copy_from_slice(&cp_count[..4]);
                for j in 0..CP_BLOCK_SIZE {
                    for slot in &mut cpo.one_hot_bwt_str {
                        *slot <<= 1;
                    }
                    let c = bwt[i + j];
                    if c < 4 {
                        cpo.one_hot_bwt_str[usize::from(c)] += 1;
                    }
                }
                cp_occ[i >> CP_SHIFT] = cpo;
            }
            cp_count[usize::from(bwt[i])] += 1;
        }
        self.cp_occ = cp_occ;

        self.reference_seq_len = ref_seq_len_with_sentinel;
        self.sentinel_index = sentinel_index;
        self.count = *count;
        self.sa_ms_byte = sa_ms_byte;
        self.sa_ls_word = sa_ls_word;
        Ok(())
    }

    /// Build the full FM-index for the `.pac` reference at `self.file_name`.
    ///
    /// Decodes the packed reference via [`pac2nt`], 2-bit-encodes it to a
    /// `<prefix>.0123` file, computes the cumulative base counts, runs SA-IS
    /// to obtain the suffix array, and delegates the checkpointed-FM emit to
    /// [`build_fm_index`].
    ///
    #[doc = "Original function: FMI_search::build_index:306"]
    pub fn build_index(&mut self) -> Result<()> {
        let prefix = &self.file_name;
        let outname = format!("{prefix}{CP_FILENAME_SUFFIX}");
        let binary_name = format!("{prefix}.0123");
        let reference_seq = Self::pac2nt(&format!("{prefix}.pac"))?;
        let binary_ref_seq = self.index_reference(reference_seq)?;
        write_file(&binary_name, |w| w.write_all(&binary_ref_seq))?;
        write_file(&outname, |w| {
            w.write_all(&self.reference_seq_len.to_le_bytes())?;
            for value in self.count {
                w.write_all(&value.to_le_bytes())?;
            }
            write_cp_occ_slice_le(w, &self.cp_occ)?;
            write_i8_slice(w, &self.sa_ms_byte)?;
            write_u32_slice_le(w, &self.sa_ls_word)?;
            w.write_all(&self.sentinel_index.to_le_bytes())
        })
    }

    pub(crate) fn from_packed_reference(
        mut bns: crate::bwa_mem2::bntseq::bntseq_t,
        pac: Vec<u8>,
    ) -> Result<(Self, Vec<u8>)> {
        let len = bns.l_pac as usize;
        Self::check_reference_len(len)?;
        let mut index = Self::ctor("");
        let reference = index.index_reference(bidirectional_reference(&pac, len)?)?;
        index.init_search_masks();
        for value in &mut index.count {
            *value += 1;
        }
        for ann in &mut bns.anns {
            if ann.anno == "(null)" {
                ann.anno.clear();
            }
        }
        index.base.idx.bns = Some(bns);
        index.base.idx.pac = pac;
        Ok((index, reference))
    }

    fn index_reference(&mut self, reference_seq: String) -> Result<Vec<u8>> {
        let pac_len = i64::try_from(reference_seq.len()).expect("reference seq len");

        let no_memory = |e| Error::io("failed to build the index", e);
        let mut binary_ref_seq = try_vec(reference_seq.len()).map_err(no_memory)?;
        let mut count = [0_i64; 16];
        for c in reference_seq.bytes() {
            let v = match c {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            };
            binary_ref_seq.push(v);
            if v < 4 {
                count[usize::from(v)] += 1;
            }
        }
        count[4] = count[0] + count[1] + count[2] + count[3];
        count[3] = count[0] + count[1] + count[2];
        count[2] = count[0] + count[1];
        count[1] = count[0];
        count[0] = 0;

        let counts5 = [count[0], count[1], count[2], count[3], count[4]];
        let suffixes =
            sais_suffixes_i64_upstream_port_mapped(reference_seq.as_bytes()).map_err(no_memory)?;
        drop(reference_seq);
        self.build_fm_index(&binary_ref_seq, pac_len, suffixes, &counts5)
            .map_err(no_memory)?;
        Ok(binary_ref_seq)
    }

    /// Load the checkpointed FM-index from `<self.file_name>.bwt.2bit.64`
    /// into in-memory buffers, then load the companion `.bns`/`.pac` files
    /// via the embedded `indexEle` loader.
    ///
    /// Initialises `one_hot_mask_array`, the per-`CP_BLOCK_SIZE` `cp_occ`
    /// table, the downsampled suffix array (`sa_ms_byte` / `sa_ls_word`),
    /// and the sentinel index.
    ///
    /// The sizes and the totals are checked. The feature `validateinput` adds a pass over the
    /// contents. Without it, the search relies on the files being as `build_index` wrote them.
    #[doc = "Original function: FMI_search::load_index:384"]
    pub fn load_index(&mut self) -> Result<()> {
        self.init_search_masks();

        let ref_file_name = self.file_name.clone();
        let cp_file_name = format!("{ref_file_name}{CP_FILENAME_SUFFIX}");
        let invalid = |what: &str| Error::InvalidIndex(format!("'{cp_file_name}': {what}"));
        let io_error = |e| Error::io(format!("failed to read '{cp_file_name}'"), e);
        // Read the large index arrays directly into their final allocations,
        // matching upstream's bulk fread calls.
        let mut cpstream = File::open(&cp_file_name)
            .map_err(|e| Error::io(format!("Unable to open the file: {cp_file_name}"), e))?;
        let file_len = cpstream.metadata().map_err(io_error)?.len();

        self.reference_seq_len = read_i64(&mut cpstream).map_err(io_error)?;
        if !(2..=MAX_REFERENCE_SEQ_LEN).contains(&self.reference_seq_len) {
            return Err(invalid("wrong reference length"));
        }
        let cp_occ_size = (self.reference_seq_len >> CP_SHIFT) + 1;
        let sa_size = (self.reference_seq_len >> SA_COMPX) + 1;
        let expected_len = 8 + 5 * 8 + cp_occ_size * 64 + sa_size * 5 + 8;
        if file_len != expected_len as u64 {
            return Err(invalid(&format!(
                "expected {expected_len} bytes, found {file_len}"
            )));
        }
        let too_long = |_| Error::InvalidIndex("too long for this platform".into());
        let cp_occ_size = usize::try_from(cp_occ_size).map_err(too_long)?;
        let sa_size = usize::try_from(sa_size).map_err(too_long)?;

        // create checkpointed occ
        for slot in &mut self.count {
            *slot = read_i64(&mut cpstream).map_err(io_error)?;
        }
        self.cp_occ = read_cp_occ_vec_le(&mut cpstream, cp_occ_size).map_err(io_error)?;
        // update read count structure
        for value in &mut self.count {
            *value = value.wrapping_add(1);
        }
        self.sa_ms_byte = read_i8_vec(&mut cpstream, sa_size).map_err(io_error)?;
        self.sa_ls_word = read_u32_vec_le(&mut cpstream, sa_size).map_err(io_error)?;
        self.sentinel_index = read_i64(&mut cpstream).map_err(io_error)?;
        self.check_totals().map_err(invalid)?;

        self.base.bwa_idx_load_ele(&ref_file_name, BWA_IDX_ALL)?;
        if let Some(bns) = &self.base.idx.bns {
            if bns.l_pac * 2 + 1 != self.reference_seq_len {
                return Err(invalid("belongs to another reference"));
            }
        }
        #[cfg(feature = "validateinput")]
        self.check_contents().map_err(invalid)?;
        Ok(())
    }

    /// Check what can be checked without going through the arrays.
    fn check_totals(&self) -> std::result::Result<(), &'static str> {
        let n = self.reference_seq_len;
        if self.count[0] != 1 || self.count[4] != n || !self.count.is_sorted() {
            return Err("wrong base counts");
        }
        if !(0..n).contains(&self.sentinel_index) {
            return Err("wrong sentinel");
        }
        let last = &self.cp_occ[self.cp_occ.len() - 1];
        for (c, range) in self.count.windows(2).enumerate() {
            let total = last.cp_count[c].checked_add(last.one_hot_bwt_str[c].count_ones().into());
            if total != Some(range[1] - range[0]) {
                return Err("the occurrence table does not match the base counts");
            }
        }
        Ok(())
    }

    /// Check the index against the packed reference in one pass over each.
    ///
    /// Every entry has to fit to its row: the suffix starts with the base of the row, and the base
    /// before it is the one in the BWT. This finds nearly all damage, and files of different
    /// references with the same length, but it does not prove that the suffixes are in order.
    #[cfg(any(test, feature = "validateinput"))]
    fn check_contents(&self) -> std::result::Result<(), &'static str> {
        let n = self.reference_seq_len;
        let l_pac = (n - 1) / 2;
        let pac = &self.base.idx.pac;
        if (pac.len() as i64) < (l_pac + 3) / 4 {
            return Err("the packed reference is too short");
        }

        let mut count = [0_i64; 4];
        for (block, start) in self.cp_occ.iter().zip((0_i64..).step_by(CP_BLOCK_SIZE)) {
            if block.cp_count != count {
                return Err("damaged occurrence table");
            }
            // One base in every row, except in that of the sentinel and after the end
            let mut expected = match n - start {
                rows @ 1..=63 => u64::MAX << (64 - rows),
                0 => 0,
                _ => u64::MAX,
            };
            if (start..start + 64).contains(&self.sentinel_index) {
                expected &= !(1 << (63 - (self.sentinel_index - start)));
            }
            let mut seen = 0;
            for (count, &bits) in count.iter_mut().zip(&block.one_hot_bwt_str) {
                if seen & bits != 0 {
                    return Err("damaged occurrence table");
                }
                seen |= bits;
                *count += i64::from(bits.count_ones());
            }
            if seen != expected {
                return Err("damaged occurrence table or sentinel");
            }
        }

        let base = |pos: i64| {
            let forward = pos.min(n - 2 - pos);
            let bits = pac[(forward >> 2) as usize] >> ((3 - (forward & 3)) << 1);
            usize::from(if pos < l_pac {
                bits & 3
            } else {
                3 - (bits & 3)
            })
        };
        let entries = self.sa_ms_byte.iter().zip(&self.sa_ls_word);
        for (row, (&ms, &ls)) in (0..n).step_by(1 << SA_COMPX).zip(entries) {
            let pos = (i64::from(ms) << 32) + i64::from(ls);
            if !(0..n).contains(&pos) || (pos == n - 1) != (row == 0) {
                return Err("damaged suffix array");
            }
            if row > 0 {
                let c = base(pos);
                if !(self.count[c]..self.count[c + 1]).contains(&row) {
                    return Err("the suffix array does not match the reference");
                }
            }
            let block = &self.cp_occ[(row >> CP_SHIFT) as usize];
            let bit = 1_u64 << (63 - (row & CP_MASK as i64));
            let matches = if pos == 0 {
                row == self.sentinel_index
            } else {
                block.one_hot_bwt_str[base(pos - 1)] & bit != 0
            };
            if !matches {
                return Err("the suffix array does not match the reference");
            }
        }
        Ok(())
    }

    /// Check the contents of `<prefix>.0123` against the packed reference.
    #[cfg(any(test, feature = "validateinput"))]
    pub(crate) fn check_reference(&self, reference: &[u8]) -> Result<()> {
        let pac = &self.base.idx.pac;
        let (forward, reverse) = reference.split_at(reference.len() / 2);
        let same = forward.len() == reverse.len()
            && forward.len().div_ceil(4) <= pac.len()
            && (forward.iter().zip(reverse.iter().rev()).enumerate()).all(|(i, (&f, &r))| {
                let c = (pac[i >> 2] >> ((3 - (i & 3)) << 1)) & 3;
                f == c && r == 3 - c
            });
        if !same {
            return Err(Error::InvalidIndex(format!(
                "'{}.0123' does not match the packed reference",
                self.file_name
            )));
        }
        Ok(())
    }

    fn init_search_masks(&mut self) {
        self.one_hot_mask_array = vec![0_u64; 64];
        self.one_hot_mask_array[0] = 0;
        let base = 0x8000_0000_0000_0000_u64;
        self.one_hot_mask_array[1] = base;
        for i in 2..64 {
            self.one_hot_mask_array[i] = (self.one_hot_mask_array[i - 1] >> 1) | base;
        }
    }

    /// Warm the two checkpoint blocks that [`Self::backward_ext`] reads for `smem`.
    #[inline(always)]
    fn prefetch_interval(&self, smem: &SMEM) {
        prefetch(&self.cp_occ, (smem.k >> CP_SHIFT) as usize);
        prefetch(&self.cp_occ, ((smem.k + smem.s) >> CP_SHIFT) as usize);
    }

    /// Advance one SMEM-search step per active read on the calling thread.
    ///
    /// For each read referenced by `rid_array[i]`, starts at
    /// `query_pos_array[i]`, runs the forward extension followed by the
    /// backward extension, appends qualifying SMEMs to `match_array`, and
    /// writes the new position to `query_pos_array[i]` so that
    /// [`get_smems_all_pos_one_thread`] can iterate until all reads are exhausted.
    ///
    /// # Arguments
    /// * `enc_qdb` - flat 0..3 encoded read buffer indexed via `query_cum_len_ar`.
    /// * `query_pos_array` - current search head per active read; updated in-place.
    /// * `min_intv_array` - minimum BWT interval size per active read.
    /// * `rid_array` - read index per active slot.
    /// * `numReads` - number of currently active slots (length cap on the arrays).
    /// * `seq_` - read records, used for sequence lengths.
    /// * `query_cum_len_ar` - cumulative offsets of each read into `enc_qdb`.
    /// * `max_readlength` - upper bound on read length; sizes the prev-array scratch.
    /// * `minSeedLen` - minimum seed length to emit.
    /// * `match_array` - destination SMEMs; new entries are pushed.
    /// * `num_total_smem` - running total of emitted SMEMs; incremented in-place.
    /// * `prev_array` - scratch, to be reused by the caller.
    #[doc = "Original function: FMI_search::getSMEMsOnePosOneThread:496"]
    pub fn get_smems_one_pos_one_thread(
        &self,
        enc_qdb: &[u8],
        query_pos_array: &mut [i16],
        min_intv_array: &mut [i32],
        rid_array: &mut [i32],
        numReads: i32,
        _batch_size: i32,
        seq_: &[bseq1_t],
        query_cum_len_ar: &[i32],
        max_readlength: i32,
        minSeedLen: i32,
        match_array: &mut Vec<SMEM>,
        num_total_smem: &mut i64,
        prev_array: &mut Vec<SMEM>,
    ) {
        let mut total = *num_total_smem;
        let need = max_readlength.max(0) as usize;
        if prev_array.len() < need {
            prev_array.resize(need, SMEM::default());
        }
        with_popcnt(
            #[inline(always)]
            || {
                self.get_smems_one_pos_one_thread_inner(
                    enc_qdb,
                    query_pos_array,
                    min_intv_array,
                    rid_array,
                    numReads,
                    _batch_size,
                    seq_,
                    query_cum_len_ar,
                    max_readlength,
                    minSeedLen,
                    match_array,
                    num_total_smem,
                    &mut total,
                    prev_array,
                )
            },
        );
        *num_total_smem = total;
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn get_smems_one_pos_one_thread_inner(
        &self,
        enc_qdb: &[u8],
        query_pos_array: &mut [i16],
        min_intv_array: &mut [i32],
        rid_array: &mut [i32],
        numReads: i32,
        _batch_size: i32,
        seq_: &[bseq1_t],
        query_cum_len_ar: &[i32],
        max_readlength: i32,
        minSeedLen: i32,
        match_array: &mut Vec<SMEM>,
        num_total_smem: &mut i64,
        total: &mut i64,
        prev_array: &mut [SMEM],
    ) {
        let _ = max_readlength;
        let _ = num_total_smem;
        let limit = usize::min(
            numReads as usize,
            usize::min(
                query_pos_array.len(),
                usize::min(min_intv_array.len(), rid_array.len()),
            ),
        );

        let min_seed_len_u32 = minSeedLen as u32;
        // Perform SMEM for original reads
        for i in 0..limit {
            let x = query_pos_array[i] as usize;
            let rid = rid_array[i] as usize;
            let mut next_x = (x + 1) as i32;
            let readlength = seq_[rid].l_seq as usize;
            let offset = query_cum_len_ar[rid] as usize;
            let min_intv = i64::from(min_intv_array[i]);
            let mut a = enc_qdb[offset + x];

            if a < 4 {
                let mut smem = SMEM {
                    rid: rid as u32,
                    m: x as u32,
                    n: x as u32,
                    k: self.count[usize::from(a)],
                    l: self.count[usize::from(3 - a)],
                    s: self.count[usize::from(a + 1)] - self.count[usize::from(a)],
                };
                let mut num_prev = 0_usize;

                for j in (x + 1)..readlength {
                    a = enc_qdb[offset + j];
                    // j < readlength which fits in i32/u32 for typical sequencing reads.
                    next_x = (j + 1) as i32;
                    if a < 4 {
                        // Forward extension is backward extension with the BWT of reverse complement
                        let mut smem_ = smem;
                        smem_.k = smem.l;
                        smem_.l = smem.k;
                        let new_smem_ = self.backward_ext(smem_, 3 - a);
                        let mut new_smem = new_smem_;
                        new_smem.k = new_smem_.l;
                        new_smem.l = new_smem_.k;
                        new_smem.n = j as u32;

                        let s_neq_mask = if new_smem.s != smem.s {
                            1_usize
                        } else {
                            0_usize
                        };
                        prev_array[num_prev] = smem;
                        num_prev += s_neq_mask;
                        if new_smem.s < min_intv {
                            next_x = j as i32;
                            break;
                        }
                        smem = new_smem;
                        // Mirror upstream's ENABLE_PREFETCH: warm cp_occ for next-iter k/l reads.
                        // Next iteration will read cp_occ[smem.l>>CP_SHIFT] and
                        // cp_occ[(smem.l+smem.s)>>CP_SHIFT] (after the k/l swap inside backward_ext).
                        prefetch(&self.cp_occ, (smem.l >> CP_SHIFT) as usize);
                        prefetch(&self.cp_occ, ((smem.l + smem.s) >> CP_SHIFT) as usize);
                    } else {
                        break;
                    }
                }

                if smem.s >= min_intv {
                    prev_array[num_prev] = smem;
                    num_prev += 1;
                }

                prev_array[..num_prev].reverse();

                // Backward search
                for j in (0..x).rev() {
                    let mut num_curr = 0_usize;
                    let mut curr_s = -1_i64;
                    a = enc_qdb[offset + j];
                    if a > 3 {
                        break;
                    }

                    let mut p = 0_usize;
                    let j_u32 = j as u32; // j < x < readlength fits in u32.
                                          // Each backward_ext call reads cp_occ[smem.k>>CP_SHIFT] and
                                          // cp_occ[(smem.k+smem.s)>>CP_SHIFT]. The next iter's smem is prev_array[p+1]
                                          // (or [0] when first while breaks into second), known up-front. Warming those
                                          // lines hides the DRAM latency that dominates the SMEM hot loop.
                    if num_prev > 0 {
                        self.prefetch_interval(&prev_array[0]);
                    }

                    while p < num_prev {
                        let smem = prev_array[p];
                        // Prefetch next iter's cp_occ (whichever path we take, p+1 is consumed
                        // either by this loop or the next).
                        if p + 1 < num_prev {
                            self.prefetch_interval(&prev_array[p + 1]);
                        }
                        let mut new_smem = self.backward_ext(smem, a);
                        new_smem.m = j_u32;

                        if (new_smem.s < min_intv) && (smem.n - smem.m + 1 >= min_seed_len_u32) {
                            match_array.push(smem);
                            *total += 1;
                            p += 1;
                            break;
                        }
                        if (new_smem.s >= min_intv) && (new_smem.s != curr_s) {
                            curr_s = new_smem.s;
                            prev_array[num_curr] = new_smem;
                            num_curr += 1;
                            p += 1;
                            break;
                        }
                        p += 1;
                    }

                    while p < num_prev {
                        let smem = prev_array[p];
                        if p + 1 < num_prev {
                            self.prefetch_interval(&prev_array[p + 1]);
                        }
                        let mut new_smem = self.backward_ext(smem, a);
                        new_smem.m = j_u32;
                        if (new_smem.s >= min_intv) && (new_smem.s != curr_s) {
                            curr_s = new_smem.s;
                            prev_array[num_curr] = new_smem;
                            num_curr += 1;
                        }
                        p += 1;
                    }

                    num_prev = num_curr;
                    if num_curr == 0 {
                        break;
                    }
                }

                if num_prev != 0 {
                    let smem = prev_array[0];
                    if smem.n - smem.m + 1 >= min_seed_len_u32 {
                        match_array.push(smem);
                        *total += 1;
                    }
                }
            }

            query_pos_array[i] = next_x as i16;
        }
    }

    /// Drive [`get_smems_one_pos_one_thread`] until every read on this thread is
    /// fully consumed.
    ///
    /// Maintains a compacting active-list: after each one-position pass the
    /// arrays are repacked to keep only reads whose search head has not yet
    /// reached `l_seq`. Resets `*num_total_smem` to zero before counting.
    ///
    /// # Arguments
    /// * `enc_qdb` - flat 0..3 encoded read buffer.
    /// * `min_intv_array` - per-read minimum BWT interval.
    /// * `rid_array` - per-read identifiers (compacted in-place).
    /// * `numReads` - initial number of reads.
    /// * `batch_size` - forwarded to the per-step driver.
    /// * `seq_` - read records (for sequence length lookup).
    /// * `query_cum_len_ar` - cumulative read offsets into `enc_qdb`.
    /// * `max_readlength` - upper bound on read length.
    /// * `minSeedLen` - minimum seed length.
    /// * `match_array` - SMEM output.
    /// * `num_total_smem` - total emitted SMEM count.
    #[doc = "Original function: FMI_search::getSMEMsAllPosOneThread:672"]
    pub fn get_smems_all_pos_one_thread(
        &self,
        enc_qdb: &[u8],
        min_intv_array: &mut [i32],
        rid_array: &mut [i32],
        numReads: i32,
        batch_size: i32,
        seq_: &[bseq1_t],
        query_cum_len_ar: &[i32],
        max_readlength: i32,
        minSeedLen: i32,
        match_array: &mut Vec<SMEM>,
        num_total_smem: &mut i64,
    ) {
        let num_reads = numReads as usize;
        let mut num_active = numReads;
        *num_total_smem = 0;
        let mut query_pos_array = vec![0_i16; num_reads];
        let mut prev_array = Vec::new();

        loop {
            let mut tail = 0_usize;
            for head in 0..(num_active as usize) {
                let readlength = seq_[rid_array[head] as usize].l_seq;
                if i32::from(query_pos_array[head]) < readlength {
                    rid_array[tail] = rid_array[head];
                    query_pos_array[tail] = query_pos_array[head];
                    min_intv_array[tail] = min_intv_array[head];
                    tail += 1;
                }
            }

            self.get_smems_one_pos_one_thread(
                enc_qdb,
                &mut query_pos_array[..tail],
                &mut min_intv_array[..tail],
                &mut rid_array[..tail],
                tail as i32,
                batch_size,
                seq_,
                query_cum_len_ar,
                max_readlength,
                minSeedLen,
                match_array,
                num_total_smem,
                &mut prev_array,
            );
            num_active = tail as i32;
            if num_active <= 0 {
                break;
            }
        }
    }

    /// Forward-only seed enumeration used by the alternate seeding strategy.
    ///
    /// For each read, scans left-to-right and accepts the first SMEM whose
    /// interval drops below `max_intv_array[i]` while its length is still at
    /// least `minSeedLen`; the seed is appended to `match_array` and the scan
    /// advances past it.
    ///
    /// # Arguments
    /// * `enc_qdb` - flat 0..3 encoded read buffer.
    /// * `max_intv_array` - per-read maximum BWT interval at which to accept a seed.
    /// * `numReads` - number of reads.
    /// * `seq_` - read records.
    /// * `query_cum_len_ar` - cumulative offsets of each read into `enc_qdb`.
    /// * `minSeedLen` - minimum seed length to emit.
    /// * `match_array` - seed output.
    ///
    /// # Returns
    /// Number of seeds appended.
    #[doc = "Original function: FMI_search::bwtSeedStrategyAllPosOneThread:726"]
    pub fn bwt_seed_strategy_all_pos_one_thread(
        &self,
        enc_qdb: &[u8],
        max_intv_array: &[i32],
        numReads: i32,
        seq_: &[bseq1_t],
        query_cum_len_ar: &[i32],
        minSeedLen: i32,
        match_array: &mut Vec<SMEM>,
    ) -> i64 {
        with_popcnt(
            #[inline(always)]
            || {
                self.bwt_seed_strategy_all_pos_one_thread_inner(
                    enc_qdb,
                    max_intv_array,
                    numReads,
                    seq_,
                    query_cum_len_ar,
                    minSeedLen,
                    match_array,
                )
            },
        )
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn bwt_seed_strategy_all_pos_one_thread_inner(
        &self,
        enc_qdb: &[u8],
        max_intv_array: &[i32],
        numReads: i32,
        seq_: &[bseq1_t],
        query_cum_len_ar: &[i32],
        minSeedLen: i32,
        match_array: &mut Vec<SMEM>,
    ) -> i64 {
        let mut num_total_seed = 0_i64;
        let limit = usize::min(
            numReads as usize,
            usize::min(
                seq_.len(),
                usize::min(max_intv_array.len(), query_cum_len_ar.len()),
            ),
        );

        for i in 0..limit {
            let readlength = seq_[i].l_seq;
            let mut x = 0_i16;
            while x < readlength as i16 {
                let mut next_x = x + 1;
                // Forward search
                let mut smem = SMEM {
                    rid: i as u32,
                    m: x as u32,
                    n: x as u32,
                    ..Default::default()
                };

                let offset = query_cum_len_ar[i] as usize;
                let a = enc_qdb[offset + x as usize];
                if a < 4 {
                    smem.k = self.count[usize::from(a)];
                    smem.l = self.count[usize::from(3 - a)];
                    smem.s = self.count[usize::from(a + 1)] - self.count[usize::from(a)];

                    for j in (i32::from(x) + 1)..readlength {
                        next_x = (j + 1) as i16;
                        let a = enc_qdb[offset + j as usize];
                        if a < 4 {
                            // Forward extension is backward extension with the BWT of reverse complement
                            let mut smem_ = smem;
                            smem_.k = smem.l;
                            smem_.l = smem.k;
                            let new_smem_ = self.backward_ext(smem_, 3 - a);
                            let mut new_smem = new_smem_;
                            new_smem.k = new_smem_.l;
                            new_smem.l = new_smem_.k;
                            new_smem.n = j as u32;
                            smem = new_smem;
                            prefetch(&self.cp_occ, (smem.k >> CP_SHIFT) as usize);
                            prefetch(&self.cp_occ, (smem.l >> CP_SHIFT) as usize);

                            if (smem.s < i64::from(max_intv_array[i]))
                                && ((smem.n as i32 - smem.m as i32 + 1) >= minSeedLen)
                            {
                                if smem.s > 0 {
                                    match_array.push(smem);
                                    num_total_seed += 1;
                                }
                                break;
                            }
                        } else {
                            break;
                        }
                    }
                }
                x = next_x;
            }
        }
        num_total_seed
    }

    /// Sequential per-thread SMEM enumerator for fixed-width reads.
    ///
    /// Partitions the `numReads` reads across `nthreads` quota-balanced slices
    /// (executed serially in this port) and runs the bidirectional SMEM walk
    /// over each read. Each thread writes its SMEMs into `match_array` at a
    /// reserved `tid * readlength` offset and reports the count via
    /// `num_total_smem[tid]`.
    ///
    /// # Arguments
    /// * `enc_qdb` - flat 0..3 encoded read buffer (all reads share `readlength`).
    /// * `numReads` - number of reads to process.
    /// * `readlength` - per-read length (uniform across the batch).
    /// * `minSeedLen` - minimum seed length to keep.
    /// * `nthreads` - thread-slot count used to partition the work.
    /// * `match_array` - destination for emitted SMEMs.
    /// * `num_total_smem` - per-thread SMEM counts (resized to `nthreads`).
    #[doc = "Original function: FMI_search::getSMEMs:815"]
    pub fn get_smems(
        &self,
        enc_qdb: &[u8],
        numReads: i32,
        _batch_size: i32,
        readlength: i32,
        minSeedLen: i32,
        nthreads: i32,
        match_array: &mut Vec<SMEM>,
        num_total_smem: &mut Vec<i64>,
    ) {
        let nthreads_usize = usize::try_from(nthreads).expect("nthreads");
        let readlength_usize = usize::try_from(readlength).expect("readlength");
        let mut prev_array = vec![SMEM::default(); nthreads_usize * readlength_usize];
        let mut curr_array = vec![SMEM::default(); nthreads_usize * readlength_usize];

        if num_total_smem.len() < nthreads_usize {
            num_total_smem.resize(nthreads_usize, 0);
        }

        for tid in 0..nthreads_usize {
            num_total_smem[tid] = 0;
            let prev_base = tid * readlength_usize;
            let curr_base = tid * readlength_usize;

            let per_thread_quota = (numReads + (nthreads - 1)) / nthreads;
            let first = i32::try_from(tid).expect("tid") * per_thread_quota;
            let mut last = (i32::try_from(tid).expect("tid") + 1) * per_thread_quota;
            if last > numReads {
                last = numReads;
            }
            let match_base = usize::try_from(first * readlength).expect("match base");

            // Perform SMEM for original reads
            for i in first..last {
                let mut x = readlength - 1;
                let mut num_prev = 0_usize;
                let mut num_smem = 0_usize;

                while x >= 0 {
                    // Forward search
                    let mut smem = SMEM {
                        rid: u32::try_from(i).expect("rid"),
                        m: u32::try_from(x).expect("m"),
                        n: u32::try_from(x).expect("n"),
                        ..Default::default()
                    };
                    let a = enc_qdb[usize::try_from(i * readlength + x).expect("enc idx")];

                    if a > 3 {
                        x -= 1;
                        continue;
                    }
                    smem.k = self.count[usize::from(a)];
                    smem.l = self.count[usize::from(3 - a)];
                    smem.s = self.count[usize::from(a + 1)] - self.count[usize::from(a)];

                    for j in (x + 1)..readlength {
                        let a = enc_qdb[usize::try_from(i * readlength + j).expect("enc idx")];
                        if a < 4 {
                            // Forward extension is backward extension with the BWT of reverse complement
                            let mut smem_ = smem;
                            smem_.k = smem.l;
                            smem_.l = smem.k;
                            let new_smem_ = self.backward_ext(smem_, 3 - a);
                            let mut new_smem = new_smem_;
                            new_smem.k = new_smem_.l;
                            new_smem.l = new_smem_.k;
                            new_smem.n = u32::try_from(j).expect("n");

                            if new_smem.s != smem.s {
                                prev_array[prev_base + num_prev] = smem;
                                num_prev += 1;
                            }
                            smem = new_smem;
                            if new_smem.s == 0 {
                                break;
                            }
                        } else {
                            prev_array[prev_base + num_prev] = smem;
                            num_prev += 1;
                            break;
                        }
                    }
                    if smem.s != 0 {
                        prev_array[prev_base + num_prev] = smem;
                        num_prev += 1;
                    }

                    prev_array[prev_base..prev_base + num_prev].reverse();
                    let mut use_prev = true;
                    let mut next_x = x - 1;
                    let mut cur_j = readlength;

                    // Backward search
                    for j in (0..x).rev() {
                        let mut num_curr = 0_usize;
                        let mut curr_s = -1_i64;
                        let a = enc_qdb[usize::try_from(i * readlength + j).expect("enc idx")];
                        if a > 3 {
                            next_x = j - 1;
                            break;
                        }

                        for p in 0..num_prev {
                            let smem = if use_prev {
                                prev_array[prev_base + p]
                            } else {
                                curr_array[curr_base + p]
                            };
                            let mut new_smem = self.backward_ext(smem, a);
                            new_smem.m = u32::try_from(j).expect("m");

                            if new_smem.s == 0 {
                                if (num_curr == 0) && (j < cur_j) {
                                    cur_j = j;
                                    if (i32::try_from(smem.n).expect("n")
                                        - i32::try_from(smem.m).expect("m")
                                        + 1)
                                        >= minSeedLen
                                    {
                                        let target = match_base
                                            + usize::try_from(num_total_smem[tid])
                                                .expect("num_total")
                                            + num_smem;
                                        if match_array.len() <= target {
                                            match_array.resize(target + 1, SMEM::default());
                                        }
                                        match_array[target] = smem;
                                        num_smem += 1;
                                    }
                                }
                            }
                            if (new_smem.s != 0) && (new_smem.s != curr_s) {
                                curr_s = new_smem.s;
                                if use_prev {
                                    curr_array[curr_base + num_curr] = new_smem;
                                } else {
                                    prev_array[prev_base + num_curr] = new_smem;
                                }
                                num_curr += 1;
                            }
                        }

                        use_prev = !use_prev;
                        num_prev = num_curr;
                        if num_curr == 0 {
                            next_x = j;
                            break;
                        } else {
                            next_x = j - 1;
                        }
                    }

                    if num_prev != 0 {
                        let smem = if use_prev {
                            prev_array[prev_base]
                        } else {
                            curr_array[curr_base]
                        };
                        if (i32::try_from(smem.n).expect("n") - i32::try_from(smem.m).expect("m")
                            + 1)
                            >= minSeedLen
                        {
                            let target = match_base
                                + usize::try_from(num_total_smem[tid]).expect("num_total")
                                + num_smem;
                            if match_array.len() <= target {
                                match_array.resize(target + 1, SMEM::default());
                            }
                            match_array[target] = smem;
                            num_smem += 1;
                        }
                        num_prev = 0;
                    }
                    x = next_x;
                }

                num_total_smem[tid] += i64::try_from(num_smem).expect("num_smem");
            }
        }
    }

    /// Sort each thread's SMEM slice in-place using [`compare_smem_ord`].
    ///
    /// # Arguments
    /// * `match_array` - flat per-thread layout produced by [`get_smems`].
    /// * `num_total_smem` - per-thread emitted counts (slice length).
    /// * `num_reads` / `readlength` - same partitioning as in [`get_smems`],
    ///   used to recover each thread's base offset.
    /// * `nthreads` - number of thread slices.
    #[doc = "Original function: FMI_search::sortSMEMs:1008"]
    pub fn sort_smems(
        &self,
        match_array: &mut [SMEM],
        num_total_smem: &[i64],
        num_reads: i32,
        readlength: i32,
        nthreads: i32,
    ) {
        let per_thread_quota = (num_reads + (nthreads - 1)) / nthreads;
        for tid in 0..nthreads as usize {
            let first = tid as i32 * per_thread_quota;
            let base = (first * readlength) as usize;
            let len = num_total_smem[tid] as usize;
            let end = base + len;
            match_array[base..end].sort_by(compare_smem_ord);
        }
    }

    /// One step of bidirectional FM-index extension to the left by base `a`.
    ///
    /// Computes the new `(k, l, s)` triplet for all four candidate bases from
    /// the checkpointed occurrence table, then writes the chosen base's
    /// result back into `smem`. The forward strand of the index handles
    /// rightward extension by passing the `3 - a` complement and swapping
    /// `k`/`l` around the call (mirroring the C++ implementation).
    ///
    /// # Arguments
    /// * `smem` - current SMEM interval; consumed and returned with updated `k`/`l`/`s`.
    /// * `a` - base to extend with (0..3); other values fall through to the `3` branch.
    #[doc = "Original function: FMI_search::backwardExt:1025"]
    #[inline(always)]
    pub fn backward_ext(&self, mut smem: SMEM, a: u8) -> SMEM {
        // Hoist the per-position lookup that's invariant across the 4 base loop. `entry_sp` /
        // `entry_ep` and `mask_sp` / `mask_ep` only depend on `sp` / `ep`, not on `b`.
        let sp = smem.k;
        let ep = smem.k + smem.s;
        let occ_id_sp = (sp >> CP_SHIFT) as usize;
        let y_sp = (sp & CP_MASK as i64) as usize;
        let occ_id_ep = (ep >> CP_SHIFT) as usize;
        let y_ep = (ep & CP_MASK as i64) as usize;
        let (k0, s0, k1, s1, k2, s2, k3, s3) = {
            let entry_sp = &self.cp_occ[occ_id_sp];
            let entry_ep = &self.cp_occ[occ_id_ep];
            let mask_sp = self.one_hot_mask_array[y_sp];
            let mask_ep = self.one_hot_mask_array[y_ep];

            let one_hot_sp0 = entry_sp.one_hot_bwt_str[0];
            let one_hot_ep0 = entry_ep.one_hot_bwt_str[0];
            let occ_sp0 = entry_sp.cp_count[0] + i64::from(countbits_64(one_hot_sp0 & mask_sp));
            let occ_ep0 = entry_ep.cp_count[0] + i64::from(countbits_64(one_hot_ep0 & mask_ep));

            let one_hot_sp1 = entry_sp.one_hot_bwt_str[1];
            let one_hot_ep1 = entry_ep.one_hot_bwt_str[1];
            let occ_sp1 = entry_sp.cp_count[1] + i64::from(countbits_64(one_hot_sp1 & mask_sp));
            let occ_ep1 = entry_ep.cp_count[1] + i64::from(countbits_64(one_hot_ep1 & mask_ep));

            let one_hot_sp2 = entry_sp.one_hot_bwt_str[2];
            let one_hot_ep2 = entry_ep.one_hot_bwt_str[2];
            let occ_sp2 = entry_sp.cp_count[2] + i64::from(countbits_64(one_hot_sp2 & mask_sp));
            let occ_ep2 = entry_ep.cp_count[2] + i64::from(countbits_64(one_hot_ep2 & mask_ep));

            let one_hot_sp3 = entry_sp.one_hot_bwt_str[3];
            let one_hot_ep3 = entry_ep.one_hot_bwt_str[3];
            let occ_sp3 = entry_sp.cp_count[3] + i64::from(countbits_64(one_hot_sp3 & mask_sp));
            let occ_ep3 = entry_ep.cp_count[3] + i64::from(countbits_64(one_hot_ep3 & mask_ep));

            (
                self.count[0] + occ_sp0,
                occ_ep0 - occ_sp0,
                self.count[1] + occ_sp1,
                occ_ep1 - occ_sp1,
                self.count[2] + occ_sp2,
                occ_ep2 - occ_sp2,
                self.count[3] + occ_sp3,
                occ_ep3 - occ_sp3,
            )
        };

        let mut sentinel_offset = 0_i64;
        if smem.k <= self.sentinel_index && (smem.k + smem.s) > self.sentinel_index {
            sentinel_offset = 1;
        }
        let l3 = smem.l + sentinel_offset;
        let l2 = l3 + s3;
        let l1 = l2 + s2;
        let l0 = l1 + s1;

        match a {
            0 => {
                smem.k = k0;
                smem.l = l0;
                smem.s = s0;
            }
            1 => {
                smem.k = k1;
                smem.l = l1;
                smem.s = s1;
            }
            2 => {
                smem.k = k2;
                smem.l = l2;
                smem.s = s2;
            }
            _ => {
                smem.k = k3;
                smem.l = l3;
                smem.s = s3;
            }
        }
        smem
    }

    /// Read the suffix-array value at BWT position `pos` from the uncompressed
    /// `(ms_byte, ls_word)` arrays (i.e. SA-compression factor 1).
    ///
    /// Reassembles the 40-bit SA entry as `(ms_byte << 32) | ls_word`.
    #[doc = "Original function: FMI_search::get_sa_entry:1054"]
    #[inline]
    pub fn get_sa_entry(&self, pos: i64) -> i64 {
        // BWT positions are non-negative and bounded by sa_ms_byte.len() == sa_ls_word.len()
        // by index construction. Caller-side correctness is enforced; skip the runtime checks.
        debug_assert!(pos >= 0 && (pos as usize) < self.sa_ms_byte.len());
        debug_assert!((pos as usize) < self.sa_ls_word.len());
        let pos_us = pos as usize;
        let ms = self.sa_ms_byte[pos_us];
        let ls = self.sa_ls_word[pos_us];
        (i64::from(ms) << 32) + i64::from(ls)
    }

    /// Bulk-resolve SA entries for an array of BWT positions.
    ///
    /// Writes `coord_array[i] = get_sa_entry(pos_array[i])` for the first
    /// `count` positions; grows `coord_array` to fit when necessary. Matches
    /// the uncompressed SA overload of `FMI_search::get_sa_entries`.
    ///
    /// # Arguments
    /// * `pos_array` - input BWT positions.
    /// * `coord_array` - output SA entries.
    /// * `count` - number of positions to process.
    #[doc = "Original function: FMI_search::get_sa_entries:1062"]
    pub fn get_sa_entries_l1062(
        &self,
        pos_array: &[i64],
        coord_array: &mut Vec<i64>,
        count: u32,
        _nthreads: i32,
    ) {
        let limit = usize::min(pos_array.len(), count as usize);
        if coord_array.len() < limit {
            coord_array.resize(limit, 0);
        }
        for (i, &pos) in pos_array[..limit].iter().enumerate() {
            coord_array[i] = self.get_sa_entry(pos);
        }
    }

    /// Expand each SMEM's BWT interval into up to `max_occ` SA-derived genomic
    /// coordinates using uncompressed [`get_sa_entry`] lookups.
    ///
    /// When the interval is larger than `max_occ`, samples it at a stride of
    /// `smem.s / max_occ`. Records the emitted count per SMEM in
    /// `coord_count_array`.
    ///
    /// # Arguments
    /// * `smem_array` - SMEMs whose intervals to expand.
    /// * `coord_array` - destination coordinates; grown as needed.
    /// * `coord_count_array` - per-SMEM emitted counts.
    /// * `count` - number of SMEMs to process.
    /// * `max_occ` - cap on coordinates emitted per SMEM.
    #[doc = "Original function: FMI_search::get_sa_entries:1077"]
    pub fn get_sa_entries_l1077(
        &self,
        smem_array: &[SMEM],
        coord_array: &mut Vec<i64>,
        coord_count_array: &mut Vec<i32>,
        count: u32,
        max_occ: i32,
    ) {
        let mut total_coord_count = 0_usize;
        let limit = usize::min(smem_array.len(), count as usize);
        if coord_count_array.len() < limit {
            coord_count_array.resize(limit, 0);
        }
        for (i, smem) in smem_array[..limit].iter().enumerate() {
            let mut c = 0_i32;
            let hi = smem.k + smem.s;
            let step = if smem.s > i64::from(max_occ) {
                smem.s / i64::from(max_occ)
            } else {
                1
            };
            let mut j = smem.k;
            while j < hi && c < max_occ {
                let sa_entry = self.get_sa_entry(j);
                let target = total_coord_count + c as usize;
                if coord_array.len() <= target {
                    coord_array.push(sa_entry);
                } else {
                    coord_array[target] = sa_entry;
                }
                j += step;
                c += 1;
            }
            coord_count_array[i] = c;
            total_coord_count += c as usize;
        }
    }

    // sa_compression
    /// Resolve a single SA entry against the SA-compressed index
    /// (compression factor `SA_COMPX`).
    ///
    /// Positions aligned to the `SA_COMPX_MASK` lattice are read directly
    /// from `sa_ms_byte`/`sa_ls_word`; otherwise the BWT is walked one
    /// position at a time until a compressed slot is hit, accumulating an
    /// offset that is added to the stored entry. The sentinel base aborts
    /// the walk with offset only.
    ///
    /// # Arguments
    /// * `pos` - BWT position to resolve.
    /// * `_tid` - thread id (unused in the Rust port; preserved for parity).
    #[doc = "Original function: FMI_search::get_sa_entry_compressed:1103"]
    #[inline]
    pub fn get_sa_entry_compressed(&self, pos: i64, _tid: i32) -> i64 {
        if (pos & SA_COMPX_MASK as i64) == 0 {
            let idx = (pos >> SA_COMPX) as usize;
            {
                let ms = self.sa_ms_byte[idx];
                let ls = self.sa_ls_word[idx];
                return (i64::from(ms) << 32) + i64::from(ls);
            }
        }

        let mut offset = 0_i64;
        let mut sp = pos;
        loop {
            let b = decode_bwt_base(&self.cp_occ, sp);
            if b == 4 {
                return offset;
            }
            let occ_sp = occ(&self.cp_occ, &self.one_hot_mask_array, sp, b);
            sp = self.count[usize::from(b)] + occ_sp;
            offset += 1;
            if (sp & SA_COMPX_MASK as i64) == 0 {
                break;
            }
        }

        let idx = (sp >> SA_COMPX) as usize;
        {
            let ms = self.sa_ms_byte[idx];
            let ls = self.sa_ls_word[idx];
            (i64::from(ms) << 32) + i64::from(ls) + offset
        }
    }

    /// Expand each SMEM's BWT interval into up to `max_occ` genomic
    /// coordinates using the SA-compressed lookup
    /// ([`get_sa_entry_compressed`]).
    ///
    /// Same striding behaviour as the uncompressed variant; aggregates the
    /// total coordinate count into `*coord_count_array`.
    ///
    /// # Arguments
    /// * `smem_array` - input SMEMs.
    /// * `coord_array` - destination coordinates.
    /// * `coord_count_array` - running coordinate total; incremented by the count.
    /// * `count` - number of SMEMs to process.
    /// * `max_occ` - cap on coordinates emitted per SMEM.
    /// * `tid` - thread id passed through to the compressed walker.
    #[doc = "Original function: FMI_search::get_sa_entries:1177"]
    pub fn get_sa_entries_l1177(
        &self,
        smem_array: &[SMEM],
        coord_array: &mut Vec<i64>,
        coord_count_array: &mut i32,
        count: u32,
        max_occ: i32,
        tid: i32,
    ) {
        let mut total_coord_count = 0_usize;
        let limit = usize::min(smem_array.len(), count as usize);
        if coord_array.is_empty() {
            coord_array.reserve(limit);
        }
        for smem in &smem_array[..limit] {
            let mut c = 0_i32;
            let hi = smem.k + smem.s;
            let step = if smem.s > i64::from(max_occ) {
                smem.s / i64::from(max_occ)
            } else {
                1
            };
            let mut j = smem.k;
            while j < hi && c < max_occ {
                let sa_entry = self.get_sa_entry_compressed(j, tid);
                let target = total_coord_count + c as usize;
                if coord_array.len() <= target {
                    coord_array.push(sa_entry);
                } else {
                    coord_array[target] = sa_entry;
                }
                j += step;
                c += 1;
            }
            *coord_count_array += c;
            total_coord_count += c as usize;
        }
    }

    // SA_COMPRESSION w/ PREFETCH
    /// Take one step of the SA-compressed BWT walk and report whether the
    /// final SA entry is now known.
    ///
    /// If `pos` is aligned to a compressed SA slot, fills `*sa_entry` and
    /// returns `1`. Otherwise decodes the BWT base, advances `pos`, and
    /// returns `1` only when the next position is itself a compressed slot
    /// (whose value is recorded with the accumulated `*offset` applied); it
    /// returns `0` to signal that the caller must continue walking.
    ///
    /// # Arguments
    /// * `pos` - current BWT position.
    /// * `sa_entry` - resolved SA entry or next walk position, written in-place.
    /// * `offset` - running offset accumulated during the walk.
    ///
    /// # Returns
    /// `1` when `*sa_entry` holds a final SA value, `0` when the walk must continue.
    #[doc = "Original function: FMI_search::call_one_step:1202"]
    #[inline(always)]
    pub fn call_one_step(&self, pos: i64, sa_entry: &mut i64, offset: &mut i64) -> i64 {
        if (pos & SA_COMPX_MASK as i64) == 0 {
            let idx = (pos >> SA_COMPX) as usize;
            {
                let ms = self.sa_ms_byte[idx];
                let ls = self.sa_ls_word[idx];
                *sa_entry = (i64::from(ms) << 32) + i64::from(ls);
            }
            return 1;
        }

        let sp = pos;
        let b = decode_bwt_base(&self.cp_occ, sp);
        if b == 4 {
            // The walk has reached the start of the reference after `offset` steps. Upstream
            // returns 0 here, which misplaces seeds in the first bases of the reference.
            *sa_entry = *offset;
            return 1;
        }

        let occ_sp = occ(&self.cp_occ, &self.one_hot_mask_array, sp, b);
        let next_sp = self.count[usize::from(b)] + occ_sp;
        *offset += 1;
        if (next_sp & SA_COMPX_MASK as i64) == 0 {
            let idx = (next_sp >> SA_COMPX) as usize;
            {
                let ms = self.sa_ms_byte[idx];
                let ls = self.sa_ls_word[idx];
                *sa_entry = (i64::from(ms) << 32) + i64::from(ls) + *offset;
            }
            1
        } else {
            *sa_entry = next_sp;
            0
        }
    }

    /// Prefetching variant of [`Self::get_sa_entries_l1177`].
    ///
    /// Each lookup is a walk of up to seven dependent reads from random places in the index.
    /// Upstream advances 20 walks in turn, one step each, and asks for the block of the next
    /// step right after each step. The memory latency then overlaps between the walks.
    ///
    /// # Arguments
    /// * `smem_array` - SMEMs to resolve.
    /// * `coord_array` - destination genomic coordinates.
    /// * `coord_count_array` - running coordinate total.
    /// * `count` - number of SMEMs to process.
    /// * `max_occ` - cap on coordinates emitted per SMEM.
    /// * `_tid` - thread id, unused in the Rust port.
    /// * `id_` - counter incremented by the number of walks started.
    #[doc = "Original function: FMI_search::get_sa_entries_prefetch:1257"]
    pub fn get_sa_entries_prefetch(
        &self,
        smem_array: &[SMEM],
        coord_array: &mut Vec<i64>,
        coord_count_array: &mut i64,
        count: i64,
        max_occ: i32,
        _tid: i32,
        id_: &mut i64,
    ) {
        with_popcnt(
            #[inline(always)]
            || {
                let n = self.get_sa_entries_prefetch_inner(smem_array, coord_array, count, max_occ);
                *coord_count_array += n as i64;
                *id_ += n as i64;
            },
        );
    }

    #[inline(always)]
    fn get_sa_entries_prefetch_inner(
        &self,
        smem_array: &[SMEM],
        coord_array: &mut Vec<i64>,
        count: i64,
        max_occ: i32,
    ) -> usize {
        const SA_BATCH_SIZE: usize = 20;

        #[derive(Clone, Copy, Default)]
        struct Walk {
            pos: i64,
            offset: i64,
            /// Which entry of `coord_array` this walk resolves.
            target: usize,
        }

        // Positions are replaced by coordinates in place, so upstream's `pos_ar` and `map_ar`
        // are not needed. Upstream sizes those by the full interval sizes, summed in 32 bits.
        coord_array.clear();
        let max_occ = max_occ.max(1);
        for smem in smem_array.iter().take(count.max(0) as usize) {
            let step = if smem.s > i64::from(max_occ) {
                smem.s / i64::from(max_occ)
            } else {
                1
            };
            coord_array.extend(
                (smem.k..smem.k + smem.s)
                    .step_by(step as usize)
                    .take(max_occ as usize),
            );
        }
        let id = coord_array.len();

        // Upstream means to pick the block by whether `pos` has a stored entry, but its test
        // `pos & SA_COMPX_MASK == 0` is always false and it always prefetches `cp_occ`.
        let prefetch_step = |pos: i64| {
            if pos & SA_COMPX_MASK as i64 == 0 {
                prefetch(&self.sa_ms_byte, (pos >> SA_COMPX) as usize);
                prefetch(&self.sa_ls_word, (pos >> SA_COMPX) as usize);
            } else {
                prefetch(&self.cp_occ, (pos >> CP_SHIFT) as usize);
            }
        };

        let mut walks = [Walk::default(); SA_BATCH_SIZE];
        let mut active = id.min(SA_BATCH_SIZE);
        let mut next = active;
        for (target, walk) in walks[..active].iter_mut().enumerate() {
            walk.pos = coord_array[target];
            walk.target = target;
            prefetch_step(walk.pos);
        }
        while active > 0 {
            let mut k = 0;
            while k < active {
                let walk = &mut walks[k];
                let mut sp = 0_i64;
                if self.call_one_step(walk.pos, &mut sp, &mut walk.offset) == 0 {
                    walk.pos = sp;
                } else {
                    coord_array[walk.target] = sp;
                    if next == id {
                        // Nothing left to start: close the gap with the last walk.
                        active -= 1;
                        walks[k] = walks[active];
                        continue;
                    }
                    *walk = Walk {
                        pos: coord_array[next],
                        offset: 0,
                        target: next,
                    };
                    next += 1;
                }
                prefetch_step(walks[k].pos);
                k += 1;
            }
        }
        id
    }
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::io::Cursor;
    use std::io::Write;
    use std::time::{SystemTime, UNIX_EPOCH};

    use crate::bwa_mem2::bntseq::bns_fasta2bntseq;
    use crate::bwa_mem2::bwa::bseq1_t;

    use super::FMI_search;
    use crate::bwa_mem2::fmi_search::SMEM;

    fn reference_and_sa(prefix: &std::path::Path) -> (String, Vec<i64>) {
        let pac = prefix.with_extension("pac");
        let reference_seq = FMI_search::pac2nt(pac.to_str().expect("utf8")).unwrap();
        let mut suffixes: Vec<i64> =
            (0..i64::try_from(reference_seq.len()).expect("len")).collect();
        suffixes.sort_by(|&a, &b| {
            let sa = &reference_seq.as_bytes()[usize::try_from(a).expect("a")..];
            let sb = &reference_seq.as_bytes()[usize::try_from(b).expect("b")..];
            sa.cmp(sb)
        });
        let mut sa_bwt = Vec::with_capacity(suffixes.len() + 1);
        sa_bwt.push(i64::try_from(reference_seq.len()).expect("len"));
        sa_bwt.extend(suffixes);
        (reference_seq, sa_bwt)
    }

    fn expected_prefetch_sa_entry(fmi: &FMI_search, pos: i64) -> i64 {
        let mut offset = 0_i64;
        let mut working = pos;
        loop {
            if (working & 0x7) == 0 {
                let idx = usize::try_from(working >> 3).expect("compressed idx");
                let mut sa_entry = i64::from(fmi.sa_ms_byte[idx]);
                sa_entry <<= 32;
                sa_entry += i64::from(fmi.sa_ls_word[idx]);
                return sa_entry;
            }

            let b = super::decode_bwt_base(&fmi.cp_occ, working);
            if b == 4 {
                return offset;
            }
            let occ_sp = super::occ(&fmi.cp_occ, &fmi.one_hot_mask_array, working, b);
            working = fmi.count[usize::from(b)] + occ_sp;
            offset += 1;
            if (working & 0x7) == 0 {
                let idx = usize::try_from(working >> 3).expect("compressed idx");
                let mut sa_entry = i64::from(fmi.sa_ms_byte[idx]);
                sa_entry <<= 32;
                sa_entry += i64::from(fmi.sa_ls_word[idx]);
                sa_entry += offset;
                return sa_entry;
            }
        }
    }

    fn bwt_from_sa(reference_seq: &str, sa_bwt: &[i64]) -> Vec<u8> {
        let mut bwt = Vec::with_capacity(sa_bwt.len());
        for &sai in sa_bwt {
            if sai == 0 {
                bwt.push(4);
            } else {
                let c = reference_seq.as_bytes()[usize::try_from(sai - 1).expect("sai")];
                bwt.push(match c {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => panic!("unexpected base"),
                });
            }
        }
        bwt
    }

    fn explicit_backward_ext(fmi: &FMI_search, bwt: &[u8], smem: SMEM, a: u8) -> SMEM {
        let mut k = [0_i64; 4];
        let mut l = [0_i64; 4];
        let mut s = [0_i64; 4];
        let sp = usize::try_from(smem.k).expect("sp");
        let ep = usize::try_from(smem.k + smem.s).expect("ep");
        for b in 0..4_u8 {
            let occ_sp = bwt[..sp].iter().filter(|&&x| x == b).count() as i64;
            let occ_ep = bwt[..ep].iter().filter(|&&x| x == b).count() as i64;
            k[usize::from(b)] = fmi.count[usize::from(b)] + occ_sp;
            s[usize::from(b)] = occ_ep - occ_sp;
        }

        let sentinel_offset =
            if smem.k <= fmi.sentinel_index && (smem.k + smem.s) > fmi.sentinel_index {
                1
            } else {
                0
            };
        l[3] = smem.l + sentinel_offset;
        l[2] = l[3] + s[3];
        l[1] = l[2] + s[2];
        l[0] = l[1] + s[1];

        SMEM {
            rid: smem.rid,
            m: smem.m,
            n: smem.n,
            k: k[usize::from(a)],
            l: l[usize::from(a)],
            s: s[usize::from(a)],
        }
    }

    fn explicit_seed_strategy(
        fmi: &FMI_search,
        bwt: &[u8],
        enc_qdb: &[u8],
        max_intv_array: &[i32],
        seqs: &[bseq1_t],
        query_cum_len_ar: &[i32],
        min_seed_len: i32,
    ) -> Vec<SMEM> {
        let mut out = Vec::new();
        for i in 0..seqs.len() {
            let readlength = seqs[i].l_seq;
            let mut x = 0_i32;
            while x < readlength {
                let mut next_x = x + 1;
                let mut smem = SMEM {
                    rid: u32::try_from(i).expect("rid"),
                    m: u32::try_from(x).expect("m"),
                    n: u32::try_from(x).expect("n"),
                    ..Default::default()
                };
                let offset = usize::try_from(query_cum_len_ar[i]).expect("offset");
                let a = enc_qdb[offset + usize::try_from(x).expect("x")];
                if a < 4 {
                    smem.k = fmi.count[usize::from(a)];
                    smem.l = fmi.count[usize::from(3 - a)];
                    smem.s = fmi.count[usize::from(a + 1)] - fmi.count[usize::from(a)];

                    for j in (x + 1)..readlength {
                        next_x = j + 1;
                        let a = enc_qdb[offset + usize::try_from(j).expect("j")];
                        if a < 4 {
                            let mut smem_ = smem;
                            smem_.k = smem.l;
                            smem_.l = smem.k;
                            let new_smem_ = explicit_backward_ext(fmi, bwt, smem_, 3 - a);
                            let mut new_smem = new_smem_;
                            new_smem.k = new_smem_.l;
                            new_smem.l = new_smem_.k;
                            new_smem.n = u32::try_from(j).expect("n");
                            smem = new_smem;
                            if (smem.s < i64::from(max_intv_array[i]))
                                && ((i32::try_from(smem.n).expect("n")
                                    - i32::try_from(smem.m).expect("m")
                                    + 1)
                                    >= min_seed_len)
                            {
                                if smem.s > 0 {
                                    out.push(smem);
                                }
                                break;
                            }
                        } else {
                            break;
                        }
                    }
                }
                x = next_x;
            }
        }
        out
    }

    #[test]
    fn compare_smem_orders_by_rid_then_m_then_reverse_n() {
        let a = SMEM {
            rid: 1,
            m: 5,
            n: 10,
            ..Default::default()
        };
        let b = SMEM {
            rid: 2,
            m: 1,
            n: 1,
            ..Default::default()
        };
        let c = SMEM {
            rid: 1,
            m: 6,
            n: 1,
            ..Default::default()
        };
        let d = SMEM {
            rid: 1,
            m: 5,
            n: 8,
            ..Default::default()
        };
        let e = SMEM {
            rid: 1,
            m: 5,
            n: 10,
            ..Default::default()
        };

        assert_eq!(super::compare_smem(&a, &b), -1);
        assert_eq!(super::compare_smem(&b, &a), 1);
        assert_eq!(super::compare_smem(&a, &c), -1);
        assert_eq!(super::compare_smem(&c, &a), 1);
        assert_eq!(super::compare_smem(&a, &d), -1);
        assert_eq!(super::compare_smem(&d, &a), 1);
        assert_eq!(super::compare_smem(&a, &e), 0);
    }

    #[test]
    fn sort_smems_sorts_each_thread_slice_only() {
        let fmi = FMI_search::default();
        let mut entries = vec![
            SMEM {
                rid: 1,
                m: 8,
                n: 2,
                ..Default::default()
            },
            SMEM {
                rid: 0,
                m: 9,
                n: 1,
                ..Default::default()
            },
            SMEM {
                rid: 0,
                m: 9,
                n: 3,
                ..Default::default()
            },
            SMEM {
                rid: 3,
                m: 4,
                n: 1,
                ..Default::default()
            },
            SMEM {
                rid: 2,
                m: 7,
                n: 5,
                ..Default::default()
            },
            SMEM {
                rid: 2,
                m: 7,
                n: 8,
                ..Default::default()
            },
            SMEM {
                rid: 99,
                m: 99,
                n: 99,
                ..Default::default()
            },
            SMEM {
                rid: 88,
                m: 88,
                n: 88,
                ..Default::default()
            },
        ];
        let counts = vec![3_i64, 3_i64];
        fmi.sort_smems(&mut entries, &counts, 4, 2, 2);

        assert_eq!(
            &entries[0..3]
                .iter()
                .map(|s| (s.rid, s.m, s.n))
                .collect::<Vec<_>>(),
            &vec![(0, 9, 3), (0, 9, 1), (1, 8, 2)]
        );
        assert_eq!(
            &entries[4..7]
                .iter()
                .map(|s| (s.rid, s.m, s.n))
                .collect::<Vec<_>>(),
            &vec![(2, 7, 8), (2, 7, 5), (99, 99, 99)]
        );
        assert_eq!((entries[3].rid, entries[7].rid), (3, 88));
    }

    fn small_index(seq: &[u8]) -> (FMI_search, Vec<u8>) {
        let fasta = [b">chr1\n", seq, b"\n"].concat();
        let (bns, pac) = crate::bwa_mem2::bntseq::pack_forward_reference(&fasta[..]).unwrap();
        FMI_search::from_packed_reference(bns, pac).unwrap()
    }

    #[test]
    fn suffix_array_lookups_are_right_everywhere() {
        let (fmi, reference) = small_index(b"ACGGTTAACCATGCATGGACTTACGATCGGATTACAGATTACACCGTA");
        let len = reference.len() as i64;
        let mut suffixes: Vec<_> = (0..=reference.len()).collect();
        suffixes.sort_by_key(|&pos| &reference[pos..]);
        let expected: Vec<_> = suffixes.iter().map(|&pos| pos as i64).collect();

        let whole = SMEM {
            k: 0,
            s: len + 1,
            ..Default::default()
        };
        let mut coords = Vec::new();
        let (mut count, mut id) = (0, 0);
        let max_occ = len as i32 + 1;
        fmi.get_sa_entries_prefetch(&[whole], &mut coords, &mut count, 1, max_occ, 0, &mut id);
        assert_eq!(coords[..count as usize], expected);
        for (pos, &entry) in expected.iter().enumerate() {
            assert_eq!(fmi.get_sa_entry_compressed(pos as i64, 0), entry);
        }
    }

    #[test]
    fn damaged_indexes_are_errors() {
        let dir = std::env::temp_dir().join(format!("bwa_mem2_rs_damaged_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let prefix = dir.join("ref").to_str().unwrap().to_string();
        let seq = b"ACGGTTAACCATGCATGGACTTACGATCGGATTACAGATTACACCGTAGGCATCGATTTAGC";
        bns_fasta2bntseq(&[b">chr1\n", &seq[..], b"\n"].concat()[..], &prefix, 1).unwrap();
        FMI_search::ctor(&prefix).build_index().unwrap();
        let load = || {
            let mut fmi = FMI_search::ctor(&prefix);
            fmi.load_index().map(|()| fmi)
        };
        assert!(load().unwrap().check_contents().is_ok());

        let path = format!("{prefix}.bwt.2bit.64");
        let good = fs::read(&path).unwrap();
        let header = 0..48;
        let last_block = 48 + (seq.len() * 2 / 64) * 64..48 + (seq.len() * 2 / 64 + 1) * 64;
        let sentinel = good.len() - 8..good.len();
        for at in header.chain(last_block).chain(sentinel) {
            let mut bad = good.clone();
            bad[at] ^= 0x80;
            fs::write(&path, bad).unwrap();
            // A flipped bit of the last block may cancel out only in the unused part.
            if let Ok(fmi) = load() {
                assert!(fmi.check_contents().is_err(), "byte {at}");
            }
        }
        fs::write(&path, &good).unwrap();
        // Entries within the range, but in the wrong order
        let mut fmi = load().unwrap();
        fmi.sa_ls_word.reverse();
        assert!(fmi.check_contents().is_err());
        let mut fmi = load().unwrap();
        fmi.sentinel_index ^= 4;
        assert!(fmi.check_contents().is_err());
        // Another reference of the same length
        let mut fmi = load().unwrap();
        let mut reference = fs::read(format!("{prefix}.0123")).unwrap();
        fmi.check_reference(&reference).unwrap();
        reference[70] ^= 1;
        assert!(fmi.check_reference(&reference).is_err());
        fmi.base.idx.pac.fill(0);
        assert!(fmi.check_contents().is_err());
        for len in [0, 7, 47, good.len() - 1] {
            fs::write(&path, &good[..len]).unwrap();
            assert!(load().is_err(), "{len} bytes");
        }
        fs::write(&path, &good).unwrap();
        for suffix in ["ann", "amb", "pac"] {
            let path = format!("{prefix}.{suffix}");
            let good = fs::read(&path).unwrap();
            fs::write(&path, &good[..good.len() / 2]).unwrap();
            assert!(load().is_err(), "{suffix}");
            fs::remove_file(&path).unwrap();
            assert!(load().is_err(), "{suffix}");
            fs::write(&path, &good).unwrap();
        }
        load().unwrap();
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn build_index_creates_expected_marker_file() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let mut pac = std::fs::File::create(dir.join("ref.pac")).expect("create pac");
        pac.write_all(&[(0 << 6) | (1 << 4) | (2 << 2) | 3, 0, 0])
            .expect("write pac");
        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        let pac = fs::read(dir.join("ref.pac")).unwrap();
        assert_eq!(FMI_search::pac_seq_len(&pac), Some(4));
        let seq = FMI_search::pac2nt(dir.join("ref.pac").to_str().expect("utf8")).unwrap();
        assert_eq!(seq, "ACGTACGT");
        fmi.build_index().unwrap();
        assert!(dir.join("ref.bwt.2bit.64").is_file());
        assert!(dir.join("ref.0123").is_file());
        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn load_index_round_trips_generated_index_and_reference_metadata() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_load_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let l_pac = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();
        assert_eq!(l_pac, 10);

        let mut built = FMI_search::ctor(prefix.to_str().expect("utf8"));
        built.build_index().unwrap();

        let mut loaded = FMI_search::ctor(prefix.to_str().expect("utf8"));
        loaded.load_index().unwrap();

        assert_eq!(loaded.reference_seq_len, 21);
        assert_eq!(loaded.sentinel_index, built.sentinel_index);
        assert_eq!(loaded.count, built.count.map(|x| x + 1));
        assert_eq!(loaded.cp_occ, built.cp_occ);
        assert_eq!(loaded.sa_ls_word, built.sa_ls_word);
        assert_eq!(loaded.sa_ms_byte, built.sa_ms_byte);
        assert_eq!(loaded.one_hot_mask_array.len(), 64);
        assert_eq!(loaded.base.idx.pac.len(), 3);
        let bns = loaded.base.idx.bns.as_ref().expect("loaded bns");
        assert_eq!(bns.n_seqs, 2);
        assert_eq!(bns.anns[0].name, "chr1");
        assert_eq!(bns.anns[1].name, "chr2");

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_sa_entry_compressed_matches_expected_suffix_array_positions() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_sa_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut built = FMI_search::ctor(prefix.to_str().expect("utf8"));
        built.build_index().unwrap();

        let (_reference_seq, sa_bwt) = reference_and_sa(&prefix);
        let mut loaded = FMI_search::ctor(prefix.to_str().expect("utf8"));
        loaded.load_index().unwrap();

        for (pos, expected) in sa_bwt.iter().enumerate() {
            assert_eq!(
                loaded.get_sa_entry_compressed(i64::try_from(pos).expect("pos"), 0),
                *expected,
                "compressed sa mismatch at pos {pos}"
            );
        }

        for pos in (0..sa_bwt.len()).step_by(8) {
            assert_eq!(
                loaded.get_sa_entry(i64::try_from(pos >> 3).expect("compressed idx")),
                sa_bwt[pos],
                "direct compressed slot mismatch at pos {pos}"
            );
        }

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn build_index_sorts_ambiguous_reference_by_ascii_sequence() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_ambiguous_sa_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nTNGCATNA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut built = FMI_search::ctor(prefix.to_str().expect("utf8"));
        built.build_index().unwrap();

        let (_reference_seq, sa_bwt) = reference_and_sa(&prefix);
        let mut loaded = FMI_search::ctor(prefix.to_str().expect("utf8"));
        loaded.load_index().unwrap();

        for (pos, expected) in sa_bwt.iter().enumerate() {
            assert_eq!(
                loaded.get_sa_entry_compressed(i64::try_from(pos).expect("pos"), 0),
                *expected,
                "ambiguous reference SA mismatch at BWT pos {pos}"
            );
        }

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn call_one_step_walks_until_a_compressed_sa_slot() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_step_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        for pos in 0..usize::try_from(fmi.reference_seq_len).expect("ref len") {
            let mut working = i64::try_from(pos).expect("pos");
            let mut sa_entry = 0_i64;
            let mut offset = 0_i64;
            loop {
                let quit = fmi.call_one_step(working, &mut sa_entry, &mut offset);
                if quit != 0 {
                    assert_eq!(
                        sa_entry,
                        expected_prefetch_sa_entry(&fmi, i64::try_from(pos).expect("pos")),
                        "call_one_step mismatch at pos {pos}"
                    );
                    break;
                }
                working = sa_entry;
            }
        }

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn prefetch_and_direct_compressed_entry_collection_match() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_collect_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let smems = vec![
            SMEM {
                k: 0,
                s: 5,
                ..Default::default()
            },
            SMEM {
                k: 6,
                s: 7,
                ..Default::default()
            },
        ];

        let mut direct = Vec::new();
        let mut direct_count = 0_i32;
        fmi.get_sa_entries_l1177(
            &smems,
            &mut direct,
            &mut direct_count,
            smems.len() as u32,
            3,
            0,
        );

        let mut prefetched = Vec::new();
        let mut prefetched_count = 0_i64;
        let mut id = 0_i64;
        fmi.get_sa_entries_prefetch(
            &smems,
            &mut prefetched,
            &mut prefetched_count,
            smems.len() as i64,
            3,
            0,
            &mut id,
        );

        let expected_prefetched: Vec<i64> = vec![
            expected_prefetch_sa_entry(&fmi, 0),
            expected_prefetch_sa_entry(&fmi, 1),
            expected_prefetch_sa_entry(&fmi, 2),
            expected_prefetch_sa_entry(&fmi, 6),
            expected_prefetch_sa_entry(&fmi, 8),
            expected_prefetch_sa_entry(&fmi, 10),
        ];

        assert_eq!(direct, vec![20, 12, 8, 13, 17, 5]);
        assert_eq!(prefetched, expected_prefetched);
        assert_eq!(prefetched_count, i64::from(direct_count));
        assert_eq!(id, prefetched_count);

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_sa_entries_direct_positions_match_scalar_lookup() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_entries_pos_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let positions = vec![0_i64, 1, 2];
        let mut coords = Vec::new();
        fmi.get_sa_entries_l1062(&positions, &mut coords, positions.len() as u32, 1);
        let expected: Vec<i64> = positions.iter().map(|&p| fmi.get_sa_entry(p)).collect();
        assert_eq!(coords, expected);

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn backward_ext_matches_bwt_interval_math_for_real_index() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_backward_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let (reference_seq, sa_bwt) = reference_and_sa(&prefix);
        let bwt = bwt_from_sa(&reference_seq, &sa_bwt);

        for seed_base in 0_u8..4 {
            let smem = SMEM {
                k: fmi.count[usize::from(seed_base)],
                l: fmi.count[usize::from(3 - seed_base)],
                s: fmi.count[usize::from(seed_base) + 1] - fmi.count[usize::from(seed_base)],
                ..Default::default()
            };

            for ext_base in 0_u8..4 {
                let actual = fmi.backward_ext(smem, ext_base);

                let sp = usize::try_from(smem.k).expect("sp");
                let ep = usize::try_from(smem.k + smem.s).expect("ep");
                let mut exp_k = [0_i64; 4];
                let mut exp_s = [0_i64; 4];
                for b in 0..4_u8 {
                    let occ_sp = bwt[..sp].iter().filter(|&&x| x == b).count() as i64;
                    let occ_ep = bwt[..ep].iter().filter(|&&x| x == b).count() as i64;
                    exp_k[usize::from(b)] = fmi.count[usize::from(b)] + occ_sp;
                    exp_s[usize::from(b)] = occ_ep - occ_sp;
                }

                let mut exp_l = [0_i64; 4];
                let sentinel_offset =
                    if smem.k <= fmi.sentinel_index && (smem.k + smem.s) > fmi.sentinel_index {
                        1
                    } else {
                        0
                    };
                exp_l[3] = smem.l + sentinel_offset;
                exp_l[2] = exp_l[3] + exp_s[3];
                exp_l[1] = exp_l[2] + exp_s[2];
                exp_l[0] = exp_l[1] + exp_s[1];

                assert_eq!(actual.k, exp_k[usize::from(ext_base)]);
                assert_eq!(actual.l, exp_l[usize::from(ext_base)]);
                assert_eq!(actual.s, exp_s[usize::from(ext_base)]);
            }
        }

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn bwt_seed_strategy_matches_explicit_interval_walk() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_seed_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let (reference_seq, sa_bwt) = reference_and_sa(&prefix);
        let bwt = bwt_from_sa(&reference_seq, &sa_bwt);
        let enc_qdb = vec![0_u8, 1, 2, 3, 0, 1];
        let seqs = vec![bseq1_t {
            l_seq: 6,
            ..Default::default()
        }];
        let max_intv = vec![2_i32];
        let query_offsets = vec![0_i32];

        let mut actual = Vec::new();
        let num = fmi.bwt_seed_strategy_all_pos_one_thread(
            &enc_qdb,
            &max_intv,
            1,
            &seqs,
            &query_offsets,
            2,
            &mut actual,
        );

        let expected =
            explicit_seed_strategy(&fmi, &bwt, &enc_qdb, &max_intv, &seqs, &query_offsets, 2);
        assert_eq!(num, i64::try_from(expected.len()).expect("expected len"));
        assert_eq!(actual, expected);

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_smems_one_pos_advances_queries_and_emits_matches() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_onepos_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let enc_qdb = vec![0_u8, 1, 2, 3, 0, 1];
        let seqs = vec![bseq1_t {
            l_seq: 6,
            ..Default::default()
        }];
        let query_offsets = vec![0_i32];
        let mut query_pos = vec![0_i16];
        let mut min_intv = vec![2_i32];
        let mut rid = vec![0_i32];
        let mut matches = Vec::new();
        let mut total = 0_i64;

        fmi.get_smems_one_pos_one_thread(
            &enc_qdb,
            &mut query_pos,
            &mut min_intv,
            &mut rid,
            1,
            1,
            &seqs,
            &query_offsets,
            6,
            2,
            &mut matches,
            &mut total,
            &mut Vec::new(),
        );

        assert_eq!(total, i64::try_from(matches.len()).expect("matches len"));
        assert!(!matches.is_empty());
        assert!(query_pos[0] > 0);
        for smem in &matches {
            assert_eq!(smem.rid, 0);
            assert!(smem.n >= smem.m);
            assert!(smem.s > 0);
        }

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_smems_all_pos_matches_manual_one_pos_driver() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_allpos_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let enc_qdb = vec![0_u8, 1, 2, 3, 0, 1, 3, 3, 0, 0];
        let seqs = vec![
            bseq1_t {
                l_seq: 6,
                ..Default::default()
            },
            bseq1_t {
                l_seq: 4,
                ..Default::default()
            },
        ];
        let query_offsets = vec![0_i32, 6_i32];

        let mut all_min_intv = vec![2_i32, 2_i32];
        let mut all_rid = vec![0_i32, 1_i32];
        let mut all_matches = Vec::new();
        let mut all_total = 0_i64;
        fmi.get_smems_all_pos_one_thread(
            &enc_qdb,
            &mut all_min_intv,
            &mut all_rid,
            2,
            2,
            &seqs,
            &query_offsets,
            6,
            2,
            &mut all_matches,
            &mut all_total,
        );

        let mut manual_query_pos = vec![0_i16, 0_i16];
        let mut manual_min_intv = vec![2_i32, 2_i32];
        let mut manual_rid = vec![0_i32, 1_i32];
        let mut manual_total = 0_i64;
        let mut manual_matches = Vec::new();
        let mut num_active = 2_i32;
        loop {
            let mut tail = 0_usize;
            for head in 0..usize::try_from(num_active).expect("num_active") {
                let readlength = seqs[usize::try_from(manual_rid[head]).expect("rid")].l_seq;
                if i32::from(manual_query_pos[head]) < readlength {
                    manual_rid[tail] = manual_rid[head];
                    manual_query_pos[tail] = manual_query_pos[head];
                    manual_min_intv[tail] = manual_min_intv[head];
                    tail += 1;
                }
            }
            fmi.get_smems_one_pos_one_thread(
                &enc_qdb,
                &mut manual_query_pos[..tail],
                &mut manual_min_intv[..tail],
                &mut manual_rid[..tail],
                i32::try_from(tail).expect("tail"),
                2,
                &seqs,
                &query_offsets,
                6,
                2,
                &mut manual_matches,
                &mut manual_total,
                &mut Vec::new(),
            );
            num_active = i32::try_from(tail).expect("tail");
            if num_active <= 0 {
                break;
            }
        }

        assert_eq!(all_total, manual_total);
        assert_eq!(all_matches, manual_matches);

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_smems_records_per_thread_counts_and_layout() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_getsmems_layout_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let readlength = 6_i32;
        let enc_qdb = vec![0_u8, 1, 2, 3, 0, 1, 3, 3, 0, 0, 0, 0];
        let mut matches = Vec::new();
        let mut totals = Vec::new();
        fmi.get_smems(&enc_qdb, 2, 2, readlength, 2, 2, &mut matches, &mut totals);

        assert_eq!(totals.len(), 2);
        let sum: i64 = totals.iter().sum();
        let mut populated = 0_i64;
        for tid in 0..2_usize {
            let per_thread_quota = (2 + (2 - 1)) / 2;
            let first = i32::try_from(tid).expect("tid") * per_thread_quota;
            let base = usize::try_from(first * readlength).expect("base");
            for idx in 0..usize::try_from(totals[tid]).expect("tid count") {
                assert!(matches[base + idx].s >= 0);
                populated += 1;
            }
        }
        assert_eq!(sum, populated);

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_smems_is_stable_across_thread_counts_after_sort() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_getsmems_threads_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let readlength = 6_i32;
        let enc_qdb = vec![0_u8, 1, 2, 3, 0, 1, 3, 3, 0, 0, 0, 0];

        let mut matches1 = Vec::new();
        let mut totals1 = Vec::new();
        fmi.get_smems(
            &enc_qdb,
            2,
            2,
            readlength,
            2,
            1,
            &mut matches1,
            &mut totals1,
        );
        fmi.sort_smems(&mut matches1, &totals1, 2, readlength, 1);
        let total1: usize = totals1
            .iter()
            .map(|&x| usize::try_from(x).expect("x"))
            .sum();
        let out1 = matches1[..total1].to_vec();

        let mut matches2 = Vec::new();
        let mut totals2 = Vec::new();
        fmi.get_smems(
            &enc_qdb,
            2,
            2,
            readlength,
            2,
            2,
            &mut matches2,
            &mut totals2,
        );
        fmi.sort_smems(&mut matches2, &totals2, 2, readlength, 2);
        let mut out2 = Vec::new();
        for tid in 0..2_usize {
            let per_thread_quota = (2 + (2 - 1)) / 2;
            let first = i32::try_from(tid).expect("tid") * per_thread_quota;
            let base = usize::try_from(first * readlength).expect("base");
            let len = usize::try_from(totals2[tid]).expect("len");
            out2.extend_from_slice(&matches2[base..base + len]);
        }
        out2.sort_by(|a, b| super::compare_smem(a, b).cmp(&0));

        let mut out1_sorted = out1;
        out1_sorted.sort_by(|a, b| super::compare_smem(a, b).cmp(&0));
        assert_eq!(out1_sorted, out2);

        fs::remove_dir_all(&dir).expect("cleanup");
    }

    #[test]
    fn get_sa_entries_plain_smem_ranges_match_scalar_lookup() {
        let mut dir = std::env::temp_dir();
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock before epoch")
            .as_nanos();
        dir.push(format!("bwa_mem2_rs_fmi_entries_smem_{nanos}"));
        fs::create_dir_all(&dir).expect("create temp dir");
        let prefix = dir.join("ref");
        let fasta = b">chr1\nACGTAC\n>chr2\nTTAA\n";
        let _ = bns_fasta2bntseq(
            Cursor::new(fasta.as_slice()),
            prefix.to_str().expect("utf8"),
            1,
        )
        .unwrap();

        let mut fmi = FMI_search::ctor(prefix.to_str().expect("utf8"));
        fmi.build_index().unwrap();
        fmi.load_index().unwrap();

        let smems = vec![
            SMEM {
                k: 0,
                s: 2,
                ..Default::default()
            },
            SMEM {
                k: 2,
                s: 1,
                ..Default::default()
            },
        ];
        let mut coords = Vec::new();
        let mut coord_counts = Vec::new();
        fmi.get_sa_entries_l1077(
            &smems,
            &mut coords,
            &mut coord_counts,
            smems.len() as u32,
            3,
        );

        assert_eq!(coord_counts, vec![2, 1]);
        let expected = vec![
            fmi.get_sa_entry(0),
            fmi.get_sa_entry(1),
            fmi.get_sa_entry(2),
        ];
        assert_eq!(coords, expected);

        fs::remove_dir_all(&dir).expect("cleanup");
    }
}
