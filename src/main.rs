use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;

use ahash::RandomState;
use anyhow::{Context, Result, anyhow};
use clap::Parser;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use zstd::Encoder;

#[derive(Parser, Debug)]
#[command(name = "snpmer", version, about = "Detect central-base SNP kmers")]
struct Args {
    /// Input FASTA file (optionally .gz)
    #[arg(short, long)]
    input: PathBuf,

    /// Output zstd-compressed FASTA file path
    #[arg(short, long)]
    output: PathBuf,

    /// K-mer length (must be odd and fit into 2*(k-1) bits <= 128)
    #[arg(short, long, default_value_t = 21)]
    k: usize,

    /// Compression level for zstd (1-21)
    #[arg(long, default_value_t = 3)]
    compression_level: i32,

    /// Override rayon worker threads
    #[arg(long)]
    threads: Option<usize>,

    /// Number of hash-map shards (power of two)
    #[arg(long, default_value_t = 8192)]
    shards: usize,

    /// Maximum number of distinct (k-1)-mer keys to keep indexed at once; 0 disables the limit
    #[arg(long, default_value_t = 10_000_000_000, alias = "max-kmers")]
    max_indexed_kmers: u64,
}

type FastMap = std::collections::HashMap<u32, u8, RandomState>;

const CHUNK_BASES: usize = 8 * 1024 * 1024;
const CHUNK_RECORDS_MAX: usize = 16_384;
const STARTS_PER_TASK: usize = 256 * 1024;

#[derive(Debug)]
struct EncodedSeq {
    codes: Vec<u8>,
    valid: Vec<u8>,
}

#[derive(Clone, Copy, Debug)]
struct WorkItem {
    seq_idx: usize,
    start: usize,
    end: usize,
}

fn main() -> Result<()> {
    let args = Args::parse();

    if args.k < 3 || args.k % 2 == 0 {
        return Err(anyhow!("k must be odd and >= 3"));
    }
    if (args.k - 1) * 2 > 128 {
        return Err(anyhow!(
            "k={} is too large to fit into u128 (max 65)",
            args.k
        ));
    }

    if let Some(t) = args.threads {
        if NonZeroUsize::new(t).is_none() {
            return Err(anyhow!("threads must be > 0"));
        }
        rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build_global()
            .context("failed to set rayon thread pool size")?;
    }

    let shard_count = args.shards.next_power_of_two().max(1);

    let key_bits = (args.k - 1) * 2;
    let shard_bits = shard_count.trailing_zeros() as usize;
    if key_bits > shard_bits + 32 {
        return Err(anyhow!(
            "k={} too large for shard_count={} to fit 32-bit quotient ({} bits > 32+{}); \
             reduce k or increase shards",
            args.k,
            shard_count,
            key_bits,
            shard_bits
        ));
    }

    let mid = args.k / 2;
    let shard_mask = (shard_count as u128).saturating_sub(1);

    let mut encoder =
        Encoder::new(File::create(&args.output)?, args.compression_level).with_context(|| {
            format!(
                "failed to create output zstd file {}",
                args.output.display()
            )
        })?;
    let zstd_workers = args
        .threads
        .unwrap_or_else(|| rayon::current_num_threads())
        .min(u32::MAX as usize) as u32;
    encoder.multithread(zstd_workers).with_context(|| {
        format!("failed to enable zstd multithreading ({zstd_workers} workers)")
    })?;
    let mut writer = std::io::BufWriter::new(encoder.auto_finish());

    let mut pending: Vec<ShardRange> = vec![ShardRange::new(0, shard_count)];
    let mut pass: usize = 0;
    let mut total_keys: u64 = 0;
    let mut snpmer_count: u64 = 0;

    while let Some(range) = pending.pop() {
        pass += 1;
        let range_start = range.start;
        let range_end = range.end;
        eprintln!(
            "pass {}: indexing shards [{}..{}) ({} shards)",
            pass,
            range_start,
            range_end,
            range.len()
        );

        let (final_range, shards) = index_partition(
            &args.input,
            args.k,
            mid,
            shard_bits,
            shard_mask,
            shard_count,
            range,
            args.max_indexed_kmers,
            &mut pending,
        )
        .with_context(|| {
            format!(
                "failed while processing shards [{}..{})",
                range_start, range_end
            )
        })?;

        total_keys += shards.iter().map(|m| m.len() as u64).sum::<u64>();
        write_partition_results(
            &mut writer,
            shards,
            final_range,
            shard_count,
            args.k,
            mid,
            &mut snpmer_count,
        )?;
    }

    eprintln!(
        "processed keys: {}, SNPmers written: {}, shards: {}",
        total_keys, snpmer_count, shard_count
    );

    Ok(())
}

fn make_reader(path: &PathBuf) -> Result<Box<dyn BufRead + Send>> {
    let file = File::open(path)?;
    let reader: Box<dyn BufRead + Send> = if path
        .extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
    {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    Ok(reader)
}

fn new_shard_vec(size: usize) -> Vec<FastMap> {
    let mut shards = Vec::with_capacity(size);
    for _ in 0..size {
        shards.push(FastMap::with_hasher(RandomState::new()));
    }
    shards
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ShardRange {
    start: usize,
    end: usize,
}

impl ShardRange {
    fn new(start: usize, end: usize) -> Self {
        Self { start, end }
    }

    fn len(&self) -> usize {
        self.end.saturating_sub(self.start)
    }

    fn contains(&self, shard_idx: usize) -> bool {
        shard_idx >= self.start && shard_idx < self.end
    }
}

struct FastaReader<R: BufRead + Send> {
    reader: R,
    pending_header: Option<String>,
    finished: bool,
}

impl<R: BufRead + Send> FastaReader<R> {
    fn new(reader: R) -> Self {
        Self {
            reader,
            pending_header: None,
            finished: false,
        }
    }
}

impl<R: BufRead + Send> Iterator for FastaReader<R> {
    type Item = Result<Vec<u8>>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }

        let mut line = String::new();
        if self.pending_header.is_none() {
            loop {
                line.clear();
                let bytes = match self.reader.read_line(&mut line) {
                    Ok(b) => b,
                    Err(e) => {
                        self.finished = true;
                        return Some(Err(e.into()));
                    }
                };
                if bytes == 0 {
                    self.finished = true;
                    return None;
                }
                if line.starts_with('>') {
                    break;
                }
            }
        } else {
            line = self.pending_header.take().unwrap();
        }

        let mut seq = Vec::new();
        loop {
            line.clear();
            match self.reader.read_line(&mut line) {
                Ok(0) => {
                    self.finished = true;
                    return Some(Ok(seq));
                }
                Ok(_) => {
                    if line.starts_with('>') {
                        self.pending_header = Some(line);
                        return Some(Ok(seq));
                    }
                    seq.extend(line.trim_end().as_bytes());
                }
                Err(e) => {
                    self.finished = true;
                    return Some(Err(e.into()));
                }
            }
        }
    }
}

#[inline]
fn encode_base(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
#[cfg(test)]
fn build_key(codes: &[u8], start: usize, k: usize, mid: usize) -> u128 {
    let mut key: u128 = 0;
    let end = start + k;
    let center = start + mid;
    for idx in start..end {
        if idx == center {
            continue;
        }
        key = (key << 2) | codes[idx] as u128;
    }
    key
}

#[inline]
#[cfg(test)]
fn build_rc_key(codes: &[u8], start: usize, k: usize, mid: usize) -> u128 {
    let mut key: u128 = 0;
    let end = start + k;
    let center = start + mid;
    for idx in (start..end).rev() {
        if idx == center {
            continue;
        }
        let comp = 3u128 - codes[idx] as u128;
        key = (key << 2) | comp;
    }
    key
}

#[inline]
#[cfg(test)]
fn canonical_key_and_center(codes: &[u8], start: usize, k: usize, mid: usize) -> (u128, u8) {
    let fwd = build_key(codes, start, k, mid);
    let rev = build_rc_key(codes, start, k, mid);
    if fwd <= rev {
        (fwd, codes[start + mid])
    } else {
        (rev, 3 - codes[start + mid])
    }
}

#[inline]
#[cfg(test)]
fn split_key_to_shard(key: u128, shard_count: usize) -> (usize, u32) {
    let shard_bits = shard_count.trailing_zeros() as usize;
    let shard_mask = (shard_count as u128).saturating_sub(1);
    split_key_to_shard_pow2(key, shard_bits, shard_mask)
}

#[inline]
fn split_key_to_shard_pow2(key: u128, shard_bits: usize, shard_mask: u128) -> (usize, u32) {
    debug_assert!(shard_bits <= 128);
    let shard_idx = (key & shard_mask) as usize;
    let quotient = (key >> shard_bits) as u32;
    (shard_idx, quotient)
}

#[inline]
fn restore_key_from_shard(quotient: u32, shard_idx: usize, shard_count: usize) -> u128 {
    (quotient as u128) * shard_count as u128 + shard_idx as u128
}

fn index_partition(
    input: &PathBuf,
    k: usize,
    mid: usize,
    shard_bits: usize,
    shard_mask: u128,
    shard_count: usize,
    mut range: ShardRange,
    max_indexed_kmers: u64,
    pending: &mut Vec<ShardRange>,
) -> Result<(ShardRange, Vec<FastMap>)> {
    let reader =
        make_reader(input).with_context(|| format!("failed to open {}", input.display()))?;
    let fasta_iter = FastaReader::new(reader);

    let mut shards = new_shard_vec(range.len());
    let mut indexed_keys: u64 = 0;

    let mut chunk: Vec<Vec<u8>> = Vec::with_capacity(CHUNK_RECORDS_MAX.min(1024));
    let mut chunk_bases: usize = 0;

    for record in fasta_iter {
        let seq = record?;
        chunk_bases = chunk_bases.saturating_add(seq.len());
        chunk.push(seq);

        if chunk_bases >= CHUNK_BASES || chunk.len() >= CHUNK_RECORDS_MAX {
            process_chunk(
                std::mem::take(&mut chunk),
                &mut range,
                &mut shards,
                &mut indexed_keys,
                k,
                mid,
                shard_bits,
                shard_mask,
                shard_count,
                max_indexed_kmers,
                pending,
            )?;
            chunk_bases = 0;
        }
    }

    if !chunk.is_empty() {
        process_chunk(
            chunk,
            &mut range,
            &mut shards,
            &mut indexed_keys,
            k,
            mid,
            shard_bits,
            shard_mask,
            shard_count,
            max_indexed_kmers,
            pending,
        )?;
    }

    Ok((range, shards))
}

fn process_chunk(
    chunk: Vec<Vec<u8>>,
    range: &mut ShardRange,
    shards: &mut Vec<FastMap>,
    indexed_keys: &mut u64,
    k: usize,
    mid: usize,
    shard_bits: usize,
    shard_mask: u128,
    shard_count: usize,
    max_indexed_kmers: u64,
    pending: &mut Vec<ShardRange>,
) -> Result<()> {
    if chunk.is_empty() {
        return Ok(());
    }

    let half_bits = 2 * mid;
    let half_mask = if half_bits == 64 {
        u64::MAX
    } else {
        (1u64 << half_bits) - 1
    };
    let insert_shift = half_bits.saturating_sub(2);

    let encoded: Vec<EncodedSeq> = chunk
        .into_par_iter()
        .map(|seq| {
            let mut codes = vec![0u8; seq.len()];
            let mut valid = vec![0u8; seq.len()];
            for (i, &b) in seq.iter().enumerate() {
                if let Some(v) = encode_base(b) {
                    codes[i] = v;
                    valid[i] = 1;
                }
            }
            EncodedSeq { codes, valid }
        })
        .collect();

    let work = build_work_items(&encoded, k, STARTS_PER_TASK);
    if work.is_empty() {
        return Ok(());
    }

    #[derive(Default)]
    struct LocalState {
        shards: Vec<FastMap>,
    }

    let range_snapshot = *range;
    let local_shards = work
        .into_par_iter()
        .fold(
            || LocalState {
                shards: new_shard_vec(range_snapshot.len()),
            },
            |mut state, item| {
                let seq = &encoded[item.seq_idx];
                process_encoded_segment_into_range(
                    &seq.codes,
                    &seq.valid,
                    item.start,
                    item.end,
                    k,
                    mid,
                    half_bits,
                    half_mask,
                    insert_shift,
                    shard_bits,
                    shard_mask,
                    range_snapshot,
                    &mut state.shards,
                );
                state
            },
        )
        .map(|state| state.shards)
        .reduce(
            || new_shard_vec(range_snapshot.len()),
            |mut left, right| {
                merge_shards(&mut left, right);
                left
            },
        );

    *indexed_keys += merge_shards_count(shards, local_shards);
    enforce_kmer_limit(
        shard_count,
        range,
        shards,
        indexed_keys,
        max_indexed_kmers,
        pending,
    )?;

    Ok(())
}

fn build_work_items(encoded: &[EncodedSeq], k: usize, starts_per_task: usize) -> Vec<WorkItem> {
    let mut work = Vec::new();
    for (seq_idx, seq) in encoded.iter().enumerate() {
        if seq.codes.len() < k {
            continue;
        }
        let total_starts = seq.codes.len() - k + 1;
        let mut start = 0usize;
        while start < total_starts {
            let end = (start + starts_per_task).min(total_starts);
            work.push(WorkItem { seq_idx, start, end });
            start = end;
        }
    }
    work
}

fn process_encoded_segment_into_range(
    codes: &[u8],
    valid: &[u8],
    start_begin: usize,
    start_end: usize,
    k: usize,
    mid: usize,
    half_bits: usize,
    half_mask: u64,
    insert_shift: usize,
    shard_bits: usize,
    shard_mask: u128,
    range: ShardRange,
    shards: &mut [FastMap],
) {
    if start_begin >= start_end || shards.is_empty() {
        return;
    }

    let mut invalid = 0usize;
    for &v in &valid[start_begin..start_begin + k] {
        if v == 0 {
            invalid += 1;
        }
    }

    let mut left_half: u64 = 0;
    for &code in &codes[start_begin..start_begin + mid] {
        left_half = (left_half << 2) | code as u64;
    }
    let mut center_code: u8 = codes[start_begin + mid];
    let mut right_half: u64 = 0;
    for &code in &codes[start_begin + mid + 1..start_begin + k] {
        right_half = (right_half << 2) | code as u64;
    }

    let mut rc_left_half: u64 = 0;
    for &code in codes[start_begin + mid + 1..start_begin + k].iter().rev() {
        rc_left_half = (rc_left_half << 2) | (3 - code) as u64;
    }
    let mut rc_right_half: u64 = 0;
    for &code in codes[start_begin..start_begin + mid].iter().rev() {
        rc_right_half = (rc_right_half << 2) | (3 - code) as u64;
    }

    for start in start_begin..start_end {
        if invalid == 0 {
            let fwd_key = ((left_half as u128) << half_bits) | right_half as u128;
            let rev_key = ((rc_left_half as u128) << half_bits) | rc_right_half as u128;
            let (key, center_bits) = if fwd_key <= rev_key {
                (fwd_key, center_code)
            } else {
                (rev_key, 3 - center_code)
            };

            let (shard_idx, quotient) = split_key_to_shard_pow2(key, shard_bits, shard_mask);
            if range.contains(shard_idx) {
                let mask = 1u8 << center_bits;
                let local_idx = shard_idx - range.start;
                shards[local_idx]
                    .entry(quotient)
                    .and_modify(|v| *v |= mask)
                    .or_insert(mask);
            }
        }

        if start + 1 == start_end {
            break;
        }

        if valid[start] == 0 {
            invalid -= 1;
        }
        if valid[start + k] == 0 {
            invalid += 1;
        }

        let old_center = center_code;
        center_code = ((right_half >> insert_shift) & 0b11) as u8;
        left_half = ((left_half << 2) & half_mask) | old_center as u64;

        let new_end = codes[start + k];
        right_half = ((right_half << 2) & half_mask) | new_end as u64;

        rc_left_half = (rc_left_half >> 2) | ((3 - new_end) as u64) << insert_shift;
        rc_right_half = (rc_right_half >> 2) | ((3 - old_center) as u64) << insert_shift;
    }
}

fn merge_shards(target: &mut [FastMap], sources: Vec<FastMap>) {
    for (dst, src) in target.iter_mut().zip(sources) {
        for (key, mask) in src {
            dst.entry(key).and_modify(|m| *m |= mask).or_insert(mask);
        }
    }
}

fn merge_shards_count(target: &mut [FastMap], sources: Vec<FastMap>) -> u64 {
    use std::collections::hash_map::Entry;

    target
        .par_iter_mut()
        .zip(sources.into_par_iter())
        .map(|(dst, src)| {
            let mut new_keys = 0u64;
            for (key, mask) in src {
                match dst.entry(key) {
                    Entry::Occupied(mut entry) => {
                        *entry.get_mut() |= mask;
                    }
                    Entry::Vacant(entry) => {
                        entry.insert(mask);
                        new_keys += 1;
                    }
                }
            }
            new_keys
        })
        .sum()
}

fn enforce_kmer_limit(
    shard_count: usize,
    range: &mut ShardRange,
    shards: &mut Vec<FastMap>,
    indexed_keys: &mut u64,
    max_indexed_kmers: u64,
    pending: &mut Vec<ShardRange>,
) -> Result<()> {
    if max_indexed_kmers == 0 {
        return Ok(());
    }

    while *indexed_keys > max_indexed_kmers {
        if range.len() <= 1 {
            return Err(anyhow!(
                "--max-indexed-kmers={} too small: shard {} alone exceeds the limit; increase the limit or use more --shards (currently {})",
                max_indexed_kmers,
                range.start,
                shard_count
            ));
        }

        let len = range.len();
        let half = len / 2;
        let split = range.start + half;
        let dropped = ShardRange::new(range.start, split);
        let kept = ShardRange::new(split, range.end);

        eprintln!(
            "limit exceeded ({} > {} keys): deferring shards [{}..{}) and continuing with [{}..{})",
            *indexed_keys, max_indexed_kmers, dropped.start, dropped.end, kept.start, kept.end
        );

        pending.push(dropped);
        *range = kept;

        let kept_maps = shards.split_off(half);
        *shards = kept_maps;

        *indexed_keys = shards.iter().map(|m| m.len() as u64).sum::<u64>();

        refine_pending_ranges(pending, range.len());
    }

    Ok(())
}

fn refine_pending_ranges(pending: &mut Vec<ShardRange>, target_len: usize) {
    if target_len == 0 {
        return;
    }
    let mut refined = Vec::with_capacity(pending.len());
    while let Some(range) = pending.pop() {
        split_range_to_len(range, target_len, &mut refined);
    }
    *pending = refined;
}

fn split_range_to_len(range: ShardRange, target_len: usize, out: &mut Vec<ShardRange>) {
    if range.len() <= target_len {
        out.push(range);
        return;
    }
    let half = range.len() / 2;
    let split = range.start + half;
    split_range_to_len(ShardRange::new(range.start, split), target_len, out);
    split_range_to_len(ShardRange::new(split, range.end), target_len, out);
}

fn write_partition_results(
    writer: &mut dyn Write,
    shards: Vec<FastMap>,
    range: ShardRange,
    shard_count: usize,
    k: usize,
    mid: usize,
    snpmer_count: &mut u64,
) -> Result<()> {
    for (offset, shard) in shards.into_iter().enumerate() {
        let shard_idx = range.start + offset;
        for (quotient, mask) in shard {
            if mask.count_ones() < 2 {
                continue;
            }
            *snpmer_count += 1;
            let full_key = restore_key_from_shard(quotient, shard_idx, shard_count);
            let sequence = build_snpmer_sequence(full_key, mask, k, mid);
            writeln!(writer, ">snpmer_{}|mask={:02X}", *snpmer_count, mask)?;
            writeln!(writer, "{sequence}")?;
        }
    }
    Ok(())
}

fn build_snpmer_sequence(key: u128, mask: u8, k: usize, mid: usize) -> String {
    let mut seq = String::with_capacity(k);
    let near_len = k - 1;
    let mut near = Vec::with_capacity(near_len);
    for pos in 0..near_len {
        let shift = 2 * (near_len - pos - 1);
        let bits = ((key >> shift) & 0b11) as u8;
        near.push(bits_to_base(bits));
    }

    let center_char = mask_to_iupac(mask);
    let mut iter = near.into_iter();
    for pos in 0..k {
        if pos == mid {
            seq.push(center_char);
        } else {
            seq.push(iter.next().unwrap());
        }
    }
    seq
}

#[inline]
fn bits_to_base(bits: u8) -> char {
    match bits & 0b11 {
        0 => 'A',
        1 => 'C',
        2 => 'G',
        _ => 'T',
    }
}

fn mask_to_iupac(mask: u8) -> char {
    match mask & 0x0F {
        0b0001 => 'A',
        0b0010 => 'C',
        0b0100 => 'G',
        0b1000 => 'T',
        0b0011 => 'M',
        0b0101 => 'R',
        0b1001 => 'W',
        0b0110 => 'S',
        0b1010 => 'Y',
        0b1100 => 'K',
        0b0111 => 'V',
        0b1011 => 'H',
        0b1101 => 'D',
        0b1110 => 'B',
        _ => 'N',
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mask_to_iupac() {
        assert_eq!(mask_to_iupac(0b0011), 'M');
        assert_eq!(mask_to_iupac(0b1100), 'K');
        assert_eq!(mask_to_iupac(0b1111), 'N');
    }

    #[test]
    fn test_build_key_roundtrip() {
        let seq = b"ACGTA";
        let k = 5;
        let mid = 2;
        let mut codes = vec![0u8; seq.len()];
        for (i, &b) in seq.iter().enumerate() {
            codes[i] = encode_base(b).unwrap();
        }
        let key = build_key(&codes, 0, k, mid);
        let snpmer = build_snpmer_sequence(key, 0b0101, k, mid);
        assert_eq!(snpmer.len(), 5);
        assert_eq!(&snpmer[..2], "AC");
        assert_eq!(&snpmer[3..], "TA");
    }

    #[test]
    fn test_canonicalization_changes_center_when_reversed() {
        // Construct a k-mer whose reverse-complement ordering is smaller.
        let seq = b"TACAG";
        let k = 5;
        let mid = 2;
        let mut codes = vec![0u8; seq.len()];
        for (i, &b) in seq.iter().enumerate() {
            codes[i] = encode_base(b).unwrap();
        }
        let fwd_key = build_key(&codes, 0, k, mid);
        let (key_can, center_can) = canonical_key_and_center(&codes, 0, k, mid);
        assert!(
            key_can < fwd_key,
            "reverse-complement should win canonicalization"
        );
        // Center base was C (1); canonical orientation is reverse, so it should complement to G (2).
        assert_eq!(center_can, 2);

        // Reverse-complemented sequence should produce the same canonical key.
        let rc_seq = b"CTGTA";
        let mut rc_codes = vec![0u8; rc_seq.len()];
        for (i, &b) in rc_seq.iter().enumerate() {
            rc_codes[i] = encode_base(b).unwrap();
        }
        let (key_rc, center_rc) = canonical_key_and_center(&rc_codes, 0, k, mid);
        assert_eq!(key_rc, key_can);
        assert_eq!(center_rc, center_can);
    }

    #[test]
    fn split_and_restore_key_roundtrip() {
        let seq = b"ACGTA";
        let k = 5;
        let mid = 2;
        let mut codes = vec![0u8; seq.len()];
        for (i, &b) in seq.iter().enumerate() {
            codes[i] = encode_base(b).unwrap();
        }
        let key = build_key(&codes, 0, k, mid);
        let (shard_idx, quotient) = split_key_to_shard(key, 1024);
        let restored = restore_key_from_shard(quotient, shard_idx, 1024);
        assert_eq!(restored, key);
    }

    #[test]
    fn enforce_kmer_limit_drops_lower_half() {
        let shard_count = 4;
        let mut range = ShardRange::new(0, shard_count);
        let mut shards = new_shard_vec(range.len());
        for (idx, map) in shards.iter_mut().enumerate() {
            map.insert(idx as u32, 0b0001);
        }
        let mut indexed_keys = shards.iter().map(|m| m.len() as u64).sum::<u64>();
        let mut pending = Vec::new();

        enforce_kmer_limit(
            shard_count,
            &mut range,
            &mut shards,
            &mut indexed_keys,
            2,
            &mut pending,
        )
        .unwrap();

        assert_eq!(range.start, 2);
        assert_eq!(range.end, 4);
        assert_eq!(shards.len(), 2);
        assert_eq!(indexed_keys, 2);
        assert_eq!(pending, vec![ShardRange::new(0, 2)]);
    }

    #[test]
    fn enforce_kmer_limit_repeats_until_under_limit() {
        let shard_count = 8;
        let mut range = ShardRange::new(0, shard_count);
        let mut shards = new_shard_vec(range.len());
        for (idx, map) in shards.iter_mut().enumerate() {
            map.insert(idx as u32, 0b0001);
        }
        let mut indexed_keys = shards.iter().map(|m| m.len() as u64).sum::<u64>();
        let mut pending = Vec::new();

        enforce_kmer_limit(
            shard_count,
            &mut range,
            &mut shards,
            &mut indexed_keys,
            1,
            &mut pending,
        )
        .unwrap();

        assert_eq!(range, ShardRange::new(7, 8));
        assert_eq!(shards.len(), 1);
        assert_eq!(indexed_keys, 1);
        pending.sort_by_key(|r| r.start);
        assert_eq!(
            pending,
            vec![
                ShardRange::new(0, 1),
                ShardRange::new(1, 2),
                ShardRange::new(2, 3),
                ShardRange::new(3, 4),
                ShardRange::new(4, 5),
                ShardRange::new(5, 6),
                ShardRange::new(6, 7),
            ]
        );
    }

    #[test]
    fn rolling_segment_matches_reference_indexing() {
        let k = 21;
        let mid = k / 2;
        let shard_count = 256usize;
        let shard_bits = shard_count.trailing_zeros() as usize;
        let shard_mask = (shard_count as u128) - 1;
        let range = ShardRange::new(0, shard_count);

        let mut seq = vec![0u8; 500];
        let bases = [b'A', b'C', b'G', b'T'];
        for (i, b) in seq.iter_mut().enumerate() {
            *b = bases[i % 4];
        }
        for &pos in &[50usize, 123, 300, 301] {
            seq[pos] = b'N';
        }

        let mut codes = vec![0u8; seq.len()];
        let mut valid = vec![0u8; seq.len()];
        for (i, &b) in seq.iter().enumerate() {
            if let Some(v) = encode_base(b) {
                codes[i] = v;
                valid[i] = 1;
            }
        }

        let total_starts = seq.len() - k + 1;
        let mut shards_ref = new_shard_vec(shard_count);
        let mut invalid = 0usize;
        for i in 0..k {
            if valid[i] == 0 {
                invalid += 1;
            }
        }
        for start in 0..total_starts {
            if invalid == 0 {
                let (key, center_bits) = canonical_key_and_center(&codes, start, k, mid);
                let (shard_idx, quotient) = split_key_to_shard_pow2(key, shard_bits, shard_mask);
                let mask = 1u8 << center_bits;
                shards_ref[shard_idx]
                    .entry(quotient)
                    .and_modify(|v| *v |= mask)
                    .or_insert(mask);
            }

            if start + 1 == total_starts {
                break;
            }
            if valid[start] == 0 {
                invalid -= 1;
            }
            if valid[start + k] == 0 {
                invalid += 1;
            }
        }

        let half_bits = 2 * mid;
        let half_mask = (1u64 << half_bits) - 1;
        let insert_shift = half_bits - 2;
        let mut shards_new = new_shard_vec(range.len());
        process_encoded_segment_into_range(
            &codes,
            &valid,
            0,
            total_starts,
            k,
            mid,
            half_bits,
            half_mask,
            insert_shift,
            shard_bits,
            shard_mask,
            range,
            &mut shards_new,
        );
        assert_eq!(shards_ref, shards_new);

        let split = total_starts / 2;
        let mut shards_split = new_shard_vec(range.len());
        process_encoded_segment_into_range(
            &codes,
            &valid,
            0,
            split,
            k,
            mid,
            half_bits,
            half_mask,
            insert_shift,
            shard_bits,
            shard_mask,
            range,
            &mut shards_split,
        );
        process_encoded_segment_into_range(
            &codes,
            &valid,
            split,
            total_starts,
            k,
            mid,
            half_bits,
            half_mask,
            insert_shift,
            shard_bits,
            shard_mask,
            range,
            &mut shards_split,
        );
        assert_eq!(shards_ref, shards_split);
    }
}
