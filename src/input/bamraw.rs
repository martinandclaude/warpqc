//! Native BAM reader for long-read mode.
//!
//! The short-read path turns BAM back into SAM text (see `bam.rs`); that is
//! far too slow when the BAM is the whole job. Here BGZF blocks are inflated
//! on a thread pool, the reader thread only cuts the byte stream into blocks
//! of whole binary records, and the workers decode those records straight
//! into `Aln`.
//!
//! Truncation is an input error (exit 2): a stream that ends inside a BGZF
//! block or inside a record, or that lacks the BGZF end-of-file block.

use std::io::{BufRead, BufReader, Read};
use std::num::NonZero;
use std::sync::Arc;

use noodles::bgzf::io::MultithreadedReader;
use parking_lot::Mutex;

use crate::error::{Error, Result, input};
use crate::record::{Aln, flag, op};

/// The empty BGZF block that ends every complete BAM.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// The last bytes that went through a reader.
#[derive(Default)]
struct Tail {
    buf: [u8; 28],
    len: usize,
}

impl Tail {
    fn push(&mut self, data: &[u8]) {
        let n = self.buf.len();
        if data.len() >= n {
            self.buf.copy_from_slice(&data[data.len() - n..]);
            self.len = n;
        } else {
            let keep = (n - data.len()).min(self.len);
            self.buf.copy_within(self.len - keep..self.len, 0);
            self.buf[keep..keep + data.len()].copy_from_slice(data);
            self.len = keep + data.len();
        }
    }
}

struct TailReader<R> {
    inner: R,
    tail: Arc<Mutex<Tail>>,
}

impl<R: Read> Read for TailReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n > 0 {
            self.tail.lock().push(&buf[..n]);
        }
        Ok(n)
    }
}

type Inner = BufReader<TailReader<Box<dyn Read + Send>>>;

fn map_io(e: std::io::Error) -> Error {
    use std::io::ErrorKind::*;
    match e.kind() {
        UnexpectedEof => input("BAM input ends inside a BGZF block; the file is truncated"),
        InvalidData | InvalidInput => input(format!("BAM input is not valid BGZF: {e}")),
        _ => crate::error::io("reading BAM input", e),
    }
}

fn header_bytes(r: &mut MultithreadedReader<Inner>, buf: &mut [u8]) -> Result<()> {
    r.read_exact(buf).map_err(|e| {
        if e.kind() == std::io::ErrorKind::UnexpectedEof {
            input("BAM input ends inside its header; the file is truncated")
        } else {
            map_io(e)
        }
    })
}

fn header_len(r: &mut MultithreadedReader<Inner>, what: &str) -> Result<usize> {
    let mut b = [0u8; 4];
    header_bytes(r, &mut b)?;
    let v = i32::from_le_bytes(b);
    // 1 << 29: far above any real header, small enough to allocate.
    if !(0..1 << 29).contains(&v) {
        return Err(input(format!("BAM header: implausible {what} ({v})")));
    }
    Ok(v as usize)
}

/// Cuts a BAM stream into blocks of whole records.
pub struct BamReader {
    reader: MultithreadedReader<Inner>,
    tail: Arc<Mutex<Tail>>,
    /// SAM header text; `@SQ` lines are rebuilt from the binary reference
    /// list when the text has none.
    pub header: String,
    pub n_ref: usize,
    block_size: usize,
    carry: Vec<u8>,
    pub records: u64,
    done: bool,
}

/// A run of whole BAM records, each with its 4-byte length prefix.
pub struct RecordBlock {
    pub data: Vec<u8>,
}

impl BamReader {
    /// `inflate_threads` decompress BGZF blocks; blocks handed out hold
    /// about `block_size` bytes.
    pub fn open(
        src: Box<dyn Read + Send>,
        inflate_threads: usize,
        block_size: usize,
    ) -> Result<BamReader> {
        let tail = Arc::new(Mutex::new(Tail::default()));
        let mut inner = BufReader::with_capacity(
            1 << 22,
            TailReader {
                inner: src,
                tail: tail.clone(),
            },
        );
        let head = inner.fill_buf().map_err(map_io)?;
        if !head.starts_with(&[0x1f, 0x8b]) {
            return Err(input(
                "--long-reads needs BAM input (BGZF); this input is not gzip-compressed. \
                 Convert SAM or CRAM with `samtools view -b` first",
            ));
        }
        let workers = NonZero::new(inflate_threads.max(1)).expect("at least one thread");
        let mut reader = MultithreadedReader::with_worker_count(workers, inner);

        let mut b4 = [0u8; 4];
        header_bytes(&mut reader, &mut b4)?;
        if &b4 != b"BAM\x01" {
            return Err(input(
                "input is gzip-compressed but not BAM (no BAM magic); --long-reads reads BAM only",
            ));
        }
        let l_text = header_len(&mut reader, "text length")?;
        let mut text = vec![0u8; l_text];
        header_bytes(&mut reader, &mut text)?;
        let n_ref = header_len(&mut reader, "reference count")?;
        let mut refs = Vec::with_capacity(n_ref.min(1 << 16));
        for _ in 0..n_ref {
            let l_name = header_len(&mut reader, "reference name length")?;
            let mut name = vec![0u8; l_name];
            header_bytes(&mut reader, &mut name)?;
            while name.last() == Some(&0) {
                name.pop();
            }
            let l_ref = header_len(&mut reader, "reference length")?;
            refs.push((String::from_utf8_lossy(&name).into_owned(), l_ref as u64));
        }
        while text.last() == Some(&0) {
            text.pop();
        }
        let mut header = String::from_utf8_lossy(&text).into_owned();
        if !header.is_empty() && !header.ends_with('\n') {
            header.push('\n');
        }
        // The binary list defines the tids. Most writers repeat it as @SQ
        // lines; if the text has none, or a different number, rebuild them.
        let text_sq = header.lines().filter(|l| l.starts_with("@SQ")).count();
        if text_sq != refs.len() {
            header = header
                .lines()
                .filter(|l| !l.starts_with("@SQ"))
                .map(|l| format!("{l}\n"))
                .collect();
            for (name, len) in &refs {
                header.push_str(&format!("@SQ\tSN:{name}\tLN:{len}\n"));
            }
        }
        Ok(BamReader {
            reader,
            tail,
            header,
            n_ref: refs.len(),
            block_size: block_size.max(1),
            carry: Vec::new(),
            records: 0,
            done: false,
        })
    }

    /// The next block of whole records, or `None` at end of input.
    pub fn next_block(&mut self) -> Result<Option<RecordBlock>> {
        if self.done {
            return Ok(None);
        }
        let mut data = std::mem::take(&mut self.carry);
        data.reserve(self.block_size + (1 << 16));
        // Offset of the first record not yet known to be complete.
        let mut off = 0usize;
        loop {
            while data.len() - off >= 4 {
                let l = u32::from_le_bytes(data[off..off + 4].try_into().unwrap()) as usize;
                if l < FIXED {
                    return Err(input(format!(
                        "malformed BAM record {}: block size {l}",
                        self.records + 1
                    )));
                }
                if data.len() - off - 4 < l {
                    break;
                }
                off += 4 + l;
                self.records += 1;
            }
            if off >= self.block_size {
                self.carry = data[off..].to_vec();
                data.truncate(off);
                return Ok(Some(RecordBlock { data }));
            }
            let buf = self.reader.fill_buf().map_err(map_io)?;
            if buf.is_empty() {
                self.done = true;
                if off != data.len() {
                    return Err(input(
                        "BAM input ends in the middle of a record; the file is truncated",
                    ));
                }
                let t = self.tail.lock();
                if t.buf[..t.len] != BGZF_EOF {
                    return Err(input(
                        "BAM input does not end with the BGZF end-of-file block; the file is truncated",
                    ));
                }
                return Ok((!data.is_empty()).then_some(RecordBlock { data }));
            }
            let n = buf.len();
            data.extend_from_slice(buf);
            self.reader.consume(n);
        }
    }
}

/// Bytes of a record before the read name.
const FIXED: usize = 32;

/// The parts of a BAM record that `Aln` does not hold.
pub struct Raw<'a> {
    pub qname: &'a [u8],
    /// 4-bit packed bases, two per byte.
    pub seq4: &'a [u8],
    pub l_seq: usize,
    /// Phred qualities as stored; empty when the record has none.
    pub qual: &'a [u8],
}

/// Calls `f` for each record of a block (without the length prefix).
pub fn for_each_record(block: &[u8], mut f: impl FnMut(&[u8]) -> Result<()>) -> Result<()> {
    let mut off = 0;
    while off < block.len() {
        let l = u32::from_le_bytes(block[off..off + 4].try_into().unwrap()) as usize;
        f(&block[off + 4..off + 4 + l])?;
        off += 4 + l;
    }
    Ok(())
}

fn bad(what: &str, qname: &[u8]) -> Error {
    input(format!(
        "malformed BAM record ({what}): {}",
        String::from_utf8_lossy(&qname[..qname.len().min(80)])
    ))
}

const SEQ_DECODE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// What a tag scan found.
#[derive(Default)]
struct Tags<'a> {
    nm: Option<u32>,
    /// The `CG:B,I` array, as raw little-endian u32s.
    cg: Option<&'a [u8]>,
}

fn scan_tags<'a>(mut t: &'a [u8], want_cg: bool) -> Option<Tags<'a>> {
    let mut out = Tags::default();
    while t.len() >= 3 {
        let (tag, ty) = ([t[0], t[1]], t[2]);
        t = &t[3..];
        let size = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => memchr::memchr(0, t)? + 1,
            b'B' => {
                let sub = *t.first()?;
                let n = u32::from_le_bytes(t.get(1..5)?.try_into().unwrap()) as usize;
                let w = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                let size = 5usize.checked_add(n.checked_mul(w)?)?;
                if &tag == b"CG" && sub == b'I' {
                    out.cg = Some(t.get(5..size)?);
                }
                size
            }
            _ => return None,
        };
        let v = t.get(..size)?;
        if &tag == b"NM" {
            out.nm = match ty {
                b'c' => u32::try_from(v[0] as i8).ok(),
                b'C' => Some(v[0] as u32),
                b's' => u32::try_from(i16::from_le_bytes([v[0], v[1]])).ok(),
                b'S' => Some(u16::from_le_bytes([v[0], v[1]]) as u32),
                b'i' => u32::try_from(i32::from_le_bytes(v.try_into().unwrap())).ok(),
                b'I' => Some(u32::from_le_bytes(v.try_into().unwrap())),
                _ => None,
            };
        }
        t = &t[size..];
        if out.nm.is_some() && (!want_cg || out.cg.is_some()) {
            break;
        }
    }
    Some(out)
}

/// Decodes one BAM record into `aln`. `aln.seq` is filled only with
/// `need_seq` (bases are needed for pileups and for the N-base quality
/// rule); `aln.qual` always is.
pub fn decode<'a>(rec: &'a [u8], n_ref: usize, need_seq: bool, aln: &mut Aln) -> Result<Raw<'a>> {
    if rec.len() < FIXED {
        return Err(bad("shorter than the fixed fields", b""));
    }
    let i32_at = |o: usize| i32::from_le_bytes(rec[o..o + 4].try_into().unwrap());
    let u16_at = |o: usize| u16::from_le_bytes(rec[o..o + 2].try_into().unwrap());
    let l_name = rec[8] as usize;
    let n_cigar = u16_at(12) as usize;
    let l_seq = u32::from_le_bytes(rec[16..20].try_into().unwrap()) as usize;
    let name_end = FIXED + l_name;
    let cigar_end = name_end + 4 * n_cigar;
    let seq_end = cigar_end + l_seq.div_ceil(2);
    let qual_end = seq_end.saturating_add(l_seq);
    if l_name == 0 || qual_end > rec.len() {
        return Err(bad(
            "field lengths exceed the record",
            &rec[FIXED..name_end.min(rec.len())],
        ));
    }
    let qname = &rec[FIXED..name_end - 1];
    let tid_ok = |t: i32| t >= -1 && (t as i64) < n_ref as i64;

    aln.tid = i32_at(0);
    aln.pos = i32_at(4) as i64;
    aln.mapq = rec[9];
    aln.flag = u16_at(14);
    aln.mate_tid = i32_at(20);
    aln.mate_pos = i32_at(24) as i64;
    aln.tlen = i32_at(28) as i64;
    if !tid_ok(aln.tid) || !tid_ok(aln.mate_tid) {
        return Err(bad("reference id not in the header", qname));
    }

    let push_cigar = |aln: &mut Aln, bytes: &[u8]| -> Result<()> {
        aln.cigar.clear();
        for c in bytes.chunks_exact(4) {
            let v = u32::from_le_bytes(c.try_into().unwrap());
            let o = (v & 0xf) as u8;
            if o > op::X {
                return Err(bad("CIGAR operation", qname));
            }
            aln.cigar.push((o, v >> 4));
        }
        Ok(())
    };
    push_cigar(aln, &rec[name_end..cigar_end])?;
    // More than 65,535 operations do not fit the fixed field: the record
    // then carries the placeholder `<l_seq>S<ref_len>N` and the real CIGAR
    // in the CG tag (SAM spec 4.2.2). Ultra-long reads do this.
    let placeholder =
        aln.cigar.len() == 2 && aln.cigar[0] == (op::S, l_seq as u32) && aln.cigar[1].0 == op::N;
    let tags =
        scan_tags(&rec[qual_end..], placeholder).ok_or_else(|| bad("optional fields", qname))?;
    if let (true, Some(cg)) = (placeholder, tags.cg) {
        push_cigar(aln, cg)?;
    }
    aln.nm = tags.nm;

    let seq4 = &rec[cigar_end..seq_end];
    let qual = &rec[seq_end..qual_end];
    let has_qual = l_seq > 0 && qual[0] != 0xff;
    aln.qual.clear();
    if has_qual {
        aln.qual.extend_from_slice(qual);
    }
    aln.seq.clear();
    if need_seq {
        aln.seq.reserve(l_seq + 1);
        for &b in seq4 {
            aln.seq.push(SEQ_DECODE[(b >> 4) as usize]);
            aln.seq.push(SEQ_DECODE[(b & 0xf) as usize]);
        }
        aln.seq.truncate(l_seq);
        // As the SAM path: N bases get quality 0.
        if has_qual {
            for (q, &b) in aln.qual.iter_mut().zip(&aln.seq) {
                if b == b'N' {
                    *q = 0;
                }
            }
        }
    }
    if aln.is_mapped() {
        let query: u64 = aln
            .cigar
            .iter()
            .filter(|(o, _)| op::consumes_query(*o))
            .map(|&(_, l)| l as u64)
            .sum();
        if aln.cigar.is_empty() || aln.pos < 0 {
            return Err(bad("mapped record without a CIGAR or position", qname));
        }
        if l_seq > 0 && query != l_seq as u64 {
            return Err(bad("CIGAR and SEQ lengths differ", qname));
        }
    } else if aln.tid < 0 {
        aln.flag |= flag::UNMAPPED;
    }
    Ok(Raw {
        qname,
        seq4,
        l_seq,
        qual: if has_qual { qual } else { &[] },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tail_keeps_the_last_28_bytes() {
        let mut t = Tail::default();
        t.push(&[1, 2, 3]);
        assert_eq!(&t.buf[..t.len], &[1, 2, 3]);
        let long: Vec<u8> = (0..40).collect();
        t.push(&long);
        assert_eq!(&t.buf[..t.len], &long[12..]);
        t.push(&[99, 98]);
        let mut want = long[14..].to_vec();
        want.extend([99, 98]);
        assert_eq!(&t.buf[..t.len], &want[..]);
    }

    fn record(n_cigar_ops: &[(u8, u32)], l_seq: usize, tags: &[u8]) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend(0i32.to_le_bytes()); // refID
        r.extend(99i32.to_le_bytes()); // pos
        r.push(2); // l_read_name
        r.push(60); // mapq
        r.extend(0u16.to_le_bytes()); // bin
        r.extend((n_cigar_ops.len() as u16).to_le_bytes());
        r.extend(0u16.to_le_bytes()); // flag
        r.extend((l_seq as u32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend(0i32.to_le_bytes());
        r.extend(b"r\0");
        for &(o, l) in n_cigar_ops {
            r.extend((l << 4 | o as u32).to_le_bytes());
        }
        // ACGTN...: A=1 C=2 G=4 T=8 N=15
        let codes = [1u8, 2, 4, 8, 15];
        let bases: Vec<u8> = (0..l_seq).map(|i| codes[i % 5]).collect();
        for c in bases.chunks(2) {
            r.push(c[0] << 4 | c.get(1).copied().unwrap_or(0));
        }
        r.extend(std::iter::repeat_n(30u8, l_seq));
        r.extend(tags);
        r
    }

    #[test]
    fn decodes_fields_seq_and_nm() {
        let mut tags = b"ASi".to_vec();
        tags.extend(7i32.to_le_bytes());
        tags.extend(b"MMZC+m,1;\0");
        tags.extend(b"NMC\x03");
        let rec = record(&[(op::S, 1), (op::M, 4)], 5, &tags);
        let mut a = Aln::default();
        let raw = decode(&rec, 1, true, &mut a).unwrap();
        assert_eq!(raw.qname, b"r");
        assert_eq!((a.tid, a.pos, a.mapq), (0, 99, 60));
        assert_eq!(a.cigar, vec![(op::S, 1), (op::M, 4)]);
        assert_eq!(a.seq, b"ACGTN");
        // The N base gets quality 0; the stored qualities are untouched.
        assert_eq!(a.qual, vec![30, 30, 30, 30, 0]);
        assert_eq!(raw.qual, &[30; 5]);
        assert_eq!(a.nm, Some(3));
        // Without need_seq the bases are not decoded.
        decode(&rec, 1, false, &mut a).unwrap();
        assert!(a.seq.is_empty());
        assert_eq!(a.qual, vec![30; 5]);
    }

    #[test]
    fn long_cigar_comes_from_the_cg_tag() {
        let mut tags = b"CGBI".to_vec();
        tags.extend(3u32.to_le_bytes());
        for (o, l) in [(op::M, 2u32), (op::D, 6), (op::M, 2)] {
            tags.extend((l << 4 | o as u32).to_le_bytes());
        }
        tags.extend(b"NMc\x06");
        let rec = record(&[(op::S, 4), (op::N, 10)], 4, &tags);
        let mut a = Aln::default();
        decode(&rec, 1, false, &mut a).unwrap();
        assert_eq!(a.cigar, vec![(op::M, 2), (op::D, 6), (op::M, 2)]);
        assert_eq!(a.end(), 109);
        assert_eq!(a.nm, Some(6));
    }

    #[test]
    fn rejects_malformed_records() {
        let mut a = Aln::default();
        let ok = record(&[(op::M, 4)], 4, b"");
        assert!(decode(&ok, 1, false, &mut a).is_ok());
        // Reference id outside the header.
        assert!(decode(&ok, 0, false, &mut a).is_err());
        // Truncated record.
        assert!(decode(&ok[..ok.len() - 2], 1, false, &mut a).is_err());
        // CIGAR query length differs from l_seq.
        let short = record(&[(op::M, 3)], 4, b"");
        assert!(decode(&short, 1, false, &mut a).is_err());
        // A tag that runs past the end.
        let cut = record(&[(op::M, 4)], 4, b"NMi\x01");
        assert!(decode(&cut, 1, false, &mut a).is_err());
    }
}
