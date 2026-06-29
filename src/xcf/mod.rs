/*
This module provides the VCF/BCF-specific I/O functions.
*/
use anyhow::Result;
use rayon::prelude::*;
use rust_htslib::{
    bcf::{
        Format, Header, IndexedReader, Read, Reader, Record, Writer,
    },
    faidx,
};
use std::{
    fmt::Display,
    path::Path,
};
use stringmetrics::levenshtein;

const CHUNK_SIZE: usize = 2048;

#[derive(Clone, Copy, Debug, Default)]
struct SvCounts {
    sv_n: usize,
    ins: usize,
    del: usize,
    inv: usize,
    idp: usize,
    dup: usize,
    complex: usize,
}

impl SvCounts {
    fn merge(&mut self, other: Self) {
        self.sv_n += other.sv_n;
        self.ins += other.ins;
        self.del += other.del;
        self.inv += other.inv;
        self.idp += other.idp;
        self.dup += other.dup;
        self.complex += other.complex;
    }
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}

fn classify_record(record: &mut Record, fasta_reader: &faidx::Reader, sv_length: u64) -> SvCounts {
    let mut counts = SvCounts::default();
    let lengths: Vec<i32> = match record.info(b"length").integer().ok() {
        Some(Some(v)) => v.to_vec(),
        _ => Vec::new(),
    };

    if !lengths.iter().any(|v| v.abs() >= sv_length as i32) {
        return counts;
    }

    counts.sv_n += 1;
    let chrom = record
        .rid()
        .and_then(|rid| record.header().rid2name(rid).ok())
        .map(|s| String::from_utf8_lossy(s).to_string())
        .unwrap_or_else(|| "Unknown".to_string());
    let pos = record.pos();
    let alleles = record.alleles();
    if alleles.is_empty() {
        return counts;
    }

    let ref_allele = alleles[0];
    let mut types: Vec<&[u8]> = Vec::with_capacity(lengths.len());
    for (allele, length) in alleles.iter().skip(1).zip(lengths.iter()) {
        let svtype = if length.abs() > sv_length as i32 {
            // Can either be an insertion or a duplication.
            if (*length > 0) && (ref_allele.len() == 1) {
                let begin = (pos as usize).saturating_sub(length.unsigned_abs() as usize);
                let end = pos as usize;
                let ref_seq = fasta_reader
                    .fetch_seq(&chrom, begin, end)
                    .expect("Cannot fetch reference sequence");
                let alt_seq = *allele;
                let distance = levenshtein(
                    &String::from_utf8_lossy(&ref_seq).to_ascii_uppercase(),
                    &String::from_utf8_lossy(alt_seq).to_ascii_uppercase(),
                );
                let denom = ref_seq.len().max(alt_seq.len()).max(1) as f32;
                let lev_score = 1.0_f32 - (distance as f32 / denom);
                if lev_score < 0.95 {
                    let inv_ref = revcomp(&ref_seq);
                    let distance_inv = levenshtein(
                        &String::from_utf8_lossy(&inv_ref).to_ascii_uppercase(),
                        &String::from_utf8_lossy(alt_seq).to_ascii_uppercase(),
                    );
                    let denom_inv = inv_ref.len().max(alt_seq.len()).max(1) as f32;
                    let lev_score_inv = 1.0_f32 - (distance_inv as f32 / denom_inv);
                    if lev_score_inv > 0.95 {
                        counts.idp += 1;
                        b"IDP"
                    } else {
                        counts.ins += 1;
                        b"INS"
                    }
                } else {
                    counts.dup += 1;
                    b"DUP"
                }
            } else if (*length < 0) && (allele.len() == 1) {
                counts.del += 1;
                b"DEL"
            } else if (*length == 0) && (ref_allele.len() > 1) {
                let inv_ref = revcomp(ref_allele);
                let alt_seq = *allele;
                let distance = levenshtein(
                    &String::from_utf8_lossy(&inv_ref).to_ascii_uppercase(),
                    &String::from_utf8_lossy(alt_seq).to_ascii_uppercase(),
                );
                let denom = alt_seq.len().max(1) as f32;
                let lev_score = 1.0_f32 - (distance as f32 / denom);
                if lev_score > 0.95 {
                    log::debug!(
                        "Reference sequence ({}bp): {:?}",
                        inv_ref.len(),
                        String::from_utf8_lossy(ref_allele)
                    );
                    log::debug!(
                        "Inverted reference sequence ({}bp): {:?}",
                        inv_ref.len(),
                        String::from_utf8_lossy(&inv_ref)
                    );
                    log::debug!(
                        "Alternative sequence ({}bp): {:?}",
                        alt_seq.len(),
                        String::from_utf8_lossy(alt_seq)
                    );
                    log::debug!("Edit distance: {}; Score: {}", distance, lev_score);
                    log::debug!(
                        "Inverted reference sequence ({}bp): {:?}",
                        inv_ref.len(),
                        String::from_utf8_lossy(&inv_ref)
                    );
                    counts.inv += 1;
                    b"INV"
                } else {
                    counts.complex += 1;
                    b"CPX"
                }
            } else {
                counts.complex += 1;
                b"CPX"
            }
        } else {
            b"NAN"
        };
        types.push(svtype);
    }

    if let Err(e) = record.push_info_string(b"SVTYPE", &types) {
        panic!("push_info_string(SVTYPE) failed: {}", e);
    }
    counts
}

fn process_chunk(records: &mut [Record], fasta_fn: &str, sv_length: u64) -> SvCounts {
    records
        .par_iter_mut()
        .fold(
            || {
                (
                    faidx::Reader::from_path(fasta_fn).expect("Cannot load FASTA file"),
                    SvCounts::default(),
                )
            },
            |(fasta_reader, mut local_counts), record| {
                local_counts.merge(classify_record(record, &fasta_reader, sv_length));
                (fasta_reader, local_counts)
            },
        )
        .map(|(_, local_counts)| local_counts)
        .reduce(SvCounts::default, |mut a, b| {
            a.merge(b);
            a
        })
}

fn write_chunk(records: &mut Vec<Record>, writer: &mut Writer) {
    for mut record in records.drain(..) {
        writer.translate(&mut record);
        writer.write(&record).expect("cannot write XCF record");
    }
}

// Data structure
// Define multiple readers for the indexed and unindexed XCF file
pub enum XcfReader {
    Indexed(IndexedReader),
    Readthrough(Reader),
}

/// Read an XCF (VCF/BCF) file, either indexed or unindexed.
///
/// # Examples
///
/// ```ignore
/// let reader = xpclrs::xcf::read_xcf("in.bcf", true).unwrap();
/// ```
pub fn read_xcf<P: AsRef<Path> + Display>(path: P, has_index: bool) -> Result<XcfReader> {
    let xcf_reader: XcfReader = if has_index {
        XcfReader::Indexed(
            IndexedReader::from_path(path).expect("Cannot load indexed BCF/VCF file"),
        )
    } else {
        XcfReader::Readthrough(Reader::from_path(path).expect("Cannot load BCF/VCF file"))
    };
    Ok(xcf_reader)
}

/// Process an indexed XCF file into `GenoData` for CLR.
///
/// # Examples
///
/// ```ignore
/// let data = xpclrs::xcf::indexed_xcf("in.bcf".to_string(), "ref.fasta".to_string(), &s1, "1", 0, None, (None, None, None, 1)).unwrap();
/// ```
pub fn indexed_xcf(
    xcf_fn: String,
    fasta_fn: String,
    sv_length: u64,
    out_fn: String,
    outformat: String,
    n_threads: usize
) -> Result<()> {
    log::info!("Indexed reader.");
    // Define output
    let uncompressed: bool = match outformat.as_str() {
        "v" => true,
        "b" => false,
        "z" => false,
        "u" => true,
        _ => true,
    };
    let format: Format = match outformat.as_str() {
        "v" => Format::Vcf,
        "b" => Format::Bcf,
        "z" => Format::Vcf,
        "u" => Format::Bcf,
        _ => Format::Vcf,
    };
    // Prepare the indexed reader
    let mut xcf_reader =
        IndexedReader::from_path(xcf_fn).expect("Cannot load indexed BCF/VCF file");
    xcf_reader
        .set_threads(n_threads)
        .expect("Failed to set reader threads");

    // Load the XCF file
    // Clone header from existing reader
    let mut new_header = Header::from_template(xcf_reader.header());
    new_header.push_record(
        b"##INFO=<ID=SVTYPE,Number=A,Type=String,Description=\"Type of the variant (INS:Insertion, DEL:Deletion, INV:Inversion, IDP:Inversion-Duplication, CPX:Complex, NAN: not classified)\">"
    );

    // Drop writer here to flush/close, or use it to write records
    let mut writer = Writer::from_path(&out_fn, &new_header, uncompressed, format)
        .expect("Cannot create VCF writer");
    writer
        .set_threads(n_threads)
        .expect("Failed to set writer threads");
    log::info!("Samples in VCF: {}", xcf_reader.header().sample_count());

    let mut counts = SvCounts::default();
    let mut chunk: Vec<Record> = Vec::with_capacity(CHUNK_SIZE);

    for r in xcf_reader.records() {
        chunk.push(r.expect("Invalid record"));
        if chunk.len() == CHUNK_SIZE {
            counts.merge(process_chunk(&mut chunk, &fasta_fn, sv_length));
            write_chunk(&mut chunk, &mut writer);
        }
    }
    if !chunk.is_empty() {
        counts.merge(process_chunk(&mut chunk, &fasta_fn, sv_length));
        write_chunk(&mut chunk, &mut writer);
    }

    // Print some info
    log::info!("Classified {} SVs", counts.sv_n);
    log::info!("Insertions: {}", counts.ins);
    log::info!("Deletions: {}", counts.del);
    log::info!("Inversions: {}", counts.inv);
    log::info!("Inversion-Duplications: {}", counts.idp);
    log::info!("Duplications: {}", counts.dup);
    log::info!("Complex: {}", counts.complex);
    Ok(())
}

/// Process an unindexed XCF file into `GenoData`.
///
/// # Examples
///
/// ```ignore
/// let data = xpclrs::xcf::readthrough_xcf("in.bcf".to_string(), "ref.fasta".to_string(), &s1, "1", 0, None, (None, None, None, 1)).unwrap();
/// ```
pub fn readthrough_xcf(
    xcf_fn: String,
    fasta_fn: String,
    sv_length: u64,
    out_fn: String,
    outformat: String,
    n_threads: usize
) -> Result<()> {
    log::info!("Streamed reader.");
    // Define output
    let uncompressed: bool = match outformat.as_str() {
        "v" => true,
        "b" => false,
        "z" => false,
        "u" => true,
        _ => true,
    };
    let format: Format = match outformat.as_str() {
        "v" => Format::Vcf,
        "b" => Format::Bcf,
        "z" => Format::Vcf,
        "u" => Format::Bcf,
        _ => Format::Vcf,
    };

    // Prepare the indexed reader
    let mut xcf_reader =
        Reader::from_path(xcf_fn).expect("Cannot load unindexed/streamed BCF/VCF file");
    xcf_reader
        .set_threads(n_threads)
        .expect("Failed to set reader threads");

    // Load the XCF file
    // Clone header from existing reader
    let mut new_header = Header::from_template(xcf_reader.header());
    new_header.push_record(
        b"##INFO=<ID=SVTYPE,Number=A,Type=String,Description=\"Type of the variant (INS:Insertion, DEL:Deletion, INV:Inversion, IDP:Inversion-Duplication, CPX:Complex)\">"
    );

    // Drop writer here to flush/close, or use it to write records
    let mut writer = Writer::from_path(&out_fn, &new_header, uncompressed, format)
        .expect("Cannot create VCF writer");
    writer
        .set_threads(n_threads)
        .expect("Failed to set writer threads");
    log::info!("Samples in VCF: {}", xcf_reader.header().sample_count());

    let mut counts = SvCounts::default();
    let mut chunk: Vec<Record> = Vec::with_capacity(CHUNK_SIZE);

    for r in xcf_reader.records() {
        chunk.push(r.expect("Invalid record"));
        if chunk.len() == CHUNK_SIZE {
            counts.merge(process_chunk(&mut chunk, &fasta_fn, sv_length));
            write_chunk(&mut chunk, &mut writer);
        }
    }
    if !chunk.is_empty() {
        counts.merge(process_chunk(&mut chunk, &fasta_fn, sv_length));
        write_chunk(&mut chunk, &mut writer);
    }

    // Print some info
    log::info!("Classified {} SVs", counts.sv_n);
    log::info!("Insertions: {}", counts.ins);
    log::info!("Deletions: {}", counts.del);
    log::info!("Inversions: {}", counts.inv);
    log::info!("Inversion-Duplications: {}", counts.idp);
    log::info!("Duplications: {}", counts.dup);
    log::info!("Complex: {}", counts.complex);
    Ok(())
}
