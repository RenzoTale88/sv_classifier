/*
This module provides the VCF/BCF-specific I/O functions.
*/
use anyhow::Result;
use counter::Counter;
use itertools::MultiUnzip;
use rust_htslib::{
    bcf::{
        record::{Genotype, GenotypeAllele},
        Format, Header, IndexedReader, Read, Reader, Record, Writer,
    },
    faidx,
    htslib::bcf_idpair_t,
};
use std::{
    fmt::{Debug, Display},
    path::Path,
    ptr::read,
};
use stringmetrics::levenshtein;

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
    // reader
    //     .set_threads(n_threads)
    //     .expect("Failed to set threads");

    // Load the FASTA file
    let fasta_reader = faidx::Reader::from_path(fasta_fn).expect("Cannot load FASTA file");

    // Load the XCF file
    // Clone header from existing reader
    let mut new_header = Header::from_template(xcf_reader.header());
    new_header.push_record(
        b"##INFO=<ID=SVTYPE,Number=A,Type=String,Description=\"Type of the variant (INS:Insertion, DEL:Deletion, INV:Inversion, IDP:Inversion-Duplication, CPX:Complex)\">"
    );

    // Drop writer here to flush/close, or use it to write records
    let mut writer = Writer::from_path(&out_fn, &new_header, uncompressed, format)
        .expect("Cannot create VCF writer");
    log::info!("Samples in VCF: {}", xcf_reader.header().sample_count());

    // Load the records, defining the counters of how many sites we skip
    let mut sv_n = 0;
    let mut ins = 0;
    let mut del = 0;
    let mut inv = 0;
    let mut idp = 0;
    let mut dup = 0;
    let mut complex = 0;

    xcf_reader.records().for_each(|r| {
        let mut record = r.expect("Invalid record");

        let lengths = match record.info(b"length").integer().ok() {
            Some(Some(v)) => v.to_vec().to_owned(),
            _ => Vec::new(),
        };
        if lengths.iter().any(|v| v.abs() >= sv_length as i32) {
            sv_n += 1;
            // Map numeric header IDs to the output header that includes SVTYPE.
            writer.translate(&mut record);
            let chrom = record
                .rid()
                .clone()
                .and_then(|rid| record.header().rid2name(rid).ok())
                .map(|s| String::from_utf8_lossy(s).to_string())
                .unwrap_or_else(|| "Unknown".to_string());
            let pos = record.pos();
            let mut types: Vec<&[u8]> = Vec::with_capacity(lengths.len());
            let alleles = record.alleles();
            let ref_allele = alleles[0].to_owned();
            let alt_alleles = alleles[1..].to_vec();
            for (allele, length) in alt_alleles.iter().zip(lengths.iter()) {
                let svtype = if length.abs() > sv_length as i32 {
                    // Can either be an insertion or a duplication.
                    if (*length > 0) & (ref_allele.len() == 1) {
                        let begin = (pos as usize).saturating_sub(length.abs() as usize);
                        let end = pos as usize;
                        let ref_seq = fasta_reader
                            .fetch_seq(&chrom, begin, end)
                            .expect("Cannot fetch reference sequence");
                        let inv_ref = ref_seq
                            .iter()
                            .rev()
                            .map(|&b| match b {
                                b'A' => b'T',
                                b'T' => b'A',
                                b'C' => b'G',
                                b'G' => b'C',
                                _ => b'N',
                            })
                            .collect::<Vec<u8>>();
                        let alt_seq = allele.to_owned();
                        let distance = levenshtein(
                            &String::from_utf8(ref_seq.clone().to_ascii_uppercase())
                                .expect("Failed ref string"),
                            &String::from_utf8(alt_seq.to_ascii_uppercase().to_vec().clone())
                                .expect("Failed alt string"),
                        );
                        let distance_inv = levenshtein(
                            &String::from_utf8(inv_ref.clone()).expect("Failed inv ref string"),
                            &String::from_utf8(alt_seq.to_ascii_uppercase().to_vec().clone())
                                .expect("Failed alt string"),
                        );
                        let lev_score =
                            1.0_f32 - (distance as f32 / ref_seq.len().max(alt_seq.len()) as f32);
                        let lev_score_inv = 1.0_f32
                            - (distance_inv as f32 / inv_ref.len().max(alt_seq.len()) as f32);
                        if lev_score > 0.95 {
                            log::debug!(
                                "Fetching reference sequence for {}:{}-{}",
                                chrom,
                                begin,
                                end
                            );
                            log::debug!(
                                "Reference sequence ({}bp): {:?}",
                                ref_seq.len(),
                                String::from_utf8(ref_seq.clone()).expect("Failed ref string")
                            );
                            log::debug!(
                                "Alternative sequence ({}bp): {:?}",
                                alt_seq.len(),
                                String::from_utf8(alt_seq.to_vec().clone())
                                    .expect("Failed alt string")
                            );
                            log::debug!("Edit distance: {}; Score: {}", distance, lev_score);
                            log::debug!(
                                "Inverted reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(inv_ref.clone()).expect("Failed inv ref string")
                            );
                            log::debug!(
                                "Inverted edit distance: {}; Score: {}",
                                distance_inv,
                                lev_score_inv
                            );
                        }
                        if lev_score_inv > 0.95 && lev_score < 0.95 {
                            idp += 1;
                            b"IDP"
                        } else if lev_score > 0.95 && lev_score_inv < 0.95 {
                            dup += 1;
                            b"DUP"
                        } else if lev_score > 0.95 && lev_score_inv > 0.95 {
                            dup += 1;
                            b"DUP"
                        } else {
                            ins += 1;
                            b"INS"
                        }
                    } else if (*length < 0) & (allele.len() == 1) {
                        del += 1;
                        b"DEL"
                    } else if (*length == 0) & (ref_allele.len() > 1) {
                        let inv_ref = ref_allele
                            .iter()
                            .rev()
                            .map(|&b| match b {
                                b'A' => b'T',
                                b'T' => b'A',
                                b'C' => b'G',
                                b'G' => b'C',
                                _ => b'N',
                            })
                            .collect::<Vec<u8>>();
                        let alt_seq = allele.to_owned();
                        let distance = levenshtein(
                            &String::from_utf8(inv_ref.clone().to_ascii_uppercase())
                                .expect("Failed ref string"),
                            &String::from_utf8(alt_seq.to_ascii_uppercase().to_vec().clone())
                                .expect("Failed alt string"),
                        );
                        let lev_score = 1.0_f32 - (distance as f32 / alt_seq.len() as f32);
                        if lev_score > 0.95 {
                            log::debug!(
                                "Reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(ref_allele.clone()).expect("Failed ref string")
                            );
                            log::debug!(
                                "Inverted reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(inv_ref.clone()).expect("Failed ref string")
                            );
                            log::debug!(
                                "Alternative sequence ({}bp): {:?}",
                                alt_seq.len(),
                                String::from_utf8(alt_seq.to_vec().clone())
                                    .expect("Failed alt string")
                            );
                            log::debug!("Edit distance: {}; Score: {}", distance, lev_score);
                            log::debug!(
                                "Inverted reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(inv_ref.clone()).expect("Failed inv ref string")
                            );
                            inv += 1;
                            b"INV"
                        } else {
                            complex += 1;
                            b"CPX"
                        }
                    } else {
                        complex += 1;
                        b"CPX"
                    }
                } else {
                    b"SNP"
                };
                types.push(svtype);
            }
            if let Err(e) = record.push_info_string(b"SVTYPE", &types) {
                panic!("push_info_string(SVTYPE) failed: {}", e);
            }
            writer.write(&record).expect("cannot write XCF record");
        } else {
            writer.translate(&mut record);
            writer.write(&record).expect("cannot write XCF record");
        }
    });

    // Print some info
    log::info!("Classified {sv_n} SVs");
    log::info!("Insertions: {ins}");
    log::info!("Deletions: {del}");
    log::info!("Inversions: {inv}");
    log::info!("Inversion-Duplications: {idp}");
    log::info!("Duplications: {dup}");
    log::info!("Complex: {complex}");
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
    //     .set_threads(n_threads)
    //     .expect("Failed to set threads");

    // Load the FASTA file
    let fasta_reader = faidx::Reader::from_path(fasta_fn).expect("Cannot load FASTA file");

    // Load the XCF file
    // Clone header from existing reader
    let mut new_header = Header::from_template(xcf_reader.header());
    new_header.push_record(
        b"##INFO=<ID=SVTYPE,Number=A,Type=String,Description=\"Type of the variant (INS:Insertion, DEL:Deletion, INV:Inversion, IDP:Inversion-Duplication, CPX:Complex)\">"
    );

    // Drop writer here to flush/close, or use it to write records
    let mut writer = Writer::from_path(&out_fn, &new_header, uncompressed, format)
        .expect("Cannot create VCF writer");
    log::info!("Samples in VCF: {}", xcf_reader.header().sample_count());

    // Load the records, defining the counters of how many sites we skip
    let mut sv_n = 0;
    let mut ins = 0;
    let mut del = 0;
    let mut inv = 0;
    let mut idp = 0;
    let mut dup = 0;
    let mut complex = 0;

    xcf_reader.records().for_each(|r| {
        let mut record = r.expect("Invalid record");

        let lengths = match record.info(b"length").integer().ok() {
            Some(Some(v)) => v.to_vec().to_owned(),
            _ => Vec::new(),
        };
        if lengths.iter().any(|v| v.abs() >= sv_length as i32) {
            sv_n += 1;
            // Map numeric header IDs to the output header that includes SVTYPE.
            writer.translate(&mut record);
            let chrom = record
                .rid()
                .clone()
                .and_then(|rid| record.header().rid2name(rid).ok())
                .map(|s| String::from_utf8_lossy(s).to_string())
                .unwrap_or_else(|| "Unknown".to_string());
            let pos = record.pos();
            let mut types: Vec<&[u8]> = Vec::with_capacity(lengths.len());
            let alleles = record.alleles();
            let ref_allele = alleles[0].to_owned();
            let alt_alleles = alleles[1..].to_vec();
            for (allele, length) in alt_alleles.iter().zip(lengths.iter()) {
                let svtype = if length.abs() > sv_length as i32 {
                    // Can either be an insertion or a duplication.
                    if (*length > 0) & (ref_allele.len() == 1) {
                        let begin = (pos as usize).saturating_sub(length.abs() as usize);
                        let end = pos as usize;
                        let ref_seq = fasta_reader
                            .fetch_seq(&chrom, begin, end)
                            .expect("Cannot fetch reference sequence");
                        let inv_ref = ref_seq
                            .iter()
                            .rev()
                            .map(|&b| match b {
                                b'A' => b'T',
                                b'T' => b'A',
                                b'C' => b'G',
                                b'G' => b'C',
                                _ => b'N',
                            })
                            .collect::<Vec<u8>>();
                        let alt_seq = allele.to_owned();
                        let distance = levenshtein(
                            &String::from_utf8(ref_seq.clone().to_ascii_uppercase())
                                .expect("Failed ref string"),
                            &String::from_utf8(alt_seq.to_ascii_uppercase().to_vec().clone())
                                .expect("Failed alt string"),
                        );
                        let distance_inv = levenshtein(
                            &String::from_utf8(inv_ref.clone()).expect("Failed inv ref string"),
                            &String::from_utf8(alt_seq.to_ascii_uppercase().to_vec().clone())
                                .expect("Failed alt string"),
                        );
                        let lev_score =
                            1.0_f32 - (distance as f32 / ref_seq.len().max(alt_seq.len()) as f32);
                        let lev_score_inv = 1.0_f32
                            - (distance_inv as f32 / inv_ref.len().max(alt_seq.len()) as f32);
                        if lev_score > 0.95 {
                            log::debug!(
                                "Fetching reference sequence for {}:{}-{}",
                                chrom,
                                begin,
                                end
                            );
                            log::debug!(
                                "Reference sequence ({}bp): {:?}",
                                ref_seq.len(),
                                String::from_utf8(ref_seq.clone()).expect("Failed ref string")
                            );
                            log::debug!(
                                "Alternative sequence ({}bp): {:?}",
                                alt_seq.len(),
                                String::from_utf8(alt_seq.to_vec().clone())
                                    .expect("Failed alt string")
                            );
                            log::debug!("Edit distance: {}; Score: {}", distance, lev_score);
                            log::debug!(
                                "Inverted reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(inv_ref.clone()).expect("Failed inv ref string")
                            );
                            log::debug!(
                                "Inverted edit distance: {}; Score: {}",
                                distance_inv,
                                lev_score_inv
                            );
                        }
                        if lev_score_inv > 0.95 && lev_score < 0.95 {
                            idp += 1;
                            b"IDP"
                        } else if lev_score > 0.95 && lev_score_inv < 0.95 {
                            dup += 1;
                            b"DUP"
                        } else if lev_score > 0.95 && lev_score_inv > 0.95 {
                            dup += 1;
                            b"DUP"
                        } else {
                            ins += 1;
                            b"INS"
                        }
                    } else if (*length < 0) & (allele.len() == 1) {
                        del += 1;
                        b"DEL"
                    } else if (*length == 0) & (ref_allele.len() > 1) {
                        let inv_ref = ref_allele
                            .iter()
                            .rev()
                            .map(|&b| match b {
                                b'A' => b'T',
                                b'T' => b'A',
                                b'C' => b'G',
                                b'G' => b'C',
                                _ => b'N',
                            })
                            .collect::<Vec<u8>>();
                        let alt_seq = allele.to_owned();
                        let distance = levenshtein(
                            &String::from_utf8(inv_ref.clone().to_ascii_uppercase())
                                .expect("Failed ref string"),
                            &String::from_utf8(alt_seq.to_ascii_uppercase().to_vec().clone())
                                .expect("Failed alt string"),
                        );
                        let lev_score = 1.0_f32 - (distance as f32 / alt_seq.len() as f32);
                        if lev_score > 0.95 {
                            log::debug!(
                                "Reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(ref_allele.clone()).expect("Failed ref string")
                            );
                            log::debug!(
                                "Inverted reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(inv_ref.clone()).expect("Failed ref string")
                            );
                            log::debug!(
                                "Alternative sequence ({}bp): {:?}",
                                alt_seq.len(),
                                String::from_utf8(alt_seq.to_vec().clone())
                                    .expect("Failed alt string")
                            );
                            log::debug!("Edit distance: {}; Score: {}", distance, lev_score);
                            log::debug!(
                                "Inverted reference sequence ({}bp): {:?}",
                                inv_ref.len(),
                                String::from_utf8(inv_ref.clone()).expect("Failed inv ref string")
                            );
                            inv += 1;
                            b"INV"
                        } else {
                            complex += 1;
                            b"CPX"
                        }
                    } else {
                        complex += 1;
                        b"CPX"
                    }
                } else {
                    b"SNP"
                };
                types.push(svtype);
            }
            if let Err(e) = record.push_info_string(b"SVTYPE", &types) {
                panic!("push_info_string(SVTYPE) failed: {}", e);
            }
            writer.write(&record).expect("cannot write XCF record");
        } else {
            writer.translate(&mut record);
            writer.write(&record).expect("cannot write XCF record");
        }
    });

    // Print some info
    log::info!("Classified {sv_n} SVs");
    log::info!("Insertions: {ins}");
    log::info!("Deletions: {del}");
    log::info!("Inversions: {inv}");
    log::info!("Inversion-Duplications: {idp}");
    log::info!("Duplications: {dup}");
    log::info!("Complex: {complex}");
    Ok(())
}
