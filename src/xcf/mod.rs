/*
This module provides the VCF/BCF-specific I/O functions.
*/
use anyhow::Result;
use counter::Counter;
use itertools::MultiUnzip;
use rust_htslib::{
    faidx,
    bcf::{
        record::{Genotype, GenotypeAllele},
        IndexedReader, Read, Reader,
    }
};
use std::{fmt::Display, path::Path, ptr::read};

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
pub fn indexed_xcf(xcf_fn: String, fasta_fn: String, sv_length: u64) -> Result<()> {
    log::info!("Indexed reader.");
    // Prepare the indexed reader
    let mut reader = IndexedReader::from_path(xcf_fn).expect("Cannot load indexed BCF/VCF file");
    // reader
    //     .set_threads(n_threads)
    //     .expect("Failed to set threads");

    // Load the FASTA file
    let fasta_reader = faidx::Reader::from_path(fasta_fn).expect("Cannot load FASTA file");

    // Load the XCF file
    let xcf_header = reader.header().clone();
    log::info!("Samples in VCF: {}", xcf_header.sample_count());

    // Load the records, defining the counters of how many sites we skip
    let mut sv_n = 0;
    let mut ins = 0;
    let mut del = 0;
    let mut inv = 0;
    let mut dup = 0;
    let mut complex = 0;

    reader
        .records()
        .filter_map(|r| {
            let record = r.ok()?;
            let ref_allele = record.alleles().get(0)?;
            let lengths = record.info(b"SVLEN");
            println!("{:?}", lengths);
            Some(lengths.string())
        })
        .collect::<Vec<_>>();

    // Print some info
    log::info!("Classified {sv_n} SVs");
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
) -> Result<()> {
    log::info!("Streamed reader.");
    log::info!("This is substantially slower than the indexed one.");
    log::info!("Consider generating an index for your BCF/VCF file.");
    // Prepare the indexed reader
    let mut reader =
        Reader::from_path(xcf_fn).expect("Cannot load unindexed/streamed BCF/VCF file");
    // reader
    //     .set_threads(n_threads)
    //     .expect("Failed to set threads");

    // Load the FASTA file
    let fasta_reader = faidx::Reader::from_path(fasta_fn).expect("Cannot load FASTA file");

    // Load the XCF file
    let xcf_header = reader.header().clone();
    log::info!("Samples in VCF: {}", xcf_header.sample_count());

    // Load the records, defining the counters of how many sites we skip
    let mut sv_n = 0;
    let mut ins = 0;
    let mut del = 0;
    let mut inv = 0;
    let mut dup = 0;
    let mut complex = 0;

    reader
        .records()
        .filter_map(|r| {
            let record = r.ok()?;
            let ref_allele = record.alleles().get(0)?;
            let lengths = record.info(b"SVLEN");
            println!("{:?}", lengths);
            Some(lengths.string())
        })
        .collect::<Vec<_>>();

    // Print some info
    log::info!("Classified {sv_n} SVs");
    Ok(())
}
