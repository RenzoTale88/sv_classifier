/*
This module provides the shared I/O functions (e.g. VCF/BCF readers, text readers etc).
*/
use crate::xcf::{indexed_xcf, readthrough_xcf};
use anyhow::Result;
use std::path::Path;

/// Load genotypes from an XCF (VCF/BCF) file into `GenoData`.
///
/// # Examples
///
/// ```ignore
/// let data = xpclrs::io::process_xcf("in.bcf".to_string(), "ref.fasta".to_string(), 1000, "out.vcf".to_string(), "v".to_string()).unwrap();
/// ```
pub fn process_xcf(
    xcf_fn: String,
    fasta_fn: String,
    sv_length: u64,
    out_fn: String,
    outformat: String,
    n_threads: usize
) -> Result<()> {
    // Prepare the input VCF
    let tbi_path = format!("{xcf_fn}.tbi");
    let csi_path = format!("{xcf_fn}.csi");
    let has_index = Path::exists(Path::new(&tbi_path)) || Path::exists(Path::new(&csi_path));
    match has_index {
        // XCF is indexed and we want XPCLR
        true => indexed_xcf(xcf_fn, fasta_fn, sv_length, out_fn, outformat, n_threads),
        // XCF is not indexed and we want CLR
        false => readthrough_xcf(xcf_fn, fasta_fn, sv_length, out_fn, outformat, n_threads),
    }
    .expect("Failed to parse the VCF/BCF file");
    Ok(())
}
