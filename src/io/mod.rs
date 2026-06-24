/*
This module provides the shared I/O functions (e.g. VCF/BCF readers, text readers etc).
*/
use crate::xcf::{indexed_xcf, indexed_xcf_pair, readthrough_xcf, readthrough_xcf_pair};
use anyhow::Result;
use flate2::write;
use flate2::Compression;
use rust_htslib::bcf::record::Genotype;

/// Load genotypes from an XCF (VCF/BCF) file into `GenoData`.
///
/// # Examples
///
/// ```ignore
/// let data = xpclrs::io::process_xcf("in.bcf".to_string(), &s1, &s2, "1", None, None, (None, None, None, 1)).unwrap();
/// ```
pub fn process_xcf(xcf_fn: String, fasta_fn: String, sv_length: u64) -> Result<> {
    // Process the data depending on the presence of the index
    let start = start.unwrap_or(0);
    // Prepare the input VCF
    let tbi_path = format!("{xcf_fn}.tbi");
    let csi_path = format!("{xcf_fn}.csi");
    let has_index = Path::exists(Path::new(&tbi_path)) || Path::exists(Path::new(&csi_path));
    let g_data = match has_index {
        // XCF is indexed and we want XPCLR
        true => indexed_xcf(xcf_fn, fasta_fn, sv_length),
        // XCF is not indexed and we want CLR
        false => readthrough_xcf(xcf_fn, fasta_fn, sv_length),
    }
    .expect("Failed to parse the VCF/BCF file");
    Ok()
}
