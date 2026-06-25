use clap::{builder::PossibleValue, value_parser, Arg, Command};
use env_logger::{self, Env};
use rayon::current_num_threads;
use sv_classifier::io::process_xcf;

fn main() {
    let version = env!("CARGO_PKG_VERSION");
    let matches = Command::new("xpclr")
        .version(version)
        .author("Andrea Talenti <andrea.talenti@ed.ac.uk>")
        .about("Classify the explicit SVs in a VCF file.\nVariant length should be annotated with vcflib's vcflength before running the tool.\n")
        .arg(
            Arg::new("INPUT")
                .short('i')
                .long("input")
                .required(true)
                .help("input file(s)"),
        )
        .arg(
            Arg::new("FASTA")
                .short('f')
                .long("fasta")
                .required(true)
                .help("Reference FASTA file."),
        )
        .arg(
            Arg::new("LENGTH")
                .short('l')
                .long("length")
                .required(false)
                .default_value("50")
                .value_parser(value_parser!(u64))
                .help("Minimum size of a variant to be considered an SV."),
        )
        .arg(
            Arg::new("OUT")
                .short('o')
                .long("out")
                .required(true)
                .help("Output file name."),
        )
        .arg(
            Arg::new("OUTFMT")
                .short('O')
                .long("outfmt")
                .required(false)
                .default_value("v")
                .value_parser([PossibleValue::new("v"), PossibleValue::new("b"), PossibleValue::new("z"), PossibleValue::new("u")])
                .help("Output format (v: VCF, z: VCF.GZ, b: BCF, u: uncompressed BCF)."),
        )
        .arg(
            Arg::new("NTHREADS")
                .short('@')
                .long("threads")
                .required(false)
                .default_value("1")
                .value_parser(value_parser!(usize))
                .help("Number of threads to use"),
        )
        .arg(
            Arg::new("LOG")
                .short('l')
                .long("log")
                .required(false)
                .default_value("info")
                .value_parser([PossibleValue::new("info"), PossibleValue::new("debug")])
                .help("Logging level."),
        )
        .get_matches();

    // Get the input file
    let input_path = matches
        .get_one::<String>("INPUT")
        .expect("Input file is required")
        .to_owned();

    // Get the reference FASTA file
    let fasta_path = matches
        .get_one::<String>("FASTA")
        .expect("Input reference fasta is required")
        .to_owned();

    // Get the minimum length
    let min_length = *matches
        .get_one::<u64>("LENGTH")
        .expect("Invalid minimum length");

    // Define threads number for I/O
    let n_threads = match matches
        .get_one::<usize>("NTHREADS")
        .expect("Number of threads invalid")
    {
        0 => current_num_threads(),
        v => *v,
    };

    // Get the output path
    let out_path = matches
        .get_one::<String>("OUT")
        .expect("Output file is required")
        .to_owned();

    // set up logging
    let outformat = matches
        .get_one::<String>("OUTFMT")
        .expect("Output format not valid")
        .to_owned();

    // set up logging
    let log_level = matches
        .get_one::<String>("LOG")
        .expect("Log level not valid")
        .to_owned();
    env_logger::Builder::from_env(Env::default().default_filter_or(log_level)).init();

    // Initial logging
    log::info!("SVcf_typer v{version}");

    process_xcf(input_path, fasta_path, min_length, out_path, outformat, n_threads)
        .expect("Failed loading VCF data");

    log::info!("SVcf_typer completed.")
}
