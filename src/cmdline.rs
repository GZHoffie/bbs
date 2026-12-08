use clap::Parser;

#[derive(Parser, Default)]
#[clap(author, version, about = "Bidirectional beam search for efficient trace reconstruction.", arg_required_else_help = true, disable_help_subcommand = true)]
pub struct Cli {
    #[clap(multiple=true, help_heading = "INPUT", help = "Clustered read files.")]
    pub files: Vec<String>,

    #[clap(short='k', default_value_t = 4, help_heading = "ALGORITHM", help = "Minimum value of k (state length; graph transitions use (k+1)-mers). Must be in 1..=62.")]
    pub k_min: u8,

    #[clap(short='K', default_value_t = 62, help_heading = "ALGORITHM", help = "Maximum value of k (state length; graph transitions use (k+1)-mers). Must be in 1..=62.")]
    pub k_max: u8,

    #[clap(short, default_value_t = 3.0, help_heading = "ALGORITHM", help = "Value of alpha for smoothing.")]
    pub alpha: f64,

    #[clap(short, default_value_t = 20, help_heading = "ALGORITHM", help = "Beam width used in beam search.")]
    pub beam_width: u8,

    #[clap(short='S', help_heading = "ALGORITHM", help = "Use single-sided de Bruijn graph. If not set, a double-sided de Bruijn graph will be used.")]
    pub single_sided: bool,

    #[clap(short, default_value_t = 100, help_heading = "INPUT", help = "Length of the target sequences.")]
    pub length: usize,

    #[clap(short, default_value_t = String::from("==="), help_heading = "INPUT", help = "Separator for clusters in Microsoft format. If the line starts with this separator, it marks the boundary/start of a new cluster.")]
    pub separator: String,

    #[clap(short, help_heading = "INPUT", hidden = true, help = "For testing only: number of reads to use in the reconstruction process. If this parameter is not set, all reads in the cluster will be used.")]
    pub num_reads: Option<usize>,

    #[clap(short, help_heading = "OUTPUT", help = "Output file.")]
    pub output_path: Option<String>,

    #[clap(short, help_heading = "DEBUG", help = "Enable debug mode.")]
    pub debug: bool,

    #[clap(long, help_heading = "INPUT", default_value_t = String::from("microsoft"), help = "Format for input clusters, currently supports 'microsoft' (default) and 'dna_storage_toolkit'.")]
    pub format: String,

    #[clap(short='t', help_heading = "ALGORITHM", help = "Number of threads for parallel cluster processing. Defaults to the number of logical CPUs.")]
    pub threads: Option<usize>,

    #[clap(long = "k-pass-ratio", default_value_t = 1.0, help_heading = "ALGORITHM", help = "Fraction of eligible reads that must have unique k-mers when selecting k, in (0.0, 1.0]. Use 1.0 to require all reads. Note: at 0.9, clusters with fewer than 10 eligible reads still require all reads to pass.")]
    pub k_pass_ratio: f64,

    #[clap(long = "confidence-temp", default_value_t = std::f64::consts::LN_2, help_heading = "ALGORITHM", help = "Softmax temperature (natural-log scale) for confidence scoring. Defaults to ln(2) ~= 0.693147, matching exp() over log2 weights.")]
    pub confidence_temp: f64,
}

impl Cli {
    pub fn validate(&self) -> Result<(), String> {
        if self.files.is_empty() {
            return Err("At least one input file must be provided.".to_string());
        }
        if self.k_min == 0 || self.k_min > 62 {
            return Err(format!(
                "k_min (-k) must be between 1 and 62, got {}.",
                self.k_min
            ));
        }
        if self.k_max == 0 || self.k_max > 62 {
            return Err(format!(
                "k_max (-K) must be between 1 and 62, got {}.",
                self.k_max
            ));
        }
        if self.k_min > self.k_max {
            return Err(format!(
                "k_min (-k={}) cannot be greater than k_max (-K={}).",
                self.k_min, self.k_max
            ));
        }
        if self.beam_width == 0 {
            return Err("Beam width (-b) must be at least 1.".to_string());
        }
        if self.length == 0 {
            return Err("Target sequence length (-l) must be at least 1.".to_string());
        }
        if !self.alpha.is_finite() || self.alpha < 0.0 {
            return Err(format!(
                "Smoothing alpha (-a) must be a finite non-negative number, got {}.",
                self.alpha
            ));
        }
        if let Some(0) = self.threads {
            return Err("Number of threads (-t) must be at least 1.".to_string());
        }
        let format = self.format.to_lowercase();
        if format != "microsoft" && format != "dna_storage_toolkit" {
            return Err(format!(
                "Unsupported input format '{}'. Expected 'microsoft' or 'dna_storage_toolkit'.",
                self.format
            ));
        }
        if !self.k_pass_ratio.is_finite() || self.k_pass_ratio <= 0.0 || self.k_pass_ratio > 1.0 {
            return Err(format!(
                "k-pass-ratio (--k-pass-ratio) must be in (0.0, 1.0], got {}.",
                self.k_pass_ratio
            ));
        }
        if !self.confidence_temp.is_finite() || self.confidence_temp <= 0.0 {
            return Err(format!(
                "Confidence temperature (--confidence-temp) must be a finite positive number, got {}.",
                self.confidence_temp
            ));
        }
        Ok(())
    }
}
