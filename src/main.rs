mod support;
mod runmanager;
mod argparser;
mod sample;
mod samplemanager;
mod config;
mod checkinstall;

use anyhow::{Context, Result};
use argparser::{Cli, Subcommands};
use clap::Parser;
use config::{AlignConfig, ConfTrait, InferConfig, PlotConfig};
use tracing::info;
use tracing_subscriber::{self, fmt};

use runmanager::{AlignRunmanager, InferRunmanager, PlotRunmanager};
use sample::{AlignData, InferData};
use samplemanager::SampleManager;


fn main() -> Result<()> {
    tracing_subscriber::fmt()
        .with_file(false)
        .with_timer(fmt::time())
        .with_target(false)
        .with_level(true) 
        .init();

    checkinstall::check_install().context("Couldn't proceed to argument parsing")?;
    let cli: Cli = Cli::parse();
    cli.validate()?;
    info!("Welcome!");
    
    match cli.command {

        // ALIGN COMMAND
        Subcommands::Align { path_to_fq_samplesheet, bowtie_indexes_dir, bowtie_indexexs_prefix, 
                             path_to_chromsizefile, path_to_blacklist, delete_intermediates } => {
            let align_config: AlignConfig = AlignConfig {
                conf_outdir: cli.outdir.canonicalize()
                    .context(format!("Failed to canonicalize outdir: {}", cli.outdir.display()))?,
                conf_threads: cli.threads,
                conf_path_to_fq_samplesheet: path_to_fq_samplesheet.canonicalize()
                    .context(format!("Failed to canonicalize path to fq samplesheet: {}", path_to_fq_samplesheet.display()))?,
                conf_bowtie_indexes_dir: bowtie_indexes_dir.canonicalize()
                    .context(format!("Failed to canonicalize bowtie index directory: {}", bowtie_indexes_dir.display()))?,
                conf_bowtie_indexes_prefix: bowtie_indexexs_prefix,
                conf_path_to_chromsizefile: path_to_chromsizefile.canonicalize()
                    .context(format!("Failed to canonicalize path to chromsizefile: {}", path_to_chromsizefile.display()))?,
                conf_path_to_blacklist: path_to_blacklist.canonicalize()
                    .context(format!("Failed to canonicalie path to blacklist: {}", path_to_blacklist.display()))?,
                conf_delete_intermediates: delete_intermediates,
            };

            align_config.create_dir_structure()?;
            let align_samplemanager: SampleManager<AlignData> = SampleManager::from_fq_samplesheet(&align_config)
                .context("Error in parsing sample data from a FASTQ samplesheet")?;
            let mut align_runmanager: AlignRunmanager = AlignRunmanager {
                config: align_config,
                sample_manager: Some(align_samplemanager),
            };
            align_runmanager.start_alignment()?;
        },

        // INFER COMMAND
        Subcommands::Infer { path_to_bam_peaks_samplesheet, path_to_coordinates_file } => {
            let infer_config: InferConfig = InferConfig {
                conf_outdir: cli.outdir.canonicalize()
                    .context(format!("Failed to canonicalise outdir: {}", cli.outdir.display()))?,
                conf_threads: cli.threads, 
                conf_path_to_bam_peaks_samplesheet: path_to_bam_peaks_samplesheet.canonicalize()
                    .context(format!("Failed to canonicalize path to bam-peaks samplesheet: {}", path_to_bam_peaks_samplesheet.display()))?,
                conf_path_to_coordinates_file: match path_to_coordinates_file {
                    Some(path) => Some(path.canonicalize()
                        .context(format!("Failed to canonicalize path to coordinates file: {}", path.display()))?),
                    _ => None
                }
            };

            infer_config.create_dir_structure()?;
            let infer_samplemanager: SampleManager<InferData> = SampleManager::from_bam_peaks_samplesheet(&infer_config)
                .context("Error in parsing sample data from a BAM-peaks samplesheet")?;
            let mut infer_runmanager: InferRunmanager = InferRunmanager {
                config: infer_config,
                sample_manager: Some(infer_samplemanager),
            };
            infer_runmanager.start_infer()?;
        },

        // PLOT COMMAND
        Subcommands::Plot { path_to_matrix } => {
            let plot_config: PlotConfig = PlotConfig {                
                conf_outdir: cli.outdir.canonicalize()
                    .context(format!("Failed to canonicalise outdir: {}", cli.outdir.display()))?,
                conf_threads: cli.threads, 
                conf_path_to_matrix: path_to_matrix 
            };
            let mut plot_runmanager: PlotRunmanager = PlotRunmanager {
                config: plot_config,
                sample_manager: None
            };
            plot_runmanager.start_plot()?;
        },
    }
    return Ok(());
}
