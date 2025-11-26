use std::path::PathBuf;
use anyhow::{anyhow, bail, Result};
use clap::{Parser, Subcommand};

use crate::support::file_exists_with_prefix;

/// Here's my app!
/// Define the structure of the command-line arguments
#[derive(Parser)]
#[command(name = "epingenrs")]
#[command(about = "An unapologetically epigenetical program")]
pub struct Cli {

    /// Output directory
    #[arg(short = 'o', long = "outdir", action)]
    pub outdir: PathBuf,
    
    /// Number of cores to (ideally) use
    #[arg(short = '@', long = "threads", action)]
    pub threads: usize,

    #[command(subcommand)]
    pub command: Subcommands,
}

/// Define the available subcommands
#[derive(Subcommand)]
pub enum Subcommands {

    /// Align and infer from raw fastqs
    Align {

        #[arg(short = 's', long = "samplesheet", action)]
        path_to_fq_samplesheet: PathBuf,

        #[arg(short = 'i', long = "indexes-dir", action)]
        bowtie_indexes_dir: PathBuf,

        #[arg(short = 'I', long = "indexes-prefix", action)]
        bowtie_indexexs_prefix: String,

        #[arg(short = 'c', long = "chromsizefile", action)]
        path_to_chromsizefile: PathBuf,

        #[arg(short = 'b', long = "blacklist", action)]
        path_to_blacklist: PathBuf,  

        #[arg(short = 'd', long = "delete-intermediates", action)]
        delete_intermediates: bool,

    },

    /// Infer from sorted and deduped BAMs
    Infer {

        #[arg(short = 'b', long = "bam-peaks-samplesheet", action)]
        path_to_bam_peaks_samplesheet: PathBuf,

        #[arg(short = 'c', long = "coordinates", action)]
        path_to_coordinates_file: Option<PathBuf>,

    },

    /// Plot a previously generated matrix
    Plot {

        #[arg(action)]
        path_to_matrix: PathBuf,
    },
}

impl Cli {
    pub fn validate(&self) -> Result<()> {

        if !self.outdir.is_dir() {
            bail!("Specified output directory is not valid or does not exist")
        }
        
        match &self.command {
            Subcommands::Align { path_to_fq_samplesheet, bowtie_indexes_dir, bowtie_indexexs_prefix, 
                                 path_to_chromsizefile, path_to_blacklist, delete_intermediates: _ } => {
                if !path_to_fq_samplesheet.is_file(){
                    return Err(anyhow!("Path to fq samplesheet does not exist: {}", path_to_fq_samplesheet.display()));
                }

                if !bowtie_indexes_dir.is_dir() {
                    return Err(anyhow!("Path to bowtie directory does not exist: {}", bowtie_indexes_dir.display()));
                }

                if !file_exists_with_prefix(bowtie_indexes_dir, &bowtie_indexexs_prefix) {
                    return Err(anyhow!("There isn't at least one file in the specified bowtie directory starting with: {}", bowtie_indexexs_prefix));
                }

                if !path_to_chromsizefile.is_file() {
                    return Err(anyhow!("Path to chromsizefile does not exist: {}", path_to_chromsizefile.display()));
                }

                if !path_to_blacklist.is_file() {
                    return Err(anyhow!("Path to blacklist does not exist: {}", path_to_blacklist.display()));
                }
                return Ok(());

            },
            Subcommands::Infer { path_to_bam_peaks_samplesheet: path_to_bam_bed_samplesheet, path_to_coordinates_file } => {
                if !path_to_bam_bed_samplesheet.is_file() {
                    return Err(anyhow!("Path to bam-bed samplesheet does not exist: {}", path_to_bam_bed_samplesheet.display()));
                }

                match path_to_coordinates_file {
                    Some(path) => if !path.is_file() {
                        bail!("Path to coordinates file does not exist: {}", path.display())
                    }
                    _ => ()
                }
                return Ok(());            
            },
            Subcommands::Plot { path_to_matrix } => {
                if !path_to_matrix.is_file() {
                    return Err(anyhow!("Path to plottable matrix does not exist: {}", path_to_matrix.display()));
                }
                return Ok(());                  
            },
        };
    }
}