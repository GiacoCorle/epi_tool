use std::{fs, path::PathBuf};
use anyhow::{bail, Result};
use tracing::info;

pub const LOGS_DIRNAME: &str = "sample_logs";
pub const ALIGNMENT_DIRNAME: &str = "bowtie2";
pub const PEAKCALLING_DIRNAME: &str = "macs2";
pub const MULTICOVS_DIRNAME: &str = "multicovs";

#[derive(Debug)]
pub struct AlignConfig {
    pub conf_outdir: PathBuf,
    pub conf_threads: usize,
    pub conf_path_to_fq_samplesheet: PathBuf,
    pub conf_bowtie_indexes_dir: PathBuf,
    pub conf_bowtie_indexes_prefix: String,
    pub conf_path_to_chromsizefile: PathBuf,
    pub conf_path_to_blacklist: PathBuf,
    pub conf_delete_intermediates: bool,
}

#[derive(Debug)]
pub struct InferConfig {
    pub conf_outdir: PathBuf,
    pub conf_threads: usize,
    pub conf_path_to_bam_peaks_samplesheet: PathBuf,
    pub conf_path_to_coordinates_file: Option<PathBuf>
}

#[derive(Debug)]
pub struct PlotConfig {
    pub conf_outdir: PathBuf,
    pub conf_threads: usize,
    pub conf_path_to_matrix: PathBuf
}

pub trait ConfTrait {
    fn create_dir_structure(&self) -> Result<()>;
}

impl ConfTrait for AlignConfig {

    fn create_dir_structure(&self) -> Result<()> {
        let logs_dir: PathBuf = self.conf_outdir.join(LOGS_DIRNAME);
        let bowtie2_dir: PathBuf = self.conf_outdir.join(ALIGNMENT_DIRNAME);
        let macs2_dir: PathBuf = self.conf_outdir.join(PEAKCALLING_DIRNAME);

        match fs::create_dir(logs_dir) {
            Err(e) => match e.kind() {
                std::io::ErrorKind::AlreadyExists => info!("Logs directory already exists, skipping its creation"),
                _ => bail!(e),
            }
            _ => ()
        }

        match fs::create_dir(bowtie2_dir) {
            Err(e) => match e.kind() {
                std::io::ErrorKind::AlreadyExists => info!("Alignment directory already exists, skipping its creation"),
                _ => bail!(e),
            }
            _ => ()
        }

        match fs::create_dir(macs2_dir) {
            Err(e) => match e.kind() {
                std::io::ErrorKind::AlreadyExists => info!("Peakcalling directory already exists, skipping its creation"),
                _ => bail!(e),
            }
            _ => ()
        }

        Ok(())
    }

}

impl ConfTrait for InferConfig {

    fn create_dir_structure(&self) -> Result<()> {
        let logs_dir: PathBuf = self.conf_outdir.join(LOGS_DIRNAME);
        let multicovs_dir: PathBuf = self.conf_outdir.join(MULTICOVS_DIRNAME);
        
        match fs::create_dir(logs_dir) {
            Err(e) => match e.kind() {
                std::io::ErrorKind::AlreadyExists => info!("Logs directory already exists, skipping its creation"),
                _ => bail!(e),
            }
            _ => ()
        }

        match fs::create_dir(multicovs_dir) {
            Err(e) => match e.kind() {
                std::io::ErrorKind::AlreadyExists => info!("Multicovs directory already exists, skipping its creation"),
                _ => bail!(e),
            }
            _ => ()
        }

        Ok(())
    }

}