use std::{fs::File, io::{BufWriter, Write}, path::PathBuf};
use anyhow::{bail, Context, Result};
use std::process::Command;
use polars::prelude::*;

use crate::{config::{AlignConfig, ALIGNMENT_DIRNAME, PEAKCALLING_DIRNAME}, sample::{AlignData, Sample}, support::{self, finfo}};

impl Sample<AlignData> {

    pub fn execute_bowtie(&mut self, config: &AlignConfig) -> Result<()> {
        match (&self.data.path_to_r1, &self.data.path_to_r2) {
            (
                Some(r1),
                Some(r2),
            ) => {

                if !r1.is_file() || !r2.is_file() {
                    bail!("R1 and/or R2 is not a file for sample {}. Report this, as it should've been caught earlier", self.id)
                }

                let sam_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}.sam", self.id));
                let bowtie_idxdir_prefix: String = config.conf_bowtie_indexes_dir.join(&config.conf_bowtie_indexes_prefix).to_str().expect("Failed to unwrap a path string").to_owned();

                finfo(&self.id, 
                    &format!("Started alignment with R1: {}, R2: {}", r1.display(), r2.display()));

                let bowtie_cmd = Command::new("bowtie2")
                    .arg("-p").arg(config.conf_threads.to_string())
                    .arg("-t")
                    .arg("--local")
                    .arg("-x").arg(bowtie_idxdir_prefix)
                    .arg("-1").arg(r1)
                    .arg("-2").arg(r2)
                    .arg("-S").arg(&sam_out_path)
                    .output()?;

                support::log_to_file(&self.logfile, "bowtie2",  &bowtie_cmd.stderr)?;

                if !bowtie_cmd.status.success() {
                    bail!("Bowtie had a non-zero exit code. Check its log for details");
                }

                finfo(&self.id, 
                    &format!("SAM created: {}", sam_out_path.display()));

                self.data.path_to_sam = Some(sam_out_path);

                Ok(())
            },
            _ => bail!("Error: sample {} has an unset fastq file. Report this, as it should've been caught earlier", self.id)
        }
    }

    pub fn sam_to_bam(&mut self, config: &AlignConfig) -> Result<()> {
        match &self.data.path_to_sam {
            Some(sam) => {

                if !sam.is_file() {
                    bail!("Sam file does not exist for sample {}. Report this, as it should've been caught earlier", self.id)
                }

                finfo(&self.id, 
                    &format!("Converting SAM to BAM"));

                let bam_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}.bam", self.id));

                let samtools_cmd = Command::new("samtools")
                    .arg("view")
                    .arg("-@")
                    .arg(config.conf_threads.to_string())
                    .arg("-b")
                    .arg("-S")
                    .arg(sam)
                    .arg("-o")
                    .arg(&bam_out_path)
                    .output()?;

                support::log_to_file(&self.logfile, "samtools view",  &samtools_cmd.stderr)?;

                if !samtools_cmd.status.success() {
                    bail!("Samtools had a non-zero exit code. Check its log for details");
                }

                self.data.path_to_bam = Some(bam_out_path);
                Ok(())
            },
            _ => bail!("Error: sample {} has an unset sam file. Report this!", self.id),
        }
    }

    pub fn sort_bam(&mut self, config: &AlignConfig) -> Result<()> {
        match &self.data.path_to_bam {
            Some(bam) => {

                if !bam.is_file() {
                    bail!("Bam file does not exist for sample {}. Report this, as it should've been caught earlier", self.id)
                }

                finfo(&self.id, 
                    &format!("Sorting BAM: {}", bam.display()));

                let sorted_bam_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}_sorted.bam", self.id));

                let samtools_cmd = Command::new("samtools")
                    .arg("sort")
                    .arg("-@")
                    .arg(config.conf_threads.to_string())
                    .arg("-o")
                    .arg(&sorted_bam_out_path)
                    .arg(bam)
                    .output()?;

                support::log_to_file(&self.logfile, "samtools sort",  &samtools_cmd.stderr)?;

                if !samtools_cmd.status.success() {
                    bail!("Samtools had a non-zero exit code. Check its log for details");
                }

                finfo(&self.id, 
                    &format!("Created a sorted BAM: {}", sorted_bam_out_path.display()));

                self.data.path_to_sorted_bam = Some(sorted_bam_out_path);
                Ok(())
            },
            _ => bail!("Error: sample {} has an unset bam file. Report this!", self.id),
        }
    }

    pub fn index_sorted_bam(&mut self, config: &AlignConfig) -> Result<()> {
        match &self.data.path_to_sorted_bam {
            Some(sorted_bam) => {

                if !sorted_bam.is_file() {
                    bail!("Sorted bam does not exist for sample {}. Report this, as it should've been caught earlier", self.id)
                }

                finfo(&self.id, 
                    &format!("Indexing sorted BAM"));

                let index_sorted_bam_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}_sorted.bam.bai", self.id));

                let samtools_cmd = Command::new("samtools")
                    .arg("index")
                    .arg("-@")
                    .arg(config.conf_threads.to_string())
                    .arg(sorted_bam)
                    .output()?;

                support::log_to_file(&self.logfile, "samtools index",  &samtools_cmd.stderr)?;
                
                if !samtools_cmd.status.success() {
                    bail!("Samtools had a non-zero exit code. Check its log for details");
                }

                self.data.path_to_sorted_bam_index = Some(index_sorted_bam_out_path);
                Ok(())
            },
            _ => bail!("Error: sample {} has an unset sorted bam file. Report this!", self.id),
        }
    }

    pub fn dedup_bam(&mut self, config: &AlignConfig) -> Result<()> {
        match (&self.data.path_to_sorted_bam, &self.data.path_to_sorted_bam_index) {
            (
                Some(sorted_bam),
                Some(sorted_bam_index),
            ) => {

                if !sorted_bam.is_file() || !sorted_bam_index.is_file() {
                    bail!("Sorted bam and/or its index do not exist for sample {}. Report this, as it should've been caught earlier", self.id)
                }

                finfo(&self.id, 
                    &format!("Deduping sorted BAM"));

                let dedup_bam_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}_sorted_dedup.bam", self.id));
                let picard_metrics_file_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}_dedup.metrics", self.id));

                let picards_cmd = Command::new("picard")
                    .arg("MarkDuplicates")
                    .arg("-I")
                    .arg(sorted_bam)
                    .arg("-O")
                    .arg(&dedup_bam_out_path)
                    .arg("-M")
                    .arg(picard_metrics_file_out_path)
                    .output()?;

                support::log_to_file(&self.logfile, "picard MarkDuplicates",  &picards_cmd.stderr)?;

                if !picards_cmd.status.success() {
                    bail!("Picard had a non-zero exit code. Check its log for details");
                }

                finfo(&self.id, 
                    &format!("Created a deduped sorted BAM: {}", dedup_bam_out_path.display()));

                self.data.path_to_sorted_dedup_bam = Some(dedup_bam_out_path);
                Ok(())
            },
            _ => bail!("Error: sample {} has an unset sorted bam/bai file. Report this!", self.id),
        }
    }

    pub fn index_dedup_bam(&mut self, config: &AlignConfig) -> Result<()> {
        match &self.data.path_to_sorted_dedup_bam {
            Some(sorted_dedup_bam) => {

                if !sorted_dedup_bam.is_file() {
                    bail!("Sorted and deduped bam does not exist for sample {}. Report this, as it should've been caught earlier", self.id)
                }

                finfo(&self.id, 
                    &format!("Indexing sorted and deduped BAM"));

                let index_sorted_dedup_bam_out_path: PathBuf = config.conf_outdir.join(ALIGNMENT_DIRNAME).join(format!("{}_sorted_dedup.bam.bai", self.id));

                let samtools_cmd = Command::new("samtools")
                    .arg("index")
                    .arg("-@")
                    .arg(config.conf_threads.to_string())
                    .arg(sorted_dedup_bam)
                    .output()?;

                support::log_to_file(&self.logfile, "samtools index",  &samtools_cmd.stderr)?;

                if !samtools_cmd.status.success() {
                    bail!("Samtools had a non-zero exit code. Check its log for details");
                }
                
                self.data.path_to_sorted_dedup_bam_index = Some(index_sorted_dedup_bam_out_path);
                Ok(())
            },
            _ => bail!("Error: sample {} has an unset dedup bam file. Report this!", self.id),
        }
    }

    pub fn delete_intermediates(&mut self) -> Result<()> {
        if let Some(sam) = &self.data.path_to_sam {
            std::fs::remove_file(sam).context("Failed to remove SAM")?;
            self.data.path_to_sam = None;
        }
        
        if let Some(bam) = &self.data.path_to_bam {
            std::fs::remove_file(bam).context("Failed to remove BAM")?;
            self.data.path_to_bam = None;
        }

        if let Some(sorted_bam) = &self.data.path_to_sorted_bam {
            std::fs::remove_file(sorted_bam).context("Failed to remove sorted BAM")?;
            self.data.path_to_sorted_bam = None;
        }

        if let Some(sorted_bam_idx) = &self.data.path_to_sorted_bam_index {
            std::fs::remove_file(sorted_bam_idx).context("Failed to remove sorted BAM index")?;
            self.data.path_to_sorted_bam_index = None;
        }

        Ok(())
    }

    pub fn call_peaks(&mut self, config: &AlignConfig) -> Result<()> {
        match (&self.data.path_to_sorted_dedup_bam, &self.data.path_to_sorted_dedup_bam_index) {
            (
                Some(sorted_dedup_bam),
                Some(idx_sorted_dedup_bam)
            ) => {

                if !sorted_dedup_bam.is_file() || !idx_sorted_dedup_bam.is_file() {
                    bail!("Sorted and deduped bam and/or its index do not exist for this sample. Report this, as it should've been caught earlier")
                }

                finfo(&self.id, 
                    &format!("Started calling peaks from BAM: {}", sorted_dedup_bam.display()));

                let macs_dir: PathBuf = config.conf_outdir.join(PEAKCALLING_DIRNAME);
                let macs_treat_pileup_path: PathBuf = macs_dir.join(self.id.to_owned() + "_treat_pileup.bdg");
                let macs_peak_narrowpeak_path: PathBuf = macs_dir.join(self.id.to_owned() + "_peaks.narrowPeak");

                let macs2_cmd = Command::new("macs2")
                    .arg("callpeak")
                    .arg("-t").arg(sorted_dedup_bam)
                    .arg("-f").arg("BAMPE")
                    .arg("-g").arg("2.7e9")
                    .arg("-n").arg(&self.id)
                    .arg("-B")
                    .arg("--keep-dup").arg("all")
                    .arg("--nomodel")
                    .arg("--outdir").arg(macs_dir)
                    .output()?;

                support::log_to_file(&self.logfile, "macs2 callpeak",  &macs2_cmd.stderr)?;
                
                if !macs2_cmd.status.success() {
                    bail!("Macs2 had a non-zero exit code. Check its log for details");
                }

                finfo(&self.id, 
                    &format!("Created pileup: {}", macs_treat_pileup_path.display()));

                finfo(&self.id, 
                    &format!("Created narrowpeak: {}", macs_peak_narrowpeak_path.display()));

                self.data.path_to_macs_treat_pileup = Some(macs_treat_pileup_path);
                self.data.path_to_macs_peak_narrowpeak = Some(macs_peak_narrowpeak_path);

                Ok(())
            }
            _ => bail!("Error: sample {} has an unset dedup bam file. Report this!", self.id),
        }
    }

    pub fn sort_and_clean_treat_pileup(&mut self) -> Result<()> {
        match &self.data.path_to_macs_treat_pileup {
            Some(path_to_treat_pileup) => {
                finfo(&self.id, "Sorting and cleaning pileup file");

                let sorted_cleaned_pileup_outpath: PathBuf = path_to_treat_pileup.parent().expect("Failed to get pileup parent dir")
                    .join(format!("{}_treat_pileup_S.bdg", self.id));

                let lazy_pileup_frame = LazyCsvReader::new(path_to_treat_pileup)
                    .with_separator('\t' as u8)
                    .with_has_header(false)
                    .finish()?;

                let valid_chromosomes = Series::new("valid_chromosomes".into(), &[
                    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
                    "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20",
                    "chr21", "chr22", "chrX", "chrY", "chrM"
                ]);

                let sorted_cleaned_lazy_pileup_frame = lazy_pileup_frame
                .filter(col("column_1").is_in(lit(valid_chromosomes)))
                .sort(["column_1", "column_2"],
                    SortMultipleOptions {
                        nulls_last: vec![true, true],
                        multithreaded: true,
                        maintain_order: true,
                        descending: vec![false, false],
                        ..Default::default()
                    });

                let mut sorted_df = sorted_cleaned_lazy_pileup_frame.collect().context("Failed to collect lazy sorted and cleaned pileup to a dataframe; report this!")?;
                
                // It sucks, but it's for maximum compatibility with unix's `sort`
                let rounded_values = sorted_df.column("column_4")?.cast(&DataType::Float64)?.f64()?
                    .into_iter()
                    .map(|opt_val| opt_val.map(|v| format!("{:.5}", v)))
                    .collect::<Vec<_>>();

                // Untold lifetimes have been spent replacing this column across realities
                sorted_df.replace("column_4",Series::new("column_4".into(), rounded_values))?;

                let mut csvops = CsvWriterOptions::default();
                csvops.include_header = false;
                csvops.serialize_options = SerializeOptions::default();
                csvops.serialize_options.separator = b'\t';
                
                let sorted_cleaned_pileup_file = File::create(sorted_cleaned_pileup_outpath.clone()).context("Failed to create output sorted cleaned pileup file")?;
                CsvWriter::new(sorted_cleaned_pileup_file).include_header(false).with_separator(b'\t').finish(&mut sorted_df).context("Failed to write sorted cleaned pileup to disk")?;
                self.data.path_to_macs_sorted_cleaned_treat_pileup = Some(sorted_cleaned_pileup_outpath);
            }

            _ => bail!("Sample has an unset pileup path. Report this, as it should've been caught earlier!")
        }
        
        Ok(())
    }

    pub fn pileup_bdg_to_bw(&mut self, config: &AlignConfig) -> Result<()> {
        match &self.data.path_to_macs_sorted_cleaned_treat_pileup {
                Some(sorted_cleaned_treat_pileup_path) => {

                if !sorted_cleaned_treat_pileup_path.is_file() {
                    bail!("Sorted pileup file does not exist for this sample. Report this, as it should've been caught earlier!")
                }

                finfo(&self.id, "Translating sorted pileup bedgraph to bigwig using the cleaned chromsizefile");

                let sorted_cleaned_treat_pileup_bigwig_path: PathBuf = PathBuf::from(sorted_cleaned_treat_pileup_path.with_extension("").to_str().unwrap().to_owned() + ".bw");

                let bdg_to_bw_cmd = Command::new("bedGraphToBigWig")
                    .arg(sorted_cleaned_treat_pileup_path)
                    .arg(&config.conf_path_to_chromsizefile)
                    .arg(sorted_cleaned_treat_pileup_bigwig_path)
                    .output()?;

                support::log_to_file(&self.logfile, "bedGraphToBigWig",  &bdg_to_bw_cmd.stderr)?;
            
                if !bdg_to_bw_cmd.status.success() {
                    bail!("bedGraphToBigWig had a non-zero exit code. Check its log for details");
                }
            },
            _ => bail!("Sample has an unset sorted pileup path. Report this, as it should've been caught earlier!")
        }
        Ok(())
    }

    pub fn intersect_narrowpeak_with_blacklist(&mut self, config: &AlignConfig) -> Result<()> {
        match &self.data.path_to_macs_peak_narrowpeak {
            Some(narrowpeak) => {

                if !narrowpeak.is_file() {
                    bail!("Narrowpeak file does not exist for this sample. Report this, as it should've been caught earlier!")
                }

                finfo(&self.id, "Started intersecting narrowPeak with specified blacklist");

                let blacklisted_narrowpeak_path: PathBuf = PathBuf::from(narrowpeak.with_extension("").to_str().unwrap().to_owned() + "_blacklisted.narrowPeak");

                let bedtools_cmd = Command::new("bedtools")
                    .arg("intersect")
                    .arg("-v")
                    .arg("-a").arg(narrowpeak)
                    .arg("-b").arg(&config.conf_path_to_blacklist)
                    .output()?;

                support::log_to_file(&self.logfile, "bedtools intersect",  &bedtools_cmd.stderr)?;
        
                if !bedtools_cmd.status.success() {
                    bail!("bedtools had a non-zero exit code. Check its log for details");
                }

                let blacklisted_narrowpeak_file: File = File::create(blacklisted_narrowpeak_path.clone()).context("Failed to create blacklisted narrowpeak file")?;
                let mut bufwriter_blacklisted_narrowpeak = BufWriter::new(blacklisted_narrowpeak_file);
                bufwriter_blacklisted_narrowpeak.write_all(&bedtools_cmd.stdout).context("Failed to write into blacklisted narrowpeak file")?;
                
                self.data.path_to_macs_peak_blacklisted_narrowpeak = Some(blacklisted_narrowpeak_path);
            },

            _ => bail!("Sample has an unset narrowpeak. Report this, as it should've been caught earlier!"),
        }

        Ok(())
    }

}
