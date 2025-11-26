use std::{fs::File, io::{BufWriter, Write}, path::PathBuf, process::Command};
use anyhow::{bail, Context, Result};
use polars::{io::SerWriter, prelude::{col, lit, CsvWriter, DataType, Field, LazyCsvReader, LazyFileListReader, NamedFrom, PlSmallStr, RankMethod, RankOptions, Schema, SchemaRef, SortMultipleOptions}, series::Series};

use crate::{config::{InferConfig, MULTICOVS_DIRNAME}, support::{self, finfo}};
use super::{InferData, Sample};

impl Sample<InferData> {
    
    pub fn multicov_on_bam_and_narrowpeak(&mut self, config: &InferConfig) -> Result<()> {
        match (&self.data.path_to_sorted_dedup_bam, &self.data.path_to_macs_peak_blacklisted_narrowpeak) {
            (
                Some(dedup_bam),
                Some(blacklisted_narrowpeak)
            ) => {

                if !dedup_bam.is_file() || !blacklisted_narrowpeak.is_file() {
                    bail!("Bam and/or peak file do not exist for this sample. Report this, as it should've been caught earlier!")
                }

                finfo(&self.id, "Started multicov on bam-peak pair");

                let multicov_out_path: PathBuf = PathBuf::from(config.conf_outdir.join(MULTICOVS_DIRNAME).join(format!("{}_multicov.txt", &self.id)));

                let bedtools_cmd = Command::new("bedtools")
                    .arg("multicov")
                    .arg("-bams").arg(dedup_bam)
                    .arg("-bed").arg(blacklisted_narrowpeak)
                    .output()?;

                support::log_to_file(&self.logfile, "bedtools multicov",  &bedtools_cmd.stderr)?;
    
                if !bedtools_cmd.status.success() {
                    bail!("samtools had a non-zero exit code. Check its log for details");
                }

                let multicov_out_file: File = File::create(multicov_out_path.clone()).context("Failed to create multicov file")?;
                let mut bufwriter_multicov = BufWriter::new(multicov_out_file);
                bufwriter_multicov.write_all(&bedtools_cmd.stdout).context("Failed to write into multicov file")?;
                bufwriter_multicov.flush().context("Failed to flush writer")?;

                self.data.path_to_multicov_file = Some(multicov_out_path);
            },

            _ => bail!("Sample has an unset bam and/or peak file. Report this, as it should've been caugt earlier!")
        }


        Ok(())
    }

    pub fn normalize_rank_multicov(&mut self, config: &InferConfig) -> Result<()> {
        match (&self.data.path_to_sorted_dedup_bam, &self.data.path_to_multicov_file) {
            (
                Some(dedup_bam),
                Some(multicov_file)
            ) => {

                if !dedup_bam.is_file() || !multicov_file.is_file() {
                    bail!("Bam and/or multicov file do not exist for this sample. Report this, as it should've been caught earlier!")
                }

                finfo(&self.id, "Started normalizing multicov using this sample's bam as libsize parameter");

                let samtools_cmd = Command::new("samtools")
                    .arg("view")
                    .arg("-@").arg(config.conf_threads.to_string())
                    .arg("-c").arg(dedup_bam)
                    .output()?;

                support::log_to_file(&self.logfile, "samtools view",  &samtools_cmd.stderr)?;

                if !samtools_cmd.status.success() {
                    bail!("samtools had a non-zero exit code. Check its log for details");
                }

                let libsize: u64 = String::from_utf8_lossy(&samtools_cmd.stdout).trim().parse::<u64>().context("Failed to parse samtools library size as an u64")?;
                finfo(&self.id, &format!("This sample's bam has a library size of: {}", libsize));

                let normalized_ranked_multicov_path: PathBuf = PathBuf::from(multicov_file.with_extension("").to_str().unwrap().to_owned() + "_normalized_ranked.txt");

                let valid_chromosomes = Series::new("valid_chromosomes".into(), &[
                    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
                    "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20",
                    "chr21", "chr22", "chrX", "chrY", "chrM",
                    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10",  
                    "11", "12", "13", "14", "15", "16", "17", "18", "19", "20",  
                    "21", "22", "X", "Y", "M"  
                ]);

                let multicov_schema_full = Schema::from_iter(vec![
                    Field::new("chr".into(), DataType::String),
                    Field::new("start".into(), DataType::UInt64),
                    Field::new("end".into(), DataType::UInt64),
                    Field::new("name".into(), DataType::String),
                    Field::new("score".into(), DataType::UInt32),
                    Field::new("strand".into(), DataType::String),
                    Field::new("signalValue".into(), DataType::Float64),
                    Field::new("pValue".into(), DataType::Float64),
                    Field::new("qValue".into(), DataType::Float64),
                    Field::new("peak".into(), DataType::Int32),
                    Field::new("reads".into(), DataType::Int32),
                ]);

                let multicov_schema_min = Schema::from_iter(vec![
                    Field::new("chr".into(), DataType::String),
                    Field::new("start".into(), DataType::UInt64),
                    Field::new("end".into(), DataType::UInt64),
                    Field::new("reads".into(), DataType::Int32),
                ]);

                let cols: usize = support::num_cols_from_file(&multicov_file)
                    .context(format!("Failed to get number of columns from file: {}", multicov_file.display()))?;

                let correct_multicov_schema: Option<SchemaRef> = match cols {
                    4 => { // finfo(&self.id, "Detected 4-column multicov schema"); 
                            Some(multicov_schema_min.into())},
                    11 =>{ // finfo(&self.id, "Detected 11-column multicov schema"); 
                            Some(multicov_schema_full.into())},
                    _ => bail!("Input multicov has a strange number of columns. Found {}, but we're looking for either 4 or 7.. this \
                                is probably due to the peaks used in the samplesheet. Report this on github", cols)
                };

                let mut normalized_ranked_multicov_frame = LazyCsvReader::new(multicov_file)
                    .with_separator('\t' as u8)
                    .with_schema(correct_multicov_schema)
                    .with_has_header(false)
                    .finish()?
                    .select([col("chr"), col("start"), col("end"), col("reads")])
                    .filter(col("chr").is_in(lit(valid_chromosomes)))
                    .with_column((col("end") - col("start")).alias("difference"))
                    .with_column(((((col("reads") / col("difference")) * lit(1_000_000) ) * lit(1_000)  / lit(libsize) )).alias("norm_peak"))
                    .sort(["norm_peak"],
                        SortMultipleOptions {   
                            nulls_last: vec![true],
                            multithreaded: true,
                            maintain_order: true,
                            descending: vec![true],
                            ..Default::default()
                        },
                    )
                    .with_column(
                        lit(1) + col("norm_peak")
                        .rank(RankOptions {
                            method: RankMethod::Ordinal,
                            descending: true,           
                        }, None)
                        .qcut_uniform(100, Option::<Vec<PlSmallStr>>::None, 
                            false, false, false)
                        .cast(DataType::UInt32)
                        .alias("rank")
                    )
                    .select([col("*").exclude(["reads", "difference"])])
                    .collect().context("Failed to collect the normalized and ranked multicov table")?;
                
                let mut normalized_ranked_multicov_file = File::create(normalized_ranked_multicov_path.clone()).context("Failed to create normalized and ranked multicov file")?;
                CsvWriter::new(&normalized_ranked_multicov_file).include_header(false).with_separator(b'\t').finish(&mut normalized_ranked_multicov_frame)
                    .context("Failed to write normalized and ranked multicov to disk")?;
                normalized_ranked_multicov_file.flush().context("Failed to flush writer")?;
                self.data.path_to_normalized_ranked_multicov_file = Some(normalized_ranked_multicov_path);
            },
    
            _ => bail!("Sample has an unset bam and/or multicov file. Report this, as it should've been caught earlier!")       
        }

        Ok(())
    }

}