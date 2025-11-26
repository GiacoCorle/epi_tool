use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::fs::{self, File};
use std::str;
use std::sync::Arc;
use anyhow::{bail, Context, Result};
use std::process::Command;
use colored::Colorize;
use polars::frame::DataFrame;
use polars::io::SerWriter;
use polars::prelude::{col, lit, when, CsvWriter, DataType, Expr, Field, LazyCsvReader, LazyFileListReader, Schema, SortMultipleOptions};
use tracing::{error, info, warn};

use crate::config::{AlignConfig, InferConfig, LOGS_DIRNAME};
use crate::{sample::*, support};
use crate::support::{ferror, finfo, fwarn};

#[derive(Debug)]
pub struct SampleManager<D> {
    pub header: Vec<String>,
    pub ok_samples: Vec<Sample<D>>,
    pub err_samples: Vec<Sample<D>>,
}

impl SampleManager<AlignData> {

    pub fn run(&mut self, config: &mut AlignConfig) -> Result<()> {

        self.ok_samples.retain_mut(|align_ok_sample: &mut Sample<AlignData>| {
            
            let _ = align_ok_sample.execute_bowtie(config)
            .context("Failed to execute the alignment; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.sam_to_bam(config)
            .context("Failed to convert SAM to BAM; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.sort_bam(config)
            .context("Failed to sort BAM; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.index_sorted_bam(config)
            .context("Failed to index sorted BAM; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.dedup_bam(config)
            .context("Failed to dedup sorted BAM; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.index_dedup_bam(config)
            .context("Failed to index dedup sorted BAM; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            if config.conf_delete_intermediates {
                if let Err(e) = align_ok_sample.delete_intermediates()
                    .context("Failed to delete intermediates") 
                {
                    fwarn(&align_ok_sample.id, &format!("{:?}\n", e));
                    return false;
                }
            }

            let _ = align_ok_sample.call_peaks(config)
            .context("Failed to call peaks; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.sort_and_clean_treat_pileup()
            .context("Failed to sort pileup file; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.pileup_bdg_to_bw(config)
            .context("Failed to convert cleaned pileup bedgraph to bigwig; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            let _ = align_ok_sample.intersect_narrowpeak_with_blacklist(config)
            .context("Failed to intersect generated narrowpeak with provided blacklist; adding to the failed samples and moving on")
            .map_err(|e| {
                ferror(&align_ok_sample.id, &format!("{:?}\n", e));
                self.err_samples.push(std::mem::take(align_ok_sample));
                return false;
            });

            finfo(&align_ok_sample.id, "Done processing sample!");
            true
        });

        if self.ok_samples.is_empty() {
            error!("{} {}", "CRITICAL".red(), "Every sample encountered an error; bailing out");
            bail!("All samples errored at some point; check your data, your installed programs, your permissions");
        } else {
            if !self.err_samples.is_empty() {
                warn!("Some samples have errored and have been excluded from the final bam-peaks samplesheet: {}", 
                    self.err_samples.iter().fold(String::new(), |mut acc_str, err_sample| {
                        acc_str.push_str(&format!("{} ", err_sample.id));
                        acc_str
                    }))
            }
        }

        self.create_bam_peaks_samplesheet(&config).context("Failed to populate bam-peaks samplesheet")?;

        Ok(())
    }

    pub fn from_fq_samplesheet(conf: &AlignConfig) -> Result<SampleManager<AlignData>> {
        let path_to_samplesheet: &Path = &conf.conf_path_to_fq_samplesheet;
        if !path_to_samplesheet.is_file() {
            bail!("specified path is not a file: {}", path_to_samplesheet.display())
        }

        let samplelist_dir: &Path = path_to_samplesheet.parent()
            .context("Failed to get samplesheet directory, check permissions")?;
        let file_reader: BufReader<File> = BufReader::new(File::open(path_to_samplesheet)
            .context(format!("Failed to open specified samplesheet: {}", path_to_samplesheet.display()))?);

        let mut expected_columns: usize = 0;
        let mut parsed_samples: Vec<Sample<AlignData>> = vec![];
        let mut header_elements: Vec<String> = vec![];
        for (index, line) in file_reader.lines().enumerate() {
            let line: String = line.context("Failed to get next line in samplesheet parsing, bailing out")?;

            if index == 0 {
                header_elements = line.split(',').map(|str| str.trim().to_owned()).collect();
                expected_columns = header_elements.len();
                if expected_columns < 3 {
                    bail!("Fastq samplesheet requires a minimum of three columns: sample ID, its R1, its R2!");
                }
                continue;
            }

            let line_elements: Vec<&str> = line.split(',').map(|str| str.trim()).collect();

            if line_elements.len() != expected_columns {
                bail!("Provided FASTQ samplesheet has an unexpected number of elements in line {}. Header has {}, but found {}.", index+1, expected_columns, line_elements.len());
            }

            let id: String = line_elements[0].to_string();
            let mut path_to_r1: PathBuf = PathBuf::from(line_elements[1]);
            let mut path_to_r2: PathBuf = PathBuf::from(line_elements[2]);

            if path_to_r1.is_relative() {
                path_to_r1 = samplelist_dir.join(&path_to_r1);
            }
            path_to_r1 = path_to_r1.canonicalize()
                .context(format!("Failed to canonicalize relative path: {}", path_to_r1.display()))?;

            if path_to_r2.is_relative() {
                path_to_r2 = samplelist_dir.join(&path_to_r2);
            }
            path_to_r2 = path_to_r2.canonicalize()
                .context(format!("Failed to canonicalize relative path: {}", path_to_r2.display()))?;

            if path_to_r1.extension() != path_to_r2.extension() {
                bail!("Found two different extensions in the same sample: {} vs {}", path_to_r1.display(), path_to_r2.display())
            }

            let mut additional_data: Vec<String> = vec![];
            if expected_columns > 3 {
                additional_data = line_elements[3..].into_iter().map(|x| x.to_string()).collect();
            }

            let logs_dir: PathBuf = conf.conf_outdir.join(LOGS_DIRNAME);
            parsed_samples.push(Sample{
                id: id.clone(),
                metadata: additional_data,
                data: AlignData::init(path_to_r1, path_to_r2),
                logfile: make_log_from_sampleid(&logs_dir, id)?,
            });
        }

        fn make_log_from_sampleid(logs_folder: &Path, id: String) -> Result<PathBuf> {
            let full_path: PathBuf = logs_folder.join(id.clone() + "_align_analysis.log");
            let _logfile: File = File::create(full_path.clone()).context(format!("Failed to create a logs file for sample: {}", id))?;
            Ok(full_path)
        }
        return Ok(SampleManager{header: header_elements, ok_samples: parsed_samples, err_samples: vec![]})
    }

    pub fn create_bam_peaks_samplesheet(&mut self, conf: &AlignConfig) -> Result<()> {
        
        let bam_peaks_samplesheet_path: PathBuf = conf.conf_outdir.join("bam_peaks_samplesheet.csv");
        let bam_peaks_samplesheet_file: File = File::create(bam_peaks_samplesheet_path.clone()).context("Failed to create bam-peaks samplesheet file")?;
        let mut bam_peaks_samplesheet_writer: BufWriter<File> = BufWriter::new(bam_peaks_samplesheet_file);
        
        let mut new_header: String = "ID,BAM,peaks".to_string();
        for elem in &self.header[3..] {
            new_header.push_str(&(",".to_string() + elem));
            
        }

        writeln!(bam_peaks_samplesheet_writer, "{}", new_header)
            .context("Failed to write header into the bam-peaks samplesheet")?;

        for align_ok_sample in &self.ok_samples {
            match (&align_ok_sample.data.path_to_sorted_dedup_bam, &align_ok_sample.data.path_to_macs_peak_blacklisted_narrowpeak) {
                (
                    Some(dedup_bam),
                    Some(blacklisted_narrowpeaks)
                ) => {
                    let mut curr_line: String = format!("{},{},{}", align_ok_sample.id, dedup_bam.display(), blacklisted_narrowpeaks.display());
                    for metadata_elem in &align_ok_sample.metadata {
                        curr_line.push_str(&(",".to_string() + &metadata_elem));
                    }
                    writeln!(bam_peaks_samplesheet_writer, "{}", curr_line)
                        .context("Failed to write a sample line into the bam-peaks samplesheet")?;
                },

                _ => bail!("Sample \"{}\" has an unset dedup bam and/or blacklisted narrowpeaks file. Report this, as it should've been caught earlier!", align_ok_sample.id)
            }
        }

        info!("Written a bed-peaks samplesheet in path: {}", bam_peaks_samplesheet_path.display());
        Ok(())
    }

}

impl SampleManager<InferData> {

    pub fn run(&mut self, config: &mut InferConfig) -> Result<()> {

        self.ok_samples.retain_mut(|infer_ok_sample: &mut Sample<InferData>| {

            let _ = infer_ok_sample.multicov_on_bam_and_narrowpeak(config)
                .context("Failed to execute multicov on sample bam-peak pair; adding to the failed samples and moving on")
                .map_err(|e| {
                    ferror(&infer_ok_sample.id, &format!("{:?}\n", e));
                    self.err_samples.push(std::mem::take(infer_ok_sample));
                    return false;
            });

            let _ = infer_ok_sample.normalize_rank_multicov(config)
                .context("Failed to normalize multicov; adding to the failed samples and moving on")
                .map_err(|e| {
                    ferror(&infer_ok_sample.id, &format!("{:?}\n", e));
                    self.err_samples.push(std::mem::take(infer_ok_sample));
                    return false;
            });

            finfo(&infer_ok_sample.id, "Done processing sample!");
            true
        });

        if self.ok_samples.is_empty() {
            error!("{} {}", "CRITICAL".red(), "Every sample encountered an error; bailing out");
            bail!("All samples errored at some point; check your data, your installed programs, your permissions");
        } else {
            if !self.err_samples.is_empty() {
                warn!("Some samples have errored and have been excluded from the final bam-peaks samplesheet: {}", 
                    self.err_samples.iter().fold(String::new(), |mut acc_str, err_sample| {
                        acc_str.push_str(&format!("{} ", err_sample.id));
                        acc_str
                    }))
            }
        }

        let path_to_coordinates_file: PathBuf = config
            .conf_path_to_coordinates_file
            .clone()
            .or_else(|| {
                self.create_coordinates_file(config)
                    .context("Failed to create the coordinates file")
                    .map_err(|e| {
                        error!("{:?}", e);
                        e
                    })
                    .ok()
        })
        .expect("Failed to determine path to coordinates file");
    
        self.create_final_matrix(&path_to_coordinates_file, config)
            .context("Failed to create the final matrix file")
            .map_err(|e| {
                error!("{:?}", e);
            e
        })?;

        Ok(())
    }

    pub fn from_bam_peaks_samplesheet(conf: &InferConfig) -> Result<SampleManager<InferData>> {
        let path_to_samplesheet: &Path = &conf.conf_path_to_bam_peaks_samplesheet;
        if !path_to_samplesheet.is_file() {
            bail!("specified path is not a file: {}", path_to_samplesheet.display())
        }

        let samplelist_dir: &Path = path_to_samplesheet.parent()
            .context("Failed to get samplesheet directory, check permissions")?;
        let file_reader: BufReader<File> = BufReader::new(File::open(path_to_samplesheet)
            .context(format!("Failed to open specified samplesheet: {}", path_to_samplesheet.display()))?);

        let mut expected_columns: usize = 0;
        let mut parsed_samples: Vec<Sample<InferData>> = vec![];
        let mut header_elements: Vec<String> = vec![];
        for (index, line) in file_reader.lines().enumerate() {
            let line: String = line.context("Failed to get next line in samplesheet parsing, bailing out")?;

            if index == 0 {
                header_elements = line.split(',').map(|str| str.trim().to_owned()).collect();
                expected_columns = header_elements.len();
                if expected_columns < 3 {
                    bail!("Bam-peaks samplesheet requires a minimum of three columns: sample ID, its BAM, its peaks!");
                }
                continue;
            }

            let line_elements: Vec<&str> = line.split(',').map(|str| str.trim()).collect();

            if line_elements.len() != expected_columns {
                bail!("Provided BAM-peaks samplesheet has an unexpected number of elements in line {}. Header has {}, but found {}.", index+1, expected_columns, line_elements.len());
            }

            let id: String = line_elements[0].to_string();
            let mut path_to_bam: PathBuf = PathBuf::from(line_elements[1]);
            let mut path_to_peaks: PathBuf = PathBuf::from(line_elements[2]);

            if path_to_bam.is_relative() {
                path_to_bam = samplelist_dir.join(&path_to_bam);
            }
            path_to_bam = path_to_bam.canonicalize()
                .context(format!("Failed to canonicalize relative path: {}", path_to_bam.display()))?;

            if path_to_peaks.is_relative() {
                path_to_peaks = samplelist_dir.join(&path_to_peaks);
            }
            path_to_peaks = path_to_peaks.canonicalize()
                .context(format!("Failed to canonicalize relative path: {}", path_to_peaks.display()))?;

            let mut additional_data: Vec<String> = vec![];
            if expected_columns > 3 {
                additional_data = line_elements[3..].into_iter().map(|x| x.to_string()).collect();
            }

            let logs_dir: PathBuf = conf.conf_outdir.join(LOGS_DIRNAME);
            parsed_samples.push(Sample{
                id: id.clone(),
                metadata: additional_data,
                data: InferData::init(path_to_bam, path_to_peaks),
                logfile: make_log_from_sampleid(&logs_dir, id)?,
            });
        }

        fn make_log_from_sampleid(logs_folder: &Path, id: String) -> Result<PathBuf> {
            let full_path: PathBuf = logs_folder.join(id.clone() + "_infer_analysis.log");
            let _logfile: File = File::create(full_path.clone()).context(format!("Failed to create a logs file for sample: {}", id))?;
            Ok(full_path)
        }
        return Ok(SampleManager{header: header_elements, ok_samples: parsed_samples, err_samples: vec![]})
    }

    pub fn create_coordinates_file(&mut self, config: &InferConfig) -> Result<PathBuf> {

        let temp_coordinates_path: PathBuf = config.conf_outdir.join("coordinates.temp.bed");

        let mut temp_dataframe_all_coords: Option<DataFrame> = None;
        let normalized_ranked_multicov_schema = Schema::from_iter(vec![
            Field::new("chr".into(), DataType::String),
            Field::new("start".into(), DataType::UInt64),
            Field::new("end".into(), DataType::UInt64),
            Field::new("rank".into(), DataType::UInt32),
        ]);

        info!("No coordinates file provided, creating one");
        for infer_ok_sample in &self.ok_samples {
            match &infer_ok_sample.data.path_to_normalized_ranked_multicov_file {
                Some(normalized_ranked_multicov_file) => {
                    if !normalized_ranked_multicov_file.is_file() {
                        error!("{}", &format!("Ranked and sorted multicov file does not exist for sample {}. Report this, as it should've been caught earlier!\n", infer_ok_sample.id));
                    }

                    let curr_normalized_ranked_multicov_frame = LazyCsvReader::new(normalized_ranked_multicov_file)
                        .with_separator('\t' as u8)
                        .with_schema(Some(normalized_ranked_multicov_schema.clone().into()))
                        .with_has_header(false)
                        .finish()?
                        .select([col("chr"), col("start"), col("end")])
                        .collect().context("Failed to collect a dataframe")?;

                    // Doing this so we avoid having to start from the first element
                    match &mut temp_dataframe_all_coords {
                        Some(frame) => {
                            frame.vstack_mut(&curr_normalized_ranked_multicov_frame).context("Failed to append a dataframe")?;
                        },
                        None => {
                            temp_dataframe_all_coords = Some(curr_normalized_ranked_multicov_frame);
                        }
                    }

                }
                None => error!("{}", &format!("Sample {} has an unset ranked and sorted multicov file. Report this, as it should've been caught earlier!\n", infer_ok_sample.id))
            };
        }

        // Sorting now
        let mut final_temp_dataframe_all_coords: DataFrame =  temp_dataframe_all_coords.expect("Critical error in unwrapping a dataframe, we should've never got here")
        .sort(["chr", "start"],
    SortMultipleOptions {
                    nulls_last: vec![true, true],
                    multithreaded: true,
                    maintain_order: true,
                    descending: vec![false, false],
                    ..Default::default()
        }).context("Failed to sort temporary coordinates file")?;

        let temp_coordinates_file: File = File::create(&temp_coordinates_path).context("Failed to create temporary coordinates file")?;
        CsvWriter::new(temp_coordinates_file).include_header(false).with_separator(b'\t').finish(&mut final_temp_dataframe_all_coords)
            .context("Failed to write normalized and ranked multicov to disk")?;
        
        // And then we merge
        let bedtools_merge_log_path: PathBuf = config.conf_outdir.join("bedtools_coordinates_merge.log");
        let bedtools_cmd = Command::new("bedtools")
            .arg("merge")
            .arg("-i").arg(&temp_coordinates_path)
            .output()?;

        support::dump_to_file(&bedtools_merge_log_path, "bedtools merge",  &bedtools_cmd.stderr)?;
            
        if !bedtools_cmd.status.success() {
            bail!("bedtools had a non-zero exit code. Check its log for details");
        }

        let merged_sorted_coordinates_path: PathBuf = config.conf_outdir.join("masterlist.bed");
        let merged_sorted_coordinates_file: File = File::create(&merged_sorted_coordinates_path).context("Failed to create final coordinates file")?;
        let mut merged_sorted_coordinates_bufwriter = BufWriter::new(merged_sorted_coordinates_file);
        merged_sorted_coordinates_bufwriter.write_all(&bedtools_cmd.stdout).context("Failed to write into the final coordinates file")?;

        info!("Created a sorted and merged coordinates file in: {}", &merged_sorted_coordinates_path.display());
        std::fs::remove_file(temp_coordinates_path).context("Failed to remove temp file")?;

        Ok(merged_sorted_coordinates_path)
    }

    pub fn create_final_matrix(&mut self, coordinates_file_path: &Path, config: &InferConfig) -> Result<()> {
        
        // This is going to be tough
        // Pray for my soul

        info!("Building final matrix");
        let running_intersection_path: PathBuf = config.conf_outdir.join("running_intersection.tsv");
        fs::copy(coordinates_file_path, &running_intersection_path)
            .context("Failed to create a copy of the provided coordinates file")?;
        let final_matrix_path: PathBuf = config.conf_outdir.join("final_matrix.tsv");
        let mut running_header: Vec<String> = vec!["chr".into(), "start".into(), "end".into()];

        let intersection_schema = Schema::from_iter(vec![
            Field::new("chr".into(), DataType::String),
            Field::new("start".into(), DataType::UInt64),
            Field::new("end".into(), DataType::UInt64),
            Field::new("tmp_chr".into(), DataType::String),
            Field::new("tmp_start".into(), DataType::Int64),
            Field::new("tmp_end".into(), DataType::Int64),
            Field::new("tmp_norm_peak".into(), DataType::Int64),
            Field::new("rank".into(), DataType::String),
        ]);

        for infer_ok_sample in &self.ok_samples {
            match &infer_ok_sample.data.path_to_normalized_ranked_multicov_file {
                Some(normalized_ranked_multicov) => {

                    if !normalized_ranked_multicov.is_file() {
                        error!("{}", &format!("Normalized and ranked multicov file does not exist for sample {}. Report this, as it should've been caught earlier!\n", infer_ok_sample.id));
                    }

                    running_header.push(infer_ok_sample.id.clone());

                    let bedtools_cmd_1 = Command::new("bedtools")
                        .arg("intersect")
                        .arg("-a").arg(coordinates_file_path)
                        .arg("-b").arg(normalized_ranked_multicov)
                        .arg("-loj")
                        .output()?;

                    support::log_to_file(&infer_ok_sample.logfile, "bedtools intersect -tmp1-",  &bedtools_cmd_1.stderr)?;

                    if !bedtools_cmd_1.status.success() {
                        bail!("bedtools on a temp file for sample {} had a non-zero exit code. Check its log for details", &infer_ok_sample.id);
                    }

                    let first_intersection_temp_path: PathBuf = config.conf_outdir.join(format!(".{}_temp_first_intersection.bed", infer_ok_sample.id));
                    let first_intersection_temp_file: File = File::create(&first_intersection_temp_path).context("Failed to create temporary first intersection file")?;
                    let mut first_intersection_temp_bufwriter = BufWriter::new(first_intersection_temp_file);
                    first_intersection_temp_bufwriter.write_all(&bedtools_cmd_1.stdout).context("Failed to write into the temporary first intersection file")?;

                    // Let's sort (equivalent of sort -k1,1 -k2,2 -k3,3)
                    let mut curr_sorted_first_intersection_frame = LazyCsvReader::new(&first_intersection_temp_path)
                        .with_separator('\t' as u8)
                        .with_schema(Some(intersection_schema.clone().into()))
                        .with_has_header(false)
                        .finish()?
                        .select([col("chr"), col("start"), col("end"), col("rank")])
                        .with_column(
                            when(col("rank").eq(lit("-1"))) 
                                .then(lit("0"))        
                                .otherwise(col("rank"))      
                                .cast(DataType::UInt32)
                                .alias("rank")
                            )
                        .sort(["chr", "start", "end"],
                        SortMultipleOptions {
                                nulls_last: vec![true, true, true],
                                multithreaded: true,
                                maintain_order: true,
                                descending: vec![false, false, false],
                                ..Default::default()
                            })
                        .collect().context("Failed to collect a dataframe")?;


                    // Saving to disk, ready for a bedtools groupby
                    let after_sort_first_intersection_temp_path: PathBuf = config.conf_outdir.join(format!(".{}_sorted_temp_first_intersection.bed", infer_ok_sample.id));
                    let after_sort_first_intersection_temp_file: File = File::create(&after_sort_first_intersection_temp_path).context("Failed to create temporary sorted first intersection file")?;
                    CsvWriter::new(after_sort_first_intersection_temp_file).include_header(false).with_separator(b'\t').finish(&mut curr_sorted_first_intersection_frame)
                        .context("Failed to write temporary sorted first intersection file to disk")?;

                    // Groupby time
                    let bedtools_cmd_2 = Command::new("bedtools")
                        .arg("groupby")
                        .arg("-i").arg(&after_sort_first_intersection_temp_path)
                        .arg("-g").arg("1,2,3")
                        .arg("-c").arg("4")
                        .arg("-o").arg("max")
                        .output()?;

                    support::log_to_file(&infer_ok_sample.logfile, "bedtools groupby -tmp2-",  &bedtools_cmd_2.stderr)?;

                    if !bedtools_cmd_2.status.success() {
                        bail!("bedtools on a temp file for sample {} had a non-zero exit code. Check its log for details", &infer_ok_sample.id);
                    }
                    
                    // Saving to disk again, groupby done
                    let groupedby_first_intersection_temp_path: PathBuf = config.conf_outdir.join(format!(".{}_groupedby_sorted_temp_first_intersection.bed", infer_ok_sample.id));
                    let groupedby_first_intersection_temp_file: File = File::create(&groupedby_first_intersection_temp_path).context("Failed to create temporary groupedby sorted first intersection file")?;
                    let mut groupedby_first_intersection_temp_bufwriter = BufWriter::new(groupedby_first_intersection_temp_file);
                    groupedby_first_intersection_temp_bufwriter.write_all(&bedtools_cmd_2.stdout).context("Failed to write into the groupedby sorted first intersection file")?;

                    // Running intersection
                    let bedtools_cmd_3 = Command::new("bedtools")
                        .arg("intersect")
                        .arg("-a").arg(&running_intersection_path)
                        .arg("-b").arg(&groupedby_first_intersection_temp_path)
                        .arg("-loj")
                        .output()?;

                    support::log_to_file(&infer_ok_sample.logfile, "bedtools intersect -tmp3-",  &bedtools_cmd_3.stderr)?;

                    if !bedtools_cmd_3.status.success() {
                        bail!("bedtools on a temp file for sample {} had a non-zero exit code. Check its log for details", &infer_ok_sample.id);
                    }

                    // Saving to disk again, second intersection done
                    let second_intersection_path: PathBuf = config.conf_outdir.join(format!(".{}_second_intersection.bed", infer_ok_sample.id));
                    let second_intersection_file: File = File::create(&second_intersection_path).context("Failed to create second intersection file")?;
                    let mut second_intersection_bufwriter = BufWriter::new(second_intersection_file);
                    second_intersection_bufwriter.write_all(&bedtools_cmd_3.stdout).context("Failed to write into the second intersection file")?;

                    // Cleaning running intersection
                    let running_intersection_frame = LazyCsvReader::new(&second_intersection_path)
                        .with_separator('\t' as u8)
                        .with_has_header(false)
                        .with_dtype_overwrite(Some(Arc::new(Schema::from_iter(
                            vec![(String::from("column_1").into(), DataType::String)]
                        ))))
                        .finish().context("Failed to formalize running intersection frame")?
                        .collect().context("Failed to collect lazy running intersection frame")?;

                    let col_names = running_intersection_frame.get_column_names();
                    let len = col_names.len();

                    if len >= 7 {
                        let cols_to_drop = vec![col_names[len - 2].to_string(), col_names[len - 3].to_string(), col_names[len - 4].to_string()];
                        let mut running_intersection_frame_filtered = running_intersection_frame.drop_many(cols_to_drop);
                        let running_intersection_file: File = File::create(&running_intersection_path).context("Failed to create running intersection file")?;
                        CsvWriter::new(running_intersection_file).include_header(false).with_separator(b'\t').finish(&mut running_intersection_frame_filtered)
                            .context("Failed to write cleaned running intersection to disk")?;

                        fs::remove_file(&first_intersection_temp_path)?;
                        fs::remove_file(&after_sort_first_intersection_temp_path)?;
                        fs::remove_file(&groupedby_first_intersection_temp_path)?;
                        fs::remove_file(&second_intersection_path)?;

                    } else {
                        bail!("Not enough columns while dropping from temporary intersection! Report this, it should've never happened");
                    }
                },
                _ => error!("{}", &format!("Sample {} has an unset normalized ranked multicov file. Report this, as it should've been caught earlier!\n", infer_ok_sample.id))  
            }
        }

        let mut sharing_index_frame = LazyCsvReader::new(&running_intersection_path)
            .with_separator('\t' as u8)
            .with_has_header(false)
            .with_dtype_overwrite(Some(Arc::new(Schema::from_iter(
                vec![(String::from("column_1").into(), DataType::String)]
            ))))
            .finish()?;

        let schema = sharing_index_frame.collect_schema()?;
        
        println!("Final matrix schema: \n{:?}", schema);

        let numeric_cols: Vec<String> = schema
            .iter()
            .skip(3)
            .map(|(name, _dtype)| name.clone().to_string())
            .collect();

        let exprs: Vec<Expr> = numeric_cols
            .iter()
            .map(|name| col(name).neq(lit(0)).cast(DataType::Int32))
            .collect();

        let zero_count_expr = exprs
            .into_iter()
            .reduce(|acc, expr| acc + expr)
            .expect("There should be at least one numeric column")
            .alias("zero_count");

        let ordered_cols = ["column_1".to_string(), "column_2".to_string(), "column_3".to_string()].iter().cloned().chain(["zero_count".to_string()]).chain(numeric_cols).collect::<Vec<_>>();
        let mut final_matrix_frame = sharing_index_frame.with_column(zero_count_expr).select(ordered_cols.iter().map(|c| col(c)).collect::<Vec<_>>()).collect()?;

        running_header.insert(3, String::from("SI"));

        let final_matrix_file: File = File::create(&final_matrix_path).context("Failed to create final matrix file")?;
        CsvWriter::new(final_matrix_file).include_header(false).with_separator(b'\t').finish(&mut final_matrix_frame)
            .context("Failed to write final matrix to disk")?;

        support::prepend_to_file(&final_matrix_path, &running_header.join("\t")).context("Failed to prepend header to the final matrix")?;
        fs::remove_file(&running_intersection_path)?;
        info!("Final matrix created: {}", &final_matrix_path.display());
        Ok(())
    }
    
}