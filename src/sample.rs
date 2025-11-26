mod align_ops;
mod infer_ops;

use std::path::PathBuf;

#[derive(Debug, Default)]
pub struct AlignData {
    pub path_to_r1: Option<PathBuf>,
    pub path_to_r2: Option<PathBuf>,
    pub path_to_sam: Option<PathBuf>,
    pub path_to_bam: Option<PathBuf>,
    pub path_to_sorted_bam: Option<PathBuf>,
    pub path_to_sorted_bam_index: Option<PathBuf>,
    pub path_to_sorted_dedup_bam: Option<PathBuf>,
    pub path_to_sorted_dedup_bam_index: Option<PathBuf>,
    pub path_to_macs_treat_pileup: Option<PathBuf>,
    pub path_to_macs_peak_narrowpeak: Option<PathBuf>,
    pub path_to_macs_sorted_cleaned_treat_pileup: Option<PathBuf>,
    pub path_to_macs_peak_blacklisted_narrowpeak: Option<PathBuf>,
}

impl AlignData {
    pub fn init(path_to_r1: PathBuf, path_to_r2: PathBuf) -> Self {
        return AlignData {
            path_to_r1: Some(path_to_r1),
            path_to_r2: Some(path_to_r2),
            path_to_sam: None,
            path_to_bam: None,
            path_to_sorted_bam: None,
            path_to_sorted_bam_index: None,
            path_to_sorted_dedup_bam: None,
            path_to_sorted_dedup_bam_index: None,
            path_to_macs_treat_pileup: None,
            path_to_macs_peak_narrowpeak: None,
            path_to_macs_sorted_cleaned_treat_pileup: None,
            path_to_macs_peak_blacklisted_narrowpeak: None,
        }
    }
}

#[derive(Debug, Default)]
pub struct InferData {
    pub path_to_sorted_dedup_bam: Option<PathBuf>,
    pub path_to_macs_peak_blacklisted_narrowpeak: Option<PathBuf>,
    pub path_to_multicov_file: Option<PathBuf>,
    pub path_to_normalized_ranked_multicov_file: Option<PathBuf>,
}

impl InferData {
    pub fn init(path_to_sorted_dedup_bam: PathBuf, path_to_blacklisted_narrowpeaks: PathBuf) -> Self {
        return InferData { 
            path_to_sorted_dedup_bam: Some(path_to_sorted_dedup_bam),
            path_to_macs_peak_blacklisted_narrowpeak: Some(path_to_blacklisted_narrowpeaks),
            path_to_multicov_file: None,
            path_to_normalized_ranked_multicov_file: None,
        }
    }
}

#[derive(Debug, Default)]
pub struct Sample<D> {
    pub id: String,
    pub metadata: Vec<String>,
    pub data: D,
    pub logfile: PathBuf
}
