use crate::{config::*, sample::*, samplemanager::SampleManager};
use anyhow::Result;
use tracing::info;

pub struct Runmanager<C, D> {
    pub config: C,
    pub sample_manager: Option<SampleManager<D>>
}

pub type AlignRunmanager = Runmanager<AlignConfig, AlignData>;
pub type InferRunmanager = Runmanager<InferConfig, InferData>;
pub type PlotRunmanager = Runmanager<PlotConfig, ()>;

impl AlignRunmanager {
    pub fn start_alignment(&mut self) -> Result<()> {
        info!("Starting align command..");
        self.sample_manager.as_mut().unwrap().run(&mut self.config)?;
        Ok(())
    }
}

impl InferRunmanager {
    pub fn start_infer(&mut self) -> Result<()> {
        info!("Starting infer command..");
        self.sample_manager.as_mut().unwrap().run(&mut self.config)?;
        Ok(())
    }
}

impl PlotRunmanager {
    pub fn start_plot(&mut self) -> Result<()> {
        info!("Starting plot command..");
        unimplemented!();
    }
}