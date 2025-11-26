use std::process::Command;
use anyhow::{bail, Result};
use colored::Colorize;

pub fn check_install() -> Result<()> {
    let required_programs: Vec<&str> = vec![
        "bowtie2",
        "samtools",
        "bedtools",
        "macs2",
        "bedGraphToBigWig",
        "picard",
    ];

    let mut one_failed: bool = false;
    for program in required_programs {
        match Command::new(program).output() {
            Err(_) => {
                println!("{} {}", "Missing requirement: ".red(), program);
                one_failed = true;
            },
            _ => ()
        }
    }

    if one_failed {
        bail!("One or more required programs are missing. Please ensure they're accessible from your $PATH with the displayed name")
    }

    Ok(())
}
