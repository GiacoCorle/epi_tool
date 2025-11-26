use std::{fs::{self, File, OpenOptions}, io::{BufRead, BufReader, BufWriter, Write}, path::Path};
use anyhow::{Context, Result};
use colored::Colorize;
use tracing::{error, info, warn};


pub fn file_exists_with_prefix(dir: &Path, prefix: &str) -> bool {
    if !dir.is_dir() {
        return false;
    }

    match fs::read_dir(dir) {
        Ok(entries) => {
            for entry in entries {
                if let Ok(entry) = entry {
                    let file_name: std::ffi::OsString = entry.file_name();
                    let file_name_str: std::borrow::Cow<'_, str> = file_name.to_string_lossy();
                    
                    // Check if AT LEAST one file starts with the prefix!
                    if file_name_str.starts_with(prefix) {
                        return true;
                    }
                }
            }
        }
        _ => return false,
    }

    return false;
}

pub fn log_to_file(file: &Path, tool: &str, content: &[u8]) -> Result<()> {
    let file_path = file.display();
    let file_writer = OpenOptions::new()
        .create(true)
        .append(true)
        .open(file)
        .context(format!("Failed to open file: {}", file_path))?;
    
    let mut buf_writer = BufWriter::new(file_writer);

    writeln!(buf_writer, "====================================")
        .context(format!("Failed to write to file: {}", file_path))?;
    writeln!(buf_writer, "# LOG SECTION: {}", tool)
        .context(format!("Failed to write to file: {}", file_path))?;

    if content.is_empty() {
        buf_writer.write_all("Program produced no stderr".as_bytes())
            .context(format!("Failed to write content to file: {}", file_path))?;
    } else {
        buf_writer.write_all(content)
            .context(format!("Failed to write content to file: {}", file_path))?;
    }

    writeln!(buf_writer, "\n")
        .context(format!("Failed to write to file: {}", file_path))?;

    Ok(())
}

pub fn dump_to_file(file: &Path, tool: &str, content: &[u8]) -> Result<()> {
    let file_path = file.display();
    let file_writer = File::create(file).context(format!("Failed to create file: {}", file_path))?;
    
    let mut buf_writer = BufWriter::new(file_writer);

    writeln!(buf_writer, "====================================")
        .context(format!("Failed to write to file: {}", file_path))?;
    writeln!(buf_writer, "# LOG SECTION: {}", tool)
        .context(format!("Failed to write to file: {}", file_path))?;

    if content.is_empty() {
        buf_writer.write_all("Program produced no stderr".as_bytes())
            .context(format!("Failed to write content to file: {}", file_path))?;
    } else {
        buf_writer.write_all(content)
            .context(format!("Failed to write content to file: {}", file_path))?;
    }

    writeln!(buf_writer, "\n")
        .context(format!("Failed to write to file: {}", file_path))?;

    Ok(())
}

pub fn prepend_to_file(path: &Path, line: &str) -> Result<()> {
    let mut contents = fs::read_to_string(path)?;  // Read existing content
    contents.insert_str(0, &format!("{}\n", line));    // Prepend new line
    
    let mut file = OpenOptions::new().write(true).truncate(true).open(path)?;
    file.write_all(contents.as_bytes())?; // Write modified content back
    
    Ok(())
}

pub fn num_cols_from_file(path: &Path) -> Result<usize> {
    Ok(
        BufReader::new(File::open(path).context("Failed to open file for column detection")?)
        .lines().next().context("Failed to get a next() line in column detection")?.context("Failed to get a string from first multicov line")?
        .split('\t').count()
    )
}

pub fn finfo(x: &str, msg: &str) {
    info!("{} {}", x.blue(), msg)
}

pub fn fwarn(x: &str, msg: &str) {
    warn!("{} {}", x.blue(), msg)
}

pub fn ferror(x: &str, msg: &str) {
    error!("{} {}", x.blue(), msg)
}