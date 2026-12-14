//! Turning the `--inputs` arguments into a list of FASTQ files.
//!
//! Each argument can be
//!   * a file: used as given, whatever its extension;
//!   * a directory: the FASTQ files directly inside it (not searched recursively);
//!   * a wildcard pattern such as `reads/*.fq.gz` or `run1_*`: the FASTQ files it matches
//!     (a matching directory is expanded like a directory argument).
//!
//! A shell normally expands unquoted wildcards itself; this handles quoted ones and shells
//! that do not expand them. "FASTQ file" means a name ending in .fastq, .fq, .fastq.gz or
//! .fq.gz (any case). Files found through a directory or wildcard are sorted by name, and
//! a file named more than once is only used once.

use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};

const EXTENSIONS: [&str; 4] = [".fastq", ".fq", ".fastq.gz", ".fq.gz"];

fn is_fastq_name(path: &Path) -> bool {
    path.file_name()
        .map(|n| {
            let n = n.to_string_lossy().to_lowercase();
            EXTENSIONS.iter().any(|e| n.ends_with(e))
        })
        .unwrap_or(false)
}

fn has_wildcard(path: &Path) -> bool {
    path.to_string_lossy().contains(['*', '?', '['])
}

/// The FASTQ files directly inside `dir`, sorted by name
fn files_in(dir: &Path) -> Result<Vec<PathBuf>, String> {
    let entries = fs::read_dir(dir).map_err(|e| format!("cannot read directory {}: {}", dir.display(), e))?;
    let mut found: Vec<PathBuf> = entries
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| p.is_file() && is_fastq_name(p))
        .collect();
    found.sort();
    Ok(found)
}

pub fn expand(args: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
    let mut files: Vec<PathBuf> = Vec::new();
    let mut seen: HashSet<PathBuf> = HashSet::new();
    let mut add = |p: PathBuf, files: &mut Vec<PathBuf>| {
        if seen.insert(fs::canonicalize(&p).unwrap_or_else(|_| p.clone())) {
            files.push(p);
        }
    };

    for arg in args {
        if arg.is_dir() {
            let found = files_in(arg)?;
            if found.is_empty() {
                return Err(format!(
                    "no FASTQ files (.fastq, .fq, .fastq.gz, .fq.gz) found in directory {}",
                    arg.display()
                ));
            }
            found.into_iter().for_each(|p| add(p, &mut files));
        } else if !arg.exists() && has_wildcard(arg) {
            let pattern = arg.to_string_lossy();
            let paths = glob::glob(&pattern).map_err(|e| format!("bad wildcard pattern '{}': {}", pattern, e))?;
            let mut matched: Vec<PathBuf> = Vec::new();
            for path in paths.filter_map(|p| p.ok()) {
                if path.is_dir() {
                    matched.extend(files_in(&path)?);
                } else if path.is_file() && is_fastq_name(&path) {
                    matched.push(path);
                }
            }
            if matched.is_empty() {
                return Err(format!("no FASTQ files match '{}'", pattern));
            }
            matched.sort();
            matched.into_iter().for_each(|p| add(p, &mut files));
        } else {
            add(arg.clone(), &mut files); // a file (or a typo, which is reported when it is opened)
        }
    }
    Ok(files)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scratch(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("lpdemux_inputs_{}_{}", name, std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(dir.join("sub")).unwrap();
        for f in ["b.fastq", "a.fq.gz", "c.FASTQ.GZ", "d.fq", "notes.txt", "e.fastq.bak", "sub/deep.fastq"] {
            fs::write(dir.join(f), "").unwrap();
        }
        dir
    }

    fn names(v: &[PathBuf]) -> Vec<String> {
        v.iter().map(|p| p.file_name().unwrap().to_string_lossy().into_owned()).collect()
    }

    #[test]
    fn directory_gives_fastq_files_only_and_is_not_recursive() {
        let dir = scratch("dir");
        let got = expand(&[dir.clone()]).unwrap();
        assert_eq!(names(&got), ["a.fq.gz", "b.fastq", "c.FASTQ.GZ", "d.fq"]);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn wildcards_match_within_one_directory() {
        let dir = scratch("glob");
        let got = expand(&[dir.join("*.fq*")]).unwrap();
        assert_eq!(names(&got), ["a.fq.gz", "d.fq"]);
        let all = expand(&[dir.join("*")]).unwrap(); // directories expand one level, other files are skipped
        assert_eq!(names(&all), ["a.fq.gz", "b.fastq", "c.FASTQ.GZ", "d.fq", "deep.fastq"]);
        assert!(expand(&[dir.join("*.xyz")]).unwrap_err().contains("no FASTQ files match"));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn explicit_files_keep_order_and_duplicates_are_dropped() {
        let dir = scratch("dup");
        let got = expand(&[dir.join("d.fq"), dir.clone(), dir.join("notes.txt")]).unwrap();
        assert_eq!(names(&got), ["d.fq", "a.fq.gz", "b.fastq", "c.FASTQ.GZ", "notes.txt"]);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn empty_directory_and_missing_file() {
        let dir = scratch("empty");
        fs::create_dir_all(dir.join("none")).unwrap();
        assert!(expand(&[dir.join("none")]).unwrap_err().contains("no FASTQ files"));
        // a missing plain name is passed through so opening it reports the problem
        assert_eq!(expand(&[dir.join("missing.fq")]).unwrap().len(), 1);
        fs::remove_dir_all(dir).unwrap();
    }
}
