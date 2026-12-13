use clap::Parser;
use glob::glob;
use polars::prelude::*;
use rayon::prelude::*;
use regex::Regex;
use std::collections::BTreeMap;
use std::error::Error;
use std::io::{BufRead, BufReader};
use std::path::PathBuf;
use std::process::exit;

/// A CLI tool that extracts per-frame values from AMBER MD .lis log files
/// and writes them to a summary CSV with mean/std statistics.
#[derive(Parser)]
#[command(name = "relis")]
#[command(author = "Simon Chapuis")]
#[command(version = "0.2.0")]
#[command(about = "Extract and summarize per-frame values from AMBER MD .lis log files")]
struct Arguments {
    /// Path and glob pattern for the .lis files to read, e.g. "dir/*.lis".
    /// The directory part is also where the output file is written.
    filename_pattern: String,
    /// Output file name, written in the pattern's directory.
    #[arg(short, long, default_value = "LISFILES_SUMMARY.CSV")]
    output: String,
    /// Write tab-separated output instead of comma-separated.
    #[arg(long)]
    tab: bool,
    /// Cap float digits in the output, e.g. --precision 5.
    #[arg(long, value_name = "N")]
    precision: Option<usize>,
    /// Drop rows that are identical in every column (restart duplicates).
    #[arg(long)]
    dedup: bool,
    /// Do not print the mean/std summary to stdout.
    #[arg(long)]
    no_summary: bool,
    /// Print search, per-file and merge information.
    #[arg(short, long)]
    verbose: bool,
}

fn main() -> Result<(), Box<dyn Error>> {
    let args = Arguments::parse();
    let path = PathBuf::from(&args.filename_pattern);
    let pattern = path
        .file_name()
        .ok_or("Failed to extract file name from the provided path")?
        .to_str()
        .ok_or("File name is not valid UTF-8")?
        .to_string();
    let mut dir = std::env::current_dir()?;
    if let Some(parent) = path.parent() {
        dir = parent.to_path_buf();
    }

    extract_all_values(&pattern, &dir, &args)?;
    Ok(())
}

fn extract_all_values(
    pattern: &str,
    path: &PathBuf,
    args: &Arguments,
) -> Result<(), Box<dyn Error>> {
    let files = list_files(path, pattern, args.verbose)?;
    let file_amount = files.len();

    if args.verbose {
        println!("Searching \"{}\" in directory {}", pattern, path.display());
        println!("Files found: {}", file_amount);
    }

    if file_amount == 0 {
        println!("WARNING! No readable file found");
        exit(1);
    }

    // Parallel parse files to DataFrames.
    let file_dfs: Vec<DataFrame> = files
        .par_iter()
        .map(|file| {
            let lines = read_lines_until_pattern(file, "RESULTS", "A V E R A G E")
                .map_err(|e| format!("{}: {}", file.display(), e))?;
            let data = extract_values(&lines).map_err(|e| format!("{}: {}", file.display(), e))?;
            let height = data.values().next().map_or(0, |v| v.len());
            let series_vec: Vec<Column> = data
                .into_iter()
                .map(|(key, values)| Column::new(key.into(), values))
                .collect();
            let temp_df = DataFrame::new(height, series_vec)
                .map_err(|e| format!("{}: {}", file.display(), e))?;
            if args.verbose {
                println!("{} rows found in {}", temp_df.height(), file.display());
            }
            Ok(temp_df)
        })
        .collect::<Result<Vec<_>, String>>()
        .map_err(|e| format!("Failed to parse file: {}", e))?;

    // Align every frame to the union of column names so that files from
    // different ensembles (which report different columns) can be merged;
    // missing columns are filled with nulls.
    let mut union_names: Vec<PlSmallStr> = Vec::new();
    for df in &file_dfs {
        for name in df.get_column_names() {
            if !union_names.contains(name) {
                union_names.push(name.clone());
            }
        }
    }
    let aligned_dfs: Vec<DataFrame> = file_dfs
        .iter()
        .map(|df| {
            let height = df.height();
            let cols: Vec<Column> = union_names
                .iter()
                .map(|name| match df.column(name.as_str()) {
                    Ok(c) => c.clone(),
                    Err(_) => Column::full_null(name.clone(), height, &DataType::Float64),
                })
                .collect();
            DataFrame::new(height, cols).expect("aligned frame construction failed")
        })
        .collect();

    let lazy_dfs: Vec<LazyFrame> = aligned_dfs.iter().map(|df| df.clone().lazy()).collect();
    let combined_lf = concat(
        &lazy_dfs,
        UnionArgs {
            parallel: true,
            rechunk: true,
            to_supertypes: false,
            diagonal: false,
            strict: false,
            from_partitioned_ds: false,
            maintain_order: false,
        },
    )?;

    let mut df = combined_lf.collect()?;

    if df.width() == 0 {
        println!("No data found.");
        exit(0);
    }

    // If there is a column named "TIME(PS)", put it in first position and
    // sort the values in ascending time order.
    let mut names = df.get_column_names_owned();
    if let Some(pos) = names.iter().position(|x| *x == "TIME(PS)") {
        names.remove(pos);
        names.insert(0, "TIME(PS)".into());
        df = df.select(names.iter().map(|c| c.as_str()))?;
        df = df.sort(["TIME(PS)"], SortMultipleOptions::default())?;
    }

    if args.dedup {
        df = df.unique_stable(None, UniqueKeepStrategy::Any, None)?;
        if args.verbose && !df.column("TIME(PS)").is_ok() {
            println!(
                "NOTE: no TIME(PS) column; --dedup only removes rows identical in every column"
            );
        }
    }

    let csv_path = path.join(&args.output);
    let mut file = std::fs::File::create(&csv_path)?;
    let mut writer = CsvWriter::new(&mut file);
    if args.tab {
        writer = writer.with_separator(b'\t');
    }
    if let Some(p) = args.precision {
        writer = writer.with_float_precision(Some(p));
    }
    writer.finish(&mut df)?;
    println!("Data saved in {}", csv_path.display());

    if !args.no_summary {
        print_summary(&df)?;
    }
    Ok(())
}

// Print the mean and standard deviation for each column in the terminal.
fn print_summary(df: &DataFrame) -> Result<(), Box<dyn Error>> {
    let names = df.get_column_names();
    let mean = df
        .clone()
        .lazy()
        .select(
            names
                .iter()
                .map(|c| col(c.as_str()).mean())
                .collect::<Vec<_>>(),
        )
        .collect()?;
    let std = df
        .clone()
        .lazy()
        .select(
            names
                .iter()
                .map(|c| col(c.as_str()).std(1))
                .collect::<Vec<_>>(),
        )
        .collect()?;
    let summary = mean.vstack(&std)?;
    for col in summary.get_column_names() {
        let s = summary.column(col.as_str())?.f64()?;
        println!(
            "          {}\n\nMean=     {}\nStd=      {}\n------------------------------",
            col,
            s.get(0).unwrap(),
            s.get(1).unwrap()
        );
    }
    Ok(())
}

// List all files matching the pattern in the specified path.
fn list_files(
    path: &PathBuf,
    pattern: &str,
    verbose: bool,
) -> Result<Vec<PathBuf>, Box<dyn Error>> {
    let mut files = Vec::new();
    let pattern_str = format!("{}/{}", path.display(), pattern);
    for entry in glob(&pattern_str)? {
        match entry {
            Ok(path) => files.push(path),
            Err(e) => eprintln!("{:?}", e),
        }
    }
    if verbose {
        for file in &files {
            println!("{}", file.display());
        }
    }
    Ok(files)
}

// Open a text file and read lines from it, keep only lines between two patterns.
fn read_lines_until_pattern(
    file_path: &PathBuf,
    pattern_start: &str,
    pattern_end: &str,
) -> Result<Vec<String>, Box<dyn Error>> {
    let file = std::fs::File::open(file_path)?;
    let reader = BufReader::new(file);
    let mut lines = Vec::new();
    let mut start = false;
    for line in reader.lines() {
        let line = line?;
        if line.contains(pattern_start) {
            start = true;
        }
        if line.contains(pattern_end) {
            break;
        }
        if start {
            lines.push(line);
        }
    }
    Ok(lines)
}

// Extract the list of the different values available for each frame in the
// .lis file using regex. Returns a BTreeMap of column name to per-frame values.
fn extract_values(lines: &[String]) -> Result<BTreeMap<String, Vec<f64>>, Box<dyn Error>> {
    let mut data = BTreeMap::new();
    let re = Regex::new(r"([1\-4\s]*[A-Za-z]+[\(A-Z)]*)\s+=\s+([-]?\d+[\.]?\d*)")?;
    for line in lines {
        for cap in re.captures_iter(line) {
            if line.contains("KE") || line.contains("err") {
                continue;
            }
            let t = cap[1].trim().to_string();
            let v = fast_float::parse(&cap[2])?;
            data.entry(t).or_insert(Vec::new()).push(v);
        }
    }
    Ok(data)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn extracts_energy_columns() {
        let lines = vec![
            String::from(
                " NSTEP =     1000   TIME(PS) =   12501.000  TEMP(K) =   294.60  PRESS =     0.0",
            ),
            String::from(
                " Etot   =     -1056.2857  EKtot   =      7774.1025  EPtot      =     -8830.3882",
            ),
            String::from(
                " BOND   =      1257.5651  ANGLE   =      3205.8338  DIHED      =        55.5788",
            ),
            String::from(
                " 1-4 NB =        62.6248  1-4 EEL =       -96.8012  VDWAALS    =     -9480.3105",
            ),
        ];
        let data = extract_values(&lines).unwrap();
        assert_eq!(data["Etot"], vec![-1056.2857]);
        assert_eq!(data["TIME(PS)"], vec![12501.0]);
        assert_eq!(data["1-4 NB"], vec![62.6248]);
        assert_eq!(data["1-4 EEL"], vec![-96.8012]);
        assert_eq!(data["TEMP(K)"], vec![294.60]);
    }

    #[test]
    fn skips_ke_and_err_lines() {
        let lines = vec![String::from(" KEtot = 1.0  err = 2.0  BOND = 3.0")];
        let data = extract_values(&lines).unwrap();
        // The whole line is skipped because it contains "KE" and "err".
        assert!(data.is_empty());
    }

    #[test]
    fn reads_block_between_markers() {
        let dir = std::env::temp_dir();
        let file = dir.join("relis_test_block.lis");
        let mut f = std::fs::File::create(&file).unwrap();
        writeln!(f, "header line").unwrap();
        writeln!(f, "   4.  RESULTS").unwrap();
        writeln!(f, " BOND = 1.0").unwrap();
        writeln!(f, " A V E R A G E S").unwrap();
        writeln!(f, " BOND = 2.0").unwrap();
        drop(f);
        let lines = read_lines_until_pattern(&file, "RESULTS", "A V E R A G E").unwrap();
        // The start marker line is included; the end marker line is not.
        assert_eq!(
            lines,
            vec![String::from("   4.  RESULTS"), String::from(" BOND = 1.0")]
        );
        std::fs::remove_file(&file).unwrap();
    }
}
