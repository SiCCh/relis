# relis

File parser for [AMBER](https://ambermd.org/) MD `.lis` log files.

It reads one or more `.lis` logs, extracts every per-frame `name = value`
pair reported between the `RESULTS` and `A V E R A G E` markers (energies,
temperature, time, box volume, …), merges the frames of all files into a
single table, and writes it to a summary CSV. Mean and standard deviation
per column are printed to the terminal.

Files from different ensembles may report different columns; missing columns
are filled with nulls so that mixed globs (e.g. heating + production) merge
correctly.

---

## Quick start

```bash
cargo build --release

# defaults: writes LISFILES_SUMMARY.CSV in the pattern's directory
./target/release/relis 'runs/*.lis'

# tab-separated, 5 float digits, no summary, deduplicated
./target/release/relis 'runs/*.lis' --tab --precision 5 --no-summary --dedup
```

Requires a Rust toolchain that supports edition 2024 (rustc ≥ 1.85).

---

## Command-line flags

| Flag | Long form | Default | Meaning |
| --- | --- | --- | --- |
| *(positional)* | — | required | Glob for input logs, optionally including a directory. The **directory part** is where the output file is written; the **last component** is the glob matched against file names. |
| `-o` | `--output` | `LISFILES_SUMMARY.CSV` | Output file name, written in the pattern's directory. |
| | `--tab` | off | Write tab-separated output instead of comma-separated. |
| | `--precision` | none | Cap float digits in the output, e.g. `--precision 5`. |
| | `--dedup` | off | Drop rows that are identical in every column (restart duplicates). |
| | `--no-summary` | off | Do not print the mean/std summary to stdout. |
| `-v` | `--verbose` | off | Print search information, the file list and the row count found in each file. |
