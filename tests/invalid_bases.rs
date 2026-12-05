//! Reads with characters other than uppercase ACGTN are skipped, counted, and
//! reported rather than ending the run (#214).

use serde_yaml_ng::Value;
use std::collections::BTreeMap;
use std::fs;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::Command;

type Record = [String; 4];

fn fixture() -> Vec<Record> {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ERR571460_100k_R1.fastq.gz");
    let reader = BufReader::new(flate2::read::MultiGzDecoder::new(
        fs::File::open(path).unwrap(),
    ));
    let lines: Vec<String> = reader.lines().map(Result::unwrap).collect();
    lines
        .chunks(4)
        .map(|chunk| [0, 1, 2, 3].map(|i| chunk[i].clone()))
        .collect()
}

/// Replace the middle base of a read with `byte`.
fn corrupt(record: &mut Record, byte: char) {
    let middle = record[1].len() / 2;
    record[1].replace_range(middle..=middle, &byte.to_string());
}

fn write(path: &Path, records: &[Record]) -> PathBuf {
    let mut text = String::new();
    for record in records {
        for line in record {
            text.push_str(line);
            text.push('\n');
        }
    }
    fs::write(path, text).unwrap();
    path.to_path_buf()
}

fn run(directory: &Path, inputs: &[&Path], extra: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_sharkmer"))
        .args([
            "-k",
            "31",
            "--chunks",
            "0",
            "-s",
            "sample",
            "--pcr-panel",
            "cnidaria",
            "--count-fingerprint",
            "-o",
        ])
        .arg(directory)
        .args(extra)
        .args(inputs)
        .output()
        .unwrap()
}

fn outputs(directory: &Path) -> (BTreeMap<String, Vec<u8>>, Value) {
    let records = fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|ext| ext == "fasta"))
        .map(|path| {
            (
                path.file_name().unwrap().to_string_lossy().to_string(),
                fs::read(path).unwrap(),
            )
        })
        .collect();
    let stats =
        serde_yaml_ng::from_slice(&fs::read(directory.join("sample.stats.yaml")).unwrap()).unwrap();
    (records, stats)
}

fn succeed(
    directory: &Path,
    inputs: &[&Path],
    extra: &[&str],
) -> (String, BTreeMap<String, Vec<u8>>, Value) {
    let output = run(directory, inputs, extra);
    let stderr = String::from_utf8_lossy(&output.stderr).to_string();
    assert!(output.status.success(), "{stderr}");
    let (records, stats) = outputs(directory);
    (stderr, records, stats)
}

/// Same counts, products, and accepted-read totals.
fn assert_equivalent(
    a: &(String, BTreeMap<String, Vec<u8>>, Value),
    b: &(String, BTreeMap<String, Vec<u8>>, Value),
) {
    assert_eq!(a.1, b.1, "FASTA products differ");
    for field in [
        "count_fingerprint",
        "n_reads_read",
        "n_bases_read",
        "n_subreads_ingested",
        "n_bases_ingested",
        "n_kmers",
    ] {
        assert_eq!(a.2[field], b.2[field], "{field}");
    }
    assert_eq!(pcr_results(&a.2), pcr_results(&b.2), "pcr_results");
}

/// Per-target results without graph-buffer peaks, which vary between runs.
fn pcr_results(stats: &Value) -> Value {
    let mut results = stats["pcr_results"].clone();
    for result in results.as_sequence_mut().unwrap() {
        result.as_mapping_mut().unwrap().remove("graph_buffers");
    }
    results
}

/// Fixture with three corrupted reads, and the same fixture with them removed.
fn corrupted_and_removed(directory: &Path) -> (PathBuf, PathBuf) {
    let mut records = fixture();
    let bad = [(10, 'D'), (5000, 'W'), (60000, 'K')];
    for (index, byte) in bad {
        corrupt(&mut records[index], byte);
    }
    let removed: Vec<Record> = records
        .iter()
        .enumerate()
        .filter(|(index, _)| !bad.iter().any(|(b, _)| b == index))
        .map(|(_, record)| record.clone())
        .collect();
    (
        write(&directory.join("corrupted.fastq"), &records),
        write(&directory.join("removed.fastq"), &removed),
    )
}

#[test]
fn skipped_reads_match_the_input_without_them_for_exact_and_legacy_counting() {
    let inputs = tempfile::tempdir().unwrap();
    let (corrupted, removed) = corrupted_and_removed(inputs.path());
    for backend in ["memory", "legacy"] {
        let options = ["--count-backend", backend];
        let a_dir = tempfile::tempdir().unwrap();
        let b_dir = tempfile::tempdir().unwrap();
        let a = succeed(a_dir.path(), &[&corrupted], &options);
        let b = succeed(b_dir.path(), &[&removed], &options);
        assert!(!a.1.is_empty());
        assert_equivalent(&a, &b);
        assert_eq!(a.2["n_reads_read"].as_u64(), Some(99_997));
        assert_eq!(a.2["n_reads_skipped_invalid"].as_u64(), Some(3));
        let counts: BTreeMap<String, u64> =
            serde_yaml_ng::from_value(a.2["invalid_character_counts"].clone()).unwrap();
        assert_eq!(
            counts,
            BTreeMap::from([("D".into(), 1), ("K".into(), 1), ("W".into(), 1)])
        );
        assert!(
            a.0.contains(
                "Skipped 3 of 100,000 reads with characters other than ACGTN (D:1 K:1 W:1)"
            ),
            "{}",
            a.0
        );
        assert_eq!(a.0.matches("Skipped ").count(), 1, "one warning per run");
        assert_eq!(b.2["n_reads_skipped_invalid"].as_u64(), Some(0));
        assert!(b.2.get("invalid_character_counts").is_none());
        assert!(!b.0.contains("characters other than ACGTN"));
    }
}

#[test]
fn max_reads_counts_only_accepted_reads() {
    let inputs = tempfile::tempdir().unwrap();
    let (corrupted, removed) = corrupted_and_removed(inputs.path());
    for backend in ["memory", "legacy"] {
        let options = ["--count-backend", backend, "--max-reads", "50000"];
        let a_dir = tempfile::tempdir().unwrap();
        let b_dir = tempfile::tempdir().unwrap();
        let a = succeed(a_dir.path(), &[&corrupted], &options);
        let b = succeed(b_dir.path(), &[&removed], &options);
        assert_equivalent(&a, &b);
        assert_eq!(a.2["n_reads_read"].as_u64(), Some(50_000));
        // Reads 10 and 5000 lie within the first 50,002 records; 60000 is never read.
        assert_eq!(a.2["n_reads_skipped_invalid"].as_u64(), Some(2));
    }
}

#[test]
fn skipped_fraction_above_the_limit_fails_without_publishing() {
    let inputs = tempfile::tempdir().unwrap();
    let (corrupted, _) = corrupted_and_removed(inputs.path());
    let directory = tempfile::tempdir().unwrap();
    // 3 of 100,000 reads is 0.003%, above 0.001%.
    let output = run(
        directory.path(),
        &[&corrupted],
        &["--max-invalid-fraction", "0.00001"],
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(
        stderr.contains("3 of 100,000 reads (0.0030%) contain characters other than ACGTN"),
        "{stderr}"
    );
    assert!(stderr.contains("--max-invalid-fraction"), "{stderr}");
    assert!(!directory.path().join("sample.stats.yaml").exists());

    let output = run(
        directory.path(),
        &[&corrupted],
        &["--max-invalid-fraction", "1.5"],
    );
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("between 0 and 1"));

    // Every read invalid, e.g. lowercase soft-masked input, still fails by default.
    let lowercase: Vec<Record> = fixture()
        .into_iter()
        .take(20_000)
        .map(|mut record| {
            record[1] = record[1].to_ascii_lowercase();
            record
        })
        .collect();
    let path = write(&inputs.path().join("lowercase.fastq"), &lowercase);
    let directory = tempfile::tempdir().unwrap();
    let output = run(directory.path(), &[&path], &[]);
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("20,000 of 20,000 reads (100.0000%)"));
}

#[test]
fn a_skipped_mate_keeps_its_partner_and_pairing() {
    let inputs = tempfile::tempdir().unwrap();
    let records = fixture();
    let (r1, r2) = records.split_at(50_000);
    let mut r1 = r1.to_vec();
    corrupt(&mut r1[100], 'R');
    let r1_path = write(&inputs.path().join("r1.fastq"), &r1);
    let r2_path = write(&inputs.path().join("r2.fastq"), r2);
    // The same reads without the bad mate, unpaired: kmer counts do not depend on pairing.
    let mut single: Vec<Record> = r1.clone();
    single.remove(100);
    single.extend_from_slice(r2);
    let single_path = write(&inputs.path().join("single.fastq"), &single);
    let single_dir = tempfile::tempdir().unwrap();
    let expected = succeed(single_dir.path(), &[&single_path], &[]);

    // Paired counting, with and without read threading (replay for exact
    // counting, Pass 2 re-reading for legacy).
    for options in [
        vec!["--paired"],
        vec!["--paired", "--read-threading"],
        vec!["--paired", "--read-threading", "--count-backend", "legacy"],
    ] {
        let directory = tempfile::tempdir().unwrap();
        let paired = succeed(directory.path(), &[&r1_path, &r2_path], &options);
        assert_eq!(
            paired.2["n_reads_skipped_invalid"].as_u64(),
            Some(1),
            "{options:?}"
        );
        assert_eq!(
            paired.2["n_reads_read"].as_u64(),
            Some(99_999),
            "{options:?}"
        );
        assert_eq!(
            paired.2["count_fingerprint"], expected.2["count_fingerprint"],
            "{options:?}"
        );
        if options.len() == 1 {
            assert_equivalent(&paired, &expected);
        }
    }
}
