//! Bounded sequencing metadata from the FASTQ records accepted during counting.

use crate::kmer::budget::collections::BudgetVec;
use crate::kmer::budget::text::BudgetString;
use crate::kmer::budget::{MemoryClass, ResourceBudget};
use anyhow::Result;
use serde::Serialize;
use std::sync::Arc;

const MAX_INPUTS: usize = 64;
const MAX_GROUPS: usize = 64;
const MAX_FIELD_BYTES: usize = 64;
const MAX_EXAMPLE_BYTES: usize = 200;
const CLASS: MemoryClass = MemoryClass::RetainedResults;

/// Recognized Illumina header formats and aggregate run states.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum HeaderFormat {
    Casava,
    IlluminaOld,
    Unrecognized,
    Mixed,
    Disabled,
}

struct HeaderGroup<'a> {
    format: HeaderFormat,
    instrument: &'a str,
    run: Option<&'a str>,
    flowcell: Option<&'a str>,
    lane: u32,
    index: Option<&'a str>,
}

fn label(value: &str) -> Option<&str> {
    (!value.is_empty()
        && value.len() <= MAX_FIELD_BYTES
        && value
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-+".contains(&b)))
    .then_some(value)
}

fn decimal(value: &str) -> bool {
    !value.is_empty() && value.bytes().all(|b| b.is_ascii_digit())
}

fn run_accession(value: &[u8]) -> bool {
    let accession = value.split(|byte| *byte == b'.').next().unwrap_or_default();
    matches!(accession, [b'S' | b'E' | b'D', b'R', b'R', rest @ ..]
        if !rest.is_empty() && rest.iter().all(u8::is_ascii_digit))
}

fn casava_index(comment: &[u8]) -> Option<&str> {
    let mut parts = std::str::from_utf8(comment).ok()?.split(':');
    let (Some("1" | "2"), Some("Y" | "N"), Some(control), Some(index), None) = (
        parts.next(),
        parts.next(),
        parts.next(),
        parts.next(),
        parts.next(),
    ) else {
        return None;
    };
    if decimal(control) { label(index) } else { None }
}

fn parse(header: &[u8]) -> Option<HeaderGroup<'_>> {
    let mut words = header
        .strip_prefix(b"@")?
        .split(u8::is_ascii_whitespace)
        .filter(|word| !word.is_empty());
    let mut name = words.next()?;
    if run_accession(name) {
        name = words.next()?;
    }
    let name = std::str::from_utf8(name.rsplit(|byte| *byte == b',').next()?).ok()?;
    let name = name
        .strip_suffix("/1")
        .or_else(|| name.strip_suffix("/2"))
        .unwrap_or(name);
    let mut parts = name.split(':');
    let first = label(parts.next()?)?;
    let second = label(parts.next()?)?;
    let third = parts.next()?;
    let fourth = parts.next()?;
    let fifth = parts.next()?;
    match (parts.next(), parts.next(), parts.next()) {
        (Some(x), Some(y), None) if decimal(second) && decimal(fifth) => {
            x.parse::<i32>().ok()?;
            y.parse::<i32>().ok()?;
            Some(HeaderGroup {
                format: HeaderFormat::Casava,
                instrument: first,
                run: Some(second),
                flowcell: Some(label(third)?),
                lane: fourth.parse().ok()?,
                index: words.next().and_then(casava_index),
            })
        }
        (None, None, None) if decimal(third) => {
            let (y, index) = fifth.split_once('#').unwrap_or((fifth, ""));
            fourth.parse::<i32>().ok()?;
            y.parse::<i32>().ok()?;
            let (instrument, run) = match first.rsplit_once('_') {
                Some((instrument, run)) if !instrument.is_empty() && decimal(run) => {
                    (instrument, Some(run))
                }
                _ => (first, None),
            };
            Some(HeaderGroup {
                format: HeaderFormat::IlluminaOld,
                instrument,
                run,
                flowcell: None,
                lane: second.parse().ok()?,
                index: label(index),
            })
        }
        _ => None,
    }
}

#[derive(Serialize)]
struct RetainedGroup {
    instrument: BudgetString,
    #[serde(skip_serializing_if = "Option::is_none")]
    run: Option<BudgetString>,
    #[serde(skip_serializing_if = "Option::is_none")]
    flowcell: Option<BudgetString>,
    lane: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    index: Option<BudgetString>,
    n_reads: u64,
}

impl RetainedGroup {
    fn matches(&self, group: &HeaderGroup<'_>) -> bool {
        self.lane == group.lane
            && self.instrument.as_str() == group.instrument
            && self.run.as_ref().map(BudgetString::as_str) == group.run
            && self.flowcell.as_ref().map(BudgetString::as_str) == group.flowcell
            && self.index.as_ref().map(BudgetString::as_str) == group.index
    }

    fn new(group: &HeaderGroup<'_>, budget: Option<&Arc<ResourceBudget>>) -> Result<Self> {
        let keep = |value| BudgetString::from_str(value, budget, CLASS);
        Ok(Self {
            instrument: keep(group.instrument)?,
            run: group.run.map(keep).transpose()?,
            flowcell: group.flowcell.map(keep).transpose()?,
            lane: group.lane,
            index: group.index.map(keep).transpose()?,
            n_reads: 1,
        })
    }
}

#[derive(Serialize)]
struct InputHeader {
    input_number: u64,
    format: HeaderFormat,
}

/// Run-level groups and input formats, in order of first observation.
#[derive(Serialize)]
pub(crate) struct ReadProvenance {
    format: HeaderFormat,
    #[serde(skip_serializing_if = "Option::is_none")]
    example_header: Option<BudgetString>,
    inputs: BudgetVec<InputHeader>,
    groups: BudgetVec<RetainedGroup>,
    n_inputs: u64,
    n_reads_parsed: u64,
    n_reads_unparsed: u64,
    n_reads_unrecognized: u64,
    other: u64,
    truncated: bool,
    #[serde(skip)]
    budget: Option<Arc<ResourceBudget>>,
}

impl ReadProvenance {
    pub(super) fn new(budget: Option<&Arc<ResourceBudget>>, enabled: bool) -> Self {
        Self {
            format: if enabled {
                HeaderFormat::Unrecognized
            } else {
                HeaderFormat::Disabled
            },
            example_header: None,
            inputs: BudgetVec::in_class(budget, CLASS),
            groups: BudgetVec::in_class(budget, CLASS),
            n_inputs: 0,
            n_reads_parsed: 0,
            n_reads_unparsed: 0,
            n_reads_unrecognized: 0,
            other: 0,
            truncated: false,
            budget: budget.cloned(),
        }
    }

    fn header_example(&self, header: &[u8]) -> Result<BudgetString> {
        let header = &header[..header.len().min(MAX_EXAMPLE_BYTES)];
        let mut sanitized = [b'?'; MAX_EXAMPLE_BYTES];
        let example = if let Ok(text) = std::str::from_utf8(header) {
            text
        } else {
            for (target, &byte) in sanitized.iter_mut().zip(header) {
                if byte.is_ascii() {
                    *target = byte;
                }
            }
            std::str::from_utf8(&sanitized[..header.len()])?
        };
        BudgetString::from_str(example, self.budget.as_ref(), CLASS)
    }

    /// Observe an accepted header. Metadata allocation failure truncates the
    /// summary while leaving the selected-read and counting paths untouched.
    pub(super) fn observe(&mut self, first: &mut Option<HeaderFormat>, header: &[u8]) {
        if self.format == HeaderFormat::Disabled {
            return;
        }
        if *first == Some(HeaderFormat::Unrecognized) {
            self.n_reads_unrecognized += 1;
            return;
        }
        let parsed = parse(header);
        if first.is_none() {
            let format = parsed
                .as_ref()
                .map_or(HeaderFormat::Unrecognized, |group| group.format);
            *first = Some(format);
            if self.n_inputs == 0 {
                self.format = format;
                self.example_header = self.header_example(header).ok();
                self.truncated |= self.example_header.is_none();
            } else if self.format != format {
                self.format = HeaderFormat::Mixed;
            }
            self.n_inputs += 1;
            if self.inputs.len() == MAX_INPUTS
                || self
                    .inputs
                    .push(InputHeader {
                        input_number: self.n_inputs,
                        format,
                    })
                    .is_err()
            {
                self.truncated = true;
            }
        }
        let Some(group) = parsed else {
            if *first == Some(HeaderFormat::Unrecognized) {
                self.n_reads_unrecognized += 1;
            } else {
                self.n_reads_unparsed += 1;
            }
            return;
        };
        self.n_reads_parsed += 1;
        if let Some(existing) = self
            .groups
            .iter_mut()
            .find(|existing| existing.matches(&group))
        {
            existing.n_reads += 1;
        } else if self.groups.len() == MAX_GROUPS
            || RetainedGroup::new(&group, self.budget.as_ref())
                .and_then(|entry| self.groups.push(entry))
                .is_err()
        {
            self.other += 1;
            self.truncated = true;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_casava_and_old_illumina_names_in_native_and_archive_headers() {
        let casava =
            parse(b"@ERR16919932.1 ar,A01180:234:H3YCJDSXC:2:1101:10004:13307/1 1:N:0:ACTG+TCAA")
                .unwrap();
        assert_eq!(casava.format, HeaderFormat::Casava);
        assert_eq!(casava.instrument, "A01180");
        assert_eq!(casava.run, Some("234"));
        assert_eq!(casava.flowcell, Some("H3YCJDSXC"));
        assert_eq!(casava.lane, 2);
        assert_eq!(casava.index, Some("ACTG+TCAA"));

        let old = parse(b"@ERR228071.1 HS19_08899:3:1101:1696:96415#2/1").unwrap();
        assert_eq!(old.format, HeaderFormat::IlluminaOld);
        assert_eq!(old.instrument, "HS19");
        assert_eq!(old.run, Some("08899"));
        assert_eq!(old.flowcell, None);
        assert_eq!(old.lane, 3);
        assert_eq!(old.index, Some("2"));
        assert_eq!(
            parse(b"@A01180:234:H3YCJDSXC:2:1101:10004:13307")
                .unwrap()
                .index,
            None
        );
        assert!(parse(b"@SRR24223652.1 1/1").is_none());
        assert!(parse(b"@instrument\xff:234:flowcell:2:1101:10:11").is_none());
    }

    #[test]
    fn retains_first_seen_groups_and_counts_excess_without_growing() {
        let mut summary = ReadProvenance::new(None, true);
        let mut first = None;
        for lane in 1..=MAX_GROUPS + 1 {
            summary.observe(&mut first, format!("@A:234:F:{lane}:1101:10:11").as_bytes());
        }
        summary.observe(&mut first, b"@A:234:F:1:1101:10:11");
        summary.observe(&mut first, b"@\xff");
        assert_eq!(summary.groups.len(), MAX_GROUPS);
        assert_eq!(summary.groups[0].n_reads, 2);
        assert_eq!(summary.n_reads_parsed, MAX_GROUPS as u64 + 2);
        assert_eq!(summary.n_reads_unparsed, 1);
        assert_eq!(summary.other, 1);
        assert!(summary.truncated);
    }

    #[test]
    fn metadata_budget_refusal_counts_the_read_and_reports_truncation() {
        let budget = ResourceBudget::new(crate::kmer::budget::ResourceLimits {
            memory_bytes: 1,
            process_overhead_bytes: 0,
            class_bytes: [0; crate::kmer::budget::MEMORY_CLASSES],
            temporary_disk_bytes: 0,
            temporary_open_files: 0,
        })
        .unwrap();
        let mut summary = ReadProvenance::new(Some(&budget), true);
        summary.observe(&mut None, b"@A:234:F:2:1101:10:11");
        assert_eq!(summary.n_reads_parsed, 1);
        assert_eq!(summary.other, 1);
        assert!(summary.truncated);
        assert!(summary.example_header.is_none());
        assert!(summary.groups.is_empty());
    }
}
