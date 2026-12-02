//! Resume ENA file reads at offsets already delivered to the gzip decoder.

use anyhow::{Context, Result, ensure};
use rand::Rng;
use serde::Serialize;
use std::io::{self, Read};
use std::time::Duration;
use ureq::{Error, ErrorKind, Response};

/// Maximum retries within one window of download progress.
pub(crate) const MAX_RETRIES: u8 = 8;
pub(super) const RETRY_PROGRESS_BYTES: u64 = 4 * 1024 * 1024;

#[derive(Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
enum Protocol {
    Http,
    Https,
    Mixed,
}

/// Successful ENA body reads and retries, excluding cache hits and headers.
#[derive(Default, Serialize)]
pub(crate) struct EnaDownloadStats {
    compressed_bytes_read: u64,
    retries: u64,
    protocol: Option<Protocol>,
}

impl EnaDownloadStats {
    pub(crate) fn performed(&self) -> bool {
        self.protocol.is_some()
    }

    fn observe(&mut self, protocol: Protocol) {
        self.protocol = Some(match self.protocol {
            Some(previous) if previous != protocol => Protocol::Mixed,
            _ => protocol,
        });
    }
}

struct Entity {
    url: String,
    etag: String,
    length: u64,
}

impl Entity {
    fn from_response(response: &Response) -> Option<Self> {
        let etag = response.header("ETag")?;
        let tag = etag.strip_prefix('"')?.strip_suffix('"')?;
        if !identity_encoding(response)
            || !tag
                .bytes()
                .all(|byte| byte == b'!' || (b'#'..=b'~').contains(&byte) || byte >= 0x80)
        {
            return None;
        }
        Some(Self {
            url: response.get_url().to_owned(),
            etag: etag.to_owned(),
            length: content_length(response)?,
        })
    }

    fn verify_resume(&self, response: &Response, offset: u64) -> Result<()> {
        ensure!(response.status() == 206, "ENA resume requires HTTP 206");
        ensure!(
            response.get_url() == self.url
                && response.header("ETag") == Some(self.etag.as_str())
                && identity_encoding(response),
            "ENA file identity changed while resuming"
        );
        let range = response
            .header("Content-Range")
            .and_then(parse_content_range);
        ensure!(
            range == Some((offset, self.length - 1, self.length))
                && content_length(response) == Some(self.length - offset),
            "ENA resume returned a different byte range than requested"
        );
        Ok(())
    }
}

fn identity_encoding(response: &Response) -> bool {
    response
        .header("Content-Encoding")
        .is_none_or(|value| value.eq_ignore_ascii_case("identity"))
}

fn content_length(response: &Response) -> Option<u64> {
    // The client prioritizes transfer framing over Content-Length. Resume only
    // when the range and length refer to the same unencoded response bytes.
    if response.has("Transfer-Encoding") {
        return None;
    }
    response.header("Content-Length")?.parse().ok()
}

fn parse_content_range(header: &str) -> Option<(u64, u64, u64)> {
    let (bounds, total) = header.strip_prefix("bytes ")?.split_once('/')?;
    let (start, end) = bounds.split_once('-')?;
    Some((start.parse().ok()?, end.parse().ok()?, total.parse().ok()?))
}

struct DownloadRequest<'a> {
    agent: ureq::Agent,
    url: &'a str,
    retries_since_progress: u8,
    last_retry_offset: u64,
    stats: &'a mut EnaDownloadStats,
}

impl DownloadRequest<'_> {
    fn retry(&mut self, offset: u64, cause: &dyn std::fmt::Display) -> bool {
        if offset.saturating_sub(self.last_retry_offset) >= RETRY_PROGRESS_BYTES {
            self.retries_since_progress = 0;
        }
        if self.retries_since_progress == MAX_RETRIES {
            log::warn!(
                "ENA retry budget exhausted for {} at compressed byte {offset} after {MAX_RETRIES} retries without sustained progress: {cause}",
                self.url
            );
            return false;
        }
        let ceiling_ms = (2_000_u64 << self.retries_since_progress).min(30_000);
        let delay =
            Duration::from_millis(rand::thread_rng().gen_range(ceiling_ms / 2..=ceiling_ms));
        self.retries_since_progress += 1;
        self.last_retry_offset = offset;
        self.stats.retries += 1;
        log::warn!(
            "Retrying ENA download {} at compressed byte {offset} ({}/{MAX_RETRIES}, delay {:.3}s): {cause}",
            self.url,
            self.retries_since_progress,
            delay.as_secs_f64()
        );
        // Local HTTP fixtures check retry behavior without waiting for backoff.
        #[cfg(not(test))]
        std::thread::sleep(delay);
        true
    }

    fn send(
        &mut self,
        range: Option<(&Entity, u64)>,
        verify: impl Fn(&Response) -> Result<()>,
    ) -> Result<Response> {
        let offset = range.map_or(0, |(_, offset)| offset);
        loop {
            let mut request = self.agent.get(self.url).set("Accept-Encoding", "identity");
            if let Some((entity, offset)) = range {
                request = request
                    .set("Range", &format!("bytes={offset}-"))
                    .set("If-Range", &entity.etag);
            }
            let response = match request.call() {
                Ok(response) => response,
                // A backend with a shorter copy can reject an otherwise
                // valid range. Keep the original identity and offset.
                Err(Error::Status(416, response)) if range.is_some() => response,
                Err(error) if retryable_request(&error) && self.retry(offset, &error) => continue,
                Err(error) => return Err(error.into()),
            };
            match verify(&response) {
                Ok(()) => return Ok(response),
                Err(error) => {
                    drop(response);
                    if !self.retry(offset, &error) {
                        return Err(error);
                    }
                }
            }
        }
    }
}

fn retryable_request(error: &Error) -> bool {
    match error {
        // ENA mirrors can return 403 transiently under concurrent load.
        Error::Status(status, _) => matches!(status, 403 | 408 | 429 | 500 | 502 | 503 | 504),
        Error::Transport(transport) => matches!(
            transport.kind(),
            ErrorKind::ConnectionFailed | ErrorKind::Dns | ErrorKind::Io
        ),
    }
}

fn retryable_read(error: &io::Error) -> bool {
    matches!(
        error.kind(),
        io::ErrorKind::UnexpectedEof
            | io::ErrorKind::TimedOut
            | io::ErrorKind::WouldBlock
            | io::ErrorKind::ConnectionReset
            | io::ErrorKind::ConnectionAborted
            | io::ErrorKind::BrokenPipe
    )
}

pub(crate) struct EnaDownload<'a> {
    request: DownloadRequest<'a>,
    entity: Option<Entity>,
    reader: Box<dyn Read + Send + Sync>,
    offset: u64,
}

impl<'a> EnaDownload<'a> {
    pub(crate) fn open(
        url: &'a str,
        expected_bytes: Option<u64>,
        stats: &'a mut EnaDownloadStats,
    ) -> Result<Self> {
        let mut request = DownloadRequest {
            agent: ureq::AgentBuilder::new()
                .timeout_connect(Duration::from_secs(30))
                .timeout_read(Duration::from_secs(60))
                .build(),
            url,
            retries_since_progress: 0,
            last_retry_offset: 0,
            stats,
        };
        let response = request.send(None, |response| {
            ensure!(response.status() == 200, "ENA download requires HTTP 200");
            if let Some(expected) = expected_bytes {
                let declared = content_length(response).filter(|_| identity_encoding(response));
                ensure!(
                    declared == Some(expected),
                    "ENA download has compressed length {}, expected {expected} bytes from fastq_bytes",
                    declared.map_or_else(|| "unverified".to_owned(), |bytes| bytes.to_string())
                );
            }
            Ok(())
        })?;
        let protocol = if response.get_url().starts_with("https://") {
            Protocol::Https
        } else {
            Protocol::Http
        };
        request.stats.observe(protocol);
        Ok(Self {
            request,
            entity: Entity::from_response(&response),
            reader: response.into_reader(),
            offset: 0,
        })
    }
}

impl Read for EnaDownload<'_> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        if bytes.is_empty()
            || self
                .entity
                .as_ref()
                .is_some_and(|entity| self.offset == entity.length)
        {
            return Ok(0);
        }
        loop {
            let error = match self.reader.read(bytes) {
                Ok(0) if self.entity.is_some() => io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "ENA file ended before its declared length",
                ),
                Ok(n) => {
                    self.offset = self.offset.checked_add(n as u64).ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidData, "ENA byte offset overflow")
                    })?;
                    if self
                        .entity
                        .as_ref()
                        .is_some_and(|entity| self.offset > entity.length)
                    {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "ENA file exceeded its declared length",
                        ));
                    }
                    self.request.stats.compressed_bytes_read += n as u64;
                    return Ok(n);
                }
                Err(error) => error,
            };
            if !retryable_read(&error) {
                return Err(error);
            }
            let Some(entity) = &self.entity else {
                log::warn!(
                    "Cannot safely resume ENA download {} at compressed byte {} without a verifiable file identity: {error}",
                    self.request.url,
                    self.offset
                );
                return Err(error);
            };
            if !self.request.retry(self.offset, &error) {
                return Err(error);
            }
            let response = self
                .request
                .send(Some((entity, self.offset)), |response| {
                    entity.verify_resume(response, self.offset)
                })
                .with_context(|| format!("Failed to resume ENA file at byte {}", self.offset))
                .map_err(io::Error::other)?;
            self.reader = response.into_reader();
        }
    }
}
