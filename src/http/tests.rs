use super::ena::RETRY_PROGRESS_BYTES;
use super::*;
use crate::kmer::budget::{MEMORY_CLASSES, ResourceBudget, ResourceLimits};
use std::io::{self, BufRead, Write};
use std::net::TcpListener;
use std::sync::Arc;

pub(super) fn budget(bytes: u64) -> Arc<ResourceBudget> {
    ResourceBudget::new(ResourceLimits {
        memory_bytes: bytes.max(1),
        process_overhead_bytes: 0,
        class_bytes: [bytes; MEMORY_CLASSES],
        temporary_disk_bytes: 0,
        temporary_open_files: 0,
    })
    .unwrap()
}

fn gzip(data: &[u8], fields: usize, header_crc: bool) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    encoder.write_all(data).unwrap();
    let compressed = encoder.finish().unwrap();
    if fields == 0 && !header_crc {
        return compressed;
    }
    let mut bytes = compressed[..10].to_vec();
    bytes[3] = 4 | 8 | 16 | if header_crc { 2 } else { 0 };
    bytes.extend((fields.min(u16::MAX as usize) as u16).to_le_bytes());
    bytes.extend(std::iter::repeat_n(0xfd, fields.min(u16::MAX as usize)));
    for _ in 0..2 {
        bytes.extend(std::iter::repeat_n(0xfe, fields));
        bytes.push(0);
    }
    if header_crc {
        let mut crc = flate2::Crc::new();
        crc.update(&bytes);
        bytes.extend((crc.sum() as u16).to_le_bytes());
    }
    bytes.extend_from_slice(&compressed[10..]);
    bytes
}

fn serve(responses: Vec<(u16, &'static str, Vec<u8>)>) -> (String, std::thread::JoinHandle<()>) {
    serve_owned(
        responses
            .into_iter()
            .map(|(s, h, b)| (s, h.to_owned(), b))
            .collect(),
    )
}

pub(super) fn serve_owned(
    responses: Vec<(u16, String, Vec<u8>)>,
) -> (String, std::thread::JoinHandle<()>) {
    serve_test_responses(
        responses
            .into_iter()
            .map(|(status, headers, body)| TestResponse {
                status,
                headers,
                declared_length: body.len(),
                body,
                expected_resume: None,
            })
            .collect(),
    )
}

#[derive(Clone)]
pub(crate) struct TestResponse {
    pub(crate) status: u16,
    pub(crate) headers: String,
    pub(crate) declared_length: usize,
    pub(crate) body: Vec<u8>,
    pub(crate) expected_resume: Option<usize>,
}

impl TestResponse {
    pub(crate) fn ena_file(bytes: &[u8], sent: usize) -> Self {
        Self {
            status: 200,
            headers: "ETag: \"ena-fixture\"\r\n".to_owned(),
            declared_length: bytes.len(),
            body: bytes[..sent].to_vec(),
            expected_resume: None,
        }
    }

    pub(crate) fn ena_resume(bytes: &[u8], offset: usize) -> Self {
        Self {
            status: 206,
            headers: format!(
                "ETag: \"ena-fixture\"\r\nContent-Range: bytes {offset}-{}/{}\r\n",
                bytes.len() - 1,
                bytes.len()
            ),
            declared_length: bytes.len() - offset,
            body: bytes[offset..].to_vec(),
            expected_resume: Some(offset),
        }
    }
}

pub(crate) fn serve_test_responses(
    responses: Vec<TestResponse>,
) -> (String, std::thread::JoinHandle<()>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}/reads", listener.local_addr().unwrap());
    let server = std::thread::spawn(move || {
        for response in responses {
            let (mut stream, _) = listener.accept().unwrap();
            stream
                .set_read_timeout(Some(std::time::Duration::from_secs(5)))
                .unwrap();
            stream
                .set_write_timeout(Some(std::time::Duration::from_secs(5)))
                .unwrap();
            let mut request = io::BufReader::new(stream.try_clone().unwrap());
            let mut received_headers = Vec::new();
            loop {
                let mut line = String::new();
                assert!(request.read_line(&mut line).unwrap() > 0);
                if line == "\r\n" {
                    break;
                }
                received_headers.push(line.to_ascii_lowercase());
            }
            if let Some(offset) = response.expected_resume {
                assert!(received_headers.contains(&format!("range: bytes={offset}-\r\n")));
                assert!(
                    received_headers
                        .iter()
                        .any(|header| header == "if-range: \"ena-fixture\"\r\n")
                );
                assert!(
                    received_headers
                        .iter()
                        .any(|header| header == "accept-encoding: identity\r\n")
                );
            }
            write!(
                stream,
                "HTTP/1.1 {} Test\r\nContent-Length: {}\r\n{}Connection: close\r\n\r\n",
                response.status, response.declared_length, response.headers
            )
            .unwrap();
            // Refusal or a malformed eager header can close the connection
            // before all bytes are sent; these fixtures intentionally allow it.
            let _ = stream.write_all(&response.body);
        }
    });
    (url, server)
}

#[test]
fn ena_resume_never_reads_bad_responses_after_exhausting_retries() {
    let bytes = b"original file bytes";
    let offset = 6;
    for defect in ["range", "etag", "full", "unsatisfiable"] {
        let mut resumed = TestResponse::ena_resume(bytes, offset);
        match defect {
            "range" => resumed.headers = resumed.headers.replace("bytes 6-", "bytes 7-"),
            "etag" => resumed.headers = resumed.headers.replace("ena-fixture", "different"),
            "full" => resumed.status = 200,
            _ => resumed.status = 416,
        }
        let mut responses = vec![TestResponse::ena_file(bytes, offset)];
        responses.extend(std::iter::repeat_n(resumed, usize::from(MAX_RETRIES)));
        let (url, server) = serve_test_responses(responses);
        let mut stats = EnaDownloadStats::default();
        let mut output = Vec::new();
        let mut reader = EnaDownload::open(&url, Some(bytes.len() as u64), &mut stats).unwrap();
        let error = reader.read_to_end(&mut output).unwrap_err();
        drop(reader);
        assert!(error.to_string().contains("ENA"), "{error}");
        assert_eq!(output, &bytes[..offset]);
        assert_eq!(
            serde_yaml_ng::to_value(&stats).unwrap()["retries"].as_u64(),
            Some(u64::from(MAX_RETRIES))
        );
        server.join().unwrap();
    }
}

#[test]
fn ena_initial_length_mismatch_exhausts_retries_before_delivering_bytes() {
    let short = TestResponse::ena_file(b"short copy", 10);
    let (url, server) = serve_test_responses(vec![short; usize::from(MAX_RETRIES) + 1]);
    let mut stats = EnaDownloadStats::default();
    let error = EnaDownload::open(&url, Some(50), &mut stats).err().unwrap();
    assert!(
        error
            .to_string()
            .contains("expected 50 bytes from fastq_bytes")
    );
    let stats = serde_yaml_ng::to_value(&stats).unwrap();
    assert_eq!(stats["retries"].as_u64(), Some(u64::from(MAX_RETRIES)));
    assert_eq!(stats["compressed_bytes_read"].as_u64(), Some(0));
    server.join().unwrap();
}

#[test]
fn ena_renews_retry_budget_after_sustained_progress() {
    let initial_offset = 6;
    let progress = RETRY_PROGRESS_BYTES as usize;
    let resumed_offset = initial_offset + progress;
    let bytes: Vec<_> = (0..resumed_offset + 37).map(|i| (i % 251) as u8).collect();
    let mut responses = vec![TestResponse::ena_file(&bytes, initial_offset)];
    let refusal = TestResponse {
        status: 503,
        headers: String::new(),
        declared_length: 0,
        body: Vec::new(),
        expected_resume: Some(initial_offset),
    };
    responses.extend(std::iter::repeat_n(refusal, usize::from(MAX_RETRIES - 1)));
    let mut partial = TestResponse::ena_resume(&bytes, initial_offset);
    partial.body.truncate(progress);
    responses.push(partial);
    responses.push(TestResponse::ena_resume(&bytes, resumed_offset));

    let (url, server) = serve_test_responses(responses);
    let mut stats = EnaDownloadStats::default();
    let mut downloaded = Vec::new();
    EnaDownload::open(&url, Some(bytes.len() as u64), &mut stats)
        .unwrap()
        .read_to_end(&mut downloaded)
        .unwrap();
    assert_eq!(downloaded, bytes);
    assert_eq!(
        serde_yaml_ng::to_value(&stats).unwrap()["retries"].as_u64(),
        Some(u64::from(MAX_RETRIES) + 1)
    );
    server.join().unwrap();
}

#[test]
fn ena_small_progress_between_drops_still_exhausts_retry_budget() {
    let bytes = b"repeatedly interrupted body";
    let mut responses = vec![TestResponse::ena_file(bytes, 1)];
    for offset in 1..=usize::from(MAX_RETRIES) {
        let mut partial = TestResponse::ena_resume(bytes, offset);
        partial.body.truncate(1);
        responses.push(partial);
    }

    let (url, server) = serve_test_responses(responses);
    let mut stats = EnaDownloadStats::default();
    let mut downloaded = Vec::new();
    assert!(
        EnaDownload::open(&url, Some(bytes.len() as u64), &mut stats)
            .unwrap()
            .read_to_end(&mut downloaded)
            .is_err()
    );
    assert_eq!(downloaded, bytes[..usize::from(MAX_RETRIES) + 1]);
    assert_eq!(
        serde_yaml_ng::to_value(&stats).unwrap()["retries"].as_u64(),
        Some(u64::from(MAX_RETRIES))
    );
    server.join().unwrap();
}

#[test]
fn automatic_gzip_preserves_members_maximum_headers_and_redirects() {
    let mut body = gzip(b"first\r\n", 65535, true);
    body.extend(gzip(b"second\n", 65535, false));
    let (url, server) = serve(vec![
        (
            302,
            "Location: /final\r\nContent-Encoding: gzip\r\n",
            gzip(b"ignored", 65535, true),
        ),
        (200, "Content-Encoding: x-gzip\r\n", body),
    ]);
    let mut reader = get(&url).unwrap();
    let mut actual = String::new();
    reader.read_to_string(&mut actual).unwrap();
    assert_eq!(actual, "first\r\nsecond\n");
    drop(reader);
    server.join().unwrap();
}

#[test]
fn http_status_and_late_gzip_errors_are_propagated() {
    let (url, server) = serve(vec![(
        404,
        "Content-Encoding: gzip\r\n",
        gzip(b"missing", 65535, true),
    )]);
    let error = get(&url).err().unwrap();
    server.join().unwrap();
    assert!(matches!(
        error.downcast_ref::<ureq::Error>(),
        Some(ureq::Error::Status(404, _))
    ));
    for too_long in [false, true] {
        let mut body = gzip(b"first\n", if too_long { 65536 } else { 65535 }, true);
        if !too_long {
            *body.last_mut().unwrap() ^= 1;
        }
        let (url, server) = serve(vec![(200, "Content-Encoding: gzip\r\n", body)]);
        let mut reader = get(&url).unwrap();
        assert!(io::copy(&mut reader, &mut io::sink()).is_err());
        drop(reader);
        server.join().unwrap();
    }
}

#[test]
fn http_content_decoding_preserves_application_gzip_and_its_buffer_budget() {
    let records = b"@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n";
    let body = gzip(&gzip(records, 65535, true), 65535, true);
    let (url, server) = serve(vec![(200, "Content-Encoding: gzip\r\n", body)]);
    let ledger = budget(2 << 20);
    let reader = get(&url).unwrap();
    assert_eq!(ledger.snapshot().reserved_memory_bytes, 0);
    let mut decoder = crate::codec::Decoder::new(reader, Some(&ledger)).unwrap();
    assert!(ledger.snapshot().reserved_memory_bytes > 0);
    let mut actual = Vec::new();
    decoder.read_to_end(&mut actual).unwrap();
    assert_eq!(actual, records);
    drop(decoder);
    server.join().unwrap();
    assert_eq!(ledger.snapshot().reserved_memory_bytes, 0);
}

#[test]
fn default_stream_closes_at_eof_without_extending_the_agents_pool_lifetime() {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let input = format!("http://{}/stream", listener.local_addr().unwrap());
    let (sent, received) = std::sync::mpsc::channel();
    let server = std::thread::spawn(move || {
        let (mut stream, _) = listener.accept().unwrap();
        stream
            .set_read_timeout(Some(std::time::Duration::from_secs(10)))
            .unwrap();
        stream
            .set_write_timeout(Some(std::time::Duration::from_secs(10)))
            .unwrap();
        let mut request = io::BufReader::new(stream.try_clone().unwrap());
        loop {
            let mut line = String::new();
            assert!(request.read_line(&mut line).unwrap() > 0);
            if line == "\r\n" {
                break;
            }
        }
        // Length exceeds the client's 8-KiB eager buffer. HTTP/1.1 without
        // Connection: close leaves a pool-return Weak in the live body stream.
        stream
            .write_all(b"HTTP/1.1 200 OK\r\nContent-Length: 32768\r\n\r\n")
            .unwrap();
        stream.write_all(&[b'x'; 32768]).unwrap();
        assert_eq!(stream.read(&mut [0u8; 1]).unwrap(), 0);
        sent.send(()).unwrap();
    });
    let mut reader = get(&input).unwrap();
    let mut body = Vec::new();
    reader.read_to_end(&mut body).unwrap();
    assert_eq!(body, [b'x'; 32768]);
    // A live body reader must not extend the shortcut Agent pool lifetime.
    received
        .recv_timeout(std::time::Duration::from_secs(10))
        .unwrap();
    drop(reader);
    server.join().unwrap();
}
