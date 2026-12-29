//! Opening of sequence files: plain or gzip, from a path, stdin or a URL.

use crate::error::{Error, Result};
use flate2::bufread::GzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Chain, Cursor, Read};

/// Upstream reads through zlib with a buffer of this order (`gzbuffer`-less `gzread`, 16 KiB).
const BUFFER_SIZE: usize = 64 << 10;

pub(crate) type InputReader = Box<dyn BufRead + Send>;

/// An input from which nothing has been read yet.
pub(crate) struct RawInput {
    path: String,
    /// `None` for a named pipe or a URL that is not open yet.
    raw: Option<Box<dyn Read + Send>>,
}

impl RawInput {
    /// Open the input if that is still to be done. For a named pipe, this waits for the program at
    /// the other end.
    pub(crate) fn open(&mut self) -> Result<()> {
        if self.raw.is_none() {
            let raw = if is_url(&self.path) {
                open_url(&self.path)
            } else {
                File::open(&self.path).map(|file| Box::new(file) as Box<dyn Read + Send>)
            };
            let raw =
                raw.map_err(|e| Error::io(format!("fail to open file `{}`", self.path), e))?;
            self.raw = Some(raw);
        }
        Ok(())
    }

    /// Read the first bytes and decompress if needed.
    pub(crate) fn decompress(mut self) -> Result<InputReader> {
        self.open()?;
        let raw = self.raw.expect("open input");
        decompress(raw).map_err(|e| Error::io(format!("fail to open file `{}`", self.path), e))
    }
}

fn is_url(path: &str) -> bool {
    path.starts_with("http://") || path.starts_with("https://")
}

#[cfg(unix)]
fn is_pipe(path: &str) -> bool {
    std::fs::metadata(path)
        .is_ok_and(|meta| std::os::unix::fs::FileTypeExt::is_fifo(&meta.file_type()))
}

#[cfg(not(unix))]
fn is_pipe(_path: &str) -> bool {
    false
}

/// An output must not be one of the files that are still to be read.
///
/// Upstream empties such a file.
pub(crate) fn check_output(output: &str, inputs: &[&str]) -> Result<()> {
    let regular_file = |path: &str| std::fs::canonicalize(path).ok().filter(|p| p.is_file());
    if let Some(file) = regular_file(output) {
        for input in inputs {
            if regular_file(input).as_ref() == Some(&file) {
                return Err(Error::InvalidOption(format!(
                    "writing to `{output}` would destroy the input `{input}`"
                )));
            }
        }
    }
    Ok(())
}

/// Open `path` and decompress if needed.
pub(crate) fn open(path: &str) -> Result<InputReader> {
    open_raw(path)?.decompress()
}

/// Open `path`, which may also be `-` for stdin or an http(s) URL.
///
/// Named pipes are not opened yet, since that and the first read can take as long as the program
/// at the other end likes. Neither are URLs, as a server may not wait for the first read.
/// Two inputs must both be open before the first is read: the program may wait for that before it
/// writes.
pub(crate) fn open_raw(path: &str) -> Result<RawInput> {
    let fail = |e| Error::io(format!("fail to open file `{path}`"), e);
    let raw: Option<Box<dyn Read + Send>> = if path == "-"
        // To open a named pipe again would wait for a writer, who may have finished.
        || matches!(path, "/dev/stdin" | "/dev/fd/0" | "/proc/self/fd/0") && is_pipe(path)
    {
        Some(Box::new(io::stdin()))
    } else if path.trim_start().starts_with('<') {
        // Upstream passes these to the shell.
        return Err(fail(io::Error::new(
            io::ErrorKind::Unsupported,
            "shell commands are not supported; pipe the output to stdin and use '-'",
        )));
    } else if is_url(path) {
        if cfg!(not(feature = "remote")) {
            open_url(path).map_err(fail)?;
        }
        None
    } else if path.starts_with("ftp://") {
        return Err(fail(io::Error::new(
            io::ErrorKind::Unsupported,
            "ftp:// is not supported",
        )));
    } else {
        if is_pipe(path) {
            None
        } else {
            let file = File::open(path).map_err(fail)?;
            if file.metadata().map_err(fail)?.is_dir() {
                return Err(fail(io::Error::other("is a directory")));
            }
            Some(Box::new(file))
        }
    };
    Ok(RawInput {
        path: path.to_string(),
        raw,
    })
}

/// Wrap `raw` so that gzip data is decompressed, as recognised by the magic bytes.
///
/// `raw` is read only once and in order, so pipes work.
pub(crate) fn decompress<'a, R: Read + Send + 'a>(
    raw: R,
) -> io::Result<Box<dyn BufRead + Send + 'a>> {
    let (gzip, raw) = read_magic(BufReader::with_capacity(BUFFER_SIZE, raw))?;
    Ok(if gzip {
        Box::new(BufReader::with_capacity(BUFFER_SIZE, GzReader::new(raw)))
    } else {
        Box::new(raw)
    })
}

/// Reads all members of a gzip file.
///
/// Like zlib's `gzread`, but unlike `MultiGzDecoder`, this ignores padding or other trailing data
/// after the last member. A truncated or damaged member is an error.
struct GzReader<R> {
    member: Option<GzDecoder<Source<R>>>,
}

type Source<R> = Chain<Cursor<Vec<u8>>, BufReader<R>>;

/// Look at the first two bytes. The result starts with them again.
fn read_magic<R: Read>(mut raw: BufReader<R>) -> io::Result<(bool, Source<R>)> {
    let mut magic = Vec::with_capacity(2);
    // A pipe may well deliver a single byte at first.
    raw.by_ref().take(2).read_to_end(&mut magic)?;
    let gzip = magic == [0x1f, 0x8b];
    Ok((gzip, Cursor::new(magic).chain(raw)))
}

impl<R: Read> GzReader<R> {
    fn new(raw: Source<R>) -> Self {
        Self {
            member: Some(GzDecoder::new(raw)),
        }
    }
}

impl<R: Read> Read for GzReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        while let Some(member) = &mut self.member {
            let n = member.read(buf)?;
            if n > 0 {
                return Ok(n);
            }
            let Some(member) = self.member.take() else {
                break;
            };
            let (_, raw) = member.into_inner().into_inner();
            let (gzip, raw) = read_magic(raw)?;
            if gzip {
                self.member = Some(GzDecoder::new(raw));
            }
        }
        Ok(0)
    }
}

#[cfg(feature = "remote")]
fn open_url(url: &str) -> io::Result<Box<dyn Read + Send>> {
    use std::time::Duration;
    // There is no limit on the whole transfer, since reads arrive at the pace of the alignment.
    let agent: ureq::Agent = ureq::Agent::config_builder()
        .timeout_connect(Some(Duration::from_secs(30)))
        .timeout_recv_response(Some(Duration::from_secs(60)))
        .build()
        .into();
    let response = agent
        .get(url)
        .header("User-Agent", "bwa-mem2-rs")
        .call()
        .map_err(io::Error::other)?;
    Ok(Box::new(response.into_body().into_reader()))
}

#[cfg(not(feature = "remote"))]
fn open_url(_url: &str) -> io::Result<Box<dyn Read + Send>> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "URLs need the `remote` feature",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    /// Returns at most one byte per call, like a slow pipe.
    struct Trickle(Cursor<Vec<u8>>);

    impl Read for Trickle {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = buf.len().min(1);
            self.0.read(&mut buf[..n])
        }
    }

    fn gzip(data: &[u8]) -> Vec<u8> {
        let mut enc = GzEncoder::new(Vec::new(), Compression::default());
        enc.write_all(data).unwrap();
        enc.finish().unwrap()
    }

    fn read_all(data: Vec<u8>) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        decompress(Trickle(Cursor::new(data)))?.read_to_end(&mut out)?;
        Ok(out)
    }

    #[test]
    fn plain_and_gzip_are_told_apart_on_slow_pipes() {
        for text in [&b""[..], b"@", b"@r\nACGT\n"] {
            assert_eq!(read_all(text.to_vec()).unwrap(), text);
            assert_eq!(read_all(gzip(text)).unwrap(), text);
        }
    }

    #[test]
    fn gzip_members_are_joined_and_trailing_data_is_ignored() {
        let two = [gzip(b"first,"), gzip(b"second")].concat();
        assert_eq!(read_all(two.clone()).unwrap(), b"first,second");
        for tail in [&[0_u8; 512][..], b"garbage", b"\x1f"] {
            assert_eq!(read_all([&two, tail].concat()).unwrap(), b"first,second");
        }
    }

    #[test]
    fn damaged_gzip_is_an_error() {
        let whole = gzip(&[b'A'; 1000]);
        for len in 2..whole.len() {
            assert!(read_all(whole[..len].to_vec()).is_err(), "{len} bytes");
        }
        let mut bad_crc = whole.clone();
        let at = whole.len() - 8;
        bad_crc[at] ^= 1;
        assert!(read_all(bad_crc).is_err());
    }

    #[test]
    fn shell_commands_and_missing_files_are_errors() {
        for path in [
            "< cat reads.fq",
            "ftp://localhost/reads.fq",
            "/nonexistent/reads.fq",
            env!("CARGO_MANIFEST_DIR"),
        ] {
            assert!(open_raw(path).is_err(), "{path}");
        }
    }

    #[cfg(feature = "remote")]
    #[test]
    fn http_urls_are_read_and_failures_reported() {
        let serve = |response: Vec<u8>| {
            let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
            let url = format!("http://{}/reads.fq", listener.local_addr().unwrap());
            let server = std::thread::spawn(move || {
                let (mut stream, _) = listener.accept().unwrap();
                let _ = stream.read(&mut [0; 1024]);
                let _ = stream.write_all(&response);
            });
            let mut text = Vec::new();
            let result = open(&url)
                .and_then(|mut r| r.read_to_end(&mut text).map_err(|e| Error::io("read", e)));
            server.join().unwrap();
            result.map(|_| text)
        };
        let head = |len: usize| format!("HTTP/1.0 200 OK\r\nContent-Length: {len}\r\n\r\n");
        let body = gzip(b"@r\nACGT\n");
        let ok = [head(body.len()).as_bytes(), &body].concat();
        assert_eq!(serve(ok).unwrap(), b"@r\nACGT\n");
        // The connection breaks early.
        assert!(serve([head(100).as_bytes(), b"@r\nACGT\n"].concat()).is_err());
        assert!(serve(b"HTTP/1.0 404 Not Found\r\nContent-Length: 0\r\n\r\n".to_vec()).is_err());
    }
}
