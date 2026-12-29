use std::fmt;
use std::io;

pub type Result<T> = std::result::Result<T, Error>;

/// Why indexing or alignment could not be carried out.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    /// Reading or writing failed. `context` says which file or stream, and what was attempted.
    Io { context: String, source: io::Error },
    /// The index files are missing pieces, damaged, or do not belong together.
    InvalidIndex(String),
    /// The reference FASTA cannot be indexed.
    InvalidReference(String),
    /// Reads are malformed, or the two mate files do not match.
    InvalidReads(String),
    /// An option value is out of range.
    InvalidOption(String),
}

impl Error {
    pub(crate) fn io(context: impl Into<String>, source: io::Error) -> Self {
        Self::Io {
            context: context.into(),
            source,
        }
    }
}

/// Allocate room for `len` values that depend on the size of the reference.
///
/// Being refused gigabytes is an error like others, and no reason to abort the process. Small
/// allocations still abort, as usual in Rust.
pub(crate) fn try_vec<T>(len: usize) -> io::Result<Vec<T>> {
    let mut values = Vec::new();
    values.try_reserve_exact(len).map_err(|_| {
        let megabytes = len as f64 * std::mem::size_of::<T>() as f64 / 1e6;
        io::Error::new(
            io::ErrorKind::OutOfMemory,
            format!("cannot allocate {megabytes:.0} MB of memory"),
        )
    })?;
    Ok(values)
}

/// [`try_vec`] filled with `len` times `value`.
pub(crate) fn try_filled_vec<T: Clone>(value: T, len: usize) -> io::Result<Vec<T>> {
    let mut values = try_vec(len)?;
    values.resize(len, value);
    Ok(values)
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io { context, source } => write!(f, "{context}: {source}"),
            Self::InvalidIndex(msg) => write!(f, "invalid index: {msg}"),
            Self::InvalidReference(msg) => write!(f, "invalid reference: {msg}"),
            Self::InvalidReads(msg) => write!(f, "invalid reads: {msg}"),
            Self::InvalidOption(msg) => write!(f, "invalid option: {msg}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}
