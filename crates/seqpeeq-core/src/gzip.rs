//! Unpacking gzipped input held in memory.

use std::io::Read;
use std::path::Path;

use flate2::read::MultiGzDecoder;

use crate::error::{Error, Result};
use crate::progress::Progress;

/// `bytes` unpacked, or `None` when they are not gzipped. Gzip is
/// recognised by its first two bytes, not by the file name; bgzip writes
/// many gzip members one after another, so all are read. `path` is used
/// only in error messages.
pub(crate) fn gunzip(bytes: &[u8], path: &Path, progress: &Progress) -> Result<Option<Vec<u8>>> {
    if !bytes.starts_with(&[0x1f, 0x8b]) {
        return Ok(None);
    }
    let mut decoder = MultiGzDecoder::new(bytes);
    let mut plain = Vec::new();
    let mut chunk = vec![0; 1 << 20];
    loop {
        if progress.is_cancelled() {
            return Err(Error::Cancelled);
        }
        let read = decoder.read(&mut chunk).map_err(|cause| Error::Io {
            path: path.to_path_buf(),
            cause,
        })?;
        if read == 0 {
            return Ok(Some(plain));
        }
        plain.extend_from_slice(&chunk[..read]);
    }
}
