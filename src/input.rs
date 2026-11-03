use flate2::read::MultiGzDecoder;
use std::io::{self, Cursor, Read};

/// Detect gzip by content, even when a stream supplies one prefix byte at a time.
pub(crate) fn decompress<'a>(mut reader: impl Read + 'a) -> io::Result<Box<dyn Read + 'a>> {
    let mut prefix = Vec::with_capacity(2);
    reader.by_ref().take(2).read_to_end(&mut prefix)?;
    let compressed = prefix == [0x1f, 0x8b];
    let reader = Cursor::new(prefix).chain(reader);
    if compressed {
        Ok(Box::new(MultiGzDecoder::new(reader)))
    } else {
        Ok(Box::new(reader))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    struct OneByte<R>(R);

    impl<R: Read> Read for OneByte<R> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let count = buf.len().min(1);
            self.0.read(&mut buf[..count])
        }
    }

    #[test]
    fn short_reads_preserve_plain_and_concatenated_gzip_inputs() {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"ACGT\n").unwrap();
        let member = encoder.finish().unwrap();
        for (bytes, expected) in [
            (Vec::new(), ""),
            (b"A".to_vec(), "A"),
            (b"ACGT\n".to_vec(), "ACGT\n"),
            ([member.clone(), member].concat(), "ACGT\nACGT\n"),
        ] {
            let mut decoded = String::new();
            decompress(OneByte(Cursor::new(bytes)))
                .unwrap()
                .read_to_string(&mut decoded)
                .unwrap();
            assert_eq!(decoded, expected);
        }
    }
}
