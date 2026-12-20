pub fn reverse_sequence(sequence: &str) -> String {
    sequence.chars().rev().collect()
}

pub fn complement_sequence(sequence: &str) -> String {
    seqspec::utils::complement_seq(sequence)
}

pub fn reverse_complement_sequence(sequence: &str) -> String {
    reverse_sequence(&complement_sequence(sequence))
}

pub fn is_concrete_dna(sequence: &str) -> bool {
    !sequence.is_empty()
        && sequence
            .bytes()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
}

pub fn project_library_sequence(
    sequence: &str,
    projected_len: usize,
    negative_strand: bool,
) -> Option<String> {
    project_library_slice(sequence, 0, projected_len, negative_strand)
}

// The offset counts from the sequenced end; the returned slice is still
// in the library orientation until the caller applies the strand.
pub(crate) fn project_library_slice(
    sequence: &str,
    offset: usize,
    projected_len: usize,
    negative_strand: bool,
) -> Option<String> {
    let end = offset.checked_add(projected_len)?;
    if end > sequence.len() {
        return None;
    }

    let start = if negative_strand {
        sequence.len() - end
    } else {
        offset
    };
    sequence
        .get(start..start + projected_len)
        .map(str::to_ascii_uppercase)
}

pub fn project_sequence_to_read(
    sequence: &str,
    projected_len: usize,
    negative_strand: bool,
) -> Option<String> {
    project_read_slice(sequence, 0, projected_len, negative_strand)
}

pub(crate) fn project_read_slice(
    sequence: &str,
    offset: usize,
    projected_len: usize,
    negative_strand: bool,
) -> Option<String> {
    let projected = project_library_slice(sequence, offset, projected_len, negative_strand)?;
    if negative_strand {
        Some(reverse_complement_sequence(&projected))
    } else {
        Some(projected)
    }
}

pub fn find_all_exact_hits(sequence: &str, pattern: &str) -> Vec<usize> {
    if pattern.is_empty() || pattern.len() > sequence.len() {
        return Vec::new();
    }

    let mut hits = Vec::new();
    let mut start = 0usize;

    while start + pattern.len() <= sequence.len() {
        let window = &sequence[start..];
        let Some(offset) = window.find(pattern) else {
            break;
        };
        let position = start + offset;
        hits.push(position);
        start = position + 1;
    }

    hits
}

pub fn closest_offset(offsets: &[i64]) -> Option<i64> {
    offsets
        .iter()
        .copied()
        .min_by_key(|offset| (offset.unsigned_abs(), *offset))
}

pub fn format_signed_offset(offset: i64) -> String {
    if offset >= 0 {
        format!("+{offset}")
    } else {
        offset.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_reverse_complement_sequence() {
        assert_eq!(reverse_complement_sequence("ATGC"), "GCAT");
    }

    #[test]
    fn test_find_all_exact_hits_returns_overlapping_hits() {
        let hits = find_all_exact_hits("AAAA", "AA");
        assert_eq!(hits, vec![0, 1, 2]);
    }

    #[test]
    fn test_closest_offset_prefers_zero_then_the_earlier_equal_distance_hit() {
        assert_eq!(closest_offset(&[-1, 0, 2]), Some(0));
        assert_eq!(closest_offset(&[-2, 2]), Some(-2));
        assert_eq!(closest_offset(&[3, -1]), Some(-1));
        assert_eq!(closest_offset(&[]), None);
    }

    #[test]
    fn test_concrete_dna_requires_nonempty_acgt_sequence() {
        assert!(is_concrete_dna("ACGTacgt"));
        assert!(!is_concrete_dna("ACNT"));
        assert!(!is_concrete_dna(""));
    }

    #[test]
    fn test_project_sequence_uses_prefix_on_positive_strand() {
        assert_eq!(
            project_sequence_to_read("AAGT", 2, false),
            Some("AA".to_string())
        );
    }

    #[test]
    fn test_project_sequence_reverse_complements_suffix_on_negative_strand() {
        assert_eq!(
            project_sequence_to_read("AAGT", 2, true),
            Some("AC".to_string())
        );
        assert_eq!(
            project_sequence_to_read("AAGT", 4, true),
            Some("ACTT".to_string())
        );
    }
}
