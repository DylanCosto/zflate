//! SSSE3 match copying for the x86-64 fast loop.

use super::FAST_COPY_SLACK;

/// Copies in 16-byte chunks, repeating short periods with one shuffle.
///
/// # Safety
///
/// Requires SSSE3, `offset > 0`, `length >= 3` and initialized readable
/// and writable output from `dst - offset` to `dst + length + FAST_COPY_SLACK`.
#[inline(always)]
pub(super) unsafe fn copy_vectors(mut dst: *mut u8, offset: usize, length: usize) {
    use std::arch::x86_64::{_mm_loadu_si128, _mm_shuffle_epi8, _mm_storeu_si128};
    const MASKS: [[u8; 16]; 16] = {
        let mut masks = [[0; 16]; 16];
        let mut offset = 1;
        while offset < 16 {
            let mut j = 0;
            while j < 16 {
                masks[offset][j] = (j % offset) as u8;
                j += 1;
            }
            offset += 1;
        }
        masks
    };
    const STEPS: [usize; 16] = {
        let mut steps = [0; 16];
        let mut period = 1;
        while period < 16 {
            steps[period] = (16 / period) * period;
            period += 1;
        }
        steps
    };
    const _: () = assert!(FAST_COPY_SLACK >= 63);

    // SAFETY: the caller supplies the feature and the initialized output
    // slice from dst-offset to dst+length+FAST_COPY_SLACK. Each iteration starts
    // before end and writes at most 64 bytes. For offset >= 16 each source
    // vector was completely produced by earlier stores. For smaller offsets
    // the shuffle only uses the first offset bytes of the initial load.
    unsafe {
        let end = dst.add(length);
        let mut src = dst.sub(offset);
        if offset >= 16 {
            loop {
                for i in 0..4 {
                    let block = _mm_loadu_si128(src.add(i * 16).cast());
                    _mm_storeu_si128(dst.add(i * 16).cast(), block);
                }
                dst = dst.add(64);
                src = src.add(64);
                if dst >= end {
                    break;
                }
            }
        } else {
            let mask = _mm_loadu_si128(MASKS[offset].as_ptr().cast());
            let bytes = _mm_shuffle_epi8(_mm_loadu_si128(src.cast()), mask);
            // Advance by the largest multiple of the period no larger
            // than 16, so overlaps agree even for offsets such as 3 or 7.
            let step = STEPS[offset];
            loop {
                _mm_storeu_si128(dst.cast(), bytes);
                _mm_storeu_si128(dst.add(step).cast(), bytes);
                dst = dst.add(step * 2);
                if dst >= end {
                    break;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn copies_every_match_length_and_short_period() {
        if cfg!(feature = "force-portable") || !is_x86_feature_detected!("ssse3") {
            return;
        }
        for offset in (1..=80).chain([255, 32768]) {
            let mut data: Vec<u8> = (0..offset).map(|i| (i * 149 + i / 7) as u8).collect();
            let prefix = data.clone();
            for length in 3..=258 {
                let end = offset + length;
                data.resize(end + FAST_COPY_SLACK + 1, 0x9d);
                data[offset..].fill(0x9d);
                // SAFETY: SSSE3 was detected. The prefix supplies offset
                // bytes and the destination has the required slack.
                unsafe { copy_vectors(data.as_mut_ptr().add(offset), offset, length) };
                assert_eq!(data[..offset], prefix);
                assert!(
                    data[offset..end]
                        .iter()
                        .zip(prefix.iter().cycle())
                        .all(|(a, b)| a == b),
                    "offset {offset}, length {length}"
                );
                assert_eq!(data[end + FAST_COPY_SLACK], 0x9d);
            }
        }
    }
}
