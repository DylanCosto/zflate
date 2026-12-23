//! Whether an input looks like part of a BCF or VCF file, which have a parser of their own at level 1.
//!
//! The [one for reads](super::fast) looks for matches of seven bytes and puts half of the
//! positions in its table. On variants that costs up to 15% in size against libdeflate's level 1,
//! for a gain in speed that shrinks to nothing on large cohorts. How well an input compresses does not tell
//! them from Illumina's reads, for which the same trade is a good one, so this looks for the
//! formats, in a sample of the bytes. It is a guess: a wrong one costs size or speed only.
//!
//! The answer depends on the input alone, not on the CPU or on earlier inputs.

/// The sample: this many pieces, evenly spaced, of [`PIECE`] bytes. With half as many, 3% of a
/// single-sample BCF's blocks were missed; more cost time that long reads do not have.
const PIECES: usize = 256;
const PIECE: usize = 8;
const ROUNDS: usize = PIECES / 16;
/// The binary bytes in a sample that rule out text, and the bases that show BAM.
const MIN_BINARY: usize = 21;
const MIN_BASES: usize = 9;

/// The bytes counted, by the 8-bit field of [`CLASSES`]' entries that counts them.
///
/// Not in printable text: control characters, and 127 and up.
const BINARY: usize = 0;
/// What separates fields in VCF: tabs and `;=|:/`.
const SEPARATOR: usize = 1;
/// Pairs of bases in BAM's four bits each: T with C, G or T. BCF hardly has these bytes, and
/// the other pairs are text, BCF's types or small numbers.
const BASES: usize = 2;
const ZERO: usize = 3;
const ONE: usize = 4;
/// BCF's genotypes for a site's first two alleles: 2 and 4, or 3 and 5 if phased.
const GENOTYPE: usize = 5;
/// Of the numbers in methylation's `MM` tags. BCF has lists in binary.
const COMMA: usize = 6;
const NUM_CLASSES: usize = 7;

static CLASSES: [u64; 256] = {
    let mut classes = [0; 256];
    let mut i = 0;
    while i < 256 {
        let byte = i as u8;
        let is = [
            !matches!(byte, b' '..=b'~' | b'\t' | b'\n'),
            matches!(byte, b'\t' | b';' | b'=' | b'|' | b':' | b'/'),
            matches!(byte, 0x82 | 0x84 | 0x88),
            byte == 0,
            byte == 1,
            matches!(byte, 2..=5),
            byte == b',',
        ];
        let mut class = 0;
        while class < NUM_CLASSES {
            classes[i] |= (is[class] as u64) << (8 * class);
            class += 1;
        }
        i += 1;
    }
    classes
};

/// Whether `data` looks like BCF or VCF.
///
/// It takes about 0.5% to 1% of the fast parser's time on BAM, and 2% to 3.5% on variants.
#[inline(never)]
pub(super) fn look_like_variants(data: &[u8]) -> bool {
    let pieces = (data.len() / PIECE).min(PIECES);
    if pieces == 0 {
        return false;
    }
    let stride = data.len() / pieces;
    let mut counts = [0; NUM_CLASSES];
    // The limits are for a whole sample, of 2,048 bytes.
    let at_least = |count: usize, limit: usize| count * PIECES >= limit * pieces;
    // Take every 16th piece, then those after them, and so on: each round is spread over the
    // input.
    for first in 0..pieces.min(ROUNDS) {
        // At most 16 pieces, so that no field exceeds 128.
        let mut sum = 0;
        for i in (first..pieces).step_by(ROUNDS) {
            let piece: &[u8; PIECE] = data[i * stride..].first_chunk().expect("a whole piece");
            for &byte in piece {
                sum += CLASSES[usize::from(byte)];
            }
        }
        for (count, n) in counts.iter_mut().zip(sum.to_le_bytes()) {
            *count += usize::from(n);
        }
        // More rounds would not change the answer. Most blocks of BAM end here after a few,
        // which matters: the pieces are in cache lines that are not loaded yet.
        if at_least(counts[BINARY], MIN_BINARY) && at_least(counts[BASES], MIN_BASES) {
            return false;
        }
    }
    if !at_least(counts[BINARY], MIN_BINARY) {
        // VCF, or another text with as many separators, such as SAM. Long runs of bases in a
        // structural variant are not: there the fast parser's output is smaller.
        return at_least(counts[SEPARATOR], 20);
    }
    if at_least(counts[COMMA], 245) {
        return false;
    }
    if at_least(counts[GENOTYPE], 1740) {
        // A large cohort, where nearly all bytes are genotypes, or the qualities of a poor
        // Nanopore read. A genotype's lowest bit says whether it is phased, which is mostly the
        // same for all people at a site: so is that of every second byte. In qualities it differs
        // half of the time.
        let differ: u32 = (0..pieces)
            .map(|i| {
                let piece = data[i * stride..].first_chunk().expect("a whole piece");
                let piece = u64::from_le_bytes(*piece);
                ((piece ^ piece >> 16) & 0x0000_0101_0101_0101).count_ones()
            })
            .sum();
        return differ as usize * 4 < pieces * (PIECE - 2);
    }
    // A record's fixed fields are half zeros. That leaves BAM's names, qualities and tags, where
    // no bases are near. Of the tags, methylation's probabilities have zeros, but about as many
    // ones; the basecaller's moves are zeros and some ones with little else, while BCF has the
    // types and lengths of its values, and small numbers.
    let others = counts[BINARY] - counts[ZERO] - counts[ONE];
    at_least(counts[ZERO].saturating_sub(2 * counts[ONE]), 16) && 3 * others >= 2 * counts[ZERO]
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);

    impl Rng {
        fn below(&mut self, n: u64) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0 % n
        }
    }

    /// Records from `record` until they fill a block, cut at both ends.
    fn block(mut record: impl FnMut(&mut Rng, &mut Vec<u8>)) -> Vec<u8> {
        let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
        let mut data = Vec::new();
        while data.len() < 70_000 {
            record(&mut rng, &mut data);
        }
        data[1000..66_000].to_vec()
    }

    /// A BCF record's fixed fields, a site's identifier and alleles, and the genotypes of
    /// `samples` people, two bytes each, of the alleles `gt` picks.
    fn bcf(samples: usize, gt: fn(&mut Rng) -> u8) -> Vec<u8> {
        block(|rng, out| {
            for field in [60, 2 * samples as u32 + 4, 3, rng.below(1 << 27) as u32, 1] {
                out.extend(field.to_le_bytes());
            }
            out.extend((rng.below(100) as f32).to_le_bytes());
            out.extend([2, 0, 2, 0]);
            out.extend((1 << 24 | samples as u32).to_le_bytes());
            out.extend(b"\x07\x17A\x17G\x11\x00\x11\x01\x15");
            out.extend((rng.below(1000) as f32 / 1000.0).to_le_bytes());
            out.extend([0x11, 0x02, 0x12]);
            out.extend((rng.below(5000) as u16).to_le_bytes());
            out.extend([0x11, 0x03, 0x21]);
            out.extend((0..2 * samples).map(|_| gt(rng)));
        })
    }

    /// A BAM record of a read of `len` bases, with qualities from `quality` and then `tag`.
    fn bam(len: usize, quality: fn(&mut Rng) -> u8, tag: fn(&mut Rng) -> u8) -> Vec<u8> {
        block(|rng, out| {
            for field in [2 * len as u32, 3, rng.below(1 << 27) as u32, 0x1249_3C10, 1] {
                out.extend(field.to_le_bytes());
            }
            out.extend((len as u32).to_le_bytes());
            out.extend([0xff; 8]);
            out.extend([0; 4]);
            out.extend(format!("read/{}\0", rng.below(1 << 40)).bytes());
            out.extend((0..len / 2).map(|_| 1 << rng.below(4) << 4 | 1 << rng.below(4)));
            out.extend((0..len).map(|_| quality(rng)));
            out.extend((0..len).map(|_| tag(rng)));
        })
    }

    #[test]
    fn variants_are_found() {
        let phased = |rng: &mut Rng| 3 + 2 * u8::from(rng.below(30) == 0);
        let unphased = |rng: &mut Rng| 2 + 2 * u8::from(rng.below(10) == 0);
        let half_missing = |rng: &mut Rng| [0, 2, 4, 2][rng.below(4) as usize];
        for samples in [1, 8, 100, 2500, 100_000] {
            assert!(look_like_variants(&bcf(samples, phased)), "{samples}");
            assert!(look_like_variants(&bcf(samples, unphased)), "{samples}");
        }
        for samples in [1, 8, 100, 2500] {
            assert!(look_like_variants(&bcf(samples, half_missing)), "{samples}");
        }
        let vcf = block(|rng, out| {
            let (pos, af) = (rng.below(1 << 27), rng.below(1000));
            out.extend(
                format!("chr7\t{pos}\t.\tC\tT\t50\tPASS\tDP=30;AF=0.{af}\tGT\t0/1\n").bytes(),
            );
        });
        assert!(look_like_variants(&vcf));
        assert!(look_like_variants(&vcf[..100]));
    }

    #[test]
    fn reads_are_not_variants() {
        let binned = |rng: &mut Rng| [2, 11, 25, 37][rng.below(4) as usize];
        let nanopore = |rng: &mut Rng| (2 + rng.below(20) + rng.below(20)) as u8;
        let moves = |rng: &mut Rng| u8::from(rng.below(15) == 0);
        // Mostly near zero.
        let methylation = |rng: &mut Rng| (rng.below(256) * rng.below(256) / 512) as u8;
        for len in [150, 15_000] {
            assert!(!look_like_variants(&bam(len, binned, binned)), "{len}");
            assert!(!look_like_variants(&bam(len, nanopore, nanopore)), "{len}");
        }
        // Blocks from the middle of a long read's qualities or tags.
        let poor = |rng: &mut Rng| [2, 3, 3, 3, 4, 4, 4, 5][rng.below(8) as usize];
        let of = |byte: fn(&mut Rng) -> u8| block(|rng, out| out.push(byte(rng)));
        for data in [
            of(binned),
            of(nanopore),
            of(poor),
            of(moves),
            of(methylation),
        ] {
            assert!(!look_like_variants(&data));
        }
        // Methylation's two tags.
        assert!(!look_like_variants(&block(|rng, out| {
            out.extend((0..3000).flat_map(|_| [b',', b'0' + rng.below(3) as u8]));
            out.extend((0..3000).map(|_| methylation(rng) / 4 * (rng.below(2) as u8)));
        })));
        assert!(!look_like_variants(&block(|rng, out| {
            out.push(b"ACGT"[rng.below(4) as usize]);
        })));
    }

    /// Any length is sampled within bounds, and the sample is all of a short input.
    #[test]
    fn every_length() {
        let data = bcf(1, |_| 2);
        for len in (0..5000).chain(65_500..=data.len().min(65_535)) {
            look_like_variants(&data[..len]);
        }
        for len in 0..8 {
            assert!(!look_like_variants(&b"\t\t\t\t\t\t\t\t"[..len]));
        }
        assert!(look_like_variants(b"\t\t\t\t\t\t\t\t"));
    }
}
