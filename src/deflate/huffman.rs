//! Length-limited canonical Huffman codes, built as libdeflate builds them (after 7-Zip's
//! `HuffEnc.c`): sort the symbols by frequency, build only the tree's inner nodes, in place,
//! from the sorted leaves, read off how many codewords each length gets, clamping depths to
//! the limit, and hand out canonical codewords in symbol order.

use super::tables::NUM_LITLEN_SYMS;

/// Each working entry holds a symbol in its low bits and a frequency, or later a parent index
/// or a depth, above them.
const NUM_SYMBOL_BITS: u32 = 10;
const SYMBOL_MASK: u32 = (1 << NUM_SYMBOL_BITS) - 1;
const FREQ_MASK: u32 = !SYMBOL_MASK;
/// The frequencies of a code may add up to this much at most.
pub(super) const MAX_FREQ: u32 = (1 << (32 - NUM_SYMBOL_BITS)) - 1;

/// Builds a canonical Huffman code for symbols with the frequencies `freqs`, whose codewords
/// are at most `max_len` bits, into `lens` and `codewords` (bit-reversed, as DEFLATE writes
/// them). Unused symbols get length 0. A code always has at least two codewords, as other
/// compressors' do and some decoders require: with fewer symbols in use, symbols 0 and 1 (or
/// the used one) get 1-bit codewords.
pub(super) fn make_code(max_len: u32, freqs: &[u32], lens: &mut [u8], codewords: &mut [u32]) {
    let num_syms = freqs.len();
    assert!(
        (2..=NUM_LITLEN_SYMS).contains(&num_syms)
            && lens.len() == num_syms
            && codewords.len() == num_syms
            && (1..=15).contains(&max_len),
        "{num_syms} symbols, {max_len}-bit codewords"
    );
    debug_assert!(freqs.iter().map(|&f| u64::from(f)).sum::<u64>() <= u64::from(MAX_FREQ));
    // The working array shares the codewords' storage, as in libdeflate.
    let a = codewords;
    let num_used = sort_symbols(freqs, lens, a);
    if num_used < 2 {
        let sym = if num_used == 1 { a[0] & SYMBOL_MASK } else { 0 };
        let other = if sym == 0 { 1 } else { sym as usize };
        a[0] = 0;
        lens[0] = 1;
        a[other] = 1;
        lens[other] = 1;
        return;
    }
    build_tree(&mut a[..num_used]);
    let mut len_counts = [0u32; 16];
    compute_length_counts(&mut a[..num_used - 1], &mut len_counts, max_len);
    gen_codewords(a, lens, &len_counts, max_len, num_used);
}

/// As [`make_code`], but faster, and the code is only close to the best one: the codewords'
/// lengths come from the frequencies' logarithms, with no sort and no tree. On BAM data the
/// output grows by less than 0.1%; where two or three symbols take most of the total, it can be
/// 10%. `N` is a multiple of 16.
///
/// Rounding every symbol's ideal length up leaves codewords unused. Moving the point where
/// lengths round, by as much as still fits, uses most of them; doing that again for only the
/// symbols whose next shorter codeword fits in the rest, most of those; and the last ones go to
/// whichever symbols they fit.
///
/// All of it is in vectors, over used and unused symbols alike: a codeword of `len` bits takes up
/// 2^-`len` of a code, as a float just the ideal share with its fraction cleared.
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
#[inline(always)]
pub(super) fn make_quick_code<const N: usize>(
    max_len: u32,
    freqs: &[u32; N],
    lens: &mut [u8; N],
    codewords: &mut [u32; N],
) {
    const { assert!(N.is_multiple_of(16) && N <= NUM_LITLEN_SYMS) };
    let total = freqs.iter().sum::<u32>();
    let num_used = freqs.iter().map(|&f| u32::from(f != 0)).sum::<u32>();
    if num_used < 3 {
        return make_code(max_len, freqs, lens, codewords);
    }
    // The shares, and the least a codeword takes up: 0 for unused symbols. The frequencies are
    // small; the conversion from `i32` is the one vectors have.
    let scale = 1.0 / total as i32 as f32;
    let shortest = f32::from_bits((127 - max_len) << 23);
    let (mut shares, mut floors) = ([0u32; N], [0f32; N]);
    for ((share, floor), &freq) in shares.iter_mut().zip(&mut floors).zip(freqs) {
        *share = (freq as i32 as f32 * scale).to_bits();
        *floor = if freq == 0 { 0.0 } else { shortest };
    }

    /// What a symbol's codeword takes up, if `up` is added to its share's bits before the
    /// fraction is cleared.
    #[inline(always)]
    fn taken(share: u32, floor: f32, up: u32) -> f32 {
        let x = f32::from_bits((share + up) & 0xff80_0000);
        let x = if x > floor { x } else { floor };
        if x < 0.5 { x } else { 0.5 }
    }
    /// The sum of [`taken`]. It is exact, as all are multiples of 2^-15, but for shares of 0
    /// with a high `up`, whose 2^-126 is lost in it.
    #[inline(always)]
    fn sum_taken<const N: usize>(shares: &[u32; N], floors: &[f32; N], up: u32) -> f32 {
        let mut sums = [0f32; 16];
        let shares = shares.as_chunks::<16>().0;
        for (shares, floors) in shares.iter().zip(floors.as_chunks::<16>().0) {
            for ((sum, &share), &floor) in sums.iter_mut().zip(shares).zip(floors) {
                *sum += taken(share, floor, up);
            }
        }
        sums.iter().sum()
    }
    /// The most that can be added to the shares' bits, up to a doubling and to its 16th part, so
    /// that they take up no more than `room`; and what they take up then.
    #[inline(always)]
    fn round_up<const N: usize>(
        shares: &[u32; N],
        floors: &[f32; N],
        (mut up, mut sum): (u32, f32),
        room: f32,
    ) -> (u32, f32) {
        for shift in (19..=22).rev() {
            let more = up + (1 << shift);
            let more_sum = sum_taken(shares, floors, more);
            (up, sum) = if more_sum <= room {
                (more, more_sum)
            } else {
                (up, sum)
            };
        }
        (up, sum)
    }

    let sum = sum_taken(&shares, &floors, 0);
    if sum > 1.0 {
        // Many rare symbols, whose lengths were cut to `max_len`.
        return make_code(max_len, freqs, lens, codewords);
    }
    let (up, sum) = round_up(&shares, &floors, (0, sum), 1.0);
    // Now only the symbols that take up no more than is left, and so can double that.
    let left = 1.0 - sum;
    let mut parts = [0f32; N];
    for ((part, share), floor) in parts.iter_mut().zip(&mut shares).zip(&mut floors) {
        *part = taken(*share, *floor, up);
        let fits = *part <= left;
        *share = if fits { *share } else { 0 };
        *floor = if fits { *floor } else { 0.0 };
    }
    let sum = sum_taken(&shares, &floors, up);
    let (up, more) = round_up(&shares, &floors, (up, sum), sum + left);
    let left = left - (more - sum);
    for (((len, &part), &share), &floor) in lens.iter_mut().zip(&parts).zip(&shares).zip(&floors) {
        let again = taken(share, floor, up);
        let part = if again > part { again } else { part };
        // An unused symbol's 0 becomes 127.
        let bits = 127 - (part.to_bits() >> 23) as u8;
        *len = if bits > 15 { 0 } else { bits };
    }
    // What is left, in codewords of `max_len`: shorten the symbol with the shortest codeword
    // that fits in it, until nothing is left. The longest codeword always fits.
    let mut left = (left * (1u32 << max_len) as f32) as i32 as u32;
    while left != 0 {
        let shortest = (max_len - left.ilog2()) as u16;
        let mut best = [u16::MAX; 16];
        for (i, lens) in lens.as_chunks::<16>().0.iter().enumerate() {
            for (j, (best, &len)) in best.iter_mut().zip(lens).enumerate() {
                let len = u16::from(len);
                let key = len << 9 | (16 * i + j) as u16;
                *best = (*best).min(if len >= shortest { key } else { u16::MAX });
            }
        }
        let best = best.iter().fold(u16::MAX, |a, &b| a.min(b));
        left -= 1 << (max_len - u32::from(best >> 9));
        lens[usize::from(best & 0x1ff)] -= 1;
    }

    // Canonical codewords: the first of each length, then in symbol order. The symbols' two
    // halves are numbered side by side, so that one need not wait for the other's last number.
    let (first, second) = lens.split_at(N / 2);
    let mut next = [[0u32; 2]; 16];
    let mut codeword = 0;
    for (len, next) in next
        .iter_mut()
        .enumerate()
        .take(max_len as usize + 1)
        .skip(1)
    {
        let count = |lens: &[u8]| {
            // Bytes are enough to count 144 symbols, and make the most of vectors.
            u32::from(lens.iter().map(|&l| u8::from(l == len as u8)).sum::<u8>())
        };
        *next = [codeword, codeword + count(first)];
        codeword = (next[1] + count(second)) << 1;
    }
    let (first_words, second_words) = codewords.split_at_mut(N / 2);
    let halves = first_words
        .iter_mut()
        .zip(first)
        .zip(second_words.iter_mut().zip(second));
    for ((a, &a_len), (b, &b_len)) in halves {
        let next_a = &mut next[usize::from(a_len & 15)][0];
        *a = *next_a;
        *next_a += 1;
        let next_b = &mut next[usize::from(b_len & 15)][1];
        *b = *next_b;
        *next_b += 1;
    }
    for (codeword, &len) in codewords.iter_mut().zip(&*lens) {
        let reversed = codeword.reverse_bits() >> ((32 - u32::from(len)) & 31);
        *codeword = if len == 0 { 0 } else { reversed };
    }
}

/// Sorts the used symbols by frequency, then by symbol, into `a` as `sym | freq << 10`;
/// sets the lengths of unused symbols to 0, and returns how many symbols are used. A counting
/// sort does most of the work, since most frequencies are small; the symbols in its last
/// bucket, the most frequent, are then sorted fully.
fn sort_symbols(freqs: &[u32], lens: &mut [u8], a: &mut [u32]) -> usize {
    let num_syms = freqs.len();
    let mut counters = [0u32; NUM_LITLEN_SYMS];
    let counters = &mut counters[..num_syms];
    let bucket = |freq: u32| (freq as usize).min(num_syms - 1);
    for &freq in freqs {
        counters[bucket(freq)] += 1;
    }
    // Make the counters the buckets' starts, skipping bucket 0, the unused symbols.
    let mut num_used = 0;
    for counter in &mut counters[1..] {
        let count = *counter;
        *counter = num_used;
        num_used += count;
    }
    for (sym, &freq) in freqs.iter().enumerate() {
        if freq == 0 {
            lens[sym] = 0;
        } else {
            debug_assert!(freq <= MAX_FREQ, "frequency {freq}");
            let slot = &mut counters[bucket(freq)];
            a[*slot as usize] = sym as u32 | freq << NUM_SYMBOL_BITS;
            *slot += 1;
        }
    }
    // The counters are now the buckets' ends: the last bucket starts where the one before
    // it ends. Its entries are distinct, so any sort gives libdeflate's order.
    a[counters[num_syms - 2] as usize..counters[num_syms - 1] as usize].sort_unstable();
    num_used as usize
}

/// Builds the inner nodes of the Huffman tree over `a`'s sorted leaves, in `a` itself:
/// `a[e]` for `e < a.len() - 1` becomes an inner node, the last of them the root, each
/// holding its parent's index (or, while unparented, its frequency) above the symbol bits,
/// which stay as they were. Leaves and unparented inner nodes are each kept in increasing
/// order of frequency, so the two lowest are always among the next two of each.
fn build_tree(a: &mut [u32]) {
    let last = a.len() - 1;
    // The next leaf without a parent, the next inner node without one, and the next inner
    // node to make.
    let (mut i, mut b, mut e) = (0, 0, 0);
    loop {
        let freq = |x: u32| x & FREQ_MASK;
        let new_freq;
        if i < last && (b == e || freq(a[i + 1]) <= freq(a[b])) {
            // Two leaves.
            new_freq = freq(a[i]) + freq(a[i + 1]);
            i += 2;
        } else if b + 2 <= e && (i > last || freq(a[b + 1]) < freq(a[i])) {
            // Two inner nodes.
            new_freq = freq(a[b]) + freq(a[b + 1]);
            a[b] = (e as u32) << NUM_SYMBOL_BITS | (a[b] & SYMBOL_MASK);
            a[b + 1] = (e as u32) << NUM_SYMBOL_BITS | (a[b + 1] & SYMBOL_MASK);
            b += 2;
        } else {
            // A leaf and an inner node.
            new_freq = freq(a[i]) + freq(a[b]);
            a[b] = (e as u32) << NUM_SYMBOL_BITS | (a[b] & SYMBOL_MASK);
            i += 1;
            b += 1;
        }
        a[e] = new_freq | (a[e] & SYMBOL_MASK);
        e += 1;
        // A tree with n leaves has n - 1 inner nodes.
        if e >= last {
            break;
        }
    }
}

/// Counts the codewords of each length from the inner nodes `nodes` that [`build_tree`]
/// made (the root last), overwriting the parent indices with depths. It starts from two
/// codewords of length 1, the root's children, and for each inner node, visited parents
/// first, turns one codeword of its depth into two one deeper. A node deeper than the limit
/// is moved up to the deepest length that still has a codeword to split, which keeps the
/// code complete; it is not optimal, but it is close and rarely needed.
fn compute_length_counts(nodes: &mut [u32], len_counts: &mut [u32; 16], max_len: u32) {
    let root = nodes.len() - 1;
    len_counts.fill(0);
    len_counts[1] = 2;
    nodes[root] &= SYMBOL_MASK;
    for node in (0..root).rev() {
        let parent = (nodes[node] >> NUM_SYMBOL_BITS) as usize;
        let parent_depth = nodes[parent] >> NUM_SYMBOL_BITS;
        let mut depth = parent_depth + 1;
        nodes[node] = (nodes[node] & SYMBOL_MASK) | depth << NUM_SYMBOL_BITS;
        if depth >= max_len {
            depth = max_len;
            loop {
                depth -= 1;
                if len_counts[depth as usize] != 0 {
                    break;
                }
            }
        }
        len_counts[depth as usize] -= 1;
        len_counts[depth as usize + 1] += 2;
    }
}

/// Gives the lengths out in decreasing order to the symbols in increasing order of
/// frequency (the first `num_used` entries of `a`), then assigns canonical codewords in
/// symbol order, overwriting `a`.
fn gen_codewords(
    a: &mut [u32],
    lens: &mut [u8],
    len_counts: &[u32; 16],
    max_len: u32,
    num_used: usize,
) {
    let mut i = 0;
    for len in (1..=max_len).rev() {
        for _ in 0..len_counts[len as usize] {
            lens[(a[i] & SYMBOL_MASK) as usize] = len as u8;
            i += 1;
        }
    }
    debug_assert_eq!(i, num_used);
    assign_codewords(lens, len_counts, a);
}

/// Assigns the canonical code with lengths `lens` (0 for unused symbols) to `codewords`,
/// bit-reversed.
pub(super) fn codewords_from_lens(lens: &[u8], codewords: &mut [u32]) {
    let mut len_counts = [0u32; 16];
    for &len in lens {
        len_counts[usize::from(len)] += 1;
    }
    assign_codewords(lens, &len_counts, codewords);
}

/// [`codewords_from_lens`] with the number of codewords of each length known.
fn assign_codewords(lens: &[u8], len_counts: &[u32; 16], codewords: &mut [u32]) {
    let mut next = [0u32; 16];
    for len in 2..16 {
        next[len] = (next[len - 1] + len_counts[len - 1]) << 1;
    }
    // No branch on unused symbols, which come and go unpredictably: they take `next[0]`,
    // which nothing else uses, and get 0.
    for (codeword, &len) in codewords.iter_mut().zip(lens) {
        let len = usize::from(len) & 15;
        *codeword = reverse_codeword(next[len], len as u32);
        next[len] += 1;
    }
}

/// `codeword`'s low `len` bits (at most 16), reversed; 0 for an unused symbol. x86 has no
/// bit-reverse instruction, so `reverse_bits` takes a dozen; a byte table takes two loads,
/// as in libdeflate.
#[inline]
pub(super) fn reverse_codeword(codeword: u32, len: u32) -> u32 {
    debug_assert!(len <= 16 && (len == 0 || codeword >> len == 0));
    let reversed = u32::from(REVERSED_BYTES[(codeword & 0xff) as usize]) << 8
        | u32::from(REVERSED_BYTES[((codeword >> 8) & 0xff) as usize]);
    reversed.checked_shr(16 - len).unwrap_or(0) & ((1 << len) - 1)
}

/// Each byte with its bits reversed.
static REVERSED_BYTES: [u8; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = (i as u8).reverse_bits();
        i += 1;
    }
    table
};

#[cfg(test)]
mod tests {
    use super::*;

    /// Checks that `lens` is a complete prefix code within `max_len` and that the codewords
    /// are canonical.
    fn check(freqs: &[u32], max_len: u32, lens: &[u8], codewords: &[u32]) {
        let used = freqs.iter().filter(|&&f| f != 0).count();
        let mut kraft = 0u64;
        for (sym, (&len, &freq)) in lens.iter().zip(freqs).enumerate() {
            assert!(u32::from(len) <= max_len, "symbol {sym}: length {len}");
            if used >= 2 {
                assert_eq!(len == 0, freq == 0, "symbol {sym}");
            }
            if len != 0 {
                kraft += 1 << (15 - len);
            }
        }
        assert_eq!(kraft, 1 << 15, "the code is not complete: {lens:?}");
        // Canonical: the codewords, unreversed, increase with (length, symbol).
        let mut syms: Vec<usize> = (0..lens.len()).filter(|&s| lens[s] != 0).collect();
        syms.sort_by_key(|&s| (lens[s], s));
        let natural = |s: usize| reverse_codeword(codewords[s], u32::from(lens[s]));
        for w in syms.windows(2) {
            let (a, b) = (w[0], w[1]);
            let (la, lb) = (u32::from(lens[a]), u32::from(lens[b]));
            assert!(natural(a) << (lb - la) < natural(b) || (la == lb && natural(a) < natural(b)));
        }
    }

    fn build(freqs: &[u32], max_len: u32) -> (Vec<u8>, Vec<u32>) {
        let mut lens = vec![0; freqs.len()];
        let mut codewords = vec![0; freqs.len()];
        make_code(max_len, freqs, &mut lens, &mut codewords);
        check(freqs, max_len, &lens, &codewords);
        (lens, codewords)
    }

    #[test]
    fn few_symbols_get_two_codewords() {
        assert_eq!(build(&[0; 30], 15).0[..3], [1, 1, 0]);
        assert_eq!(build(&[0, 0, 7, 0], 15).0, [1, 0, 1, 0]);
        assert_eq!(build(&[9, 0, 0, 0], 15).0, [1, 1, 0, 0]);
    }

    #[test]
    fn matches_textbook_huffman() {
        // Frequencies 1, 1, 2, 4, 8: lengths 4, 4, 3, 2, 1.
        assert_eq!(build(&[8, 4, 2, 1, 1], 15).0, [1, 2, 3, 4, 4]);
    }

    #[test]
    fn limits_lengths() {
        // Fibonacci frequencies make the deepest unlimited tree.
        let mut freqs = vec![1u32, 1];
        while freqs.len() < 30 {
            freqs.push(freqs[freqs.len() - 1] + freqs[freqs.len() - 2]);
        }
        for max_len in [7, 14, 15] {
            build(&freqs, max_len);
        }
        let (lens, _) = build(&freqs[..19], 7);
        assert_eq!(lens.iter().max(), Some(&7));
    }

    #[test]
    fn random_frequencies() {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        for round in 0..2000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let num_syms = [19, 30, 32, 288][round % 4];
            let max_len = [7, 15, 15, 14][round % 4];
            let freqs: Vec<u32> = (0..num_syms)
                .map(|i| {
                    let r = x.rotate_left(i as u32 * 7);
                    if r & 3 == 0 {
                        0
                    } else {
                        (r >> 8) as u32 % [2, 50, 10_000][round % 3]
                    }
                })
                .collect();
            build(&freqs, max_len);
        }
    }

    /// Codes of [`make_quick_code`] are valid, and nearly as good as [`make_code`]'s.
    #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
    #[test]
    fn quick_codes() {
        fn build_quick<const N: usize>(freqs: &[u32; N], max_len: u32) {
            let (mut lens, mut codewords) = ([1; N], [1; N]);
            make_quick_code(max_len, freqs, &mut lens, &mut codewords);
            check(freqs, max_len, &lens, &codewords);
            let cost = |lens: &[u8]| -> u64 {
                let bits = freqs.iter().zip(lens);
                bits.map(|(&f, &l)| u64::from(f) * u64::from(l)).sum()
            };
            let best = cost(&build(freqs, max_len).0);
            let quick = cost(&lens);
            // The most it loses is about 10%, where two or three symbols take most of the
            // total. `make_code` limits lengths by a heuristic, so it can also be ahead.
            let limit = best * 9 / 8;
            assert!(quick <= limit + 8, "{quick} bits, not {best}: {freqs:?}");
        }
        fn shapes<const N: usize>(max_len: u32) {
            let mut x = 0x9e37_79b9_7f4a_7c15u64;
            for round in 0..if cfg!(miri) { 20 } else { 3000 } {
                // From no symbols to all, with shares from equal to steeply falling, and no more
                // in all than a block has.
                let (used, slope) = (round % (N + 1), round % 13);
                let mut freqs = [0u32; N];
                for i in 0..used {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    let shift = (i * slope / 16).min(15);
                    freqs[(i * 7 + round) % N] =
                        (((x >> 40) as u32 % (65_000 / used as u32)) >> shift) + 1;
                }
                build_quick(&freqs, max_len);
            }
            // One symbol with nearly everything, and the most even code.
            let mut freqs = [1; N];
            build_quick(&freqs, max_len);
            freqs[N / 2] = 65_000;
            build_quick(&freqs, max_len);
        }
        shapes::<288>(14);
        shapes::<32>(15);
        shapes::<32>(7);
    }
}
