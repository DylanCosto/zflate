//! Times the ordinary decoder, the branch-free one and libdeflate on the BGZF
//! blocks of each file, taking turns in a new order each round, and checks every output.
//!
//! `cargo run --release --example compare -- [rounds] <file>...`

#[path = "../benches/support/corpus.rs"]
mod corpus;

use std::hint::black_box;
use std::time::Instant;

const NAMES: [&str; 3] = ["libdeflate", "ordinary", "branchless"];

fn main() {
    let mut args = std::env::args().skip(1).peekable();
    let rounds = args
        .next_if(|a| a.parse::<usize>().is_ok())
        .map_or(9, |a| a.parse().expect("rounds"));
    println!(
        "{:<18} {:>6} {:>10} {:>10} {:>10}  {:>9} {:>9}",
        "file", "ratio", NAMES[0], NAMES[1], NAMES[2], "vs ord.", "vs libd."
    );
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    for path in args {
        // SAFETY: nothing else in this process reads or writes the environment.
        unsafe { std::env::set_var("ZFLATE_CORPUS", &path) };
        let file = corpus::files().pop().expect("corpus file");
        let mut ordinary = zflate::Decompressor::new();
        ordinary.set_branchless(false).unwrap();
        let mut branchless = zflate::Decompressor::new();
        branchless.set_branchless(true).unwrap();
        let mut l = libdeflater::Decompressor::new();
        let mut out = vec![0; 65_536];
        let mut run = |which: usize, check: bool| {
            let start = Instant::now();
            for b in &file.blocks {
                let out = &mut out[..b.len];
                let n = match which {
                    0 => l.deflate_decompress(&b.deflate, out).unwrap(),
                    1 => ordinary.deflate_decompress(&b.deflate, out).unwrap(),
                    _ => branchless
                        .deflate_decompress_branchless(&b.deflate, out)
                        .unwrap(),
                };
                if check {
                    assert_eq!((n, zflate::crc32(0, &out[..n])), (b.len, b.crc32));
                }
                black_box(n);
            }
            start.elapsed().as_secs_f64()
        };
        for which in 0..3 {
            run(which, true);
        }
        let mut times = [const { Vec::new() }; 3];
        for _ in 0..rounds {
            let mut order = [0, 1, 2];
            for i in (1..3).rev() {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                order.swap(i, (seed % (i as u64 + 1)) as usize);
            }
            for which in order {
                times[which].push(run(which, false));
            }
        }
        let bytes = file.inflated_len() as f64;
        let speed = times.map(|mut t| {
            t.sort_by(f64::total_cmp);
            bytes / t[t.len() / 2] / f64::from(1 << 30)
        });
        println!(
            "{:<18} {:>6.2} {:>10.3} {:>10.3} {:>10.3}  {:>8.1}% {:>8.1}%",
            file.name,
            bytes / file.deflated_len() as f64,
            speed[0],
            speed[1],
            speed[2],
            100.0 * speed[2] / speed[1],
            100.0 * speed[2] / speed[0]
        );
    }
}
