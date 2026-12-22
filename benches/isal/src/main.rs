//! Races zflate's compressors against ISA-L's on the blocks of BGZF files. See README.md.

#[path = "../../support/corpus.rs"]
mod corpus;

use std::{
    collections::BTreeMap,
    ffi::{CStr, c_char, c_void},
    hint::black_box,
    path::Path,
    process::Command,
    time::Instant,
};

unsafe extern "C" {
    fn isal_version() -> *const c_char;
    fn isal_new(level: u32) -> *mut c_void;
    fn isal_compress(c: *mut c_void, i: *const u8, len: u32, out: *mut u8, room: u32) -> usize;
}

const USAGE: &str = "usage: isal-race [-n RUNS] [-r ROUNDS] [-m MB] [-c CODEC,...] FILE...
  RUNS     processes per file, whose spread shows the noise (default 10)
  ROUNDS   timings per process, of which the fastest counts (default 5)
  MB       how much of each file to use, compressed, from its middle (default 8)
  FILE     BGZF; FILE@0.2 centres the window at 20% of it
  CODECs   isal0-3, fast (try_new_fast), ordinary (level 1 without AVX2's parser),
           zflate0-12, libdeflate0-12; the others are compared with the first
           (default isal1,fast,ordinary)";

type Codec = Box<dyn FnMut(&[u8], &mut [u8]) -> usize>;

fn codec(name: &str) -> Codec {
    let split = name
        .find(|c: char| c.is_ascii_digit())
        .unwrap_or(name.len());
    let level: u32 = name[split..].parse().unwrap_or(0);
    let zflate = |mut c: zflate::Compressor| -> Codec {
        Box::new(move |data, out| c.deflate_compress(data, out).expect("zflate compresses"))
    };
    match &name[..split] {
        "fast" => zflate(zflate::Compressor::try_new_fast().expect("memory")),
        "ordinary" => zflate(zflate::Compressor::try_new_ordinary_level_1().expect("memory")),
        "zflate" => {
            let level = zflate::CompressionLevel::new(level as u8).expect("a zflate level");
            zflate(zflate::Compressor::new(level))
        }
        "libdeflate" => {
            let level = libdeflater::CompressionLvl::new(level as i32).expect("a level");
            let mut c = libdeflater::Compressor::new(level);
            Box::new(move |data, out| c.deflate_compress(data, out).expect("it compresses"))
        }
        "isal" => {
            // SAFETY: it takes any level, and fails with a null pointer.
            let c = unsafe { isal_new(level) };
            assert!(!c.is_null(), "ISA-L has levels 0 to 3");
            Box::new(move |data, out| {
                let (len, room) = (data.len() as u32, out.len() as u32);
                // SAFETY: `c` is from `isal_new`, and the pointers are to `len` bytes and `room`.
                let n = unsafe { isal_compress(c, data.as_ptr(), len, out.as_mut_ptr(), room) };
                assert!(n > 0, "ISA-L compresses");
                n
            })
        }
        _ => panic!("unknown codec {name}\n{USAGE}"),
    }
}

/// The file's blocks, uncompressed.
fn blocks(path: &str, mb: usize) -> Vec<Vec<u8>> {
    // SAFETY: there is one thread.
    unsafe {
        std::env::set_var("ZFLATE_CORPUS", path);
        std::env::set_var("ZFLATE_WINDOW_MB", mb.to_string());
    }
    let file = corpus::files().pop();
    let file = file.unwrap_or_else(|| panic!("cannot read {path}"));
    let mut d = libdeflater::Decompressor::new();
    let inflate = |b: &corpus::Block| {
        let mut data = vec![0; b.len];
        d.deflate_decompress(&b.deflate, &mut data)
            .expect("a valid block");
        data
    };
    let blocks = file.blocks.iter().filter(|b| b.len > 0);
    blocks.map(inflate).collect()
}

/// One process: prints each codec's MiB/s and output size, having checked its output.
fn child(rounds: usize, mb: usize, names: &str, path: &str) {
    let blocks = blocks(path, mb);
    let total: usize = blocks.iter().map(Vec::len).sum();
    let mut out = vec![0; 200_000];
    let mut check = libdeflater::Decompressor::new();
    let mut codecs: Vec<_> = names.split(',').map(codec).collect();
    let mut sizes = vec![0; codecs.len()];
    for (codec, size) in codecs.iter_mut().zip(&mut sizes) {
        for data in &blocks {
            let n = codec(data, &mut out);
            let mut back = vec![0; data.len()];
            let len = check.deflate_decompress(&out[..n], &mut back);
            assert!(
                len == Ok(data.len()) && back == *data,
                "{path}: wrong output"
            );
            *size += n;
        }
    }
    let mut best = vec![f64::MAX; codecs.len()];
    let seed = std::process::id() as usize;
    for round in 0..rounds {
        for i in 0..codecs.len() {
            // Each round starts with another codec, and goes the other way.
            let i = if round % 2 == 0 {
                i
            } else {
                codecs.len() - 1 - i
            };
            let k = (seed + round / 2 + i) % codecs.len();
            let start = Instant::now();
            for data in &blocks {
                black_box(codecs[k](data, &mut out));
            }
            best[k] = best[k].min(start.elapsed().as_secs_f64());
        }
    }
    for (seconds, size) in best.iter().zip(&sizes) {
        println!("{} {size} {total}", total as f64 / 1_048_576.0 / seconds);
    }
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    (values[(n - 1) / 2] + values[n / 2]) / 2.0
}

fn main() {
    let (mut runs, mut rounds, mut mb) = (10, 5, 8);
    let mut names = String::from("isal1,fast,ordinary");
    let (mut paths, mut is_child) = (Vec::new(), false);
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        let mut value = || args.next().expect(USAGE);
        match &arg[..] {
            "-n" => runs = value().parse().expect(USAGE),
            "-r" => rounds = value().parse().expect(USAGE),
            "-m" => mb = value().parse().expect(USAGE),
            "-c" => names = value(),
            "--child" => is_child = true,
            _ if arg.starts_with('-') => panic!("{USAGE}"),
            _ => paths.push(arg),
        }
    }
    assert!(!paths.is_empty() && runs > 0 && rounds > 0, "{USAGE}");
    if is_child {
        return child(rounds, mb, &names, &paths[0]);
    }

    let names: Vec<&str> = names.split(',').collect();
    // SAFETY: it returns a constant string.
    let version = unsafe { CStr::from_ptr(isal_version()) };
    println!("{}", cpu());
    println!(
        "ISA-L {}, {runs} processes, {mb} MB of each file, compressed\n",
        version.to_string_lossy()
    );
    println!(
        "| File | Codec | MiB/s | Speed against {0} (range, sd) | Size | Size against {0} |",
        names[0]
    );
    println!("|---|---|---:|---:|---:|---:|");
    // The runs take turns with the files, so that a disturbance does not hit one file only.
    let mut results: BTreeMap<(usize, usize), Vec<(f64, f64)>> = BTreeMap::new();
    let mut sizes = BTreeMap::new();
    for _ in 0..runs {
        for (f, path) in paths.iter().enumerate() {
            let me = std::env::current_exe().expect("a path");
            let mut run = Command::new(me);
            run.args(["--child", "-r", &rounds.to_string(), "-m", &mb.to_string()]);
            let output = run
                .args(["-c", &names.join(","), path])
                .output()
                .expect("a process");
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let text = String::from_utf8(output.stdout).expect("numbers");
            let mut first = None;
            for (k, line) in text.lines().enumerate() {
                let n: Vec<f64> = line
                    .split(' ')
                    .map(|n| n.parse().expect("a number"))
                    .collect();
                let first = *first.get_or_insert(n[0]);
                results
                    .entry((f, k))
                    .or_default()
                    .push((n[0], n[0] / first));
                sizes.insert((f, k), (n[1], n[2]));
            }
        }
    }
    for ((f, k), runs) in &results {
        let (mut speeds, mut ratios): (Vec<_>, Vec<_>) = runs.iter().copied().unzip();
        let (speed, ratio) = (median(&mut speeds), median(&mut ratios));
        let mean = ratios.iter().sum::<f64>() / ratios.len() as f64;
        let var = ratios.iter().map(|r| (r - mean).powi(2)).sum::<f64>();
        let sd = (var / (ratios.len().max(2) - 1) as f64).sqrt();
        let (size, total) = sizes[&(*f, *k)];
        let file = Path::new(&paths[*f])
            .file_name()
            .expect("a file")
            .to_string_lossy();
        println!(
            "| {file} | {} | {speed:.0} | {ratio:.3}× ({:.3}–{:.3}, {sd:.3}) | {:.4} | {:+.2}% |",
            names[*k],
            ratios[0],
            ratios[ratios.len() - 1],
            size / total,
            100.0 * (size / sizes[&(*f, 0)].0 - 1.0)
        );
    }
}

/// The CPU's name, and which of the instructions that matter here it has. ISA-L picks its code by
/// the CPU; zflate's fast level has AVX2 code and portable code.
fn cpu() -> String {
    let info = std::fs::read_to_string("/proc/cpuinfo").unwrap_or_default();
    let name = info
        .lines()
        .find_map(|l| l.strip_prefix("model name")?.split(':').nth(1));
    let mut text = name.unwrap_or(std::env::consts::ARCH).trim().to_string();
    #[cfg(target_arch = "x86_64")]
    for (name, has) in [
        ("AVX2", is_x86_feature_detected!("avx2")),
        ("AVX-512", is_x86_feature_detected!("avx512bw")),
    ] {
        text += &format!(", {name} {}", if has { "yes" } else { "no" });
    }
    text
}
