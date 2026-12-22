//! Compresses or decompresses a BGZF file of any size on several threads, as `bgzip -@` does.
//!
//! `cargo run --release --example bgzf -- <compress|decompress> <in> <out> [threads] [level]`
//!
//! `threads` defaults to the number of CPUs, and `level` to 1.

use std::{fs::File, thread};

use zflate::{CompressionLevel, bgzf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [mode, from, to, rest @ ..] = &args[..] else {
        return Err("usage: bgzf <compress|decompress> <in> <out> [threads] [level]".into());
    };
    let threads = match rest.first() {
        Some(threads) => threads.parse()?,
        None => thread::available_parallelism()?,
    };
    let level = rest.get(1).map_or(Ok(1), |level| level.parse())?;
    let level = CompressionLevel::new(level).ok_or("the level is 0 to 12")?;
    match mode.as_str() {
        "compress" => {
            bgzf::compress_stream(File::open(from)?, File::create(to)?, level, threads)?;
        }
        "decompress" => {
            let found = bgzf::decompress_stream(File::open(from)?, File::create(to)?, threads)?;
            if !found.has_eof_marker {
                eprintln!("warning: {from} has no end marker, and may be cut off");
            }
        }
        _ => return Err(format!("compress or decompress, not {mode}").into()),
    }
    Ok(())
}
