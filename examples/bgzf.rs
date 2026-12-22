//! Compresses or decompresses a BGZF file of any size, a part at a time, from standard input to
//! standard output.
//!
//! `cargo run --release --example bgzf -- <compress|decompress> [threads] [level] < in > out`
//!
//! `threads` defaults to the number of CPUs, and `level` to 1. It does not read or write while it
//! works on a part: with many threads, a program that does, as bgzip, is faster.

use std::{
    io::{self, Read, Write},
    num::NonZero,
    thread,
};

use zflate::{
    CompressionLevel,
    bgzf::{EOF_MARKER, MAX_BLOCK_DATA, ParallelCompressor, ParallelDecompressor},
};

/// The bytes read at a time: whole blocks' data when compressing.
const PART: usize = 512 * MAX_BLOCK_DATA;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let threads = match args.get(1) {
        Some(n) => n.parse()?,
        None => thread::available_parallelism()?,
    };
    let level = args.get(2).map_or(Ok(1), |level| level.parse())?;
    let level = CompressionLevel::new(level).ok_or("the level is 0 to 12")?;
    let (from, to) = (io::stdin().lock(), io::stdout().lock());
    match args.first().map(String::as_str) {
        Some("compress") => compress(from, to, level, threads)?,
        Some("decompress") => decompress(from, to, threads)?,
        _ => return Err("usage: bgzf <compress|decompress> [threads] [level]".into()),
    }
    Ok(())
}

fn compress(
    mut from: impl Read,
    mut to: impl Write,
    level: CompressionLevel,
    threads: NonZero<usize>,
) -> io::Result<()> {
    let mut compressor = ParallelCompressor::new(level, threads);
    let (mut input, mut output) = (Vec::new(), Vec::new());
    while from.by_ref().take(PART as u64).read_to_end(&mut input)? > 0 {
        compressor.compress(&input, &mut output);
        to.write_all(&output)?;
        input.clear();
    }
    to.write_all(&EOF_MARKER)?;
    to.flush()
}

fn decompress(mut from: impl Read, mut to: impl Write, threads: NonZero<usize>) -> io::Result<()> {
    let mut decompressor = ParallelDecompressor::new(threads);
    let (mut input, mut output) = (Vec::new(), Vec::new());
    let mut ends_with_marker = false;
    while from.by_ref().take(PART as u64).read_to_end(&mut input)? > 0 {
        let used = decompressor
            .decompress(&input, &mut output)
            .map_err(io::Error::other)?;
        to.write_all(&output)?;
        if used > 0 {
            ends_with_marker = input[..used].ends_with(&EOF_MARKER);
        }
        // The start of a block whose end is in the next part.
        input.drain(..used);
    }
    if !input.is_empty() {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    if !ends_with_marker {
        eprintln!("warning: no end marker: the file may be cut off");
    }
    to.flush()
}
