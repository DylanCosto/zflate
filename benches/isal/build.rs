//! Compiles the calls to ISA-L and links it, from `ISAL_PREFIX` if set (the folder with its
//! `include` and `lib`), or else from where the system has it.

fn main() {
    println!("cargo::rerun-if-changed=src/isal.c");
    println!("cargo::rerun-if-env-changed=ISAL_PREFIX");
    let mut build = cc::Build::new();
    if let Ok(prefix) = std::env::var("ISAL_PREFIX") {
        build.include(format!("{prefix}/include"));
        println!("cargo::rustc-link-search=native={prefix}/lib");
        println!("cargo::rustc-link-arg=-Wl,-rpath,{prefix}/lib");
    }
    build.file("src/isal.c").compile("isal_calls");
    println!("cargo::rustc-link-lib=isal");
}
