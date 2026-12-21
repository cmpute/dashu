//! Caller for the hidden tuning harness (`dashu_int::tuning_bench`).
//!
//! Run an entry with:
//! ```sh
//! cargo bench -p dashu-int --features tuning --bench tuning -- <name>
//! ```
//! Use `list` to print the entry names, and add `--features tuning,fma-ntt`
//! on a fused 64-bit target for the FMA entries. `RUSTFLAGS="-C target-cpu=native"`
//! is recommended for meaningful timings.

fn main() {
    let args: Vec<String> = std::env::args()
        .skip(1)
        .filter(|arg| arg != "--bench" && arg != "--")
        .collect();
    match args.as_slice() {
        [cmd] if cmd == "list" || cmd == "--list" => {
            for name in dashu_int::tuning_bench::entries() {
                println!("{name}");
            }
        }
        [name] => {
            if let Err(err) = dashu_int::tuning_bench::validate(name)
                .and_then(|()| dashu_int::tuning_bench::run(name))
            {
                eprintln!("error: {err}");
                std::process::exit(1);
            }
        }
        _ => {
            eprintln!("usage: tuning <name> | list");
            eprintln!("entries:");
            for name in dashu_int::tuning_bench::entries() {
                eprintln!("  {name}");
            }
            std::process::exit(2);
        }
    }
}
