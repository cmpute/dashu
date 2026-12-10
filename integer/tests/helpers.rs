//! Helpers shared by the integration-test files.

use dashu_int::{UBig, Word};

pub const WORD_BITS: usize = Word::BITS as usize;

/// Run `f` with the environment variables set, restoring the process
/// environment afterwards. The values are process-global: only one test per
/// binary may use this at a time.
pub fn with_env<T>(vars: &[(&str, &str)], f: impl FnOnce() -> T) -> T {
    for (name, value) in vars {
        std::env::set_var(name, value);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    for (name, _) in vars {
        std::env::remove_var(name);
    }
    match result {
        Ok(v) => v,
        Err(e) => {
            let message = e
                .downcast_ref::<String>()
                .map(String::as_str)
                .or_else(|| e.downcast_ref::<&str>().copied())
                .unwrap_or_default();
            panic!("panicked with {:?}: {}", vars, message)
        }
    }
}

/// `2^(p words) - 1` and `2^(q words) - 3`
pub fn operands(p: usize, q: usize) -> (UBig, UBig) {
    (
        (UBig::ONE << (WORD_BITS * p)) - UBig::ONE,
        (UBig::ONE << (WORD_BITS * q)) - UBig::from(3u8),
    )
}

/// `(2^P - 1)(2^Q - 3) = 2^(P+Q) - 3*2^P - 2^Q + 3`, with no big
/// multiplication involved (an independent oracle).
pub fn product(p: usize, q: usize) -> UBig {
    (UBig::ONE << (WORD_BITS * (p + q)))
        - (UBig::from(3u8) << (WORD_BITS * p))
        - (UBig::ONE << (WORD_BITS * q))
        + UBig::from(3u8)
}

/// `(2^P - 1)^2 = 2^(2P) - 2^(P+1) + 1`
pub fn square(p: usize) -> UBig {
    (UBig::ONE << (2 * WORD_BITS * p)) - (UBig::ONE << (WORD_BITS * p + 1)) + UBig::ONE
}
