use dashu_base::UnsignedAbs;
use dashu_int::IBig;

struct Repr {
    significand: IBig,
}

fn main() {
    let a = std::hint::black_box(IBig::from(-12));
    let repr = std::hint::black_box(Repr {
        significand: IBig::from(-12),
    });
    let r = std::hint::black_box(&a);

    let _ = r.clone().unsigned_abs();
    let _ = (&a).clone().unsigned_abs();
    // Not flagged: on a field expression the direct call resolves to the by-value
    // implementation, so the clone is the only copy behind the borrow.
    let _ = repr.significand.clone().unsigned_abs();
    // Not flagged: the clone is the only copy of the owned value.
    let _ = a.clone().unsigned_abs();
}
