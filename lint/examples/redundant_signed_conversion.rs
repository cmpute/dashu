use dashu_int::{IBig, UBig};

// A function of this crate that happens to be called like a conversion is not one.
fn from(n: UBig) -> IBig {
    IBig::from(n)
}

fn patterns(value: &IBig, other: &UBig, owned: UBig) {
    // Either side of the mixing operators.
    let _ = value * IBig::from(other.clone());
    let _ = IBig::from(owned.clone()) * value;
    let _ = value - IBig::from(other.clone());
    let _ = IBig::from(other.clone()) - value;
    let _ = value / IBig::from(other.clone());
    let _ = value + IBig::from(other.clone());
    let _ = value & IBig::from(other.clone());
    let _ = IBig::from(other.clone()) | value;
    let _ = IBig::from(other.clone()) ^ value;
    // `%` keeps the type of its left operand: only the right operand mixes.
    let _ = value % IBig::from(other.clone());
    // The compound assignments of a signed integer.
    let mut a = value.clone();
    a += IBig::from(other.clone());
    a %= IBig::from(other.clone());
    a /= IBig::from(other.clone());
    a ^= IBig::from(other.clone());
}

fn negative_cases(value: &IBig, other: &UBig, owned: UBig, n: u64) {
    // `%` with the converted integer on the left: the mixed operator returns the unsigned type.
    let _ = IBig::from(owned.clone()) % value;
    // Both operands converted: one of the conversions is needed.
    let _ = IBig::from(other.clone()) * IBig::from(owned.clone());
    let _ = IBig::from(owned.clone()) + IBig::from(other.clone());
    // The other operand is a `UBig`: the conversion makes the result signed.
    let _ = IBig::from(owned.clone()) * other;
    // A conversion of a primitive integer is `redundant_big_conversion`'s.
    let _ = value * IBig::from(n);
    let _ = value * IBig::from(UBig::from_word(n));
    // Comparisons do not mix the types.
    let _ = *value == IBig::from(other.clone());
    let _ = IBig::from(owned.clone()) < *value;
    // Shifts do not take a big integer.
    let _ = IBig::from(owned.clone()) << 3;
    // The compound assignment of an unsigned integer keeps its type.
    let mut b = other.clone();
    b %= IBig::from(owned.clone());
    // Not a conversion of `dashu-int`.
    let _ = value * from(other.clone());
    // Not an operator.
    let _ = IBig::from(owned);
}

fn main() {
    let (value, other) = (IBig::from(3), UBig::from(4u8));
    patterns(&value, &other, UBig::from(5u8));
    negative_cases(&value, &other, UBig::from(5u8), 5);
}
