use super::*;

/// Exact `sig · 10^er ≥ man · 2^et`; a negative decimal exponent cross-multiplies with 5^|er|.
fn covers_base10(sig: IBig, er: i128, man: IBig, et: i128) -> bool {
    if er >= 0 {
        let pow10 = IBig::from(dashu_int::UBig::from(10u8).pow(er as usize));
        dycmp((sig * pow10, 0), (man, et)) != Less
    } else {
        let five_m = IBig::from(dashu_int::UBig::from(5u8).pow((-er) as usize));
        dycmp((sig, 0), (man * five_m, et + er)) != Less
    }
}

#[test]
fn log2_base_values_are_pinned() {
    const D: i128 = 1_000_000_000_000_000_000; // 10^18
    let assert_bracket = |floor: i128, (l, fb): (u64, u32)| {
        let (l, den) = (l as i128, 1i128 << fb);
        assert!(
            (l + 1) * D > floor * den && l * D < (floor + 1) * den,
            "log2 fixed point {l}/2^{fb} misses [{floor}, {floor}+1)·10^-18"
        );
    };
    assert_bracket(D, log2_base::<2>());
    assert_bracket(1_584_962_500_721_156_181, log2_base::<3>());
    assert_bracket(3_321_928_094_887_362_347, log2_base::<10>());
}

// Representative bases/exponents (power of two, decimal, max base 36) replace the former
// broad base/exponent sweep: the fixed-point log2 bracket must land within one bit.
#[test]
fn generic_base_powers_are_one_bit_tight() {
    fn assert_one_bit_tight<const BASE: Word>() {
        for e in [-5000isize, -257, -3, -1, 1, 2, 255, 4096] {
            let mag = Mag::from_base_pow::<BASE>(e).mul_pow2(-(e as i128));
            let bits = {
                use dashu_base::BitTest as _;
                dashu_int::UBig::from_word(BASE)
                    .pow(e.unsigned_abs())
                    .bit_len()
            } as i128;
            let sh = if e > 0 {
                bits - 1 - e as i128
            } else {
                -(e as i128) - bits
            };
            let v = dy(&mag);
            assert!(
                dycmp(v.clone(), (IBig::ONE, sh)) != Less
                    && dycmp(v, (IBig::ONE, sh + 1)) != Greater,
                "base {BASE} e {e}: not one-bit tight"
            );
        }
    }
    macro_rules! check_base {
        ($base:expr) => {{
            const BASE: Word = $base as Word;
            // a base that does not fit this target's `Word` truncates into a different
            // value (e.g. `1u64 << 40` under 16-bit limbs) — nothing to test there
            if u64::from(BASE) == $base {
                assert_one_bit_tight::<BASE>();
            }
        }};
    }
    check_base!(3);
    check_base!(5);
    check_base!(7);
    check_base!(10);
    check_base!(12);
    check_base!(36);
    check_base!(100);
    check_base!(1u64 << 20);
    check_base!((1u64 << 40) + 1);
}

// The bound side flips with the exponent sign; the oracle is a wider walk of the same shape
// pinning the ceil(e·log2 BASE) bound on representative huge-negative edge exponents.
fn assert_sound_huge_negative<const BASE: Word>() {
    let (_, fb) = log2_base::<BASE>();
    let int_bits: u32 = Word::BITS - 1 - BASE.leading_zeros();
    let mut m: u128 = (BASE as u128) << (63 - int_bits);
    let mut frac: u128 = 0;
    let mut i = fb + 10;
    while i > 0 {
        i -= 1;
        m = (m * m) >> 63;
        if m >> 64 != 0 {
            frac |= 1 << i;
            m >>= 1;
        }
    }
    let wide = (((int_bits as u128) << (fb + 10)) | frac) as i128;
    let lo_ceil = |e: i128| {
        let num = e * wide;
        let den = 1i128 << (fb + 10);
        num.div_euclid(den) + (num.rem_euclid(den) != 0) as i128
    };
    for j in [1isize, 4096] {
        let e = (-(1i128 << fb) - j as i128).max(isize::MIN as i128 + 1) as isize;
        let got = Mag::from_base_pow::<BASE>(e).exp - 1;
        assert!(got >= lo_ceil(e as i128), "base {BASE} e {e}: exponent {got} undershoots");
    }
}

#[test]
fn generic_base_pow_sound_for_huge_negative_exponents() {
    macro_rules! check_base {
        ($base:expr) => {{
            const BASE: Word = $base as Word;
            if u64::from(BASE) == $base {
                assert_sound_huge_negative::<BASE>();
            }
        }};
    }
    check_base!(100);
    check_base!(1000);
}

#[test]
fn to_repr_base10_is_upper_bound() {
    let m = Mag::from_word(7);
    let r = m.to_repr::<10>();
    let (man, et) = dy(&m);
    assert!(covers_base10(r.significand().clone(), r.exponent() as i128, man, et));
    let m = Mag::from_pow2(-100);
    let r = m.to_repr::<10>();
    assert!(r.exponent() >= -50 && !r.significand().is_zero());
    let (man, et) = dy(&m);
    assert!(covers_base10(r.significand().clone(), r.exponent() as i128, man, et));
}
