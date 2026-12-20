//! Fixed tests for `Display`/`Debug` formatting and `FromStr` parsing.

mod helpers;
use dashu_base::ParseError;
use dashu_cmplx::CBig;
use dashu_float::round::mode;
use dashu_float::FBig;

type C = CBig<mode::HalfAway, 10>;

// --- Display / Debug ---

#[test]
fn display_algebraic() {
    assert_eq!(format!("{}", cbig!(0, 0)), "0");
    assert_eq!(format!("{}", cbig!(5, 0)), "5");
    assert_eq!(format!("{}", cbig!(0, 1)), "i");
    assert_eq!(format!("{}", cbig!(0, -1)), "-i");
    assert_eq!(format!("{}", cbig!(0, 4)), "4i");
    assert_eq!(format!("{}", cbig!(0, -4)), "-4i");
    assert_eq!(format!("{}", cbig!(1, 2)), "1+2i");
    assert_eq!(format!("{}", cbig!(-3, -4)), "-3-4i");
    assert_eq!(format!("{}", cbig!(1, 1)), "1+i");
    assert_eq!(format!("{}", cbig!(2, -1)), "2-i");
}

#[test]
fn display_constants() {
    assert_eq!(format!("{}", C::I), "i");
    assert_eq!(format!("{}", C::ONE), "1");
    assert_eq!(format!("{}", C::ZERO), "0");
}

#[test]
fn debug_structured() {
    let z = C::from_parts(FBig::from(3), FBig::from(4));
    let s = format!("{:?}", z);
    assert!(s.starts_with("re:3 * 10 ^ 0 im:4 * 10 ^ 0 (prec:"), "{s}");
}

#[test]
fn debug_parts_are_base_agnostic() {
    // A base-2 part's `Display` is native binary positional (`0.1` = one half), which
    // reads as garbage when glanced at as decimal — `CBig`'s `Debug` must render its
    // parts through `FBig`'s `Debug` (`significand * base ^ exponent`) instead.
    let z = CBig::<mode::HalfEven, 2>::from_parts(
        FBig::<mode::HalfEven, 2>::try_from(0.5).unwrap(),
        FBig::<mode::HalfEven, 2>::try_from(0.25).unwrap(),
    );
    let s = format!("{z:?}");
    assert!(
        s.starts_with("re:1 * 2 ^ -1 im:1 * 2 ^ -2 (prec:"),
        "binary positional leaked into Debug: {s}"
    );
}

#[test]
fn display_signed_zero() {
    // Signed-zero components: a vanishing `±0` term is dropped from the algebraic form, and
    // the surviving component inherits FBig's `-0` rule — `-0` always carries its sign, as
    // `f64`'s does.
    type F = FBig<mode::HalfAway, 10>;
    let n0 = || -F::ZERO; // -0
    let p0 = || F::ZERO; // +0
    let mk = |re: F, im: F| C::from_parts(re, im);

    // a vanishing ±0 term is dropped; the surviving -0 keeps its sign
    assert_eq!(format!("{}", mk(n0(), p0())), "-0"); // (-0, 0)
    assert_eq!(format!("{}", mk(p0(), n0())), "0"); // ( 0,-0) im dropped, re is +0
    assert_eq!(format!("{}", mk(n0(), n0())), "-0"); // (-0,-0)
    assert_eq!(format!("{}", mk(n0(), F::from(5))), "5i"); // (-0, 5) re dropped
    assert_eq!(format!("{}", mk(F::from(3), n0())), "3"); // ( 3,-0) im dropped
    assert_eq!(format!("{}", mk(F::from(-3), n0())), "-3");

    // the `+` flag is a no-op on an already-signed zero
    assert_eq!(format!("{:+}", mk(n0(), p0())), "-0");
    assert_eq!(format!("{:+}", mk(n0(), n0())), "-0");

    // Debug renders both components via FBig Debug (sig×base^exp), which carries no sign
    // on a zero significand — the -0 sign is only visible through Display
    let s = format!("{:?}", mk(n0(), n0()));
    assert!(s.starts_with("re:0 * 10 ^"), "got {s}");
}

// --- FromStr ---

fn parse_ok(s: &str) -> C {
    s.parse()
        .unwrap_or_else(|e| panic!("failed to parse {s:?}: {e:?}"))
}

#[test]
fn roundtrip_display_fromstr() {
    let cases = [
        "0", "5", "-7i", "i", "-i", "1+2i", "-3-4i", "1+i", "2-i", "4i",
    ];
    for s in cases {
        let z: C = parse_ok(s);
        assert_eq!(format!("{}", z), s, "roundtrip failed for {s:?}");
    }
}

#[test]
fn pure_real() {
    let z: C = "5".parse().unwrap();
    assert!(z.im().is_pos_zero());
    assert_eq!(z.re().significand(), &5.into());
}

#[test]
fn pure_imaginary_unit() {
    let z: C = "i".parse().unwrap();
    assert!(z.re().is_pos_zero());
    assert_eq!(z.im().significand(), &1.into());

    let z: C = "-i".parse().unwrap();
    assert_eq!(z.im().significand(), &(-1i32).into());
}

#[test]
fn malformed_rejected() {
    // structurally malformed inputs return InvalidSyntax
    assert_eq!("(1 2)".parse::<C>().unwrap_err(), ParseError::InvalidSyntax); // MPC form
    assert_eq!("ii".parse::<C>().unwrap_err(), ParseError::InvalidSyntax); // multiple 'i'
    assert_eq!("1+2ii".parse::<C>().unwrap_err(), ParseError::InvalidSyntax); // multiple 'i'
    assert_eq!("i5".parse::<C>().unwrap_err(), ParseError::InvalidSyntax); // 'i' not trailing
    assert_eq!("1+2".parse::<C>().unwrap_err(), ParseError::InvalidDigit); // 'i' required
    assert_eq!("".parse::<C>().unwrap_err(), ParseError::NoDigits);
}

#[test]
fn display_infinity() {
    let pos = C::from(FBig::<mode::HalfAway, 10>::INFINITY);
    assert_eq!(format!("{}", pos), "inf");

    let neg = C::from(FBig::<mode::HalfAway, 10>::NEG_INFINITY);
    assert_eq!(format!("{}", neg), "-inf");
}
