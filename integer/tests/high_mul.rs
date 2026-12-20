mod helpers;

use dashu_int::{high, UBig, Word};

/// Operand of `len` words with the word value 1 at each listed index.
fn sparse(len: usize, idx: &[usize]) -> UBig {
    let mut w = vec![0 as Word; len];
    for &i in idx {
        w[i] = 1;
    }
    UBig::from_words(&w)
}

/// Check the `mul_high` contract (one-sided value, error bound, exact sticky flag) against the
/// full product.
fn check(a: &UBig, b: &UBig, n: usize) {
    let (wa, wb) = (a.as_words().len(), b.as_words().len());
    let (v, sticky) = high::mul_high(a, b, n);
    let full = a * b;
    let s = (wa + wb - n) * Word::BITS as usize;
    let top = &full >> s;
    assert!(v <= top, "one-sidedness, n = {n}, a = {a:?}, b = {b:?}");
    assert!(&top - &v <= UBig::from(n + 2), "error bound, n = {n}, a = {a:?}, b = {b:?}");
    assert_eq!(sticky, full != (&top << s), "sticky, n = {n}, a = {a:?}, b = {b:?}");
}

#[test]
fn test_mul_high_sticky_sparse_reported() {
    // A low word of one operand times a middle word of the other lands below the window,
    // in a part of the product that the recursive split does not compute.
    check(&sparse(97, &[1, 96]), &sparse(97, &[24, 96]), 97);
    check(&sparse(97, &[1, 96]), &sparse(97, &[23, 96]), 97);
    check(&sparse(97, &[1, 96]), &sparse(97, &[0, 24, 96]), 97);
    check(&sparse(96, &[1, 95]), &sparse(96, &[24, 95]), 96);
    check(&sparse(100, &[50, 99]), &sparse(100, &[1, 99]), 100);
    for n in [126, 127, 200, 380] {
        check(&sparse(n, &[1, n - 1]), &sparse(n, &[95, n - 1]), n);
    }
}

#[test]
fn test_mul_high_sticky_sparse_sweep() {
    // One low/middle word in each operand, placed around the boundaries of the recursive
    // split (l = n / 4, k = n - l), plus the top word.
    for n in [97usize, 100, 131, 200, 385] {
        let (l, k) = (n / 4, n - n / 4);
        let positions = [0, 1, l - 1, l, l + 1, n / 2, k - 2, k - 1, k, n - 2];
        for &i in &positions {
            for &j in &positions {
                let (a, b) = (sparse(n, &[i, n - 1]), sparse(n, &[j, n - 1]));
                check(&a, &b, n);
                // windows narrower than the operands truncate them first
                check(&a, &b, n - 1);
            }
        }
    }
}

/// Check the `mul_low` contract (exact low window, sticky = content above the
/// window) against the full product.
fn check_low(a: &UBig, b: &UBig, n: usize) {
    let (v, sticky) = high::mul_low(a, b, n);
    let full = a * b;
    let mask = (UBig::ONE << (n * Word::BITS as usize)) - 1u32;
    assert_eq!(v, &full & &mask, "window value, n = {n}, a = {a:?}, b = {b:?}");
    assert_eq!(sticky, full > mask, "sticky, n = {n}, a = {a:?}, b = {b:?}");
}

#[test]
fn test_mul_low_matches_full_product() {
    // The block kernel's shape: a window one word wider than each operand.
    for n in [3usize, 4, 8, 16, 33, 40, 97, 100, 131, 200, 385] {
        let a = sparse(n, &[1, n / 2, n - 1]);
        let b = sparse(n, &[0, n / 3, n - 2]);
        check_low(&a, &b, n + 1);
        check_low(&b, &a, n + 1);
        // dense patterns through the recursive split
        let da = {
            let mut w = vec![Word::MAX; n];
            w[0] ^= 0x1234;
            UBig::from_words(&w)
        };
        let db = {
            let mut w = vec![Word::MAX ^ (Word::MAX / 3); n];
            w[n - 1] ^= 0x0f0f as Word;
            UBig::from_words(&w)
        };
        check_low(&da, &db, n + 1);
        check_low(&da, &db, n / 2);
    }
}

#[test]
fn test_mul_low_boundaries() {
    let small = ubig!(0xfedc_ba98_7654_3211);
    // full coverage is exact with a false flag
    check_low(&small, &small, 2);
    // everything above an empty window
    let (v, sticky) = high::mul_low(&small, &small, 0);
    assert_eq!(v, UBig::ZERO);
    assert!(sticky);
    // zero operands
    let (v, sticky) = high::mul_low(&UBig::ZERO, &small, 3);
    assert_eq!(v, UBig::ZERO);
    assert!(!sticky);
    // a product with content above the window: a two-word window of a
    // two-word-by-two-word product
    let two = UBig::from_words(&[Word::MAX; 2]);
    let (v, sticky) = high::mul_low(&two, &two, 2);
    assert_eq!(v, &(&two * &two) & &((UBig::ONE << (2 * Word::BITS as usize)) - 1u32));
    assert!(sticky);
}
