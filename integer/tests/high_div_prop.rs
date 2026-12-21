//! Bounded property test for the public short-division error contract.

use dashu_base::BitTest;
use dashu_int::{UBig, Word};
use proptest::prelude::*;

mod helpers;
use helpers::check_div_high_case as check_case;

// Generate the denominator directly at a valid width. The numerator is resized
// to the required bit length at every band edge, including after shrinking.
const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]
    #[test]
    fn quotient_error_bound(
        (n, mut denominator, numerator) in (2usize..97).prop_flat_map(|n| (
            Just(n),
            prop::collection::vec(any::<Word>(), 2..=n),
            prop::collection::vec(any::<Word>(), 2 * n + 1),
        ))
    ) {
        *denominator.last_mut().unwrap() |= 1;
        let denom = UBig::from_words(&denominator);
        let raw = UBig::from_words(&numerator);
        for sigma in -2..=2isize {
            let bits = (denom.bit_len() + n * Word::BITS as usize) as isize - sigma;
            let top = UBig::ONE << (bits as usize - 1);
            let numer = (&raw & (&top - UBig::ONE)) | top;
            check_case(numer.as_words(), &denominator, n);
        }
    }
}
