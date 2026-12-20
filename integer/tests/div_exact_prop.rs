//! Bounded property checks that `div_exact` and `is_multiple_of` agree with the
//! general remainder-based divisibility test (moved from the fuzz crate).

mod helpers;
use dashu_base::{DivExact, DivRem};
use dashu_int::{UBig, Word};
use proptest::prelude::*;

fn ubig_strategy(max_words: usize) -> impl Strategy<Value = UBig> {
    prop::collection::vec(any::<Word>(), 0..max_words).prop_map(|mut words| {
        while words.last() == Some(&0) {
            words.pop();
        }
        if words.is_empty() {
            UBig::ZERO
        } else {
            UBig::from_words(&words)
        }
    })
}

const BASE_CASES: u32 = 4096;

proptest! {
    #![proptest_config(helpers::proptest_config(BASE_CASES))]

    #[test]
    fn ubig_div_exact_matches_div_rem(
        a in ubig_strategy(4),
        b in ubig_strategy(5).prop_filter("nonzero", |b| !b.is_zero()),
    ) {
        let is_multiple = a.is_multiple_of(&b);
        let d = a.clone().div_exact(b.clone(), &());
        let (q, r) = a.div_rem(&b);
        let exact = r.is_zero();
        let expected = if exact { Some(q) } else { None };
        prop_assert_eq!(d, expected);
        prop_assert_eq!(is_multiple, exact);
    }
}
